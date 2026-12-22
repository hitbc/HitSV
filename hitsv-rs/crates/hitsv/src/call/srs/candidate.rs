//! Project an assembled short-read contig onto the local reference and
//! reconcile CIGAR gap lengths with offsets independently suggested by reads.
use super::super::variant::{Contig, Variant};
use super::{
    coverage::Coverage,
    greedy::{self, Assembly},
    reads::{Fragment, Segment},
    signal::{Kind, Pair},
};
use crate::{
    alignment::{Aligner, Op, Path, SCAFFOLD_AXIS},
    cli::Call,
};
use anyhow::Result;
use std::sync::Arc;

fn lengths(pos: &[(i64, usize)]) -> Vec<i64> {
    let mut del = 0;
    let mut ins = 0;
    let mut v = vec![];
    for w in pos.windows(2) {
        let d = w[0].0 - w[1].0;
        if d < 0 {
            del += d;
        } else {
            ins += d;
        }
        v.push(d);
    }
    for d in [del, ins, ins + del] {
        if d != 0 && !v.contains(&d) {
            v.push(d);
        }
    }
    v
}

fn suggestion(len: i64, suggestions: &[i64]) -> Option<i64> {
    suggestions
        .iter()
        .copied()
        .filter(|&s| {
            let d = len.abs_diff(s);
            s.signum() == len.signum() && (d <= 8 || d * 100 <= s.unsigned_abs() * 12)
        })
        .min_by_key(|&s| len.abs_diff(s))
}

#[derive(Clone, Copy)]
pub(super) enum Source<'a> {
    Local,
    Tail(&'a Segment),
    Remote,
}

pub struct Region<'a> {
    pub cfg: &'a Call,
    pub genome: &'a [u8],
    pub pair: Pair,
    pub read_len: usize,
}

impl Region<'_> {
    /// Infer candidate lengths from read placements before dynamic
    /// programming. Select the target span and band from the source of
    /// the assembly, then project the selected gaps to reference coordinates.
    pub fn realign(
        &self,
        assembly: &Assembly,
        reads: &[Fragment],
        aligner: &mut Aligner,
        repeated: &mut bool,
        source: Source<'_>,
    ) -> Result<Vec<Variant>> {
        let positions = greedy::suggestions(assembly, reads);
        tracing::trace!(
            k = assembly.k,
            size = assembly.bases.len(),
            placements = assembly.placements.len(),
            ?positions,
            "contig start suggestions"
        );
        let sv_len = lengths(&positions);
        let min = self.cfg.min_sv_len.get();
        if !sv_len.iter().any(|s| s.unsigned_abs() >= min as u64) {
            return Ok(vec![]);
        }
        let span = self.pair.b.hi.saturating_sub(self.pair.a.lo);
        let gap = sv_len.iter().copied().max().unwrap_or(0);
        let radius = if matches!(source, Source::Remote) && gap > 800 {
            if gap < 5000 { 5000 } else { 50_000 }
        } else if self.pair.kind != Kind::Del {
            1200
        } else if span <= 1800 {
            2000
        } else if span < 5000 {
            5000
        } else if span < 50_000 {
            50_000
        } else {
            return Ok(vec![]);
        };
        let start = positions[0].0;
        let lo = self.pair.a.lo.saturating_sub(self.read_len);
        let skip = (lo as i64 - start).max(0) as usize;
        let start = start.max(lo as i64) as usize;
        if skip + 40 >= assembly.bases.len() || start >= self.genome.len() {
            return Ok(vec![]);
        }
        let seq = &assembly.bases[skip..];
        // HitSV aligns past the predicted breakpoint. The extra 400
        // reference bases are real sequence, capped at the chromosome end.
        // For a split-read cluster the default additional load is 500 bp.
        let extra = if radius == 1200 { 500 } else { radius };
        let end = (start + seq.len() + extra + 60)
            .min(self.pair.b.hi)
            .saturating_add(400)
            .min(self.genome.len());
        if end <= start + 20 {
            return Ok(vec![]);
        }
        let target = &self.genome[start..end];
        let mut path = if seq.len().max(target.len()) > SCAFFOLD_AXIS {
            aligner.contig_path(seq, target, self.cfg.preset)?
        } else {
            aligner
                .align(
                    seq,
                    target,
                    self.cfg.preset.scoring(),
                    radius,
                    radius as u16,
                )?
                .path
        };
        let start = start + path.adjust(15);
        tracing::trace!(start,k=assembly.k,bases=seq.len(),?positions,%path,"assembled short reads");
        let c = Arc::new(Contig {
            start,
            bases: seq.to_vec(),
            path,
        });
        if !matches!(source, Source::Local) {
            let mut calls = self.extract_calls(&c, None, &sv_len, |_, _| {});
            calls.retain_mut(|v| {
                if v.length() < min as i64 {
                    return false;
                }
                v.imprecise = true;
                if let Source::Tail(seg) = source {
                    // A length inferred from two separate homopolymer tails
                    // is not a second, independent placement estimate.
                    return super::insert::validate_join(v, seg, self.genome, self.read_len);
                }
                true
            });
            return Ok(calls);
        }
        let coverage = Coverage::new(assembly, reads, &c, self.genome, skip);
        let found = self.extract_calls(&c, Some(&coverage), &sv_len, |_, _| {});
        if found.is_empty() && c.path.0.iter().any(|op| !op.paired() && op.len >= min) {
            *repeated = true;
        }
        Ok(found)
    }

    /// Project each local structural gap independently. For a VNTR or
    /// reconstructed sequence, also try compatible groups of gaps. Expose
    /// the unanchored query interval to the caller while projecting the
    /// alignment, before a left anchor is prepended to both VCF alleles.
    pub(super) fn extract_calls(
        &self,
        c: &Arc<Contig>,
        local_coverage: Option<&Coverage<'_>>,
        suggested: &[i64],
        mut observe: impl FnMut(&mut Variant, std::ops::Range<usize>),
    ) -> Vec<Variant> {
        let min = self.cfg.min_sv_len.get();
        let Path(ops) = &c.path;
        let matches = ops
            .iter()
            .filter(|op| op.paired())
            .map(|op| op.len)
            .sum::<usize>();
        let mismatches = ops
            .iter()
            .filter(|op| op.op == Op::Diff)
            .map(|op| op.len)
            .sum::<usize>();
        if matches < 40 || mismatches * 20 > matches {
            return vec![];
        }
        let mut out = vec![];
        let (mut t, mut q) = (c.start, 0);
        let mut gaps = vec![];
        let mut matched = 0;
        for (i, &op) in ops.iter().enumerate() {
            if !op.paired()
                && i > 0
                && i + 1 < ops.len()
                && t > 0
                && q >= 12
                && q + op.query() + 12 <= c.bases.len()
            {
                gaps.push((t, q, op, matched));
            }
            if op.op == Op::Match {
                matched += op.len;
            }
            q += op.query();
            t += op.target();
        }
        let signal = (self.pair.a.lo, self.pair.b.hi);
        // Only ordinary local assemblies have this coverage check.
        // Follow Contig_aligner::get_canditate_SVs here: adding a nearby
        // small indel can improve the net length estimate while changing
        // the structural allele. Other sources still use the full span.
        let max_gaps = if local_coverage.is_some() { 1 } else { 12 };
        for (i, &(t, q, _, before)) in gaps.iter().enumerate() {
            for &(r, p, last, after) in gaps[i..].iter().take(max_gaps) {
                // getMiddleMatchLen: distant gaps are separate events.
                if after - before >= 30 {
                    break;
                }
                let a = p + last.query() - q;
                let b = r + last.target() - t;
                let delta = a as i64 - b as i64;
                if delta.unsigned_abs() < min as u64
                    || t + b > self.genome.len()
                    || q + a > c.bases.len()
                {
                    continue;
                }
                let Some(s) = suggestion(delta, suggested) else {
                    continue;
                };
                if let Some(d) = local_coverage
                    && !d.supports(q, a, delta > 0)
                {
                    // Require exact, continuous support across *both* edges
                    // and the interior, including in masked tandem repeats.
                    if b != 0 || s != delta || !d.spanning_insertion(q, a) {
                        tracing::trace!(pos = t, delta, q, a, "insufficient contig coverage");
                        continue;
                    }
                    tracing::trace!(pos = t, delta, q, "insertion spanned by independent reads");
                }
                // Always anchor on the base immediately BEFORE the gap.
                let mut alt = vec![self.genome[t - 1]];
                alt.extend_from_slice(&c.bases[q..q + a]);
                let mut v = Variant::new(t - 1, self.genome[t - 1..t + b].to_vec(), alt, signal);
                v.contig = Some(c.clone());
                v.suggested = s;
                observe(&mut v, q..q + a);
                out.push(v);
            }
        }
        out
    }
}

/// Follow resultFilter: retain the closest agreement between the
/// independently suggested length and the aligned net change. Only a
/// placement at or above the configured minimum can set the maximum
/// accepted discrepancy. An equally close smaller estimate may still
/// explain a gap whose reconstructed length passes the minimum. Resolve
/// ties in discovery order for each placement estimate, even when the
/// insertion is marked IMPRECISE.
pub fn filter(candidates: &mut Vec<Variant>, min: usize) {
    let Some(best) = candidates
        .iter()
        .filter(|v| v.suggested.unsigned_abs() >= min as u64)
        .map(|v| v.suggested.abs_diff(v.length()))
        .min()
    else {
        candidates.clear();
        return;
    };
    let mut included = Vec::new();
    candidates.retain(|v| {
        if v.suggested.abs_diff(v.length()) > best || included.contains(&v.suggested) {
            return false;
        }
        included.push(v.suggested);
        true
    });
}

pub fn dedup(v: &mut Vec<Variant>) -> Vec<Variant> {
    v.sort_by_key(|x| x.pos);
    let mut remove = vec![false; v.len()];
    for (i, a) in v.iter().enumerate() {
        for (j, b) in v.iter().enumerate().skip(i + 1) {
            if b.pos - a.pos > 300 || remove[i] {
                break;
            }
            if remove[j] || a.length().signum() != b.length().signum() {
                continue;
            }
            let diff = a.length().abs_diff(b.length());
            if diff * 10 > b.length().unsigned_abs() {
                continue;
            }
            if b.vntr.is_some() {
                remove[j] = true
            } else {
                remove[i] = true
            }
        }
    }
    let mut alternatives = Vec::new();
    let original = std::mem::take(v);
    for (item, drop) in original.into_iter().zip(remove) {
        if drop {
            alternatives.push(item)
        } else {
            v.push(item)
        }
    }
    alternatives
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn local_deletion_stays_separate_from_a_neighboring_small_insertion() {
        use crate::cli::{Cli, Command};
        use clap::Parser;
        let Command::Call(cfg) = Cli::try_parse_from([
            "hitsv", "call", "-r", "ref", "-n", "reads", "-I", "index", "-m", "20",
        ])
        .unwrap()
        .command
        else {
            panic!()
        };
        // 60D3I. The -57 bp read placement is compatible with both the
        // net length and the structural deletion. Support spans both edges.
        let left = b"AGTACTGCGGCACCCTTGCTACCCCCGATGATCAGAACTC";
        let right = b"TCCCGAGCACGGATCATATAGACGAGTAGGTGCTCTTGAT";
        let genome = [left.as_slice(), &[b'A'; 60], right].concat();
        let bases = [left.as_slice(), b"TCG", right].concat();
        let mut path = Path::default();
        path.push(Op::Match, left.len());
        path.push(Op::Del, 60);
        path.push(Op::Ins, 3);
        path.push(Op::Match, right.len());
        let c = Arc::new(Contig {
            start: 0,
            bases: bases.clone(),
            path,
        });
        let reads = [0, 1].map(|i| Fragment {
            seq: bases[i..].to_vec(),
            start: Some(i),
            remote: None,
        });
        let assembly = Assembly {
            k: 26,
            bases,
            placements: (0..2)
                .map(|read| greedy::Placement {
                    read,
                    offset: read as i64,
                })
                .collect(),
        };
        let coverage = Coverage::new(&assembly, &reads, &c, &genome, 0);
        let region = Region {
            cfg: &cfg,
            genome: &genome,
            pair: Pair {
                kind: Kind::Del,
                ..Pair::repeat(0, 0, genome.len())
            },
            read_len: reads[0].seq.len(),
        };
        let local = region.extract_calls(&c, Some(&coverage), &[-57], |_, _| {});
        assert_eq!(local.len(), 1);
        let anchor = left.len() - 1;
        assert_eq!(local[0].pos, anchor);
        assert_eq!(local[0].reference, genome[anchor..=anchor + 60]);
        assert_eq!(local[0].alternate, genome[anchor..=anchor]);
        // A reconstructed sequence without the local read-coverage test
        // still permits the compound allele for the same path.
        let joined = region.extract_calls(&c, None, &[-57], |_, _| {});
        assert_eq!(
            joined.iter().map(Variant::length).collect::<Vec<_>>(),
            [-60, -57]
        );
        // -51 is only compatible with the combined gap.
        let distant = region.extract_calls(&c, Some(&coverage), &[-51], |_, _| {});
        assert!(distant.is_empty());
    }

    #[test]
    fn imprecise_gap_chain_competes_by_net_length_before_deduplication() {
        let make = |reference: usize, alt: usize| {
            let mut v = Variant::new(50, vec![b'A'; reference], vec![b'A'; alt], (10, 100));
            v.suggested = 70;
            v.imprecise = true;
            v
        };
        let mut candidates = vec![make(1, 74), make(6, 76), make(7, 77)];
        filter(&mut candidates, 25);
        assert_eq!(candidates.len(), 1);
        assert_eq!(candidates[0].reference.len(), 6);
        assert_eq!(candidates[0].length(), 70);
    }

    #[test]
    fn small_suggestions_cannot_displace_a_qualifying_length() {
        let mut borderline = Variant::new(20, vec![b'A'], vec![b'A'; 26], (10, 100));
        borderline.suggested = 24;
        let mut candidates = vec![borderline.clone()];
        filter(&mut candidates, 25);
        assert!(candidates.is_empty());
        let mut larger = Variant::new(50, vec![b'A'; 65], vec![b'A'], (10, 100));
        larger.suggested = -60;
        let mut candidates = vec![borderline, larger];
        filter(&mut candidates, 25);
        assert_eq!(
            candidates.iter().map(|v| v.suggested).collect::<Vec<_>>(),
            [24, -60]
        );
    }

    #[test]
    fn suggestion_threshold_uses_bp_or_ratio() {
        assert_eq!(suggestion(-109, &[-100]), Some(-100));
        assert_eq!(suggestion(38, &[30]), Some(30));
        assert_eq!(suggestion(39, &[30]), None);
        assert_eq!(suggestion(-60, &[60]), None);
    }
}
