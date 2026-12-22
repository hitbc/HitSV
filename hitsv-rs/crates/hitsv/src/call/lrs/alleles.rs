//! Convert a realigned local haplotype into anchored alleles, then
//! combine identical calls. This stage does not read BAMs or pick paths.
use super::signal::Signal;
use crate::{
    alignment::{Op, Path},
    call::variant::{Contig, Local, Support, Variant},
    cli::{Call, Platform},
    dna::words,
};
use rustc_hash::FxHashMap;
use std::sync::Arc;

/// A singleton supported predominantly by a novel 10-mer repeat has to
/// share at least one repeated seed with the surrounding contig.
fn novel_repeat(alt: &[u8], seq: &[u8], q: usize) -> bool {
    if alt.len() < 20 {
        return false;
    }
    let mut counts = FxHashMap::default();
    for (_, k) in words(alt, 10) {
        *counts.entry(k).or_insert(0usize) += 1;
    }
    counts.retain(|_, n| *n >= 6);
    if counts.values().sum::<usize>() * 5 <= (alt.len() - 19) * 2 {
        return false;
    }
    let end = (q + alt.len()).min(seq.len());
    let around = [
        &seq[q.saturating_sub(100)..q],
        &seq[end..(end + 100).min(seq.len())],
    ]
    .concat();
    !words(&around, 10).any(|(_, k)| counts.contains_key(&k))
}

/// Alignment and literal query share coordinates, even after Hybrid polishing.
/// A masked base in the alignment need not be ambiguous in the assembly.
pub(super) struct Query<'a> {
    pub alignment: &'a Arc<Contig>,
    pub literal: &'a [u8],
}

/// Walk paired sequence and gaps in query and reference coordinates.
/// Anchored alleles include the preceding reference base. A single-read
/// path must also pass the repeat, event-count and gap-spacing checks.
pub(super) fn extract(
    genome: &[u8],
    Query {
        alignment: c,
        literal,
    }: Query<'_>,
    counts: Support,
    local: Local,
    cfg: &Call,
    sig: Signal,
    window_end: usize,
) -> Vec<Variant> {
    debug_assert_eq!(literal.len(), c.bases.len());
    let signal = (sig.start, sig.end);
    let min = cfg.min_sv_len.get();
    let Path(ops) = &c.path;
    let mut out = Vec::new();
    let (mut q, mut t) = (0, c.start);
    let mut big = Vec::new();
    for (i, &op) in ops.iter().enumerate() {
        let n = op.len;
        if op.paired() {
            if cfg.emit_small() {
                for (j, (&a, &b)) in genome[t..t + n].iter().zip(&literal[q..q + n]).enumerate() {
                    if a != b {
                        out.push(Variant::new(t + j, vec![a], vec![b], signal));
                    }
                }
            }
        } else if (n >= min || cfg.emit_small())
            && i != 0
            && i + 1 < ops.len()
            && t > 0
            && (op.op != Op::Ins || t.abs_diff(window_end) >= 20)
        {
            let reference = genome[t - 1..t + op.target()].to_vec();
            let mut alt = vec![genome[t - 1]];
            alt.extend_from_slice(&literal[q..q + op.query()]);
            if n >= min {
                if counts.alternate == 1 && novel_repeat(&alt, literal, q) {
                    return vec![];
                }
                big.push(out.len());
            }
            out.push(Variant::new(t - 1, reference, alt, signal));
        }
        q += op.query();
        t += op.target();
    }
    if big.is_empty() && !sig.replacement {
        return vec![];
    }
    if counts.alternate <= 1 {
        if big.len() > 5 {
            return vec![];
        }
        for pair in big.windows(2) {
            let (a, b) = (&out[pair[0]], &out[pair[1]]);
            let d = a
                .pos
                .abs_diff(b.pos)
                .min((a.pos + a.reference.len()).abs_diff(b.pos + b.reference.len()));
            if cfg.platform == Platform::ErrorProne {
                if d < 100 {
                    return vec![];
                }
            } else if d < 10
                && a.suggested.signum() != b.suggested.signum()
                && a.suggested + b.suggested != 0
            {
                return vec![];
            }
        }
    }
    let count = out.len();
    for (index, v) in out.iter_mut().enumerate() {
        v.long = Some(counts);
        v.local = Some(Local {
            index,
            count,
            ..local
        });
        if v.suggested.unsigned_abs() >= 10 {
            v.contig = Some(c.clone());
        }
    }
    out
}

/// The same allele may occur on both selected haplotypes, or in two
/// overlapping regions. Add votes only across different haplotypes of
/// the same region. Across regions the supporting reads can be shared.
pub(super) fn combine(calls: &mut Vec<Variant>) {
    calls.sort_by_key(|v| v.pos);
    let mut merged: Vec<Variant> = Vec::with_capacity(calls.len());
    for v in calls.drain(..) {
        let same = merged
            .iter_mut()
            .rev()
            .take_while(|x| x.pos == v.pos)
            .find(|x| x.same(&v));
        if let Some(first) = same {
            let (a, b) = (first.local.unwrap(), v.local.unwrap());
            if a.region == b.region && a.hap != b.hap {
                let extra = v.long.unwrap().alternate;
                let counts = first.long.as_mut().unwrap();
                counts.alternate += extra;
                counts.reference = counts.reference.saturating_sub(extra);
            }
        } else {
            merged.push(v);
        }
    }
    for v in &mut merged {
        v.gt = v.long.unwrap().long_genotype();
    }
    *calls = merged;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::call::variant::Genotype;

    #[test]
    fn noisy_insert_uses_literal_bases_and_preserves_genuine_ambiguity() {
        use crate::cli::{Cli, Command};
        use clap::Parser;
        let Command::Call(cfg) = Cli::try_parse_from([
            "hitsv",
            "call",
            "-r",
            "ref",
            "-l",
            "bam",
            "-p",
            "ERR_PRONE",
            "-m",
            "20",
        ])
        .unwrap()
        .command
        else {
            panic!()
        };
        let genome = vec![b'A'; 100];
        let mut literal = genome.clone();
        literal.splice(40..40, b"TGANTGAGTCCATGCGACCT".iter().copied());
        let mut bases = literal.clone();
        bases[40..47].fill(b'N');
        let mut path = Path::default();
        path.push(Op::Match, 40);
        path.push(Op::Ins, 20);
        path.push(Op::Match, 60);
        let alignment = Arc::new(Contig {
            start: 0,
            bases,
            path,
        });
        let calls = extract(
            &genome,
            Query {
                alignment: &alignment,
                literal: &literal,
            },
            Support {
                reference: 0,
                alternate: 3,
                unknown: 0,
            },
            Local {
                region: 1,
                hap: 0,
                ploidy: 1,
                index: 0,
                count: 1,
            },
            &cfg,
            Signal {
                start: 38,
                end: 44,
                support: 3,
                replacement: false,
            },
            99,
        );
        assert_eq!(calls.len(), 1);
        assert_eq!(calls[0].alternate, b"ATGANTGAGTCCATGCGACCT");
        assert_eq!(&calls[0].contig.as_ref().unwrap().bases[40..47], b"NNNNNNN");
    }

    #[test]
    fn only_the_same_allele_from_the_other_haplotype_adds_support() {
        let call = |region, hap, pos, alt: &[u8]| {
            let mut v = Variant::new(pos, vec![b'A'], alt.to_vec(), (1200, 1300));
            v.local = Some(Local {
                region,
                hap,
                ploidy: 2,
                index: 0,
                count: 1,
            });
            v.long = Some(Support {
                reference: 6,
                alternate: 6,
                unknown: 0,
            });
            v
        };
        let mut calls = vec![
            call(7, 0, 1200, b"AGGTC"),
            call(7, 0, 1200, b"AGGTC"),
            call(8, 1, 1200, b"AGGTC"),
            call(7, 1, 1200, b"AGGTTC"),
            call(7, 1, 1201, b"AGGTC"),
        ];
        combine(&mut calls);
        assert_eq!(calls.len(), 3);
        assert!(
            calls
                .iter()
                .all(|v| v.gt == Genotype::Het && v.long.unwrap().alternate == 6)
        );
        calls.push(call(7, 1, 1200, b"AGGTC"));
        combine(&mut calls);
        assert_eq!(calls.len(), 3);
        assert_eq!(calls[0].gt, Genotype::Alt);
        let s = calls[0].long.unwrap();
        assert_eq!((s.reference, s.alternate), (0, 12));
        assert!(calls[1..].iter().all(|v| v.gt == Genotype::Het));
    }
}
