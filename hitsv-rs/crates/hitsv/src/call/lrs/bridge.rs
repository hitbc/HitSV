//! Check the allele at a gap, independent of SNPs elsewhere on the path.
//! Validate isolated single-read paths using the original CIGARs. For
//! apparent ONT homozygotes, check the exact sequence between unique
//! anchors. Neither test creates an allele or changes its sequence.
use super::{super::variant::Genotype, Segment, Support, Variant};
use crate::dna::word_code;
use memchr::memmem::Finder;
use rustc_hash::{FxHashMap, FxHashSet};

const K: usize = 40;
const MIN: usize = 3;
const MAX_LEN: usize = 10_000;

/// Spanning reads may contain short sequencing errors. Treat at most
/// ten inserted or deleted bases across both 200 bp flanks as intact.
/// More than one disrupted read or one-sided coverage is inconclusive.
const GAP_TOLERANCE: usize = 10;
const FLANK: usize = 200;

fn refutes_singleton(reads: impl Iterator<Item = (usize, bool, usize)>) -> bool {
    let mut seen = FxHashSet::default();
    let mut strands = 0;
    // Retain the assembly's one ALT vote even if the read did not span
    // both flanks or had low MAPQ. Reuse the strict 6:1 genotype boundary.
    let mut votes = Support {
        alternate: 1,
        ..Support::default()
    };
    for (start, reverse, gaps) in reads {
        if !seen.insert((start, reverse)) {
            continue;
        }
        if gaps <= GAP_TOLERANCE {
            votes.reference += 1;
            strands |= 1 << u8::from(reverse);
        } else {
            votes.unknown += 1;
            if votes.unknown > 1 {
                return false;
            }
        }
    }
    strands == 3 && votes.long_genotype() == Genotype::Ref
}

/// A singleton path can survive when other reads failed to thread the
/// assembly graph. Check the actual junction before accepting that path.
/// When the gap exceeds the combined flanks, split mappings and shorter
/// fragments can selectively hide ALT support. Keep the assembly call.
pub(super) fn check_singleton(v: &mut Variant, seg: &Segment, min_len: usize) {
    if v.gt != Genotype::Het
        || !v.long.is_some_and(|s| s.alternate == 1 && s.reference > 0)
        || !(min_len.max(2 * GAP_TOLERANCE + 1) as u64..=(2 * FLANK) as u64)
            .contains(&v.length().unsigned_abs())
    {
        return;
    }
    let Some(lo) = (v.pos + 1).checked_sub(FLANK) else {
        return;
    };
    let end = v.pos + v.reference.len() + FLANK;
    if refutes_singleton(seg.primary_gaps(lo..end)) {
        tracing::debug!(pos = v.pos + 1, ?v.long, "intact alignments refute singleton path");
        v.gt = Genotype::Ref;
    }
}

fn unique(key: &Finder<'_>, seq: &[u8]) -> Option<usize> {
    let pos = key.find(seq)?;
    // Include overlapping matches in the uniqueness check.
    key.find(&seq[pos + 1..]).is_none().then_some(pos)
}

fn anchor(seq: &[u8], edge: usize, left: bool) -> Option<Finder<'_>> {
    for n in [K, 2 * K, 3 * K] {
        let range = if left {
            edge.checked_sub(n)?..edge
        } else {
            edge..edge + n
        };
        let bases = seq.get(range)?;
        if bases.iter().any(|&b| word_code(b) >= 4) {
            break;
        }
        let key = Finder::new(bases);
        if unique(&key, seq).is_some() {
            return Some(key);
        }
    }
    None
}

fn gap(v: &Variant) -> Option<(&[u8], usize)> {
    let c = v.contig.as_deref()?;
    let (mut q, mut t) = (0, c.start);
    for &op in &c.path.0 {
        if !op.paired()
            && t == v.pos + 1
            && op.target() + 1 == v.reference.len()
            && op.query() + 1 == v.alternate.len()
            && c.bases.get(q..q + op.query())? == &v.alternate[1..]
        {
            return Some((&c.bases, q));
        }
        t += op.target();
        q += op.query();
    }
    None
}

#[derive(Default)]
struct Votes {
    n: usize,
    strands: u8,
}

fn different(a: &[u8], b: &[u8]) -> bool {
    if a.len().abs_diff(b.len()) < 3 && a.len() != b.len() {
        return false;
    }
    // Even multiple bases of length uncertainty in the same homopolymer
    // can recur on ONT. Do not count these as independent haplotypes.
    let compact = |seq: &[u8]| {
        seq.chunk_by(|x, y| x == y)
            .map(|r| r[0])
            .collect::<Vec<_>>()
    };
    compact(a) != compact(b)
}

fn evidence<S: AsRef<[u8]>>(
    assembly: &[u8],
    q: usize,
    alt: &[u8],
    reads: impl Iterator<Item = (usize, bool, S)>,
) -> Option<Support> {
    let left = anchor(assembly, q, true)?;
    let right = anchor(assembly, q + alt.len(), false)?;
    let mut seen = FxHashSet::default();
    // Reads are decoded lazily. Retain only the short alleles that vote.
    let mut votes = FxHashMap::<Vec<u8>, Votes>::default();
    for (pos, rev, seq) in reads {
        if !seen.insert((pos, rev)) {
            continue;
        }
        let seq = seq.as_ref();
        let Some(l) = unique(&left, seq) else {
            continue;
        };
        let Some(r) = unique(&right, seq) else {
            continue;
        };
        let Some(x) = seq.get(l + left.needle().len()..r) else {
            continue;
        };
        if x.len() > MAX_LEN || x.iter().any(|&b| word_code(b) >= 4) {
            continue;
        }
        let c = votes.entry(x.to_vec()).or_default();
        c.n += 1;
        c.strands |= 1 << u8::from(rev);
    }
    let primary = votes.remove(alt)?;
    if primary.n < MIN || primary.strands != 3 {
        return None;
    }
    let mut competing = votes.into_iter().filter(|(_, v)| v.n >= MIN);
    let (other, second) = competing.next()?;
    let paired = primary.n + second.n;
    if competing.next().is_some()
        || second.strands != 3 // Both alleles need forward and reverse support.
        || paired * 2 < seen.len()
        || primary.n.max(second.n) > 4 * primary.n.min(second.n)
        || !different(alt, &other)
    {
        return None;
    }
    Some(Support {
        alternate: primary.n,
        reference: second.n,
        unknown: seen.len() - paired, // Includes reads without two unique anchors.
    })
}

pub(super) fn confirm(v: &mut Variant, seg: &Segment, min_len: usize) {
    if v.gt != Genotype::Alt
        || v.long.is_none_or(|s| s.alternate < MIN)
        || !(min_len as u64..=MAX_LEN as u64).contains(&v.suggested.unsigned_abs())
    {
        return;
    }
    let Some(start) = (v.pos + 1).checked_sub(K) else {
        return;
    };
    let Some((seq, q)) = gap(v) else { return };
    let reads = seg.spanning_primary(start..v.pos + v.reference.len() + K);
    if let Some(s) = evidence(seq, q, &v.alternate[1..], reads) {
        tracing::debug!(pos=v.pos,old=?v.long,counts=?s,"two sequences spanning the assembled gap");
        v.long = Some(s);
        v.gt = s.long_genotype();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        alignment::{Op, Path},
        call::variant::Contig,
        dna::Generator,
    };
    use std::sync::Arc;

    fn context() -> Vec<u8> {
        let mut g = Generator(75737);
        (0..240)
            .map(|_| b"ACGT"[(g.advance() & 3) as usize])
            .collect()
    }

    #[test]
    fn singleton_requires_independent_reference_spans_on_both_strands() {
        let reads = (0..7).map(|i| (i, i == 0, GAP_TOLERANCE));
        assert!(!refutes_singleton(reads.clone().take(6)));
        assert!(!refutes_singleton(
            reads.clone().take(6).chain([(1, false, 0)])
        ));
        assert!(!refutes_singleton(
            reads.clone().map(|(i, _, n)| (i, false, n))
        ));
        assert!(refutes_singleton(reads.clone().chain([(8, true, 70)])));
        assert!(!refutes_singleton(
            reads.chain([(8, true, 70), (9, false, 11)])
        ));
    }

    #[test]
    fn overlapping_anchor_repeats_and_homopolymer_noise_do_not_vote() {
        assert_eq!(unique(&Finder::new(b"CACA"), b"CACACA"), None);
        assert_eq!(unique(&Finder::new(b"CACA"), b"GCACATT"), Some(1));
        assert!(!different(b"CAAAAGT", b"CAAAAAAAAGT"));
        assert!(!different(b"CGT", b"CAAGT"));
        assert!(different(b"CAT", b"CGT"));
        assert!(anchor(&[b'N'; 90], 50, true).is_none());
        assert!(anchor(&[b'A'; 241], 120, true).is_none());
    }

    #[test]
    fn remap_insertions_and_deletions_on_the_contig() {
        let seq = context();
        for op in [Op::Ins, Op::Del] {
            let mut path = Path(vec![]);
            path.push(Op::Match, 88);
            path.push(op, 64);
            path.push(Op::Match, if op == Op::Ins { 88 } else { 152 });
            let mut allele = vec![seq[87]];
            allele.extend_from_slice(&seq[88..152]);
            let (r, a) = if op == Op::Ins {
                (vec![seq[87]], allele)
            } else {
                (allele, vec![seq[87]])
            };
            let mut v = Variant::new(1_087, r, a, (1050, 1100));
            v.contig = Some(Arc::new(Contig {
                bases: seq.clone(),
                path,
                start: 1000,
            }));
            assert_eq!(gap(&v), Some((seq.as_slice(), 88)));
            v.pos += 1;
            assert_eq!(gap(&v), None);
        }
    }

    #[test]
    fn two_distinct_balanced_bistrand_alleles_are_required() {
        let ctx = context();
        let other = [&ctx[..80], &ctx[160..]].concat();
        let third = [&ctx[..80], b"CTACCCGTAT", &ctx[160..]].concat();
        let seq = |i: usize| match i {
            0..=4 => ctx.as_slice(),
            5..=8 => other.as_slice(),
            _ => third.as_slice(),
        };
        let infer = |n: usize, dup: bool, strand: bool| {
            evidence(
                &ctx,
                80,
                &ctx[80..160],
                (0..n).map(|i| {
                    (
                        if dup && i >= 5 { 5 } else { i },
                        strand && i % 2 == 0,
                        seq(i),
                    )
                }),
            )
        };
        assert_eq!(
            infer(10, false, true),
            Some(Support {
                reference: 4,
                alternate: 5,
                unknown: 1
            })
        );
        assert_eq!(infer(7, false, true), None);
        assert_eq!(infer(9, true, true), None);
        assert_eq!(infer(9, false, false), None);
        assert_eq!(infer(12, false, true), None);
        let reads = (0..9).map(|i| (i, i % 2 == 0, seq(i)));
        assert_eq!(
            evidence(&other, 80, &[], reads),
            Some(Support {
                reference: 5,
                alternate: 4,
                unknown: 0
            })
        );
    }
}
