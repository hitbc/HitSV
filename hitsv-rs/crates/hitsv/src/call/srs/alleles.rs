//! Resolve competing non-reference alleles. Ordinary HitSV genotypes
//! each contig against the reference independently. If both chromosomes
//! carry different alleles, both comparisons can return homozygous ALT.
//! Require reads specific to each alternate before changing either genotype.
use super::super::variant::{Competition, Genotype, Support, Variant, VariantKind};
use super::{genotype, reads::Segment};
use crate::{alignment::Aligner, stats::Stats};
use anyhow::Result;
use rustc_hash::{FxHashMap, FxHashSet};
use std::sync::Arc;

fn compete(a: &Variant, b: &Variant) -> bool {
    if a.kind != b.kind
        || a.imprecise
        || b.imprecise
        || !a.dr_pass
        || !b.dr_pass
        || a.competition.is_some()
        || b.competition.is_some()
        || a.length().unsigned_abs().max(b.length().unsigned_abs()) > 10_000
        || a.same(b)
        || a.pos.abs_diff(b.pos) > 25
    {
        return false;
    }
    let Some((x, y)) = a.contig.as_ref().zip(b.contig.as_ref()) else {
        return false;
    };
    if Arc::ptr_eq(x, y) {
        return false;
    }
    match a.kind {
        VariantKind::Ins => {
            a.reference.len() == 1
                && b.reference.len() == 1
                && (a.pos == b.pos
                    || (a.vntr.is_some() && b.vntr.is_some() && a.signal == b.signal))
        }
        // Deletions sharing most of the interval cannot be on the same
        // physical chromosome. Do not combine adjacent independent gaps.
        VariantKind::Del if a.alternate.len() == 1 && b.alternate.len() == 1 => {
            let end = (a.pos + a.reference.len()).min(b.pos + b.reference.len());
            let overlap = end.saturating_sub(a.pos.max(b.pos) + 1);
            overlap * 4 >= (a.reference.len().max(b.reference.len()) - 1) * 3
        }
        _ => false,
    }
}

/// A word present on several haplotypes cannot distinguish them. Counting
/// multiple k values helps with copy-number alleles that share short words.
/// Return at most one vote per independent read start and strand.
fn evidence<S: AsRef<[u8]>>(
    haps: [&[u8]; 3],
    reads: impl Iterator<Item = (usize, bool, S)>,
) -> [usize; 3] {
    let mut kmers = FxHashMap::<&[u8], u8>::default();
    const WIDTHS: [usize; 3] = [31, 61, 91];
    for (i, h) in haps.iter().enumerate() {
        for k in WIDTHS {
            for s in h.windows(k).filter(|s| !s.contains(&b'N')) {
                *kmers.entry(s).or_default() |= 1 << i;
            }
        }
    }
    let mut votes = [0; 3];
    let mut used = FxHashSet::default();
    for (start, reverse, read) in reads {
        let mut support = 0u8;
        for k in WIDTHS {
            let (mut last, mut run) = (0u8, 0usize);
            for word in read.as_ref().windows(k) {
                let bit = kmers.get(word).copied().unwrap_or_default();
                if !bit.is_power_of_two() {
                    run = 0;
                    continue;
                }
                run = if bit == last { run + 1 } else { 1 };
                last = bit;
                if run >= 3 {
                    support |= bit;
                }
            }
        }
        if support.is_power_of_two() && used.insert((start, reverse)) {
            votes[support.trailing_zeros() as usize] += 1;
        }
    }
    votes
}

// REF-informative reads alone are insufficient in repeats. Reject an
// apparent medium-sized deletion only when both the junction sequence and
// the unambiguous insert sizes contradict it. Too few observations in
// either channel leave the initial genotype and FILTER unchanged.
fn contradicts_deletion(
    [reference, alternate, _]: [usize; 3],
    [proper, _, _, discordant]: [usize; 4],
) -> bool {
    reference >= 10
        && alternate < 3
        && reference >= 5 * alternate
        && proper >= 8
        && proper > 4 * discordant
}

/// Paired reads are binned by compatibility with the original and shortened
/// insert sizes. The order is REF only, ambiguous, neither, ALT only.
pub(super) fn check_deletion(v: &mut Variant, seg: &Segment, genome: &[u8], stats: &Stats) {
    let delta = v.length();
    if delta >= 0 {
        return;
    }
    let size = delta.unsigned_abs() as usize;
    let check = v.gt != Genotype::Ref
        && v.dr_pass
        && !v.imprecise
        && (stats.analysis_read_length..=stats.max_insert).contains(&size);
    if !check && (!tracing::enabled!(tracing::Level::TRACE) || !(30..=10000).contains(&size)) {
        return;
    }
    let n = stats.analysis_read_length;
    let lo = v.pos.saturating_sub(n);
    let end = v.pos + v.reference.len();
    let hi = (end + n).min(genome.len());
    let h = [&genome[lo..v.pos], &v.alternate, &genome[end..hi]].concat();
    let reads = seg
        .overlap(lo..hi)
        .filter(|r| r.mapq >= 10)
        .map(|r| (r.start(), r.reverse(), seg.seq(r)));
    let votes = evidence([&genome[lo..hi], &h, &[]], reads);
    let mut pairs = [0; 4];
    for r in seg.overlap(v.pos.saturating_sub(stats.max_insert)..v.pos + 1) {
        if r.mapq < 10 || r.end > v.pos + 1 || r.reverse() || !r.mate_reverse() || r.insert() <= 0 {
            continue;
        }
        let Some((tid, m)) = r.mate() else { continue };
        if tid != seg.tid || m < v.pos + 1 {
            continue;
        }
        let span = r.insert() as usize;
        if span > stats.max_insert * 2 + v.reference.len() {
            continue;
        }
        let adjusted = span.saturating_sub(v.length().unsigned_abs() as usize);
        let normal = stats.min_insert..=stats.max_insert;
        let a = normal.contains(&span);
        let b = m >= end && normal.contains(&adjusted);
        pairs[usize::from(!a) * 2 + usize::from(b)] += 1;
    }
    if check && contradicts_deletion(votes, pairs) {
        v.dr_pass = false;
        tracing::trace!(
            pos = v.pos + 1,
            len = delta,
            "discordant pairs and junction contradict deletion"
        );
    }
    tracing::trace!(
        pos = v.pos + 1,
        len = v.length(),
        ?votes,
        ?pairs,
        "deletion evidence"
    );
}

fn balanced([reference, a, b]: [usize; 3]) -> bool {
    let minor = a.min(b);
    minor >= 3 && minor * 4 >= a.max(b) && reference * 2 < minor
}

fn compare(
    a: &Variant,
    b: &Variant,
    segment: &Segment,
    genome: &[u8],
    read_len: usize,
) -> Option<[usize; 3]> {
    if !compete(a, b) {
        return None;
    }
    let lo = a.pos.min(b.pos).saturating_sub(read_len);
    let hi =
        ((a.pos + a.reference.len()).max(b.pos + b.reference.len()) + read_len).min(genome.len());
    let make = |v: &Variant| {
        [
            &genome[lo..v.pos],
            &v.alternate[..],
            &genome[v.pos + v.reference.len()..hi],
        ]
        .concat()
    };
    let ha = make(a);
    let hb = make(b);
    let reads = segment
        .overlap(lo..hi)
        .filter(|r| r.mapq >= 10)
        .map(|r| (r.start(), r.reverse(), segment.seq(r)));
    let votes = evidence([&genome[lo..hi], &ha, &hb], reads);
    tracing::trace!(
        pos = a.pos + 1,
        len = a.length(),
        second = b.pos + 1,
        len2 = b.length(),
        ?votes,
        "competing alleles"
    );
    Some(votes)
}

fn clear_alt(v: &Variant) -> bool {
    v.gt == Genotype::Alt
        && v.short
            .is_some_and(|s| s.alternate >= 10 && s.reference * 10 <= s.alternate)
}
fn confident(a: &Variant, b: &Variant, votes: [usize; 3]) -> bool {
    let [r, x, y] = votes;
    // In low-complexity sequence a word can look reference-specific
    // after alignment of repeated copies. Require corroboration from
    // both reference vs. assembly comparisons to relax this test.
    balanced(votes)
        || (clear_alt(a)
            && clear_alt(b)
            && x.min(y) >= 5
            && x.max(y) <= x.min(y) * 2
            && r < x.min(y)
            && 3 * r <= x + y)
}

fn phase(a: &mut Variant, b: &mut Variant, votes: [usize; 3]) {
    // Keep the original SR counts. GQ uses only discriminating reads.
    for (j, v) in [a, b].into_iter().enumerate() {
        let counts = Support {
            alternate: votes[1 + j],
            reference: votes[2 - j],
            unknown: 0,
        };
        v.gt = Genotype::Het;
        v.competition = Some(Competition {
            first: j == 0,
            gq: counts.quality(Genotype::Het, false).1,
        });
    }
}

/// Resolve nearby competing calls after their individual genotypes
/// are available. Require support specific to each sequence before
/// reinstating an allele discarded by the length filter.
pub(super) fn resolve(
    calls: &mut Vec<Variant>,
    mut alternatives: Vec<Variant>,
    segment: &Segment,
    genome: &[u8],
    stats: &Stats,
    aligner: &mut Aligner,
) -> Result<()> {
    let n = stats.analysis_read_length;
    for i in 0..calls.len() {
        let (before, after) = calls.split_at_mut(i + 1);
        let a = &mut before[i];
        if a.gt == Genotype::Ref {
            continue;
        }
        for b in after.iter_mut().take_while(|v| v.pos <= a.pos + 25) {
            if b.gt == Genotype::Ref || (a.gt != Genotype::Alt && b.gt != Genotype::Alt) {
                continue;
            }
            if let Some(votes) = compare(a, b, segment, genome, n)
                && confident(a, b, votes)
            {
                phase(a, b, votes);
                break;
            }
        }
    }

    // Original length-only deduplication merges distinct alleles within
    // ten percent. Reinstate a second one only after independent read
    // support, per-allele genotyping, and a diploid consistency check.
    let mut recovered = vec![];
    for i in 0..calls.len() {
        let a = &calls[i];
        if a.gt == Genotype::Ref || a.competition.is_some() || a.imprecise {
            continue;
        }
        let peers = &calls[calls.partition_point(|v| v.pos + 25 < a.pos)
            ..calls.partition_point(|v| v.pos <= a.pos + 25)];
        if peers
            .iter()
            .any(|p| !std::ptr::eq(p, a) && p.gt != Genotype::Ref && p.kind == a.kind)
        {
            continue;
        }
        let start = alternatives.partition_point(|v| v.pos + 25 < a.pos);
        let mut best = None;
        for (j, b) in alternatives
            .iter_mut()
            .enumerate()
            .skip(start)
            .take_while(|(_, v)| v.pos <= a.pos + 25)
        {
            let d = a.length().abs_diff(b.length());
            if d * 10 > a.length().unsigned_abs().max(b.length().unsigned_abs()) {
                continue;
            }
            let Some(votes) = compare(a, b, segment, genome, n) else {
                continue;
            };
            let minor = votes[1].min(votes[2]);
            if minor < 3 || best.is_some_and(|(_, _, m)| minor <= m) {
                continue;
            }
            genotype::call(segment, b, stats, genome, aligner)?;
            if b.gt != Genotype::Ref && b.dr_pass && confident(a, b, votes) {
                best = Some((j, votes, minor));
            }
        }
        if let Some((j, votes, _)) = best {
            let b = &mut alternatives[j];
            tracing::trace!(
                pos = a.pos + 1,
                len = a.length(),
                second = b.pos + 1,
                len2 = b.length(),
                ?votes,
                "restored second allele"
            );
            phase(&mut calls[i], b, votes);
            recovered.push(b.clone());
        }
    }
    if !recovered.is_empty() {
        calls.extend(recovered);
        calls.sort_by_key(|v| v.pos)
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn inconclusive_repeat_or_supported_fragment_keeps_deletion() {
        assert!(contradicts_deletion([40, 0, 0], [18, 15, 5, 2]));
        assert!(!contradicts_deletion([0, 0, 0], [18, 15, 5, 2]));
        assert!(!contradicts_deletion([40, 0, 0], [18, 15, 5, 7]));
        assert!(!contradicts_deletion([40, 11, 0], [18, 15, 5, 2]));
        assert!(!contradicts_deletion([40, 1, 0], [2, 40, 0, 0]));
    }
    #[test]
    fn deletion_overlap_requires_different_haplotypes() {
        use super::super::super::variant::Contig;
        use crate::alignment::Path;
        let make = |pos, n: usize| {
            let mut v = Variant::new(pos, vec![b'A'; n + 1], vec![b'A'], (80, 220));
            v.contig = Some(Arc::new(Contig {
                start: 80,
                bases: vec![],
                path: Path(vec![]),
            }));
            v
        };
        let a = make(100, 60);
        assert!(compete(&a, &make(104, 56)));
        assert!(!compete(&a, &make(120, 60)));
        assert!(!compete(&a, &make(100, 60)));
        let mut b = make(104, 56);
        b.contig = a.contig.clone();
        assert!(!compete(&a, &b));
    }
    #[test]
    fn independent_discriminating_reads() {
        let r = [b'A'; 120];
        let a = [b'C'; 120];
        let b = [b'G'; 120];
        let mut reads = vec![];
        for n in 0..6 {
            reads.push((n, true, &a[..]));
        }
        for n in 0..4 {
            reads.push((n, false, &b[..]));
        }
        reads.push((0, false, &b[..]));
        let shared = [&a[..60], &b[..60]].concat();
        reads.push((10, true, &shared));
        let votes = evidence([&r, &a, &b], reads.into_iter());
        assert_eq!(votes, [0, 6, 4]);
        assert!(balanced(votes));
        for unclear in [[0, 10, 0], [0, 2, 4], [3, 6, 4], [0, 15, 3]] {
            assert!(!balanced(unclear));
        }
    }

    #[test]
    fn shared_repeat_without_a_unique_junction_is_uninformative() {
        let tandem = b"CTG".repeat(90);
        let votes = evidence(
            [&tandem[..120], &tandem[..200], &tandem],
            (0..40).map(|j| (j, true, &tandem[..150])),
        );
        assert_eq!(votes, [0; 3]);
    }
}
