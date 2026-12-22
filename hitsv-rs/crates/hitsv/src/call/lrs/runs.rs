//! Resolve homopolymer length errors on a single assembled path.
//! Unique 40-mers may disappear in periodic sequence. A full read with
//! exactly the same run bases can still vote on their lengths unambiguously.
use super::{paths::Haplotype, signal::Fragment};

const MAX: usize = 6;
const MIN_READS: usize = 4;

fn lengths(bases: &[u8]) -> impl Iterator<Item = (u8, usize)> + '_ {
    bases.chunk_by(|a, b| a == b).map(|run| (run[0], run.len()))
}

/// Use complete, well-mapped HiFi reads agreeing on the full run
/// sequence. A length change requires at least four fifths of these
/// reads to agree. Ambiguous or masked paths stay unchanged.
pub(super) fn polish(h: &mut Haplotype, reads: &[Fragment]) {
    if h.full < MIN_READS || !h.masked.is_empty() || h.reads.len() != h.support {
        return;
    }
    let mut path = h.bases.clone();
    path.dedup();
    if path.len() < 3 || path.iter().any(|&b| crate::dna::word_code(b) == 4) {
        return;
    }

    // Accumulate counts only after checking the entire read. Never count
    // a shared prefix of a different allele, or bridge an unknown base.
    let mut votes = vec![[0usize; MAX]; path.len()];
    let mut observed = Vec::with_capacity(path.len());
    let mut complete = 0;
    for &id in &h.reads {
        let r = &reads[id];
        if r.mapq < 20 || r.mapq == 255 || !r.full_left || !r.full_right {
            continue;
        }
        observed.clear();
        let same = lengths(&r.seq).all(|(b, n)| {
            if path.get(observed.len()) != Some(&b) {
                return false;
            }
            observed.push(n);
            true
        });
        if !same || observed.len() != path.len() {
            continue;
        }
        complete += 1;
        for (&n, counts) in observed.iter().zip(&mut votes) {
            if n <= MAX {
                counts[n - 1] += 1;
            }
        }
    }
    if complete < MIN_READS || 2 * complete < h.full {
        return;
    }
    let threshold = MIN_READS.max((4 * complete).div_ceil(5));
    let mut edits = 0;
    observed.clear();
    for (i, (_, n)) in lengths(&h.bases).enumerate() {
        // The first and last run may be truncated at the window boundary.
        let new = if i != 0 && i + 1 < path.len() && n <= MAX {
            votes[i]
                .iter()
                .position(|&count| count >= threshold)
                .map(|x| x + 1)
                .filter(|x| x.abs_diff(n) == 1)
                .unwrap_or(n)
        } else {
            n
        };
        edits += usize::from(n != new);
        observed.push(new);
    }
    if edits != 0 {
        tracing::trace!(
            complete,
            full = h.full,
            edits,
            "short homopolymer consensus"
        );
        h.bases.clear();
        for (b, n) in path.into_iter().zip(observed) {
            h.bases.extend(std::iter::repeat_n(b, n));
        }
    }
}

// Keep the original upper median, including lengths that agree with
// the path. Store only disagreements at most sites. For a longer run,
// length measurements are dispersed, so require three quarters of the
// observations to agree on the direction, not one exact new length.
fn proposed_length(old: usize, same: usize, other: &mut [usize], full: usize) -> Option<usize> {
    let total = same + other.len();
    if total < MIN_READS || 2 * total < full || other.len() < MIN_READS {
        return None;
    }
    let less = other.iter().filter(|&&n| n < old).count();
    let more = other.len() - less;
    if less.max(more) < MIN_READS.max((3 * total).div_ceil(4)) {
        return None;
    }
    let rank = if less > more {
        total / 2
    } else {
        total / 2 - same
    };
    let new = *other.select_nth_unstable(rank).1;
    if old.abs_diff(new) > 10 {
        return None;
    }
    if old.max(new) <= MAX {
        let exact = other.iter().filter(|&&n| n == new).count();
        if exact < MIN_READS.max((4 * total).div_ceil(5)) {
            return None;
        }
    }
    Some(new)
}

// A substitution far from a gap must not disqualify an otherwise exact
// run-length observation. Only the best path receives this read's vote.
// Require a unique oriented context on both the read and the assembly.
pub(super) fn local(h: &mut Haplotype, reads: &[Fragment]) {
    use crate::dna::words;
    use rustc_hash::FxHashMap;
    const K: usize = 31;
    const HALF: usize = K / 2;
    const REPEAT: usize = usize::MAX;
    if h.full < MIN_READS || h.support == 0 || !h.masked.is_empty() {
        return;
    }
    let (path, mut sizes): (Vec<_>, Vec<_>) = lengths(&h.bases).unzip();
    if path.len() < K {
        return;
    }
    let mut index = FxHashMap::with_capacity_and_hasher(path.len(), Default::default());
    for (p, key) in words(&path, K) {
        index
            .entry(key)
            .and_modify(|id| *id = REPEAT)
            .or_insert(p + HALF);
    }

    // A repeated context within a read contributes no vote.
    let mut same = vec![0usize; path.len()];
    let mut other = FxHashMap::<usize, Vec<usize>>::default();
    let mut hits = vec![0usize; path.len()];
    let mut touched = Vec::new();
    let mut bases = Vec::new();
    let mut lens = Vec::new();
    for &id in &h.assigned {
        let read = &reads[id];
        if read.mapq < 20 || read.mapq == 255 || !read.full_left || !read.full_right {
            continue;
        }
        bases.clear();
        lens.clear();
        for (b, n) in lengths(&read.seq) {
            bases.push(b);
            lens.push(n);
        }
        for (p, key) in words(&bases, K) {
            let Some(&center) = index.get(&key) else {
                continue;
            };
            if center == REPEAT {
                continue;
            }
            let hit = &mut hits[center];
            if *hit == 0 {
                touched.push(center);
                *hit = lens[p + HALF];
            } else {
                *hit = REPEAT;
            }
        }
        for center in touched.drain(..) {
            let n = std::mem::take(&mut hits[center]);
            if n == sizes[center] {
                same[center] += 1;
            } else if n != REPEAT {
                other.entry(center).or_default().push(n);
            }
        }
    }
    let mut edits = 0;
    for (i, mut votes) in other {
        if let Some(new) = proposed_length(sizes[i], same[i], &mut votes, h.full) {
            sizes[i] = new;
            edits += 1;
        }
    }
    if edits != 0 {
        tracing::trace!(edits, full = h.full, "local run-length consensus");
        h.bases.clear();
        for (b, n) in path.into_iter().zip(sizes) {
            h.bases.extend(std::iter::repeat_n(b, n));
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;

    fn consensus(start: &[u8], reads: &[&[u8]]) -> Vec<u8> {
        let reads: Vec<_> = reads
            .iter()
            .map(|s| Fragment {
                mapq: 60,
                seq: s.to_vec(),
                full_left: true,
                full_right: true,
                clip_left: 0,
                clip_right: 0,
            })
            .collect();
        let mut h = Haplotype {
            bases: start.to_vec(),
            masked: vec![],
            support: reads.len(),
            full: reads.len(),
            mapping_margin: 100,
            left: 0,
            right: 0,
            runs: 0,
            reads: (0..reads.len()).collect(),
            assigned: (0..reads.len()).collect(),
        };
        polish(&mut h, &reads);
        h.bases
    }

    #[test]
    fn oriented_quartile_guard_keeps_ambiguous_and_undercovered_runs() {
        assert_eq!(proposed_length(20, 1, &mut [19, 17, 16, 15], 5), Some(17));
        assert_eq!(
            proposed_length(12, 1, &mut [14, 15, 16, 15, 19], 6),
            Some(15)
        );
        assert_eq!(proposed_length(18, 1, &mut [16, 19, 21, 15], 5), None);
        assert_eq!(proposed_length(18, 0, &mut [13, 15, 16, 15], 9), None);
        assert_eq!(proposed_length(30, 0, &mut [13, 15, 16, 15], 4), None);
        assert_eq!(proposed_length(2, 0, &mut [3, 4, 3, 4, 4], 5), None);
        assert_eq!(proposed_length(2, 1, &mut [4, 4, 4, 4], 5), Some(4));
    }

    #[test]
    fn sparse_median_includes_unchanged_votes() {
        for same in 0..15 {
            for less in 0..15 {
                for more in 0..15 {
                    let mut others: Vec<_> = (0..less)
                        .map(|x| 15 - x % 5)
                        .chain((0..more).map(|x| 17 + x % 5))
                        .collect();
                    let mut all = others.clone();
                    all.extend(std::iter::repeat_n(16, same));
                    all.sort_unstable();
                    let strong = less.max(more) >= 4 && less.max(more) * 4 >= 3 * all.len();
                    let expect = strong.then(|| all[all.len() / 2]);
                    assert_eq!(proposed_length(16, same, &mut others, all.len()), expect);
                }
            }
        }
    }

    #[test]
    fn local_votes_must_be_unique_and_belong_to_the_path() {
        let fragment = |seq: Vec<u8>| Fragment {
            mapq: 60,
            seq,
            full_left: true,
            full_right: true,
            clip_left: 0,
            clip_right: 0,
        };
        let path = |bases: Vec<u8>, n: usize| Haplotype {
            bases,
            support: n,
            full: n,
            masked: vec![],
            mapping_margin: 100,
            left: 0,
            right: 0,
            runs: 0,
            reads: (0..n + 5).collect(),
            assigned: (0..n).collect(),
        };
        let mut seq =
            b"ACGAGTATGCTAAGTGTCTCTCGTGTAGATCTGTCGTAATAGTGCATGTCTGTCGTCGACAGCAGACT".to_vec();
        seq.dedup();
        let mut corrected = seq.clone();
        corrected.insert(29, seq[29]);
        let mut noisy = corrected.clone();
        noisy[0] = b'T';
        let mut reads: Vec<_> = (0..4).map(|_| fragment(noisy.clone())).collect();
        reads.extend((0..5).map(|_| fragment(seq.clone())));
        let mut h = path(seq.clone(), 4);
        local(&mut h, &reads);
        assert_eq!(h.bases, corrected);
        // Repeated contexts in the assembly or in one read cannot vote.
        let mut h = path(seq.repeat(2), 4);
        local(&mut h, &reads);
        assert_eq!(h.bases, seq.repeat(2));
        let mut h = path(seq.clone(), 4);
        reads[3].seq = noisy.repeat(2);
        local(&mut h, &reads);
        assert_eq!(h.bases, seq);
        reads[3].seq = noisy;
        reads[3].mapq = 0;
        local(&mut h, &reads);
        assert_eq!(h.bases, seq);
        reads[3].mapq = 60;
        reads[3].full_right = false;
        local(&mut h, &reads);
        assert_eq!(h.bases, seq);
        let mut h = path(seq.clone(), 6);
        local(&mut h, &reads);
        assert_eq!(h.bases, seq);
    }
    #[test]
    fn same_run_path_and_strong_majority_are_required() {
        let a = b"AAACCCTGTT";
        let b = b"AACCTTTGGT";
        let c = b"AACCTGGT";
        assert_eq!(consensus(a, &[a, c, c, c, c]), b"AAACCTGGTT");
        assert_eq!(consensus(a, &[c, c, c]), a);
        assert_eq!(consensus(a, &[c, c, c, a, a]), a);
        assert_eq!(consensus(a, &[b, b, b, b]), b"AAACCTGGTT");
        assert_eq!(consensus(a, &[b"ACCTGTA".as_slice(); 5]), a);
        assert_eq!(consensus(a, &[b"ACCT".as_slice(); 5]), a);
        assert_eq!(consensus(a, &[b"ACNTGGT".as_slice(); 5]), a);
        assert_eq!(
            consensus(b"ACCCCCCCG", &[b"ACCCCCCG".as_slice(); 6]),
            b"ACCCCCCCG"
        );
    }
}
