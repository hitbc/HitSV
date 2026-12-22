//! Choose supported paths in the long-read graph, then correct short run-length
//! differences from the fragments assigned to each haplotype.
use super::{
    graph::Graph,
    paths::{self, Haplotype},
    signal::Fragment,
};
use crate::{cli::Platform, dna::words40};
use rustc_hash::FxHashMap;
use std::cmp::Reverse;

/// Build a local de Bruijn graph, thread fragments and select haplotypes.
/// ERR_PRONE uses k=10 and one quarter of the read count as a depth
/// threshold. The k=20 paths use one sixth, except low-depth ONT where
/// a third (rounded up) is needed to suppress single-read noise.
pub fn assemble(reads: &[Fragment], reference: &[u8], platform: Platform) -> Vec<Haplotype> {
    let noisy = platform == Platform::ErrorProne;
    let depth = match platform {
        Platform::Ont if reads.len() < 10 => reads.len().div_ceil(3),
        Platform::ErrorProne => reads.len() / 4,
        _ => reads.len() / 6,
    };
    let k = if noisy { 10 } else { 20 };
    // Keep reference branch boundaries for the longer words. They help
    // distinguish low-coverage haplotypes in the hybrid caller. Short
    // ERR_PRONE words must instead derive both topology and masking depth
    // from reads alone, as in upstream kmerCounting(k, true, false).
    let anchors = (!noisy).then_some(reference);
    let graph = Graph::new(k, anchors, reads.iter().map(|r| r.seq.as_slice()), depth);
    if graph.units.is_empty() {
        return vec![];
    }
    let mut paths = paths::generate(&graph, reads, depth, noisy);
    tracing::trace!(
        k,
        depth,
        unitigs = graph.units.len(),
        paths = paths.len(),
        "threaded long reads"
    );
    super::clip::combine(&mut paths);
    paths.sort_by_key(|p| Reverse(p.runs));
    let tolerance = if platform == Platform::Hifi { 5 } else { 10 };
    select(paths, tolerance)
        .into_iter()
        .map(|mut p| {
            if matches!(platform, Platform::Ont | Platform::Hifi) && p.support != 0 {
                correct(&mut p, reads);
                super::runs::polish(&mut p, reads);
                // A mismatch far from the gap can invalidate whole-path
                // agreement. Recheck runs with unique local context in
                // reads already assigned to this haplotype.
                super::runs::local(&mut p, reads);
            }
            p
        })
        .collect()
}

// CONTIG_SELECT::set marks every well-supported path as final before
// select_contig also marks the best representative of each length group.
// Close lengths alone cannot distinguish two nonreference haplotypes.
fn select(paths: Vec<Haplotype>, tolerance: usize) -> Vec<Haplotype> {
    let mut selected = vec![false; paths.len()];
    let mut best = 0;
    let mut head = None;
    for (i, p) in paths.iter().enumerate() {
        tracing::trace!(
            support = p.support,
            full = p.full,
            left = p.left,
            right = p.right,
            runs = p.runs,
            bases = p.bases.len(),
            "candidate path"
        );
        selected[i] = p.support >= 3;
        if head.is_none_or(|n: usize| n.abs_diff(p.runs) >= tolerance) {
            if head.is_some() {
                selected[best] = true;
            }
            head = Some(p.runs);
            best = i;
        } else if p.support > paths[best].support {
            best = i;
        }
    }
    if !selected.is_empty() {
        selected[best] = true;
    }
    let mut out: Vec<_> = paths
        .into_iter()
        .zip(selected)
        .filter_map(|(p, keep)| keep.then_some(p))
        .collect();
    if out.len() > 2 {
        out.sort_by_key(|p| Reverse(p.support));
        out.truncate(2);
    }
    out
}

fn unique(seq: &[u8]) -> FxHashMap<u128, usize> {
    let mut idx = FxHashMap::default();
    for (i, key) in words40(seq) {
        idx.entry(key).and_modify(|p| *p = usize::MAX).or_insert(i);
    }
    idx.retain(|_, p| *p != usize::MAX);
    idx
}

/// Compare distances between neighboring, unique 40-mers on each read.
/// Use the median distance with unchanged observations included. An
/// edit requires two changed observations and a single eligible interval.
fn correct(p: &mut Haplotype, reads: &[Fragment]) {
    if p.reads.len() <= 1 {
        return;
    }
    let mut index = unique(&p.bases);
    if index.len() < 2 {
        return;
    }
    let mut positions = Vec::with_capacity(index.len());
    for (i, k) in words40(&p.bases) {
        if let Some(rank) = index.get_mut(&k) {
            *rank = positions.len();
            positions.push(i);
        }
    }

    // Most observations equal the contig distance. Count those and keep
    // only deviations for median selection. A single scratch array replaces
    // the hash table of *all* unique 40-mers previously kept for each read.
    const ABSENT: usize = usize::MAX;
    const MULTIPLE: usize = usize::MAX - 1;
    let mut hits = vec![ABSENT; positions.len()];
    let mut same = vec![0; positions.len() - 1];
    let mut other = FxHashMap::<usize, Vec<(usize, usize, usize)>>::default();
    for (r, &id) in p.reads.iter().enumerate() {
        hits.fill(ABSENT);
        for (i, k) in words40(&reads[id].seq) {
            if let Some(&rank) = index.get(&k) {
                let hit = &mut hits[rank];
                *hit = if *hit == ABSENT { i } else { MULTIPLE };
            }
        }
        for (n, w) in hits.windows(2).enumerate() {
            let (l, h) = (w[0], w[1]);
            if h >= MULTIPLE || l >= h {
                continue;
            }
            if h - l == positions[n + 1] - positions[n] {
                same[n] += 1;
            } else {
                other.entry(n).or_default().push((h - l, r, l));
            }
        }
    }
    let mut edit = None;
    for (n, mut votes) in other {
        // HOMOPOLYMER_CORRECTION_HANDLER::detect_bubbles checks the
        // number of differing distances *before* adding unchanged votes.
        if votes.len() < 2 {
            continue;
        }
        let (i, j) = (positions[n], positions[n + 1]);
        let middle = (votes.len() + same[n]) / 2;
        let less = votes.iter().filter(|v| v.0 < j - i).count();
        if (less..less + same[n]).contains(&middle) {
            continue;
        }
        let rank = if middle < less {
            middle
        } else {
            middle - same[n]
        };
        let (diff, r, l) = *votes.select_nth_unstable(rank).1;
        if diff.abs_diff(j - i) <= 10 {
            if edit.is_some() {
                return;
            }
            edit = Some((i, j, &reads[p.reads[r]].seq[l..l + diff]));
        }
    }
    if let Some((i, j, segment)) = edit {
        p.bases.splice(i..j, segment.iter().copied());
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn correct_reference(p: &mut Haplotype, reads: &[Fragment]) {
        if p.reads.len() <= 1 {
            return;
        }
        let map = unique(&p.bases);
        let keys: Vec<_> = words40(&p.bases)
            .filter(|(_, k)| map.contains_key(k))
            .collect();
        // With unique overlapping 40-mers the distance is fixed in most
        // intervals. A shorter shift can only occur across a periodic sequence.
        let read_maps: Vec<_> = p.reads.iter().map(|&i| unique(&reads[i].seq)).collect();
        let mut edit = None;
        let mut bound = Vec::with_capacity(read_maps.len());
        for w in keys.windows(2) {
            let [(i, a), (j, b)] = [w[0], w[1]];
            bound.clear();
            for (r, idx) in read_maps.iter().enumerate() {
                if let (Some(&l), Some(&h)) = (idx.get(&a), idx.get(&b))
                    && h > l
                {
                    bound.push((h - l, r, l));
                }
            }
            if bound.iter().filter(|e| e.0 != j - i).count() < 2 {
                continue;
            }
            let middle = bound.len() / 2;
            let (diff, r, l) = *bound.select_nth_unstable(middle).1;
            if diff != j - i && diff.abs_diff(j - i) <= 10 {
                if edit.is_some() {
                    return;
                }
                edit = Some((i, j, &reads[p.reads[r]].seq[l..l + diff]));
            }
        }
        if let Some((i, j, segment)) = edit {
            p.bases.splice(i..j, segment.iter().copied());
        }
    }
    #[test]
    fn two_different_distances_are_required_before_taking_the_upper_median() {
        let seq = |n| [b"CGT".as_slice(), &vec![b'A'; n], b"TGC"].concat();
        let reads: Vec<_> = [55, 57, 57]
            .into_iter()
            .map(|n| Fragment {
                seq: seq(n),
                mapq: 60,
                full_left: true,
                full_right: true,
                clip_left: 0,
                clip_right: 0,
            })
            .collect();
        for (n, expected) in [(2, 55), (3, 57)] {
            let mut h = Haplotype {
                bases: seq(55),
                masked: vec![],
                support: n,
                mapping_margin: 0,
                full: n,
                left: 0,
                right: 0,
                runs: 7,
                reads: (0..n).collect(),
                assigned: (0..n).collect(),
            };
            correct(&mut h, &reads);
            assert_eq!(h.bases, seq(expected));
        }
    }

    #[test]
    fn streamed_anchors_keep_upper_median_and_unique_read_semantics() {
        use crate::dna::Generator;
        let mut rng = Generator(183);
        let mut changed = 0;
        for trial in 0..64 {
            let left: Vec<_> = (0..60)
                .map(|_| b"ACGT"[(rng.advance() & 3) as usize])
                .collect();
            let right: Vec<_> = (0..70)
                .map(|_| b"ACGT"[(rng.advance() & 3) as usize])
                .collect();
            let seq = |n: usize| [left.as_slice(), &vec![b'A'; n], right.as_slice()].concat();
            let reads: Vec<_> = (0..2 + trial % 10)
                .map(|r| {
                    let mut bases = seq(if r % 4 == 1 {
                        55
                    } else {
                        45 + (trial * 3 + r % 3) % 22
                    });
                    if trial % 4 == 0 && r % 3 == 0 {
                        bases.extend_from_slice(&left)
                    }
                    if trial % 5 == 0 && r % 2 == 0 {
                        bases[40] = b'N'
                    }
                    Fragment {
                        seq: bases,
                        mapq: 60,
                        clip_left: 0,
                        clip_right: 0,
                        full_left: true,
                        full_right: true,
                    }
                })
                .collect();
            let path = || Haplotype {
                bases: seq(55),
                masked: vec![],
                support: reads.len(),
                mapping_margin: 0,
                full: reads.len(),
                left: 0,
                right: 0,
                runs: 0,
                reads: (0..reads.len()).collect(),
                assigned: (0..reads.len()).collect(),
            };
            let (mut a, mut b) = (path(), path());
            correct_reference(&mut a, &reads);
            correct(&mut b, &reads);
            if a.bases != seq(55) {
                changed += 1
            }
            assert_eq!(a.bases, b.bases, "trial {trial}");
        }
        assert!(changed > 10);
    }
    #[test]
    fn graph_combines_three_full_reads_with_anchored_clip_support() {
        use crate::dna::Generator;
        let mut rng = Generator(32);
        let seq: Vec<_> = (0..2600)
            .map(|_| b"ACGT"[(rng.advance() & 3) as usize])
            .collect();
        for right in [false, true] {
            let reads: Vec<_> = (0..7)
                .map(|i| {
                    let full = i < 3;
                    let range = if full {
                        0..seq.len()
                    } else if right {
                        0..1980
                    } else {
                        620..seq.len()
                    };
                    Fragment {
                        seq: seq[range].to_vec(),
                        mapq: 60,
                        full_left: full || right,
                        full_right: full || !right,
                        clip_left: if !right && !full { 500 } else { 0 },
                        clip_right: if right && !full { 500 } else { 0 },
                    }
                })
                .collect();
            let paths = assemble(&reads, &seq, Platform::Hifi);
            let h = paths
                .iter()
                .find(|p| p.support > 0)
                .expect("select a full path");
            assert_eq!(h.bases, seq);
            assert_eq!(h.full, 3);
            assert_eq!(h.left + h.right, 4);
            assert_eq!(h.support, 7);
            assert_eq!(h.reads.len(), 7);
            assert!(
                assemble(&reads[3..], &seq, Platform::Hifi)
                    .iter()
                    .all(|p| p.support == 0)
            );
        }
    }

    #[test]
    fn two_supported_alleles_keep_separate_genotypes() {
        fn path(runs: usize, n: usize) -> Haplotype {
            Haplotype {
                bases: vec![],
                runs,
                support: n,
                full: n,
                mapping_margin: 0,
                masked: vec![],
                left: 0,
                right: 0,
                reads: vec![],
                assigned: vec![],
            }
        }
        let result = select(vec![path(110, 13), path(109, 8), path(108, 2)], 5);
        assert_eq!(
            result.iter().map(|p| p.support).collect::<Vec<_>>(),
            vec![13, 8]
        );
        assert_eq!(select(vec![path(110, 1), path(110, 2)], 5).len(), 1);
    }
}
