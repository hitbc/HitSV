//! VNTR_DepthLow evidence, corresponding to PathFilter::runFilterM2.
//! This is a diagnostic INFO flag. It never gates the candidate or GT.
use super::graph::valid_windows;
use crate::dna::word_code;
use rustc_hash::{FxHashMap, FxHashSet};
use std::ops::Range;

/// Only the innermost 200 k-mer starts on either flanking unitig may
/// place a read. The internal unitigs, including repeats, are kept whole.
pub(super) fn seed_interval(first: usize, last: usize, len: usize, k: usize) -> Range<usize> {
    let starts = |n: usize| (n + 1).saturating_sub(k);
    starts(first).saturating_sub(200)..starts(len).saturating_sub(starts(last).saturating_sub(200))
}

/// One short read may legitimately map onto multiple copies of a repeat.
/// Count the same read at the same offset only once, even when dozens of
/// neighbouring k-mers place it there. Do not pack signed offsets into IDs.
fn placements(alt: &[u8], reads: &[Vec<u8>], k: usize, seeds: Range<usize>) -> Vec<(usize, isize)> {
    let mut index = FxHashMap::<&[u8], Vec<usize>>::default();
    for (i, word) in valid_windows(alt, k) {
        if seeds.contains(&i) {
            index.entry(word).or_default().push(i);
        }
    }
    let mut out = vec![];
    let mut seen = FxHashSet::default();
    for (id, read) in reads.iter().enumerate() {
        seen.clear();
        for (j, word) in valid_windows(read, k) {
            if let Some(hits) = index.get(word) {
                for &i in hits {
                    let pos = i as isize - j as isize;
                    if seen.insert(pos) {
                        out.push((id, pos));
                    }
                }
            }
        }
    }
    out
}

/// Enumerate the read part that overlaps the contig, clipping either end.
fn aligned(read: &[u8], offset: isize, len: usize) -> (usize, &[u8]) {
    let start = offset.max(0) as usize;
    let clipped = &read[offset.min(0).unsigned_abs()..];
    (start, &clipped[..clipped.len().min(len - start)])
}

pub(super) struct Depth {
    spans: Vec<Range<usize>>,
    end: usize,
}

impl Depth {
    /// Establish all placements first. A read supporting a competing base
    /// with depth >= 3 anywhere in its overlap cannot support this route.
    /// A lower-frequency difference may be a sequencing error.
    pub fn new(alt: &[u8], reads: &[Vec<u8>], k: usize, seeds: Range<usize>) -> Self {
        let end = seeds.end + k;
        let offsets = placements(alt, reads, k, seeds);
        let mut votes = vec![[0_u8; 4]; alt.len()];
        for &(id, offset) in &offsets {
            let (pos, bases) = aligned(&reads[id], offset, alt.len());
            for (counts, &base) in votes[pos..].iter_mut().zip(bases) {
                if let Some(count) = counts.get_mut(usize::from(word_code(base))) {
                    *count = count.saturating_add(1);
                }
            }
        }
        let spans = offsets
            .into_iter()
            .filter_map(|(id, offset)| {
                let (pos, bases) = aligned(&reads[id], offset, alt.len());
                for (i, &base) in bases.iter().enumerate() {
                    if base != alt[pos + i]
                        && votes[pos + i]
                            .get(usize::from(word_code(base)))
                            .is_some_and(|&d| d >= 3)
                    {
                        return None;
                    }
                }
                Some(pos..pos + bases.len())
            })
            .collect();
        Self { spans, end }
    }

    /// Values are k-mer *start* positions on the alternate contig. Require
    /// at least ten windows centered over or within 20 bp of the event.
    /// Depth >= 3 is required for every window (110 bp DEL, 90 bp INS).
    pub fn passes(&self, query: Range<usize>, deletion: bool) -> bool {
        let w = if deletion { 110 } else { 90 };
        let lo = query.start.saturating_sub(w / 2 + 20);
        let hi = (query.end + 20)
            .saturating_sub(w / 2)
            .min(self.end.saturating_sub(w + 10));
        if hi.saturating_sub(lo) < 10 {
            return false;
        }
        // Each surviving placement increments an interval. Prefix sums
        // avoid visiting every covered window once per read.
        let mut delta = vec![0_i64; hi - lo + 1];
        for span in &self.spans {
            let left = lo.max(span.start);
            let right = hi.min((span.end + 1).saturating_sub(w));
            if left < right {
                delta[left - lo] += 1;
                delta[right - lo] -= 1;
            }
        }
        let mut depth = 0;
        delta[..hi - lo].iter().all(|&d| {
            depth += d;
            depth >= 3
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna::Generator;

    fn contig() -> Vec<u8> {
        let mut rng = Generator(896);
        (0..450)
            .map(|_| b"ACGT"[(rng.advance() >> 17) as usize % 4])
            .collect()
    }

    #[test]
    fn flank_starts_and_offsets_are_bounded_and_deduplicated() {
        assert_eq!(seed_interval(320, 340, 900, 60), 61..760);
        assert_eq!(seed_interval(210, 210, 900, 120), 0..781);
        let bases = contig();
        let mut left = vec![b'N'; 10];
        left.extend_from_slice(&bases[..110]);
        let mut right = bases[330..].to_vec();
        right.extend_from_slice(&[b'N'; 40]);
        let reads = vec![left, right];
        let offsets = placements(&bases, &reads, 60, 0..391);
        assert_eq!(offsets, [(0, -10), (1, 330)]);
        assert!(placements(&bases, &reads, 60, 51..330).is_empty());
        assert_eq!(
            Depth::new(&bases, &reads, 60, 0..391).spans,
            [0..110, 330..450]
        );
    }

    #[test]
    fn three_votes_exclude_competing_branches_but_not_sequencing_errors() {
        let seq = contig();
        let mut allele = seq[100..250].to_vec();
        allele[66] = if allele[66] == b'A' { b'T' } else { b'A' };
        let mut reads = vec![seq[100..250].to_vec(); 2];
        reads.extend([allele.clone(), allele.clone()]);
        let profile = |r: &[Vec<u8>]| Depth::new(&seq, r, 60, 0..391);
        assert_eq!(profile(&reads).spans.len(), 4);
        assert!(profile(&reads).passes(175..175, true));
        reads.push(allele);
        assert_eq!(profile(&reads).spans.len(), 2);
        assert!(!profile(&reads).passes(175..175, true));
        reads.push(seq[100..250].to_vec());
        assert!(profile(&reads).passes(175..175, true));
    }

    #[test]
    fn difference_counts_agree_with_direct_window_coverage() {
        let mut rng = Generator(71);
        let draw = |rng: &mut Generator| (rng.advance() >> 20) as usize;
        for _ in 0..500 {
            let mut spans = vec![];
            for _ in 0..draw(&mut rng) % 50 {
                let lo = draw(&mut rng) % 400;
                spans.push(lo..(lo + 60 + draw(&mut rng) % 120).min(450));
            }
            let d = Depth {
                spans,
                end: 240 + draw(&mut rng) % 212,
            };
            let lo = draw(&mut rng) % 401;
            let span = draw(&mut rng) % 50;
            for (deletion, w) in [(true, 110usize), (false, 90)] {
                let event = lo..lo + if deletion { 0 } else { span };
                let valid: Vec<_> = (0..450)
                    .filter(|&x| {
                        x + w + 10 < d.end && x + w / 2 + 20 >= lo && x + w / 2 < event.end + 20
                    })
                    .collect();
                let ok = valid.len() >= 10
                    && valid.iter().all(|&x| {
                        d.spans
                            .iter()
                            .filter(|s| s.start <= x && x + w <= s.end)
                            .count()
                            >= 3
                    });
                assert_eq!(d.passes(event, deletion), ok);
            }
        }
    }

    #[test]
    fn insertion_interior_cannot_be_inferred_from_covered_flanks() {
        let d = Depth {
            end: 450,
            spans: [55..200, 230..390].into_iter().cycle().take(6).collect(),
        };
        assert!(!d.passes(140..310, false));
        assert!(d.passes(130..130, false));
        assert!(d.passes(300..300, false));
        assert!(!d.passes(0..0, true));
    }
}
