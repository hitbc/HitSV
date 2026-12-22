//! Long-read Clip_contig_combine_Handler. Targets were threaded separately
//! by clipping direction. Join them only after a long, collinear overlap.
use super::paths::Haplotype;
use crate::dna::{word_code, words40};
use rustc_hash::FxHashMap;
use std::cmp::Reverse;

const MIN_READS: usize = 3;
const MIN_SCORE: usize = 1000;

#[derive(Debug, Clone, Copy)]
struct Run {
    x: usize,
    y: usize,
    count: usize,
    score: usize,
    start: usize,
}

// C groups consecutive matching 20-mers on each diagonal and requires
// count > 20. Every such run starts with one common 40-mer. Enumerating
// left-maximal hits directly avoids sorting one entry per matched base.
struct Prefix<'a> {
    bases: &'a [u8],
    last: FxHashMap<u128, usize>,
    prev: Vec<usize>,
}
impl<'a> Prefix<'a> {
    fn new(bases: &'a [u8]) -> Self {
        let mut last = FxHashMap::default();
        let mut prev = vec![usize::MAX; bases.len()];
        for (x, key) in words40(bases) {
            if let Some(old) = last.insert(key, x) {
                prev[x] = old;
            }
        }
        Self { bases, last, prev }
    }

    fn overlap(&self, suffix: &[u8]) -> Option<Join> {
        if self.bases.len().min(suffix.len()) <= MIN_SCORE + 19 {
            return None;
        }
        let mut runs = Vec::new();
        let mut work = 0;
        for (y, key) in words40(suffix) {
            let Some(&head) = self.last.get(&key) else {
                continue;
            };
            let mut x = head;
            while x != usize::MAX {
                // Do not spend quadratic time on low-complexity overlaps.
                // Keep both original paths if an overlap is ambiguous.
                work += 1;
                if work > 8_000_000 {
                    tracing::debug!("skipping highly repetitive clip overlap");
                    return None;
                }
                if x == 0
                    || y == 0
                    || self.bases[x - 1] != suffix[y - 1]
                    || !canonical(suffix[y - 1])
                {
                    let extra = self.bases[x + 40..]
                        .iter()
                        .zip(&suffix[y + 40..])
                        .take_while(|(a, b)| a == b && canonical(**a))
                        .count();
                    work += extra;
                    runs.push(Run {
                        x,
                        y,
                        count: 21 + extra, // A 40 bp seed spans 21 overlapping 20-mers.
                        score: 0,
                        start: 0,
                    });
                }
                x = self.prev[x];
            }
        }
        if runs.len() > 30_000 {
            runs.retain(|m| m.count > 100);
            if runs.len() > 30_000 {
                return None;
            }
        }
        chain(&mut runs, self.bases.len(), suffix.len())
    }
}

fn canonical(b: u8) -> bool {
    word_code(b) < 4
}

#[derive(Debug)]
struct Join {
    x: usize,
    y: usize,
    right_extension: usize,
    score: usize,
}

fn chain(runs: &mut [Run], prefix: usize, suffix: usize) -> Option<Join> {
    runs.sort_unstable_by_key(|m| (m.x, m.y));
    let mut best = 0;
    for i in 0..runs.len() {
        let (seen, rest) = runs.split_at_mut(i);
        let m = &mut rest[0];
        m.start = i;
        m.score = m.count;
        for prev in seen.iter().rev() {
            if prev.y > m.y || prev.score + m.count <= m.score {
                continue;
            }
            let diagonal = (m.x - prev.x).abs_diff(m.y - prev.y) as u64;
            let gap = (prev.x + prev.count).abs_diff(m.x) as u64;
            // C casts the whole score to int after subtracting 0.3*d^2 + 0.5*gap.
            let penalty = (3 * diagonal * diagonal + 5 * gap).div_ceil(10) as usize;
            let score = (prev.score + m.count).saturating_sub(penalty);
            if score > m.score {
                m.score = score;
                m.start = prev.start;
            }
        }
        if runs[i].score > runs[best].score {
            best = i;
        }
    }
    let last = runs.get(best)?;
    if last.score <= MIN_SCORE {
        return None;
    }
    let first = &runs[last.start];
    let x = last.x + last.count - first.x;
    let y = last.y + last.count - first.y;
    let absorbed = x * 20 > prefix * 19 || y * 20 > suffix * 19; // >95% of either path.
    let linked = (prefix - last.x - last.count) * 10 < x && first.y * 10 < y;
    (absorbed || linked).then_some(Join {
        x: first.x,
        y: first.y,
        right_extension: (suffix - last.y - last.count)
            .saturating_sub(prefix - last.x - last.count),
        score: last.score,
    })
}

/// Splice at the chosen pair of coordinates and project the masks
/// onto the combined path. Recompute the mean-MAPQ cutoff from the
/// pooled counts before treating the result as a supported haplotype.
fn join(a: &Haplotype, b: &Haplotype, cut: Join) -> Haplotype {
    // A clipped path that is already contained contributes votes, but
    // small indels in its overlap should not overwrite the full contig.
    // Require at least one new seed length beyond the opposite endpoint.
    let contained = if a.full != 0 && cut.right_extension < 20 {
        Some(a)
    } else if b.full != 0 && cut.x.saturating_sub(cut.y) < 20 {
        Some(b)
    } else {
        None
    };
    let (bases, masked) = if let Some(h) = contained {
        (h.bases.clone(), h.masked.clone())
    } else {
        let bases = [&a.bases[..cut.x], &b.bases[cut.y..]].concat();
        let mut masked = Vec::new();
        for r in &a.masked {
            if r.start < cut.x {
                masked.push(r.start..r.end.min(cut.x))
            }
        }
        for r in &b.masked {
            if r.end > cut.y {
                masked.push(cut.x + r.start.saturating_sub(cut.y)..cut.x + (r.end - cut.y));
            }
        }
        (bases, masked)
    };
    let full = a.full + b.full;
    let left = a.left + b.left;
    let right = a.right + b.right;
    let mapping_margin = a.mapping_margin + b.mapping_margin;
    let support = if full > 0 && mapping_margin >= 0 {
        full + left + right
    } else {
        0
    };
    let runs = bases.windows(2).filter(|w| w[0] != w[1]).count() + 1;
    tracing::debug!(
        full,
        left,
        right,
        support,
        score = cut.score,
        contained = contained.is_some(),
        len = bases.len(),
        "joined clipped contig"
    );
    Haplotype {
        bases,
        masked,
        full,
        left,
        right,
        support,
        runs,
        mapping_margin,
        reads: [&a.reads[..], &b.reads[..]].concat(),
        assigned: [&a.assigned[..], &b.assigned[..]].concat(),
    }
}

/// Rank compatible clipped paths by their overlap chains. Consume
/// each path at most once so one set of reads cannot vote twice.
pub(super) fn combine(paths: &mut Vec<Haplotype>) {
    if paths.len() < 2 {
        return;
    }
    let mut prefixes = vec![];
    let mut suffixes = vec![];
    let mut full = vec![];
    for (id, h) in paths.iter().enumerate() {
        if h.right >= MIN_READS {
            prefixes.push(id)
        } else if h.left >= MIN_READS {
            suffixes.push(id)
        } else if h.full >= MIN_READS {
            full.push(id)
        }
    }
    // The C selector requires a full-cover read even after stitching.
    // Two pure clip paths cannot contribute to a germline call on their own.
    if full.is_empty() || prefixes.is_empty() == suffixes.is_empty() {
        return;
    }
    if prefixes.is_empty() {
        prefixes = full
    } else {
        suffixes = full
    }
    let mut candidates = Vec::new();
    for a in prefixes {
        let prefix = Prefix::new(&paths[a].bases);
        for &b in &suffixes {
            if let Some(cut) = prefix.overlap(&paths[b].bases) {
                candidates.push((a, b, cut));
            }
        }
    }
    if candidates.is_empty() {
        return;
    }
    // A shared prefix may hit multiple alleles. Do not give the same best
    // reads to two genotypes. Stable order resolves score ties.
    candidates.sort_by_key(|(_, _, c)| Reverse(c.score));
    let mut used = vec![false; paths.len()];
    let mut joined = vec![];
    for (a, b, cut) in candidates {
        if used[a] || used[b] {
            continue;
        }
        let h = join(&paths[a], &paths[b], cut);
        if h.support != 0 {
            used[a] = true;
            used[b] = true;
            joined.push(h);
        }
    }
    let mut deleted = used.into_iter();
    paths.retain(|_| !deleted.next().unwrap());
    paths.extend(joined);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna::Generator;

    fn dna(n: usize) -> Vec<u8> {
        let mut rng = Generator(972);
        (0..n)
            .map(|_| b"ACGT"[(rng.advance() & 3) as usize])
            .collect()
    }
    fn hap(seq: &[u8], full: usize, left: usize, right: usize, start: usize) -> Haplotype {
        Haplotype {
            bases: seq.to_vec(),
            full,
            left,
            right,
            reads: (start..start + full + left + right).collect(),
            assigned: (start..start + full + left + right).collect(),
            support: full,
            masked: vec![],
            runs: 1,
            mapping_margin: 30,
        }
    }
    #[test]
    fn clipped_prefix_and_suffix_both_join_without_double_counting() {
        let seq = dna(3200);
        for right in [false, true] {
            let mut paths = vec![
                hap(
                    &seq[..2200],
                    if right { 0 } else { 3 },
                    0,
                    if right { 4 } else { 0 },
                    0,
                ),
                hap(
                    &seq[900..],
                    if right { 3 } else { 0 },
                    if right { 0 } else { 4 },
                    0,
                    6,
                ),
            ];
            paths[0].masked.push(850..930);
            paths[1].masked.push(950..1000);
            combine(&mut paths);
            assert_eq!(paths.len(), 1);
            let h = &paths[0];
            assert_eq!(h.bases, seq);
            assert_eq!(h.support, 7);
            assert_eq!(h.reads.len(), 7);
            assert_eq!(h.masked, vec![850..900, 1850..1900]);
        }
    }
    #[test]
    fn absorbed_clips_add_support_without_changing_an_established_haplotype() {
        let seq = dna(3200);
        let mut suffix = seq[900..].to_vec();
        suffix.insert(874, b'A');
        suffix[1300] = b'G';
        let mut paths = vec![hap(&seq, 9, 0, 0, 0), hap(&suffix, 0, 3, 0, 9)];
        paths[0].masked.push(1405..1412);
        combine(&mut paths);
        assert_eq!(paths.len(), 1);
        assert_eq!(paths[0].support, 12);
        assert_eq!(paths[0].bases, seq);
        assert_eq!(paths[0].masked, vec![1405..1412]);
    }

    #[test]
    fn one_small_indel_can_bridge_two_matching_runs() {
        let seq = dna(3200);
        let mut b = seq[900..].to_vec();
        b.insert(625, b'T');
        let cut = Prefix::new(&seq[..2200]).overlap(&b).unwrap();
        assert_eq!((cut.x, cut.y), (900, 0));
        assert!(cut.score > 1100);
    }
    #[test]
    fn weak_internal_and_clip_only_overlaps_are_not_accepted() {
        let seq = dna(5100);
        let a = Prefix::new(&seq[..3200]);
        assert!(a.overlap(&seq[2300..]).is_none());
        let other = [&seq[3600..4600], &seq[1000..2200], &seq[4000..]].concat();
        assert!(a.overlap(&other).is_none());
        let mut paths = vec![hap(&seq[..3000], 0, 0, 4, 0), hap(&seq[1200..], 0, 5, 0, 4)];
        combine(&mut paths);
        assert!(paths.iter().all(|p| p.support == 0));
    }
    #[test]
    fn shared_prefix_only_supports_the_strongest_join() {
        let seq = dna(4300);
        let mut paths = vec![
            hap(&seq[..2500], 3, 0, 0, 0),
            hap(&seq[1150..], 0, 4, 0, 3),
            hap(&seq[600..], 0, 6, 0, 7),
        ];
        combine(&mut paths);
        assert_eq!(paths.len(), 2);
        assert_eq!(paths.iter().map(|p| p.support).sum::<usize>(), 9);
    }
}
