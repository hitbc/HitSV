//! HitSV's iterative greedy local assembly. Select branches by the
//! number of supporting reads, with the first base winning ties.
//! A cycle triggers a larger k and pseudo-reads.
mod index;
use super::reads::Fragment;
use index::Index;
use rustc_hash::{FxHashMap, FxHashSet};
use std::cmp::Reverse;

const K: [usize; 10] = [26, 31, 36, 41, 51, 61, 71, 81, 101, 121];

#[derive(Clone, Copy, Debug)]
pub struct Placement {
    /// Index into the original local fragments, excluding pseudo-reads.
    pub read: usize,
    /// Oriented read start relative to contig base zero. May be negative.
    pub offset: i64,
}

impl Placement {
    fn errors(&self, bases: &[u8], read: &[u8], k: usize) -> usize {
        let (x, y) = (self.offset.max(0) as usize, (-self.offset).max(0) as usize);
        let n = bases
            .len()
            .saturating_sub(x)
            .min(read.len().saturating_sub(y));
        if n < k {
            return 9;
        }
        bases[x..x + n]
            .iter()
            .zip(&read[y..y + n])
            .filter(|&(a, b)| *b != b'N' && a != b)
            .take(9)
            .count()
    }
}

#[derive(Debug)]
pub struct Assembly {
    pub bases: Vec<u8>,
    pub placements: Vec<Placement>,
    pub k: usize,
}

impl<const N: usize> Index<'_, N> {
    /// Extend the seed right, then left. A read offsets the current path
    /// until a competing branch disqualifies it. Epochs mark rejections
    /// belonging to this step, so a read cannot immediately rejoin.
    fn walk(&self, seed: usize, unused: &mut [bool]) -> (Assembly, bool) {
        use std::collections::VecDeque;
        let mut active = vec![None; self.sequences.len()];
        let mut rejected = vec![0usize; active.len()];
        let mut epoch = 1;
        for &(id, p) in &self.nodes[seed].hits {
            active[id] = Some(-(p as i64));
        }
        // At a fork ending at the seed, disallow the alternate last base.
        for v in self.alternatives(seed) {
            for &(id, _) in &self.nodes[v].hits {
                rejected[id] = epoch;
            }
        }
        let mut visited = FxHashSet::default();
        let mut cycle = false;
        visited.insert(seed);
        unused[seed] = false;
        let mut bases = VecDeque::from(self.sequence(seed).to_vec());
        let mut left = 0i64;
        let mut scratch = Vec::new();
        for right in [true, false] {
            let mut prev = seed;
            let mut pos = 0i64;
            loop {
                let options = self.choices(prev, right);
                let mut best = 0;
                let mut next = None;
                for v in options.into_iter().flatten() {
                    let shared = self.nodes[v]
                        .hits
                        .iter()
                        .filter(|&&(id, _)| active[id].is_some())
                        .count();
                    if shared > best {
                        next = Some(v);
                        best = shared;
                    }
                }
                let Some(idx) = next else {
                    break;
                };
                let node = &self.nodes[idx];
                if node.depth < 2 {
                    break;
                }
                if !visited.insert(idx) {
                    cycle = true;
                    break;
                }
                epoch += 1;
                let end = self.sequence(idx);
                if right {
                    bases.push_back(end[self.k - 1]);
                    pos += 1;
                } else {
                    bases.push_front(end[0]);
                    pos -= 1;
                    left += 1;
                }
                // A competing branch with more than two reads is not
                // explained by the SNP allowance (MAX_ALLEL_AS_SNP).
                let on_path = |id| node.hits.binary_search_by_key(&id, |v| v.0).is_ok();
                for v in options.into_iter().flatten().filter(|&v| v != idx) {
                    let hits = &self.nodes[v].hits;
                    if !hits.iter().any(|&(id, _)| active[id].is_some()) {
                        continue;
                    }
                    scratch.clear();
                    scratch.extend(hits.iter().map(|h| h.0).filter(|&id| !on_path(id)));
                    if scratch.len() > 2 {
                        let remove = scratch.iter().filter(|&&id| active[id].is_some()).count() > 2;
                        for &id in &scratch {
                            rejected[id] = epoch;
                            if remove {
                                active[id] = None;
                            }
                        }
                    }
                }
                // Check reads arriving from the opposite side of the
                // chosen (k-1)-mer too, before admitting any new read.
                for v in self
                    .choices(idx, !right)
                    .into_iter()
                    .flatten()
                    .filter(|&v| v != prev && v != idx)
                {
                    let hits = &self.nodes[v].hits;
                    if hits.len() <= 2 {
                        continue;
                    }
                    scratch.clear();
                    scratch.extend(
                        hits.iter()
                            .map(|h| h.0)
                            .filter(|&id| active[id].is_none() || !on_path(id)),
                    );
                    if scratch.len() > 2 {
                        for &id in &scratch {
                            rejected[id] = epoch;
                            active[id] = None;
                        }
                    }
                }
                for &(id, j) in &node.hits {
                    if active[id].is_some() || rejected[id] == epoch {
                        continue;
                    }
                    let seq = self.sequences[id];
                    let j = if !right && node.repeated {
                        seq.windows(self.k).rposition(|s| s == end).unwrap_or(j)
                    } else {
                        j
                    };
                    let distance = if right { j } else { seq.len() - self.k - j };
                    if distance >= 5 {
                        if rejected[id] > 0 {
                            continue;
                        }
                        let n = distance.min(bases.len() - self.k);
                        let wrong = (0..n)
                            .filter(|&i| {
                                let (x, b) = if right {
                                    (seq[j - 1 - i], bases[bases.len() - self.k - 1 - i])
                                } else {
                                    (seq[j + self.k + i], bases[self.k + i])
                                };
                                x != b'N' && x != b
                            })
                            .take(6)
                            .count();
                        if wrong == 6 {
                            rejected[id] = epoch;
                            continue;
                        }
                    }
                    rejected[id] = 0;
                    active[id] = Some(pos - j as i64);
                }
                unused[idx] = false;
                prev = idx;
            }
        }
        let bases = Vec::from(bases);
        let placements = active
            .into_iter()
            .take(self.normal)
            .enumerate()
            .filter_map(|(read, offset)| {
                let offset = offset? + left;
                let p = Placement { read, offset };
                (p.errors(&bases, self.sequences[read], self.k) <= 8).then_some(p)
            })
            .collect();
        (
            Assembly {
                bases,
                placements,
                k: self.k,
            },
            cycle,
        )
    }

    fn build(&self, max: usize) -> (Vec<Assembly>, bool) {
        let seeds = self.seeds();
        let cyclic = self.repeat_seeds();
        let mut unused = vec![true; self.nodes.len()];
        let mut candidates = vec![];
        let mut repeat = false;
        for seed in seeds {
            if !unused[seed] {
                continue;
            }
            if cyclic[seed] {
                repeat = true;
                unused[seed] = false;
                continue;
            }
            let (c, cyclic) = self.walk(seed, &mut unused);
            repeat |= cyclic;
            if c.bases.len() > self.k {
                candidates.push(c);
            }
            if candidates.len() >= max * 2 {
                break;
            }
        }
        (candidates, repeat)
    }
}

/// Increase k only when a cycle prevents unambiguous extension. The
/// next pass retains assembled sequences longer than twice the old k.
/// Each final contig must add at least three unused physical reads.
pub fn assemble(reads: &[Fragment], max: usize) -> (Vec<Assembly>, bool) {
    let mut pseudo: Vec<Vec<u8>> = vec![];
    if reads.len() < 3 {
        return (vec![], false);
    }
    let mut repeated = false;
    let mut candidates = vec![];
    for k in K {
        let (assembled, cycle) = match k {
            1..=32 => Index::<1>::new(reads, &pseudo, k).build(max),
            33..=64 => Index::<2>::new(reads, &pseudo, k).build(max),
            65..=96 => Index::<3>::new(reads, &pseudo, k).build(max),
            _ => Index::<4>::new(reads, &pseudo, k).build(max),
        };
        tracing::trace!(k, cycle, assembled = assembled.len(), "greedy assembly");
        candidates = assembled;
        if !cycle {
            break;
        }
        repeated = true;
        if k == K[K.len() - 1] {
            return (vec![], true);
        }
        pseudo = candidates
            .iter()
            .filter(|v| v.bases.len() > 2 * k)
            .map(|v| v.bases.clone())
            .collect();
    }
    let mut selected = Vec::new();
    let mut used = vec![false; reads.len()];
    while selected.len() < max {
        let best = candidates
            .iter()
            .enumerate()
            .map(|(i, c)| {
                let new = c.placements.iter().filter(|p| !used[p.read]).count();
                (new, c.bases.len(), Reverse(i))
            })
            .max();
        let Some((new, _, Reverse(idx))) = best else {
            break;
        };
        if new < 3 {
            break;
        }
        let c = candidates.remove(idx);
        if c.bases.len() < 100 {
            continue;
        }
        for p in &c.placements {
            used[p.read] = true;
        }
        selected.push(c);
    }
    (selected, repeated)
}

/// Reference start estimates from the relative placement of each supporting
/// read. The jump between consecutive estimates predicts the signed SV length.
pub fn suggestions(c: &Assembly, reads: &[Fragment]) -> Vec<(i64, usize)> {
    let mut groups = FxHashMap::default();
    for p in &c.placements {
        let Some(pos) = reads[p.read].start else {
            continue;
        };
        let start = pos as i64 - p.offset;
        let errors = p.errors(&c.bases, &reads[p.read].seq, c.k);
        if errors > 8 {
            continue;
        }
        let entry = groups.entry(start).or_insert((0i64, 0usize, 0usize));
        entry.0 += p.offset;
        entry.1 += 1;
        entry.2 += usize::from(errors < 3);
    }
    let mut v: Vec<_> = groups
        .into_iter()
        .filter(|(_, (_, n, good))| *n >= 2 && *good >= 1 && *n <= *good * 5)
        .map(|(pos, (sum, n, _))| (sum as f64 / (n as f64 + 0.1), pos, n))
        .collect();
    v.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    v.into_iter().map(|(_, pos, n)| (pos, n)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna::Generator;

    #[test]
    fn clipped_overlap_recovers_missing_length() {
        let mut rng = Generator(374);
        let seq: Vec<_> = (0..260)
            .map(|_| b"ACGT"[(rng.advance() & 3) as usize])
            .collect();
        let reads: Vec<_> = (0..12)
            .map(|i| {
                let x = i * 10;
                Fragment {
                    seq: seq[x..x + 150].to_vec(),
                    start: Some(1000 + x - if i > 5 { 60 } else { 0 }),
                    remote: None,
                }
            })
            .collect();
        let (c, rep) = assemble(&reads, 5);
        assert!(!rep);
        assert_eq!(c.len(), 1);
        assert_eq!(c[0].bases, seq[10..250]);
        assert_eq!(suggestions(&c[0], &reads), [(1010, 6), (950, 6)]);
    }
}
