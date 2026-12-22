//! Oriented k-mer index for local greedy assembly. Preserve all 2*k
//! bits. Each physical read contributes once per word, at its first hit.
//! Pseudo-reads from the previous pass contribute twice to depth but
//! cannot appear in the final read placements.
use super::Fragment;
use rustc_hash::FxHashMap;
use std::cmp::Reverse;

#[derive(Default)]
pub(super) struct Word {
    pub(super) hits: Vec<(usize, usize)>,
    pub(super) depth: usize,
    pub(super) repeated: bool,
}

// The least significant pair is the newest base. A fixed index never
// mixes k values, so the complete 2*k bits uniquely identify its words.
#[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
struct Key<const N: usize>([u64; N]);

impl<const N: usize> Key<N> {
    #[inline]
    fn append(mut self, code: u64, mask: u64) -> Self {
        for i in 1..N {
            self.0[i - 1] = (self.0[i - 1] << 2) | (self.0[i] >> 62);
        }
        self.0[N - 1] = (self.0[N - 1] << 2) | code;
        self.0[0] &= mask;
        self
    }

    #[inline]
    fn prepend(mut self, code: u64, shift: usize) -> Self {
        for i in (1..N).rev() {
            self.0[i] = (self.0[i] >> 2) | (self.0[i - 1] << 62);
        }
        self.0[0] = (self.0[0] >> 2) | (code << shift);
        self
    }
}

pub(super) struct Index<'a, const N: usize> {
    table: FxHashMap<Key<N>, usize>,
    codes: Vec<Key<N>>,
    mask: u64,
    shift: usize,
    pub(super) nodes: Vec<Word>,
    pub(super) k: usize,
    pub(super) normal: usize,
    pub(super) sequences: Vec<&'a [u8]>,
}

impl<'a, const N: usize> Index<'a, N> {
    pub(super) fn new(reads: &'a [Fragment], pseudo: &'a [Vec<u8>], k: usize) -> Self {
        assert_eq!(N, k.div_ceil(32));
        let shift = 2 * ((k - 1) % 32);
        let mask = u64::MAX >> (62 - shift);
        let mut table = FxHashMap::default();
        let mut codes = vec![];
        let mut nodes = Vec::<Word>::new();
        let sequences: Vec<_> = reads
            .iter()
            .map(|r| r.seq.as_slice())
            .chain(pseudo.iter().map(Vec::as_slice))
            .collect();
        for (id, seq) in sequences.iter().enumerate() {
            let weight = if id < reads.len() { 1 } else { 2 };
            let mut key = Key([0; N]);
            let mut first = 0;
            for (j, &base) in seq.iter().enumerate() {
                let code = crate::dna::word_code(base);
                if code == 4 {
                    first = j + 1;
                    continue;
                }
                key = key.append(u64::from(code), mask);
                if j + 1 - first < k {
                    continue;
                }
                let start = j + 1 - k;
                let idx = *table.entry(key).or_insert_with(|| {
                    codes.push(key);
                    nodes.push(Word::default());
                    nodes.len() - 1
                });
                let w = &mut nodes[idx];
                if w.hits.last().is_some_and(|x| x.0 == id) {
                    w.repeated = true;
                    continue;
                }
                w.hits.push((id, start));
                w.depth += weight;
            }
        }
        Self {
            table,
            codes,
            mask,
            shift,
            nodes,
            k,
            normal: reads.len(),
            sequences,
        }
    }

    pub(super) fn sequence(&self, word: usize) -> &[u8] {
        let (id, start) = self.nodes[word].hits[0];
        &self.sequences[id][start..start + self.k]
    }

    pub(super) fn choices(&self, word: usize, right: bool) -> [Option<usize>; 4] {
        let key = self.codes[word];
        [0, 1, 2, 3].map(|b| {
            let next = if right {
                key.append(b, self.mask)
            } else {
                key.prepend(b, self.shift)
            };
            self.table.get(&next).copied()
        })
    }

    /// Match getRepeatKmers. A word in a cycle of at most 51 words
    /// or with a direct self-loop cannot seed greedy extension.
    pub(super) fn repeat_seeds(&self) -> Vec<bool> {
        super::super::cycles::members(self.nodes.len(), 51, |u| {
            self.choices(u, true).into_iter().flatten()
        })
    }

    /// Break equal-depth ties by the complete oriented sequence.
    pub(super) fn seeds(&self) -> Vec<usize> {
        let mut seeds: Vec<_> = self
            .nodes
            .iter()
            .enumerate()
            .filter_map(|(i, n)| (n.depth >= 2).then_some(i))
            .collect();
        // Most significant word first and A<C<G<T preserve the ASCII tie order.
        seeds.sort_unstable_by_key(|&i| (Reverse(self.nodes[i].depth), self.codes[i]));
        seeds
    }

    /// Keep all but the last base fixed. Enumerate alternative final
    /// bases in A, C, G, T order without materializing the sequence.
    pub(super) fn alternatives(&self, seed: usize) -> impl Iterator<Item = usize> + '_ {
        let mut fork = self.codes[seed];
        (0..4).filter_map(move |b| {
            fork.0[N - 1] = (fork.0[N - 1] & !3) | b;
            self.table.get(&fork).copied().filter(|&id| id != seed)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna::Generator;

    // Build edges from raw overlaps, independently of the packed key
    // shifts and Tarjan's stack. Mutual reachability defines a component.
    fn verify_cycles(words: Vec<Vec<u8>>, k: usize) {
        let reads: Vec<_> = words
            .into_iter()
            .map(|seq| Fragment {
                seq,
                start: None,
                remote: None,
            })
            .collect();
        let index = Index::<1>::new(&reads, &[], k);
        let n = index.nodes.len();
        let mut reachable: Vec<Vec<bool>> = (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| index.sequence(i)[1..] == index.sequence(j)[..k - 1])
                    .collect()
            })
            .collect();
        let loops: Vec<_> = (0..n).map(|i| reachable[i][i]).collect();
        for via in 0..n {
            for i in 0..n {
                if reachable[i][via] {
                    for j in 0..n {
                        let via_path = reachable[via][j];
                        reachable[i][j] |= via_path;
                    }
                }
            }
        }
        let expected: Vec<_> = (0..n)
            .map(|i| {
                let size = (0..n)
                    .filter(|&j| reachable[i][j] && reachable[j][i])
                    .count();
                loops[i] || (2..=51).contains(&size)
            })
            .collect();
        assert_eq!(index.repeat_seeds(), expected);
    }

    #[test]
    fn repeat_mask_agrees_with_mutual_reachability() {
        // 64 distinct 3-mers form one large component. A self-loop
        // must still disqualify an individual seed inside that component.
        let words: Vec<_> = (0..64usize)
            .map(|v| {
                (0..3)
                    .map(|i| b"ACGT"[(v >> (2 * i)) & 3])
                    .collect::<Vec<_>>()
            })
            .collect();
        let mut rng = Generator(43178);
        for n in [1, 14, 25, 40, 51, 52, 59, 63, 64] {
            let mut order = words.clone();
            for _ in 0..4 {
                order.sort_by_cached_key(|_| rng.advance());
                verify_cycles(order[..n].to_vec(), 3);
            }
        }
    }

    fn compare_with_slices<const N: usize>(k: usize) {
        use std::collections::BTreeMap;
        let mut rng = Generator(423 + k as u64);
        let seq: Vec<_> = (0..k + 52)
            .map(|_| b"ACGT"[((rng.advance() >> 13) % 4) as usize])
            .collect();
        let mut noisy = seq.clone();
        noisy[20] = b'N';
        noisy[31] = b'a';
        let mut reads: Vec<_> = [seq.clone(), noisy, vec![b'T'; k + 7], seq[..k - 1].to_vec()]
            .into_iter()
            .map(|seq| Fragment {
                seq,
                start: None,
                remote: None,
            })
            .collect();
        // Force all four incoming and outgoing neighbors at each width.
        for &b in b"ACGT" {
            let mut fork = seq[..k + 2].to_vec();
            fork[0] = b;
            fork[k + 1] = b;
            reads.push(Fragment {
                seq: fork,
                start: None,
                remote: None,
            });
        }
        let pseudo = vec![seq[1..].to_vec()];
        let index = Index::<N>::new(&reads, &pseudo, k);
        let mut map = BTreeMap::new();
        let mut expected = vec![];
        for (id, s) in index.sequences.iter().enumerate() {
            for (pos, window) in s.windows(k).enumerate() {
                if !window.iter().all(|b| b"ACGT".contains(b)) {
                    continue;
                }
                let j = *map.entry(window).or_insert_with(|| {
                    expected.push(Word::default());
                    expected.len() - 1
                });
                let node = &mut expected[j];
                if node.hits.iter().any(|e| e.0 == id) {
                    node.repeated = true;
                } else {
                    node.hits.push((id, pos));
                    node.depth += if id < reads.len() { 1 } else { 2 };
                }
            }
        }
        assert_eq!(index.nodes.len(), map.len());
        let mut prev = None;
        for (&seq, &id) in &map {
            assert_eq!(index.sequence(id), seq);
            assert!(prev.is_none_or(|last| last < index.codes[id]));
            prev = Some(index.codes[id]);
            let alternatives: Vec<_> = (*b"ACGT")
                .into_iter()
                .filter_map(|base| {
                    let mut alt = seq.to_vec();
                    alt[k - 1] = base;
                    map.get(alt.as_slice()).copied().filter(|&v| v != id)
                })
                .collect();
            assert_eq!(index.alternatives(id).collect::<Vec<_>>(), alternatives);
            let actual = &index.nodes[id];
            assert_eq!(actual.depth, expected[id].depth);
            assert_eq!(actual.repeated, expected[id].repeated);
            assert_eq!(actual.hits, expected[id].hits);
            for right in [false, true] {
                let neighbors = (*b"ACGT").map(|b| {
                    let mut word = seq.to_vec();
                    if right {
                        word.rotate_left(1);
                        word[k - 1] = b;
                    } else {
                        word.rotate_right(1);
                        word[0] = b;
                    }
                    map.get(word.as_slice()).copied()
                });
                assert_eq!(index.choices(id, right), neighbors, "k={k} right={right}");
            }
        }
    }

    #[test]
    fn packed_graph_matches_raw_windows_at_all_widths() {
        for k in 1..=32 {
            compare_with_slices::<1>(k);
            compare_with_slices::<2>(k + 32);
            compare_with_slices::<3>(k + 64);
            compare_with_slices::<4>(k + 96);
        }
    }
}
