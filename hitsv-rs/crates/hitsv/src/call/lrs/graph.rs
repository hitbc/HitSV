//! Directed de Bruijn graph with nonbranching runs collapsed into unitigs.
use crate::dna::words;
use rustc_hash::FxHashMap;

const NONE: u32 = u32::MAX;

#[derive(Debug, Default)]
struct Count {
    depth: u32,
    reference: bool,
    head: bool,
    tail: bool,
}

#[derive(Debug)]
pub struct Unitig {
    pub bases: Vec<u8>,
    /// True only if every k-mer occurs once in the read set.
    pub depth_one: bool,
}

pub struct Graph {
    pub k: usize,
    pub units: Vec<Unitig>,
    location: FxHashMap<u64, (u32, u32)>,
}

impl Graph {
    /// Compact directed words shared by aligned fragments. Optional reference
    /// words preserve branch boundaries below the read depth cutoff. They
    /// supply no depth or votes and cannot seed a haplotype without a read.
    pub fn new<'a>(
        k: usize,
        reference: Option<&'a [u8]>,
        reads: impl Iterator<Item = &'a [u8]>,
        min_depth: usize,
    ) -> Self {
        let mut counts: FxHashMap<u64, Count> = FxHashMap::default();
        let anchors = reference.into_iter().map(|seq| (seq, true));
        for (seq, is_reference) in anchors.chain(reads.map(|seq| (seq, false))) {
            for (j, key) in words(seq, k) {
                let c = counts.entry(key).or_default();
                if is_reference {
                    c.reference = true;
                } else {
                    c.depth += 1;
                }
                if seq.len() > 5000 {
                    c.head |= j == 0;
                    c.tail |= j + k == seq.len();
                }
            }
        }
        counts.retain(|_, c| c.reference || c.depth as usize >= min_depth);
        let mut ids = FxHashMap::with_capacity_and_hasher(counts.len(), Default::default());
        let mut keys = Vec::with_capacity(counts.len());
        for &key in counts.keys() {
            ids.insert(key, keys.len() as u32);
            keys.push(key);
        }
        let mut next = vec![NONE; keys.len()];
        let mut prev = vec![NONE; keys.len()];
        let mask = u64::MAX >> (64 - 2 * k);
        // A link belongs to a unitig exactly when both incident degrees are
        // one. Preserve the long-fragment boundaries used by the C graph.
        for (i, &key) in keys.iter().enumerate() {
            if counts[&key].tail {
                continue;
            }
            let prefix = (key << 2) & mask;
            let mut out = (0..4).filter_map(|base| ids.get(&(prefix | base)));
            let Some(&j) = out.next() else { continue };
            if out.next().is_some() || counts[&keys[j as usize]].head {
                continue;
            }
            let suffix = keys[j as usize] >> 2;
            if (0..4).any(|base| {
                let pred = (base << (2 * (k - 1))) | suffix;
                pred != key && ids.contains_key(&pred)
            }) {
                continue;
            }
            next[i] = j;
            prev[j as usize] = i as u32;
        }
        drop(ids);
        let mut units = Vec::new();
        let mut location = FxHashMap::with_capacity_and_hasher(keys.len(), Default::default());
        // Second traversal starts any remaining isolated cycles. Hash table
        // iteration is deterministic and is never a ranking criterion.
        for start in (0..keys.len())
            .filter(|&i| prev[i] == NONE)
            .chain(0..keys.len())
        {
            if location.contains_key(&keys[start]) {
                continue;
            }
            let mut p = start as u32;
            let mut depth_one = true;
            let mut bases = Vec::new();
            let key = keys[start];
            for shift in (1..k).rev() {
                bases.push(b"ACGT"[((key >> (2 * shift)) & 3) as usize]);
            }
            while p != NONE {
                let key = keys[p as usize];
                location.insert(key, (units.len() as u32, (bases.len() + 1 - k) as u32));
                // Only read-only graphs use the ERR_PRONE mask. In that
                // case all counts are positive, so an exact mean of one
                // requires every count to be one. Never round down 1.5.
                depth_one &= counts[&key].depth == 1;
                bases.push(b"ACGT"[(key & 3) as usize]);
                p = next[p as usize];
                if p == start as u32 {
                    break;
                }
            }
            units.push(Unitig { depth_one, bases });
        }
        Self { k, units, location }
    }

    pub fn len(&self, uid: usize) -> usize {
        self.units[uid].bases.len() + 1 - self.k
    }

    pub fn matches<'a>(
        &'a self,
        seq: &'a [u8],
    ) -> impl Iterator<Item = (usize, usize, usize)> + 'a {
        words(seq, self.k).filter_map(|(p, key)| {
            let &(u, j) = self.location.get(&key)?;
            Some((p, u as usize, j as usize))
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn branch_depth_and_unknown_bases() {
        let r = b"ACGTGGATAC";
        let alt = b"ACGTCCATAC";
        let a = Graph::new(4, None, [r.as_slice(), alt.as_slice()].into_iter(), 2);
        assert_eq!(a.matches(alt).count(), 2);
        let b = Graph::new(4, None, [r.as_slice(), alt.as_slice()].into_iter(), 1);
        assert!(b.units.len() >= 4);
        for read in [r, alt] {
            let mut count = 0;
            for (i, u, j) in b.matches(read) {
                assert_eq!(b.units[u].bases[j..j + 4], read[i..i + 4]);
                count += 1;
            }
            assert_eq!(count, 7);
        }
        assert_eq!(b.matches(b"ACGNTAC").count(), 0);
    }
    #[test]
    fn reference_preserves_nodes_without_inflating_read_support() {
        let r = b"ACGTGGATAC".as_slice();
        let alt = b"ACGTCCATAC".as_slice();
        let anchored = Graph::new(4, Some(r), std::iter::once(alt), 2);
        assert_eq!(anchored.matches(r).count(), 7);
        assert_eq!(anchored.matches(alt).count(), 2);
        let plain = Graph::new(4, None, std::iter::once(alt), 2);
        assert!(plain.units.is_empty());

        let once = Graph::new(4, Some(r), std::iter::once(r), 1);
        assert!(once.units.iter().all(|unit| unit.depth_one));
        let absent = Graph::new(4, Some(r), std::iter::empty(), 1);
        assert!(absent.units.iter().all(|unit| !unit.depth_one));
    }

    #[test]
    fn depth_one_requires_each_word_exactly_once() {
        let whole = b"AACGT".as_slice();
        let single = Graph::new(4, None, std::iter::once(whole), 0);
        assert_eq!(single.units.len(), 1);
        assert!(single.units[0].depth_one);
        let mixed = Graph::new(4, None, [whole, &whole[..4]].into_iter(), 1);
        assert_eq!(mixed.units.len(), 1);
        assert!(!mixed.units[0].depth_one);
        let filtered = Graph::new(4, None, std::iter::once(whole), 2);
        assert!(filtered.units.is_empty());
    }

    #[test]
    fn isolated_cycles_are_finite() {
        let g = Graph::new(4, None, std::iter::once(b"ACACACAC".as_slice()), 1);
        assert_eq!(g.units.len(), 1);
        assert_eq!(g.matches(b"ACACACAC").count(), 5);
    }
}
