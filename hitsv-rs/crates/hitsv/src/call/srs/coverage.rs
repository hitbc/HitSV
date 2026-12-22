//! Require exact supporting reads anchored outside repeated sequence.
//! The insertion mask is in the new contig, the deletion mask is projected
//! from the reference through the contig's CIGAR.
use super::super::variant::Contig;
use super::{greedy::Assembly, reads::Fragment};
use crate::alignment::Op;
use rustc_hash::{FxHashMap, FxHashSet};
use std::cell::OnceCell;

fn repeats(bases: &[u8]) -> Vec<bool> {
    let mut all = vec![false; bases.len()];
    let mut mask = all.clone();
    for k in [15, 31, 55] {
        let mut last = None;
        let mut seen = FxHashMap::<&[u8], (usize, bool)>::default();
        mask.fill(false);
        for (i, key) in bases.windows(k).enumerate() {
            if let Some((start, repeated)) = seen.get_mut(key) {
                let dist = i - *start;
                let flag = last == Some(dist);
                last = Some(dist);
                if !*repeated {
                    mask[*start..*start + k].fill(flag);
                }
                mask[i..i + k].fill(flag);
                *repeated = true;
                *start = i;
            } else {
                seen.insert(key, (i, false));
                last = None;
            }
        }
        for (x, &y) in all.iter_mut().zip(&mask) {
            *x |= y;
        }
    }
    all
}

fn depth(c: &Assembly, reads: &[Fragment], mask: &[bool]) -> Vec<usize> {
    let mut diff = vec![0i32; c.bases.len() + 1];
    for p in &c.placements {
        let r = &reads[p.read];
        let lo = p.offset.max(0) as usize;
        let hi = (p.offset + r.seq.len() as i64).clamp(0, c.bases.len() as i64) as usize;
        if lo + 8 >= hi {
            continue;
        }
        let q = (-p.offset).max(0) as usize;
        if r.start.is_some() && c.bases[lo..hi] != r.seq[q..q + hi - lo] {
            continue;
        }
        let mut left = lo + 3;
        let mut right = hi - 4;
        while left < right && mask[left] {
            left += 1;
        }
        while left < right && mask[right] {
            right -= 1;
        }
        if left < right {
            diff[left] += 1;
            diff[right] -= 1;
        }
    }
    let mut value = 0;
    diff.into_iter()
        .map(|v| {
            value += v;
            value as usize
        })
        .collect()
}
/// Count independent read starts spanning every 31-mer centered on a
/// candidate path. A long same-base run, a low quality base, or a mismatch
/// cannot bridge a gap in the evidence by the mean coverage of its neighbors.
fn spanning(c: &Assembly, reads: &[Fragment]) -> Vec<u32> {
    const FLANK: usize = 15;
    let mut difference = vec![0i32; c.bases.len() + 1];
    let mut starts = FxHashSet::default();
    for p in &c.placements {
        let read = &reads[p.read].seq;
        if !starts.insert(p.offset) {
            continue;
        }
        let (x, y) = (p.offset.max(0) as usize, (-p.offset).max(0) as usize);
        let len = c
            .bases
            .len()
            .saturating_sub(x)
            .min(read.len().saturating_sub(y));
        if len <= 2 * FLANK {
            continue;
        }
        let mut lo = x;
        for i in x..=x + len {
            if i == x + len || c.bases[i] == b'N' || c.bases[i] != read[y + i - x] {
                if i - lo > 2 * FLANK {
                    difference[lo + FLANK] += 1;
                    difference[i - FLANK] -= 1;
                }
                lo = i + 1;
            }
        }
    }
    let mut depth = 0;
    difference
        .into_iter()
        .map(|n| {
            depth += n;
            depth as u32
        })
        .collect()
}

pub struct Coverage<'a> {
    assembly: &'a Assembly,
    reads: &'a [Fragment],
    spanning: OnceCell<Vec<u32>>,
    ins: Vec<usize>,
    del: Vec<usize>,
    skip: usize,
}
impl<'a> Coverage<'a> {
    pub fn new(
        assembly: &'a Assembly,
        reads: &'a [Fragment],
        c: &Contig,
        genome: &[u8],
        skip: usize,
    ) -> Self {
        let ins = if c.path.0.iter().any(|run| run.op == Op::Ins) {
            depth(assembly, reads, &repeats(&assembly.bases))
        } else {
            Vec::new()
        };
        let del = if c.path.0.iter().any(|run| run.op == Op::Del) {
            let n: usize = c.path.0.iter().map(|run| run.target()).sum();
            let target = repeats(&genome[c.start..c.start + n]);
            let mut mask = vec![false; assembly.bases.len()];
            let (mut q, mut t) = (skip, 0);
            for run in &c.path.0 {
                if run.paired() {
                    mask[q..q + run.len].copy_from_slice(&target[t..t + run.len]);
                }
                q += run.query();
                t += run.target();
            }
            depth(assembly, reads, &mask)
        } else {
            Vec::new()
        };
        Self {
            ins,
            del,
            skip,
            assembly,
            reads,
            spanning: OnceCell::new(),
        }
    }
    pub fn spanning_insertion(&self, q: usize, n: usize) -> bool {
        let depths = self
            .spanning
            .get_or_init(|| spanning(self.assembly, self.reads));
        let lo = q + self.skip;
        let end = lo + n;
        let Some(core) = depths.get(lo..=end) else {
            return false;
        };
        core.iter().all(|&n| n >= 3)
    }

    pub fn supports(&self, q: usize, n: usize, ins: bool) -> bool {
        let d = if ins { &self.ins } else { &self.del };
        let lo = (q + self.skip).saturating_sub(10);
        let hi = (q + self.skip + n + 10).min(d.len());
        lo < hi && d[lo..hi].iter().filter(|&&n| n < 2).count() <= if ins { 20 } else { 0 }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn spanning_requires_distinct_offsets_and_both_junctions() {
        use super::super::greedy::Placement;
        let mut reads = vec![
            Fragment {
                seq: vec![b'C'; 100],
                start: Some(1),
                remote: None
            };
            4
        ];
        let a = Assembly {
            bases: vec![b'C'; 120],
            k: 26,
            placements: [0, 0, 4, 8]
                .into_iter()
                .enumerate()
                .map(|(read, offset)| Placement { read, offset })
                .collect(),
        };
        let cov = spanning(&a, &reads);
        assert_eq!(cov[20], 2);
        assert_eq!(cov[24], 3);
        assert_eq!(cov[85], 2);
        reads[2].seq[48] = b'N';
        let cov = spanning(&a, &reads);
        assert_eq!(cov[52], 2);
        assert_eq!(cov[68], 3);
    }

    #[test]
    fn consecutive_repeated_seeds() {
        let mask = repeats(&b"AGCTATGAG".repeat(20));
        assert!(mask[50..100].iter().all(|&x| x));
        assert_eq!(repeats(b"ACGT"), vec![false; 4]);
    }
}
