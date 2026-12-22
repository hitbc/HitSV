//! Contig_align_region_Handler and the split-reference deletion path.
//! Only clip-dominated fragments require a segment-wide sampled reference.
use super::Haplotype;
use crate::{
    alignment::{Op, Path},
    dna::words,
};
use rustc_hash::FxHashMap;
use std::ops::Range;

const K: usize = 16;
const EDGE: usize = 500;
const EXPAND: usize = 800;

pub(super) fn needs_remote(h: &Haplotype) -> bool {
    let clips = h.left + h.right;
    clips * 2 > h.support && h.full < 3 && h.left.min(h.right) < 3
}

pub(super) struct Index {
    offset: usize,
    hits: FxHashMap<u32, u32>,
}

#[derive(Clone, Debug)]
struct Cluster {
    reference: Range<usize>,
    query: Range<usize>,
}
impl Cluster {
    fn diagonal(&self) -> i64 {
        self.reference.start as i64 - self.query.start as i64
    }
    fn overlap(&self, local: &Range<usize>) -> usize {
        self.reference
            .end
            .min(local.end)
            .saturating_sub(self.reference.start.max(local.start))
    }
}

impl Index {
    pub(super) fn build(genome: &[u8], block: &Range<usize>) -> Self {
        let mut hits = FxHashMap::with_capacity_and_hasher(block.len() / 3 + 1, Default::default());
        for (i, w) in words(&genome[block.clone()], K) {
            if i.is_multiple_of(3) {
                hits.entry(w as u32)
                    .and_modify(|p| *p = u32::MAX)
                    .or_insert(i as u32);
            }
        }
        Self {
            offset: block.start,
            hits,
        }
    }

    fn clusters(&self, contig: &[u8]) -> Vec<Cluster> {
        let mut pairs: Vec<_> = words(contig, K)
            .filter_map(|(q, w)| {
                let &p = self.hits.get(&(w as u32))?;
                (p != u32::MAX).then_some((self.offset + p as usize, q))
            })
            .collect();
        pairs.sort_unstable_by_key(|&(p, q)| p as i64 - q as i64);
        let mut clusters = vec![];
        let mut hits = pairs.as_slice();
        while let Some(&(p, q)) = hits.first() {
            let max = p as i64 - q as i64 + 100;
            let n = hits.partition_point(|&(x, y)| x as i64 - y as i64 <= max);
            if n > 60 {
                let mut c = Cluster {
                    reference: p..p + K,
                    query: q..q + K,
                };
                for &(x, y) in &hits[1..n] {
                    c.reference.start = c.reference.start.min(x);
                    c.reference.end = c.reference.end.max(x + K);
                    c.query.start = c.query.start.min(y);
                    c.query.end = c.query.end.max(y + K);
                }
                clusters.push(c)
            }
            hits = &hits[n..];
        }
        clusters
    }

    /// Build an alternative alignment target from two ordered clusters
    /// of query/reference matches. A sufficiently supported clip can supply
    /// the local anchor when only the far end matches unambiguously.
    pub(super) fn locate(
        &self,
        h: &Haplotype,
        local: Range<usize>,
        limit: usize,
    ) -> Option<Target> {
        let n = h.bases.len();
        if local.len() < EDGE || n <= EDGE {
            return None;
        }
        let mut clusters = self.clusters(&h.bases);
        if clusters.is_empty() {
            return None;
        }
        // A left clip fixes the right local anchor, and vice versa.
        let mut clip = None;
        if h.left >= 2 {
            let anchor = Cluster {
                reference: local.end - EDGE..local.end,
                query: n - EDGE..n,
            };
            clusters.retain(|c| c.reference.start < anchor.reference.end);
            clip = Some(anchor.diagonal());
            if !clusters
                .iter()
                .any(|c| c.overlap(&local) > 400 && c.diagonal().abs_diff(anchor.diagonal()) <= 100)
            {
                clusters.push(anchor)
            }
        }
        if h.right >= 2 {
            let anchor = Cluster {
                reference: local.start..local.start + EDGE,
                query: 0..EDGE,
            };
            clusters.retain(|c| c.reference.end > anchor.reference.start);
            clip = Some(anchor.diagonal());
            if !clusters
                .iter()
                .any(|c| c.overlap(&local) > 400 && c.diagonal().abs_diff(anchor.diagonal()) <= 100)
            {
                clusters.push(anchor)
            }
        }
        if clusters.len() < 2 {
            return None;
        }
        clusters.sort_by_key(Cluster::diagonal);
        let mut suggested = 0;
        let mut target = None;
        for pair in clusters.windows(2) {
            let (l, r) = if pair[0].query.start < pair[1].query.start {
                (&pair[0], &pair[1])
            } else {
                (&pair[1], &pair[0])
            };
            if l.reference.start >= r.reference.start {
                continue;
            }
            let center = |c: &Cluster| {
                ((c.query.start + c.query.end) as i64
                    - (c.reference.start + c.reference.end) as i64)
                    / 2
            };
            let delta = center(r) - center(l);
            if delta.abs() <= 1000 || delta >= 50_000 {
                continue;
            }
            let (a, b) = (l.overlap(&local) > 400, r.overlap(&local) > 400);
            if !a && !b {
                continue;
            }
            suggested = delta;
            target = Some(if a && b {
                Target::one(local.clone())
            } else {
                // The first and last K-mers can be off the sampling grid.
                // Project at most one seed outwards, leaving the junction
                // estimates for the two inner ends unchanged.
                let start = l.reference.start.saturating_sub(l.query.start.min(K));
                let end = (r.reference.end + (n - r.query.end).min(K)).min(limit);
                Target::pair(start..l.reference.end, r.reference.start..end)
            });
            break;
        }
        let aligned = n as i64 - suggested.max(0);
        let ref_len = local.len() as i64 + suggested.min(0);
        if aligned > 5000 && aligned > 2 * ref_len {
            if let Some(d) = clip {
                clusters.retain(|c| c.diagonal().abs_diff(d) <= suggested.unsigned_abs() + 5000);
            }
            clusters.sort_by_key(|c| c.query.start);
            if let (Some(a), Some(b)) = (clusters.first(), clusters.last()) {
                let lo = a.reference.start.saturating_sub(a.query.start);
                let hi = (b.reference.end + n - b.query.end).min(limit);
                let span = hi.saturating_sub(lo);
                if span > n / 2 && span < 2 * n {
                    target = Some(Target::one(lo..hi))
                }
            }
        }
        target
    }
}

#[derive(Debug)]
pub(super) struct Target {
    pub span: Range<usize>,
    gap: Option<Range<usize>>,
}

impl Target {
    pub(super) fn one(span: Range<usize>) -> Self {
        Self { span, gap: None }
    }
    fn pair(left: Range<usize>, right: Range<usize>) -> Self {
        let span = left.start..left.end.max(right.end);
        let gap = left.end + EXPAND..right.start.saturating_sub(EXPAND);
        Self {
            span,
            gap: (!gap.is_empty()).then_some(gap),
        }
    }
    pub(super) fn bases<'a>(&self, genome: &'a [u8]) -> std::borrow::Cow<'a, [u8]> {
        match &self.gap {
            Some(g) => [
                &genome[self.span.start..g.start],
                &genome[g.end..self.span.end],
            ]
            .concat()
            .into(),
            None => (&genome[self.span.clone()]).into(),
        }
    }
    // An alignment to a synthetic junction is meaningful only if the
    // deletion actually straddles that junction. Reintroduce omitted bases
    // in the CIGAR exactly once, using half-open reference coordinates.
    pub(super) fn expand_path(&self, path: &mut Path, shift: usize) -> bool {
        let Some(g) = &self.gap else { return true };
        let mut t = self.span.start + shift;
        let mut matched = [0usize; 2];
        let mut at = None;
        for (i, op) in path.0.iter().enumerate() {
            if op.op == Op::Match {
                matched[usize::from(at.is_some())] += op.len
            }
            if op.op == Op::Del && t < g.start && t + op.len > g.start {
                at = Some(i)
            }
            t += op.target();
        }
        let Some(i) = at else { return false };
        let n = path.0[i].len + g.len();
        if n > 100_000 && matched[0].min(matched[1]) < 1500 {
            return false;
        }
        path.0[i].len = n;
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        alignment::{Aligner, DEFAULT_BUDGET, Preset},
        dna::Generator,
    };
    fn sequence(n: usize) -> Vec<u8> {
        let mut rng = Generator(566);
        (0..n)
            .map(|_| b"ACGT"[(rng.advance() & 3) as usize])
            .collect()
    }
    #[test]
    fn clip_anchor_recovers_distant_deletion_on_both_sides() -> anyhow::Result<()> {
        let genome = sequence(16_000);
        let span = 0..genome.len();
        let index = Index::build(&genome, &span);
        let mut aligner = Aligner::new(DEFAULT_BUDGET)?;
        for left in [true, false] {
            let h = Haplotype {
                bases: [&genome[1000..3000], &genome[11000..13000]].concat(),
                reads: vec![],
                assigned: vec![],
                masked: vec![],
                support: 4,
                full: 1,
                mapping_margin: 0,
                left: if left { 3 } else { 0 },
                right: if left { 0 } else { 3 },
                runs: 3000,
            };
            assert!(needs_remote(&h));
            let local = if left { 11000..13000 } else { 1000..3000 };
            let target = index.locate(&h, local, genome.len()).unwrap();
            assert!(target.gap.as_ref().is_some_and(|g| g.len() > 6000));
            let bases = target.bases(&genome);
            let mut path = aligner.contig_path(&h.bases, &bases, Preset::Asm5)?;
            let shift = path.adjust(15);
            assert!(
                target.expand_path(&mut path, shift),
                "{left} {target:?} {path}"
            );
            let mut t = target.span.start + shift;
            let mut replay = vec![];
            for run in &path.0 {
                match run.op {
                    Op::Del => assert_eq!(run.len, 8000),
                    Op::Match => replay.extend_from_slice(&genome[t..t + run.len]),
                    _ => panic!("unexpected path {path}"),
                }
                t += run.target();
            }
            assert_eq!(replay, h.bases);
        }
        Ok(())
    }
    #[test]
    fn no_support_on_one_side_does_not_create_a_deletion() {
        let target = Target::pair(10..510, 200_010..200_510);
        let mut fake = Path::default();
        fake.push(Op::Match, 2600);
        assert!(!target.expand_path(&mut fake, 0));
        let mut short = Path::default();
        short.push(Op::Match, 500);
        short.push(Op::Del, 1600);
        short.push(Op::Match, 500);
        assert!(!target.expand_path(&mut short, 0));
        let genome = vec![b'A'; 8000];
        let idx = Index::build(&genome, &(0..genome.len()));
        assert!(idx.clusters(&genome).is_empty());
    }
}
