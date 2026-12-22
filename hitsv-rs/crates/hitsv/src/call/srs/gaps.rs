//! Precisely placed gaps already spanned by short reads. These can be
//! missed by a clip-only assembly in an otherwise well-aligned region.
use super::super::variant::{Contig, Variant};
use super::reads::Segment;
use crate::alignment::{Op, Path};
use rustc_hash::FxHashMap;
use std::{ops::Range, sync::Arc};

#[derive(Debug, Hash, PartialEq, Eq, PartialOrd, Ord)]
struct Gap {
    bp: usize,
    removed: usize,
    inserted: Vec<u8>,
}
impl Gap {
    fn variant(self, genome: &[u8], edge: usize) -> Variant {
        let p = self.bp;
        let t = p + self.removed;
        let pos = p - 1;
        let lo = p.saturating_sub(edge);
        let hi = (t + edge).min(genome.len());
        let mut alt = vec![genome[pos]];
        alt.extend_from_slice(&self.inserted);
        let mut v = Variant::new(pos, genome[pos..t].to_vec(), alt, (p, t));
        let mut path = Path::default();
        path.push(Op::Match, p - lo);
        path.push(Op::Del, self.removed);
        path.push(Op::Ins, self.inserted.len());
        path.push(Op::Match, hi - t);
        let mut bases = genome[lo..p].to_vec();
        bases.extend(self.inserted);
        bases.extend_from_slice(&genome[t..hi]);
        v.contig = Some(Arc::new(Contig {
            start: lo,
            bases,
            path,
        }));
        v
    }
}

/// Recover literal CIGAR gaps with exact 12 bp flanks on both sides.
/// Require three distinct alignment starts for the identical anchored
/// allele. Sorted read order allows counting with just the previous start.
pub fn supported(
    seg: &Segment,
    block: Range<usize>,
    min: usize,
    genome: &[u8],
    edge: usize,
) -> Vec<Variant> {
    let mut found = FxHashMap::<Gap, (usize, usize)>::default();
    for (r, cigar) in seg.gapped() {
        let (mut t, mut q) = (r.pos, 0usize);
        for (i, &packed) in cigar.iter().enumerate() {
            let len = (packed >> 4) as usize;
            let op = packed & 15;
            if matches!(op, 1 | 2)
                && (min..=50_000).contains(&len)
                && t >= 12
                && block.contains(&(t - 1))
                && i > 0
                && i + 1 < cigar.len()
                && [cigar[i - 1], cigar[i + 1]]
                    .iter()
                    .all(|&p| matches!(p & 15, 0 | 7) && p >> 4 >= 12)
            {
                let last = q + if op == 1 { len } else { 0 };
                let removed = if op == 2 { len } else { 0 };
                if t + removed + 12 <= genome.len() && last + 12 <= r.len() && q >= 12 {
                    let seq = seg.seq(r);
                    if seq[q - 12..q] == genome[t - 12..t]
                        && seq[last..last + 12] == genome[t + removed..t + removed + 12]
                        && !seq[q..last].contains(&b'N')
                    {
                        let key = Gap {
                            bp: t,
                            removed,
                            inserted: seq[q..last].to_vec(),
                        };
                        let entry = found.entry(key).or_insert((usize::MAX, 0));
                        if entry.0 != r.pos {
                            *entry = (r.pos, entry.1 + 1);
                        }
                    }
                }
            }
            if matches!(op, 0 | 2 | 3 | 7 | 8) {
                t += len;
            }
            if matches!(op, 0 | 1 | 4 | 7 | 8) {
                q += len;
            }
        }
    }
    let mut gaps = found
        .into_iter()
        .filter_map(|(gap, (_, n))| (n >= 3).then_some(gap))
        .collect::<Vec<_>>();
    gaps.sort_unstable();
    gaps.into_iter()
        .map(|gap| gap.variant(genome, edge))
        .collect()
}
