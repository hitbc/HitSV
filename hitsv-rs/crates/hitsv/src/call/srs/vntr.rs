//! Reference-anchored repeat assembly using a range of large k-mer sizes.
mod correction;
mod depth;
mod graph;
mod score;
use super::super::{
    lrs,
    variant::{Contig, Genotype, Variant},
};
use super::{candidate::Region, reads::Segment};
use crate::alignment::Aligner;
use anyhow::Result;
use graph::Graph;
use score::Route;
use std::sync::Arc;

struct Assembly {
    lo: usize,
    hi: usize,
    bases: Vec<u8>,
    qual: i32,
    seeds: std::ops::Range<usize>,
    hom: bool,
}
/// Find repeat paths between stable reference unitigs. When branches
/// first reach different stops, extend the earlier ones to a common
/// reference endpoint so the length and depth votes are comparable.
fn routes(g: &Graph, reference: &[u8], min: usize) -> (Vec<Assembly>, bool) {
    let mut results = vec![];
    let mut complex = false;
    let mut anchors = g
        .units
        .iter()
        .enumerate()
        .filter_map(|(id, u)| u.anchor.map(|p| (p, id)))
        .collect::<Vec<_>>();
    anchors.sort_unstable();
    let mut stops = g
        .units
        .iter()
        .map(|u| u.anchor.is_some())
        .collect::<Vec<_>>();
    for (begin, i) in anchors {
        if !stops[i] {
            continue;
        }
        // If two paths from one anchor reach different reference unitigs,
        // resolve both against the furthest one before scoring their depths.
        let groups = loop {
            let (groups, ambiguous) = g.paths(i, &stops);
            complex |= ambiguous;
            if groups.len() <= 1 {
                break groups;
            }
            let last = *groups.keys().max_by_key(|&&j| g.units[j].anchor).unwrap();
            for &j in groups.keys() {
                if j != last {
                    stops[j] = false;
                }
            }
        };
        for (end, paths) in groups {
            let last = &g.units[end];
            let stop = last.anchor.unwrap() + last.bases.len();
            if stop > reference.len() || stop <= begin {
                continue;
            }
            let routes = paths
                .into_iter()
                .map(|path| {
                    let n = g.k - 1
                        + path
                            .iter()
                            .map(|&p| g.units[p].bases.len() + 1 - g.k)
                            .sum::<usize>();
                    Route {
                        path,
                        delta: n as i64 - (stop - begin) as i64,
                    }
                })
                .collect::<Vec<_>>();
            if !routes.iter().any(|r| r.delta.unsigned_abs() >= min as u64) {
                continue;
            }
            let Some(fit) = score::choose(g, &routes, min) else {
                continue;
            };
            for idx in fit
                .indices
                .into_iter()
                .take(if fit.homozygous { 1 } else { 2 })
            {
                let r = &routes[idx];
                if r.delta.unsigned_abs() < min as u64 {
                    continue;
                }
                let bases = g.spell(&r.path);
                let seeds = depth::seed_interval(
                    g.units[i].bases.len(),
                    last.bases.len(),
                    bases.len(),
                    g.k,
                );
                results.push(Assembly {
                    lo: begin,
                    hi: stop,
                    bases,
                    qual: fit.qual,
                    seeds,
                    hom: fit.homozygous,
                });
            }
        }
    }
    (results, complex)
}

/// Assemble a local repeat with a read-count limit per candidate.
/// Short-read depth determines the graph. Optional long fragments help
/// traverse paths after short-read correction and filtering.
pub(super) fn call(
    region: &Region<'_>,
    seg: &Segment,
    long: Option<&lrs::Segment>,
    aligner: &mut Aligner,
) -> Result<Vec<Variant>> {
    let start = region.pair.a.lo.saturating_sub(region.read_len + 250);
    let end = (region.pair.b.hi + 251).min(region.genome.len());
    if end <= start + 120 || end - start > 10_000 {
        return Ok(vec![]);
    }
    // Repetitive reads can map non-uniquely even when every base is
    // accurate. The C VNTR path screens bases at Q3 and caps the entire
    // assembly at 60,000 reads. It applies no per-read MAPQ threshold.
    const LIMIT: usize = 60_000;
    let mut reads: Vec<Vec<u8>> = seg
        .overlap(start..end)
        .filter(|r| r.len() >= 60)
        .take(LIMIT)
        .map(|r| seg.repeat_sequence(r))
        .collect();
    if !(3..LIMIT).contains(&reads.len()) {
        return Ok(vec![]);
    }
    let n_short = reads.len();
    if let Some(long) = long {
        reads.extend(
            long.vntr_fragments(&(start..end), 100)
                .into_iter()
                .map(|r| r.seq),
        );
    }
    if reads.len() >= LIMIT {
        return Ok(vec![]);
    }
    let reference = &region.genome[start..end];
    correction::correct(&mut reads, n_short);
    let mut out = vec![];
    for k in [60, 80, 100, 120] {
        let graph = Graph::build(reference, &reads, k);
        let (paths, complex) = routes(&graph, reference, region.cfg.min_sv_len.get());
        for Assembly {
            lo,
            hi,
            bases,
            qual,
            seeds,
            hom,
        } in paths
        {
            let delta = bases.len() as i64 - (hi - lo) as i64;
            let target = &reference[lo..hi];
            let mut path = aligner.contig_path(&bases, target, region.cfg.preset)?;
            let nm: usize = path
                .0
                .iter()
                .filter(|r| r.op == crate::alignment::Op::Diff)
                .map(|r| r.len)
                .sum();
            let aligned: usize = path.0.iter().filter(|r| r.paired()).map(|r| r.len).sum();
            if nm * 20 > aligned {
                continue;
            }
            let shift = path.adjust(15);
            let contig = Arc::new(Contig {
                start: start + lo + shift,
                bases,
                path,
            });
            // Only short reads contribute to PathFilter's NGS_rp evidence.
            // Build it lazily, once per route that actually yields a variant.
            let mut coverage = None;
            let mut calls = region.extract_calls(&contig, None, &[delta], |v, span| {
                let d = coverage.get_or_insert_with(|| {
                    depth::Depth::new(&contig.bases, &reads[..n_short], k, seeds.clone())
                });
                v.vntr = Some((qual, d.passes(span, v.length() < 0)));
                v.gt = if hom { Genotype::Alt } else { Genotype::Het };
            });
            super::candidate::filter(&mut calls, region.cfg.min_sv_len.get());
            out.extend(calls);
        }
        if !complex {
            break;
        }
    }
    if out.iter().any(|v| v.length() > 0) && out.iter().any(|v| v.length() < 0) {
        out.clear();
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::dna::Generator;
    #[test]
    fn assembled_bubble_has_diploid_support() {
        let mut rng = Generator(15091);
        let mut seq = |len| {
            (0..len)
                .map(|_| b"ACGT"[(rng.advance() >> 17) as usize % 4])
                .collect::<Vec<_>>()
        };
        let reference = seq(600);
        let mut alt = reference.clone();
        alt.splice(300..300, seq(81));
        let reads = [&reference, &alt]
            .into_iter()
            .flat_map(|s| s.windows(150).step_by(4).map(<[u8]>::to_vec))
            .collect::<Vec<_>>();
        let g = Graph::build(&reference, &reads, 60);
        let (events, _) = routes(&g, &reference, 30);
        assert_eq!(events.len(), 1);
        let Assembly {
            lo,
            hi,
            bases,
            qual,
            hom,
            ..
        } = &events[0];
        assert!(!hom);
        assert_eq!(*qual, 30);
        assert_eq!(bases.len(), hi - lo + 81);
        assert_eq!(bases, &alt[*lo..*hi + 81]);
    }
    #[test]
    fn missing_and_repeat_only_graphs_terminate() {
        let reads = vec![b"AC".repeat(80); 20];
        for k in [60, 80, 100, 120] {
            let g = Graph::build(&reads[0], &reads, k);
            assert!(routes(&g, &reads[0], 30).0.is_empty());
        }
    }
}
