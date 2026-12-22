//! Incomplete Alu insertions rescued from a directional consensus hit.
//! The consensus locates the insertion. Only observed bases and explicit
//! unknowns are used in the reconstructed allele.
use crate::{
    alignment::{Aligner, Op, Path, Preset},
    call::{
        srs::{
            candidate::Region,
            greedy::{self, Assembly},
            reads::Fragment,
        },
        variant::{Contig, Variant},
    },
    dna::{revcomp, revcomp_in_place},
};
use anyhow::Result;
use std::sync::Arc;

// The five directional probes and the consensus are from ALU_force_handler
// (SV_core_SRS_inv_tra.cpp). Missing read bases remain unknown in the VCF.
const PROBES: [(usize, usize); 5] = [(28, 20), (68, 18), (109, 16), (190, 17), (213, 16)];
const CONSENSUS: &[u8] = include_bytes!("../alu.txt");

fn anchor(seq: &[u8]) -> Option<usize> {
    for (p, n) in PROBES {
        if let Some(start) = seq.windows(n).position(|x| x == &CONSENSUS[p..p + n])
            && start >= p
        {
            return Some(start - p);
        }
    }
    None
}

/// Anchor the first 200 bases against the consensus with M2 scoring.
/// Require over 180 matches including unknowns, then at least 80 observed
/// bases unexplained by the local reference, to avoid calling a resident Alu.
pub(in crate::call::srs) fn alu(
    region: &Region<'_>,
    assemblies: &[Assembly],
    reads: &[Fragment],
    aligner: &mut Aligner,
) -> Result<Option<Variant>> {
    for c in assemblies {
        let pos = greedy::suggestions(c, reads);
        if pos.is_empty() {
            continue;
        }
        let rev;
        let (bases, offset, reversed) = if let Some(i) = anchor(&c.bases) {
            (&c.bases, i, false)
        } else {
            rev = revcomp(&c.bases);
            let Some(i) = anchor(&rev) else {
                continue;
            };
            (&rev, i, true)
        };
        let suggested = if reversed {
            pos.last().unwrap().0 + (c.bases.len() - offset) as i64
        } else {
            pos[0].0 + offset as i64
        };
        let Ok(bp) = usize::try_from(suggested) else {
            continue;
        };
        if bp < region.pair.a.lo + 100 || bp + 100 > region.pair.b.hi || bp >= region.genome.len() {
            continue;
        }
        // A length estimate for an incomplete Alu. Do not vary it according
        // to the genomic coordinate, which carries no size evidence.
        let len = 320usize;
        let mut inserted = bases[offset..(offset + len).min(bases.len())].to_vec();
        inserted.resize(len, b'N');
        if inserted.iter().filter(|&&b| b == b'N').count() > 50 || offset < 25 {
            continue;
        }
        let check = aligner.align(
            &inserted[..200],
            &CONSENSUS[..200],
            Preset::M2.scoring(),
            80,
            200,
        )?;
        let n_match = check
            .path
            .0
            .iter()
            .filter(|x| x.op == Op::Match)
            .map(|x| x.len)
            .sum::<usize>();
        if n_match + inserted[..200].iter().filter(|&&x| x == b'N').count() <= 180 {
            continue;
        }
        if reversed {
            revcomp_in_place(&mut inserted);
        }
        let edge = region.read_len.max(80);
        let lo = bp.saturating_sub(len + edge);
        let hi = (bp + len + edge).min(region.genome.len());
        let target = &region.genome[lo..hi];
        let cmp = aligner.align(&inserted, target, region.cfg.preset.scoring(), 1200, 1200)?;
        let same = cmp
            .path
            .0
            .iter()
            .filter(|x| x.op == Op::Match)
            .map(|x| x.len)
            .sum::<usize>();
        if len.saturating_sub(same + inserted.iter().filter(|&&b| b == b'N').count()) < 80 {
            continue;
        }
        let left = bp.saturating_sub(edge);
        let right = (bp + edge).min(region.genome.len());
        let mut assembled = region.genome[left..bp].to_vec();
        assembled.extend_from_slice(&inserted);
        assembled.extend_from_slice(&region.genome[bp..right]);
        let mut path = Path::default();
        path.push(Op::Match, bp - left);
        path.push(Op::Ins, len);
        path.push(Op::Match, right - bp);
        let mut alt = vec![region.genome[bp - 1]];
        alt.extend(inserted);
        let mut v = Variant::new(
            bp - 1,
            alt[..1].to_vec(),
            alt,
            (region.pair.a.lo, region.pair.b.hi),
        );
        v.contig = Some(Arc::new(Contig {
            start: left,
            bases: assembled,
            path,
        }));
        v.imprecise = true;
        v.force_alu = true;
        return Ok(Some(v));
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn consensus_direction() {
        let mut seq = vec![b'A'; 70];
        seq.extend_from_slice(CONSENSUS);
        assert_eq!(anchor(&seq), Some(70));
        assert_eq!(anchor(&revcomp(&revcomp(&seq))), Some(70));
        assert_eq!(anchor(&[b'C'; 350]), None);
    }
}
