//! Reference and alternative haplotypes for a single cluster. Each
//! overlapping read is compared in both possible breakpoint projections.
use super::{
    MAX_ALTERNATES, Site,
    diploid::{Competition, Score},
};
use crate::{
    alignment::{Aligner, Op, Path as AlignmentPath, query_end_score},
    io,
};
use anyhow::{Context, Result, ensure};
use rust_htslib::bam;

/// Unlike ordinary GT's mismatch shortcut, forceCalling.hpp counts *all*
/// differences in the score, using quality > 12 only to decide when to realign.
fn score(
    a: &mut Aligner,
    read: &[u8],
    quality: &[u8],
    hap: &[u8],
    start: i64,
) -> Result<Option<Score>> {
    let Ok(p) = usize::try_from(start) else {
        return Ok(None);
    };
    let Some(target) = hap.get(p..p + read.len()) else {
        return Ok(None);
    };
    let (mut high, mut all) = (0, 0);
    for ((x, y), &q) in read.iter().zip(target).zip(quality) {
        if x != y {
            all += 1;
            high += i32::from(q > 12);
        }
        if high >= 6 {
            break;
        }
    }
    if high < 6 {
        return Ok(Some(Score {
            value: read.len() as i32 * 2 - 8 * all,
            indel: false,
        }));
    }
    let result = a.force_alignment(read, target)?;
    let mut path = AlignmentPath::default();
    for &op in result
        .hit
        .cigar
        .as_deref()
        .context("missing force-calling CIGAR")?
    {
        let action = match op & 15 {
            0 => Op::Match,
            1 => Op::Ins,
            2 => Op::Del,
            _ => anyhow::bail!("unexpected force CIGAR"),
        };
        path.push(action, (op >> 4) as usize);
    }
    path.adjust(15);
    let indel = path.0.is_empty() || path.0.iter().any(|r| !r.paired());
    Ok(Some(Score {
        value: query_end_score(&result),
        indel,
    }))
}

pub(super) struct Haplotype {
    bases: Vec<u8>,
    left: i64,
    right: i64,
    shift: i64,
}

impl Haplotype {
    pub fn new(site: &Site, origin: usize, reference: &[u8]) -> Result<Self> {
        let p = site.pos - origin;
        let end = p + site.reference.len();
        let original = reference.get(p..end).context("allele outside reference")?;
        ensure!(
            original.eq_ignore_ascii_case(site.reference.as_bytes()),
            "REF mismatch at tid {} position {}",
            site.tid,
            site.pos + 1
        );
        let mut bases = Vec::with_capacity(reference.len() + site.alt.len());
        bases.extend_from_slice(&reference[..p]);
        bases.extend_from_slice(site.alt.as_bytes());
        bases.extend_from_slice(&reference[end..]);
        bases.make_ascii_uppercase();
        Ok(Self {
            bases,
            left: p as i64 + 1,
            right: end as i64,
            shift: site.alt.len() as i64 - site.reference.len() as i64,
        })
    }
    fn overlap(&self, start: i64, end: i64, over: i64) -> [bool; 2] {
        [
            start + over < self.left && end > self.left,
            start <= self.right && end > self.right + over,
        ]
    }
}

pub(super) struct Scorer {
    pub competition: Competition,
    packed: Vec<u8>,
    read: Vec<u8>,
}

impl Scorer {
    pub fn new(n: usize) -> Self {
        Self {
            competition: Competition::new(n),
            packed: Vec::new(),
            read: Vec::new(),
        }
    }

    pub fn add(
        &mut self,
        r: &bam::Record,
        origin: usize,
        reference: &[u8],
        haps: &[Haplotype],
        aligner: &mut Aligner,
    ) -> Result<()> {
        let alignment = io::alignment_summary(r)?;
        let start = r.pos() - origin as i64 - alignment.left as i64;
        let end = r.pos() + alignment.span as i64 - origin as i64 + alignment.right as i64;
        let overlap = (r.seq_len() * 15 / 100) as i64;
        let mut overlaps = [[false; 2]; MAX_ALTERNATES];
        let sides = &mut overlaps[..haps.len()];
        for (h, s) in haps.iter().zip(sides.iter_mut()) {
            *s = h.overlap(start, end, overlap);
        }
        if !sides.iter().flatten().any(|&on| on) {
            return Ok(());
        }
        self.read.clear();
        crate::dna::append_bam(
            io::aligned_seq(r, reference, origin, &mut self.packed)?,
            &mut self.read,
        );
        let read = self.read.as_slice();
        let Some(original) = score(aligner, read, r.qual(), reference, start)? else {
            return Ok(());
        };
        let mut scores = [original; MAX_ALTERNATES + 1];
        let mut active = [false; MAX_ALTERNATES + 1];
        active[0] = true; // Slot zero is the reference, even if no ALT can be scored.
        for (i, (h, &[left, right])) in haps.iter().zip(sides.iter()).enumerate() {
            let mut best = None;
            for (used, x) in [(left, start), (right, start + h.shift)] {
                if used
                    && let Some(next) = score(aligner, read, r.qual(), &h.bases, x)?
                    && best.is_none_or(|old: Score| old.value < next.value)
                {
                    best = Some(next);
                }
            }
            if let Some(value) = best {
                scores[i + 1] = value; // At most one vote across both breakpoint projections.
                active[i + 1] = true;
            }
        }
        let width = haps.len() + 1;
        self.competition.observe(&scores[..width], &active[..width]);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alignment::DEFAULT_BUDGET;
    #[test]
    fn force_counts_all_mismatches_in_shortcut() -> Result<()> {
        let mut a = Aligner::new(DEFAULT_BUDGET)?;
        let mut t = [b'A'; 150];
        t[..6].fill(b'C');
        assert_eq!(
            score(&mut a, &[b'A'; 150], &[10; 150], &t, 0)?
                .unwrap()
                .value,
            252
        );
        let aligned = score(&mut a, &[b'A'; 150], &[30; 150], &t, 0)?.unwrap();
        assert_eq!(
            aligned.value,
            query_end_score(&a.force_alignment(&[b'A'; 150], &t)?)
        );
        Ok(())
    }
}
