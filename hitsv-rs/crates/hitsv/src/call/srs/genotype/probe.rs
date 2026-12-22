//! Score a read against both sides of a contig gap. Only the winning
//! projection determines which bases are scored against the reference.
use super::bound;
use super::{Aligner, Evidence, ReadInfo, Result};

pub(super) struct Probe<'a> {
    seq: &'a [u8],
    qual: &'a [u8],
    reference_score: &'a std::cell::Cell<u16>,
    /// Candidate read origins from the two clipped alignment endpoints.
    starts: [i64; 2],
}

#[derive(Clone, Copy, Default, PartialEq, Eq)]
struct Projection {
    lo: usize,
    hi: usize,
    target: usize,
}

/// The first five high-quality mismatches use HitSV's ungapped shortcut.
/// A sixth requires the strict, banded genotype alignment.
fn ungapped(seq: &[u8], qual: &[u8], target: &[u8]) -> Option<i32> {
    debug_assert_eq!(seq.len(), target.len());
    debug_assert_eq!(seq.len(), qual.len());
    let max = seq.len() as i32 * 2;
    if seq == target {
        return Some(max);
    }
    let (blocks, tail) = seq.as_chunks::<8>();
    let (targets, rest) = target.as_chunks::<8>();
    let mut errors = 0;
    for (i, (&a, &b)) in blocks.iter().zip(targets).enumerate() {
        for j in crate::dna::different_bytes(a, b) {
            if qual[i * 8 + j] > 12 {
                errors += 1;
                if errors == 6 {
                    return None;
                }
            }
        }
    }
    for (i, (&a, &b)) in tail.iter().zip(rest).enumerate() {
        if a != b && qual[8 * blocks.len() + i] > 12 {
            errors += 1;
        }
    }
    (errors < 6).then_some(max - errors * 8)
}

#[cfg(test)]
fn score(aligner: &mut Aligner, seq: &[u8], qual: &[u8], target: &[u8]) -> Result<i32> {
    if let Some(value) = ungapped(seq, qual, target) {
        return Ok(value);
    }
    aligner.read_score(seq, target)
}

/// Highest alternate score which cannot affect the vote. With a shared
/// interval a reference above the minimum needs a strict 5-point lead.
/// Otherwise only a winning alternate matters. With different intervals
/// we can only skip a later projection tied with or below the current best.
fn discard_through(n: usize, reference: Option<i32>, best: Option<i32>) -> Option<i32> {
    let threshold = reference.map(|s| {
        let minimum = minimum(n as i32);
        if s > minimum {
            s - 5
        } else {
            minimum.max(s + 4)
        }
    });
    threshold.max(best)
}

fn minimum(n: i32) -> i32 {
    2 * (n - 80).max(50)
}

impl<'a> Probe<'a> {
    pub(super) fn new(read: &'a ReadInfo, seq: &'a [u8], qual: &'a [u8]) -> Self {
        Self {
            seq,
            qual,
            reference_score: &read.reference_score,
            starts: [
                read.pos as i64 - read.left() as i64,
                (read.end + read.right()) as i64 - read.len() as i64,
            ],
        }
    }

    /// At most two starts per breakpoint. Keep the original traversal order
    /// because ties select the first projection, including its clipping.
    fn projections<'b>(
        &self,
        contig_len: usize,
        origin: [i64; 2],
        use_side: [bool; 2],
        slots: &'b mut [Projection; 4],
    ) -> &'b [Projection] {
        let mut len = 0;
        for side in 0..2 {
            if !use_side[side] {
                continue;
            }
            for start in self.starts {
                let p = start - origin[side];
                let item = Projection {
                    lo: (-p).max(0) as usize,
                    hi: self.seq.len().min((contig_len as i64 - p).max(0) as usize),
                    target: p.max(0) as usize,
                };
                if item.hi > item.lo && !slots[..len].contains(&item) {
                    slots[len] = item;
                    len += 1;
                }
            }
        }
        &slots[..len]
    }

    fn reference(&self, aligner: &mut Aligner, genome: &[u8], p: Projection) -> Result<i32> {
        let (lo, hi) = (self.starts[0] + p.lo as i64, self.starts[0] + p.hi as i64);
        if lo < 0 || hi > genome.len() as i64 {
            return Ok(0);
        }
        // Nearby candidates may project the identical read onto its
        // original full reference interval. The chromosome sequence and
        // read stay fixed for the lifetime of the metadata page. Clipped
        // projections can have different endpoints and must be rescored.
        let reusable = aligner.audit.is_none() && p.lo == 0 && p.hi == self.seq.len();
        if reusable && let Some(value) = self.reference_score.get().checked_sub(1) {
            return Ok(i32::from(value));
        }
        let q = &self.seq[p.lo..p.hi];
        let t = &genome[lo as usize..hi as usize];
        if let Some(value) = ungapped(q, &self.qual[p.lo..p.hi], t) {
            return Ok(value);
        }
        // The reference only affects a vote via the minimum score, the
        // four-point margin and the perfect-read counter. At or below
        // this ceiling it cannot vote, hinder any passing ALT, or count
        // as perfect. Return zero for this vote only, never cache it.
        let n = q.len() as i32;
        let limit = (minimum(n) - 4).min(2 * n - 11);
        if aligner.audit.is_none() && bound::at_most(q, t, limit) {
            return Ok(0);
        }
        let score = aligner.read_score(q, t)?;
        if reusable
            && let Ok(value) = u16::try_from(score)
            && let Some(stored) = value.checked_add(1)
        {
            self.reference_score.set(stored);
        }
        Ok(score)
    }

    /// Cast at most one vote per read. The winning ALT placement selects
    /// the exact query interval for REF scoring too. A tie retains the first
    /// placement. Only skip a score when no vote or perfect count can change.
    pub(super) fn evaluate(
        &self,
        aligner: &mut Aligner,
        genome: &[u8],
        contig: &[u8],
        origin: [i64; 2],
        use_side: [bool; 2],
        result: &mut Evidence,
    ) -> Result<()> {
        let mut slots = [Projection::default(); 4];
        let choices = self.projections(contig.len(), origin, use_side, &mut slots);
        let Some(&first) = choices.first() else {
            result.support.unknown += 1;
            return Ok(());
        };
        // Reorder only when all projections retain identical read bases.
        // Otherwise a losing projection may have a different reference score.
        let shared = if aligner.audit.is_none()
            && choices.iter().all(|p| (p.lo, p.hi) == (first.lo, first.hi))
        {
            Some(self.reference(aligner, genome, first)?)
        } else {
            None
        };
        let mut best = None;
        for &p in choices {
            let n = p.hi - p.lo;
            if aligner.audit.is_none() && best.is_some_and(|(s, _)| s as i64 >= 2 * n as i64) {
                continue;
            }
            let q = &self.seq[p.lo..p.hi];
            let t = &contig[p.target..p.target + n];
            let value = if let Some(value) = ungapped(q, &self.qual[p.lo..p.hi], t) {
                value
            } else if aligner.audit.is_none()
                && discard_through(n, shared, best.map(|(s, _)| s))
                    .is_some_and(|limit| bound::at_most(q, t, limit))
            {
                continue;
            } else {
                aligner.read_score(q, t)?
            };
            if best.is_none_or(|(s, _)| value > s) {
                best = Some((value, p));
            }
        }
        // An empty best is possible only for a shared interval when
        // no alternate score can affect the vote or perfect-read count.
        let chosen = best.map_or(first, |(_, p)| p);
        let original = match shared {
            Some(s) => s,
            None => self.reference(aligner, genome, chosen)?,
        };
        let n = (chosen.hi - chosen.lo) as i32;
        let minimum = minimum(n);
        result.perfect += usize::from(original + 10 >= 2 * n);
        if best.is_some_and(|(alt, _)| alt > original + 4 && alt > minimum) {
            result.support.alternate += 1;
        } else if original > minimum && best.is_none_or(|(alt, _)| original > alt + 4) {
            result.support.reference += 1;
        } else {
            result.support.unknown += 1;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alignment::DEFAULT_BUDGET;

    #[test]
    fn packed_shortcut_matches_quality_aware_scalar_scan() {
        let mut rng = crate::dna::Generator(121);
        let mut draw = |n| (rng.advance() >> 11) as usize % n;
        for n in [1, 7, 8, 9, 25, 49, 64, 75, 100, 149, 150, 151, 250, 301] {
            for e in [0, 1, 2, 5, 6, 7, 10, 25, 90] {
                for _ in 0..32 {
                    let q: Vec<_> = (0..n).map(|_| b"ACGTN"[draw(5)]).collect();
                    let mut t = q.clone();
                    for _ in 0..e {
                        t[draw(n)] = b"ACGTN"[draw(5)];
                    }
                    let qual: Vec<_> = (0..n).map(|_| [2, 5, 12, 13, 40, 255][draw(6)]).collect();
                    let errors = (0..n).filter(|&i| q[i] != t[i] && qual[i] > 12).count();
                    let expected = (errors < 6).then_some(2 * n as i32 - 8 * errors as i32);
                    assert_eq!(ungapped(&q, &qual, &t), expected);
                }
            }
        }
    }

    #[test]
    fn fast_score_ignores_low_quality_mismatches() -> Result<()> {
        let mut a = Aligner::new(DEFAULT_BUDGET)?;
        let q = [b'A'; 150];
        let mut t = q;
        t[..5].fill(b'C');
        assert_eq!(score(&mut a, &q, &[12; 150], &t)?, 300);
        assert_eq!(score(&mut a, &q, &[13; 150], &t)?, 260);
        t[5] = b'C';
        assert_eq!(score(&mut a, &q, &[13; 150], &t)?, a.read_score(&q, &t)?);
        Ok(())
    }

    // Independent traversal without pruning, preserving the original
    // order, all clipping decisions, and the first tie at the best score.
    impl Probe<'_> {
        fn exhaustive(
            &self,
            aligner: &mut Aligner,
            genome: &[u8],
            contig: &[u8],
            origin: [i64; 2],
            use_side: [bool; 2],
            result: &mut Evidence,
        ) -> Result<()> {
            let bg = self.starts[0];
            let ends = self.starts;
            let mut best = None;
            let mut seen = [i64::MIN; 4];
            let mut tried = 0;
            for side in 0..2 {
                if !use_side[side] {
                    continue;
                }
                for start in ends {
                    let p = start - origin[side];
                    if seen[..tried].contains(&p) {
                        continue;
                    }
                    seen[tried] = p;
                    tried += 1;
                    let lo = (-p).max(0) as usize;
                    let hi = self
                        .seq
                        .len()
                        .min((contig.len() as i64 - p).max(0) as usize);
                    if hi <= lo {
                        continue;
                    }
                    let j = p.max(0) as usize;
                    let score = score(
                        aligner,
                        &self.seq[lo..hi],
                        &self.qual[lo..hi],
                        &contig[j..j + hi - lo],
                    )?;
                    if best.is_none_or(|(s, _, _)| score > s) {
                        best = Some((score, lo, hi));
                    }
                }
            }
            let Some((alt, lo, hi)) = best else {
                result.support.unknown += 1;
                return Ok(());
            };
            let original = if bg + lo as i64 >= 0 && bg + hi as i64 <= genome.len() as i64 {
                score(
                    aligner,
                    &self.seq[lo..hi],
                    &self.qual[lo..hi],
                    &genome[(bg + lo as i64) as usize..(bg + hi as i64) as usize],
                )?
            } else {
                0
            };
            let n = (hi - lo) as i32;
            let minimum = 2 * (n - 80).max(50);
            result.perfect += usize::from(original + 10 >= 2 * n);
            if alt > original + 4 && alt > minimum {
                result.support.alternate += 1;
            } else if original > alt + 4 && original > minimum {
                result.support.reference += 1;
            } else {
                result.support.unknown += 1;
            }
            Ok(())
        }
    }

    #[test]
    fn voting_matches_exhaustive_alignment() -> Result<()> {
        let mut a = Aligner::new(DEFAULT_BUDGET)?;
        let mut b = Aligner::new(DEFAULT_BUDGET)?;
        let mut random = crate::dna::Generator(36125);
        let mut draw = |max: usize| (random.advance() >> 12) as usize % max;
        for i in 0..2_160 {
            let n = [21, 50, 53, 81, 149, 150, 151, 193][i % 8];
            let mut bases = |len| (0..len).map(|_| b"ACGT"[draw(4)]).collect::<Vec<_>>();
            let genome = bases(n + 300);
            let mut contig = if i % 2 == 0 {
                genome.clone()
            } else {
                bases(n + 200)
            };
            let mut read = match i / 720 {
                0 => genome[100..100 + n].to_vec(),
                1 => contig[100..100 + n].to_vec(),
                _ => bases(n),
            };
            for _ in 0..(i / 8) % 12 {
                read[draw(n)] = b"ACGTNRa="[draw(8)];
            }
            for _ in 0..(i / 16) % 20 {
                contig[100 + draw(n)] = b"ACGTNN="[draw(7)];
            }
            let qualities = (0..n)
                .map(|_| [5, 12, 13, 40, 255][draw(5)])
                .collect::<Vec<_>>();
            let start = if i % 11 == 0 { -10 } else { 100 };
            let ends = [
                start,
                start + if i % 3 == 0 { 0 } else { draw(61) as i64 - 30 },
            ];
            let probe = Probe {
                seq: &read,
                qual: &qualities,
                reference_score: &Default::default(),
                starts: ends,
            };
            let origin = [
                if i % 7 == 0 {
                    100 + draw(160) as i64
                } else {
                    0
                },
                draw(501) as i64 - 250,
            ];
            let sides = [i % 5 != 0, i % 4 != 0];
            let mut expected = Evidence::default();
            let mut actual = Evidence::default();
            probe.exhaustive(&mut a, &genome, &contig, origin, sides, &mut expected)?;
            probe.evaluate(&mut b, &genome, &contig, origin, sides, &mut actual)?;
            assert_eq!(expected.support, actual.support, "vote {i}");
            assert_eq!(expected.perfect, actual.perfect, "perfect {i}");
            let mut again = Evidence::default();
            probe.evaluate(&mut b, &genome, &contig, origin, sides, &mut again)?;
            assert_eq!(expected.support, again.support, "second vote {i}");
            assert_eq!(expected.perfect, again.perfect, "second perfect {i}");
        }
        Ok(())
    }

    #[test]
    fn reference_memo_reuses_only_full_read_dp_and_never_audits_implicitly() -> Result<()> {
        let mut a = Aligner::new(DEFAULT_BUDGET)?;
        let mut read = [b'A'; 150];
        read[10..16].fill(b'T');
        let original = [b'A'; 150];
        let memo = std::cell::Cell::new(0);
        let probe = Probe {
            seq: &read,
            qual: &[40; 150],
            starts: [0; 2],
            reference_score: &memo,
        };
        let full = Projection {
            lo: 0,
            hi: 150,
            target: 0,
        };
        let first = probe.reference(&mut a, &original, full)?;
        assert_eq!(a.score_reuse(), (1, 0));
        assert_eq!(probe.reference(&mut a, &original, full)?, first);
        assert_eq!(a.score_reuse(), (1, 0));
        assert_eq!(
            probe.reference(&mut a, &original, Projection { lo: 20, ..full })?,
            260
        );
        assert_eq!(probe.reference(&mut a, &original, full)?, first);
        a.audit = Some(|_, _, _| Ok(123));
        assert_eq!(probe.reference(&mut a, &original, full)?, 123);
        a.audit = None;
        assert_eq!(probe.reference(&mut a, &original, full)?, first);
        Ok(())
    }

    #[test]
    fn neither_haplotype_can_vote_for_a_disjoint_read() -> Result<()> {
        let mut a = Aligner::new(DEFAULT_BUDGET)?;
        let read = [b'A'; 150];
        let probe = Probe {
            seq: &read,
            qual: &[40; 150],
            reference_score: &Default::default(),
            starts: [0, 0],
        };
        let mut res = Evidence::default();
        probe.evaluate(
            &mut a,
            &[b'C'; 150],
            &[b'T'; 150],
            [0; 2],
            [true; 2],
            &mut res,
        )?;
        assert_eq!(a.score_reuse(), (0, 0));
        assert_eq!(
            (
                res.support.reference,
                res.support.alternate,
                res.support.unknown,
                res.perfect
            ),
            (0, 0, 1, 0)
        );
        probe.evaluate(&mut a, &[b'C'; 150], &read, [0; 2], [true; 2], &mut res)?;
        assert_eq!(a.score_reuse(), (0, 0));
        assert_eq!(
            (res.support.alternate, res.support.unknown, res.perfect),
            (1, 1, 0)
        );
        Ok(())
    }

    #[test]
    fn bounded_skip_preserves_the_strict_margin() -> Result<()> {
        let read = [b'A'; 150];
        let mut alt = read;
        alt[..3].fill(b'C');
        assert_eq!(discard_through(150, Some(280), None), Some(275));
        assert!(!bound::at_most(&read, &alt, 275));
        assert!(bound::at_most(&read, &alt, 276));
        assert_eq!(discard_through(150, Some(140), None), Some(144));
        assert_eq!(discard_through(150, Some(141), None), Some(136));
        assert_eq!(discard_through(150, None, Some(205)), Some(205));
        assert_eq!(discard_through(150, None, None), None);
        let mut aligner = Aligner::new(DEFAULT_BUDGET)?;
        let mut res = Evidence::default();
        alt[..6].fill(b'C');
        let probe = Probe {
            seq: &read,
            qual: &[13; 150],
            reference_score: &Default::default(),
            starts: [0, 0],
        };
        probe.evaluate(&mut aligner, &read, &alt, [0; 2], [true; 2], &mut res)?;
        assert_eq!(res.support.reference, 1);
        assert_eq!(res.perfect, 1);
        assert_eq!(aligner.score_reuse(), (0, 0));
        Ok(())
    }
}
