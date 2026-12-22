//! Checked, compact CIGAR access. HTSlib supplies four-byte BAM words
//! for both BAM and CRAM. Retain those words only on accepted alignments
//! and decode one operation at a time during interval projection.
use anyhow::{Result, ensure};
use rust_htslib::bam::record::Cigar;

// Hard clips are absent from SEQ. For e.g. 10H20S80M the first
// 20 stored bases, not the missing 10, constitute the overhang.
pub(crate) fn soft_clip(mut ops: impl Iterator<Item = u32>) -> usize {
    ops.find(|op| op & 15 != 5)
        .filter(|op| op & 15 == 4)
        .map_or(0, |op| (op >> 4) as usize)
}

/// Projection needed by the short-read scanner, the remote-mate lookup
/// and the cohort scorer. Soft-clipped sequence is stored in SEQ. Hard
/// clips contribute neither aligned reference nor recoverable bases.
#[derive(Debug, Default, PartialEq, Eq)]
pub(crate) struct Summary {
    pub span: usize,
    pub gaps: usize,
    pub left: usize,
    pub right: usize,
}

/// Sum reference and query consumption in one pass over BAM words.
/// A placed unmapped mate can have a position and no CIGAR. Secondary
/// records may retain a CIGAR without SEQ. Both remain usable for depth.
#[inline]
pub(crate) fn summarize(r: &rust_htslib::bam::Record) -> Result<Summary> {
    let ops = r.raw_cigar();
    // Most short reads have a single M. Avoid decoding both ends and
    // running a second pass to validate the query length in this case.
    if let [op] = ops
        && op & 15 == 0
        && (op >> 4) as usize == r.seq_len()
    {
        return Ok(Summary {
            span: r.seq_len(),
            ..Default::default()
        });
    }
    let mut result = Summary::default();
    let mut query = 0;
    for &op in ops {
        let n = (op >> 4) as usize;
        match op & 15 {
            0 | 7 | 8 => {
                result.span += n;
                query += n;
            }
            1 => {
                result.gaps += n;
                query += n;
            }
            2 => {
                result.gaps += n;
                result.span += n;
            }
            3 => result.span += n,
            4 => query += n,
            5 | 6 => {}
            code => anyhow::bail!(
                "invalid BAM CIGAR opcode {code} at target {} position {}",
                r.tid(),
                r.pos()
            ),
        }
    }
    ensure!(
        r.is_unmapped() || r.seq_len() == 0 || ops.is_empty() || query == r.seq_len(),
        "CIGAR consumes {query} bases but SEQ has {} at target {} position {}",
        r.seq_len(),
        r.tid(),
        r.pos()
    );
    result.left = soft_clip(ops.iter().copied());
    result.right = soft_clip(ops.iter().rev().copied());
    Ok(result)
}

pub(crate) struct Runs<T>(T);

impl<'a> Runs<&'a [u32]> {
    pub fn checked(words: &'a [u32]) -> Result<Self> {
        // rust-htslib 1.0.2 panics in Record::cigar for reserved codes.
        // Check the complete stream, including any tail skipped by filters.
        ensure!(
            words.iter().all(|&v| v & 15 <= 8),
            "invalid BAM CIGAR opcode"
        );
        Ok(Self(words))
    }

    pub fn retain(self) -> Runs<Box<[u32]>> {
        Runs(self.0.into())
    }
}

impl<T: AsRef<[u32]>> Runs<T> {
    pub fn iter(&self) -> impl DoubleEndedIterator<Item = Cigar> + ExactSizeIterator + '_ {
        self.0.as_ref().iter().map(|&v| {
            let n = v >> 4;
            match v & 15 {
                0 => Cigar::Match(n),
                1 => Cigar::Ins(n),
                2 => Cigar::Del(n),
                3 => Cigar::RefSkip(n),
                4 => Cigar::SoftClip(n),
                5 => Cigar::HardClip(n),
                6 => Cigar::Pad(n),
                7 => Cigar::Equal(n),
                8 => Cigar::Diff(n),
                _ => unreachable!("checked CIGAR"),
            }
        })
    }

    /// Length of each end missing from the mapped part of a long read.
    /// H and S both describe unaligned sequence for this filter, even though
    /// only an S contributes bases during fragment extraction.
    pub fn terminal_clips(&self) -> (usize, usize) {
        fn clipped(ops: impl Iterator<Item = u32>) -> usize {
            ops.take_while(|v| matches!(v & 15, 4 | 5))
                .map(|v| (v >> 4) as usize)
                .sum()
        }
        let ops = self.0.as_ref().iter().copied();
        (clipped(ops.clone()), clipped(ops.rev()))
    }

    #[cfg(test)]
    pub fn reference_span(&self) -> i64 {
        self.iter()
            .map(|op| match op {
                Cigar::Match(n)
                | Cigar::RefSkip(n)
                | Cigar::Del(n)
                | Cigar::Equal(n)
                | Cigar::Diff(n) => i64::from(n),
                _ => 0,
            })
            .sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::{Record, record::CigarString};

    #[test]
    fn packed_and_borrowed_runs_match_htslib_including_clips_and_skips() {
        use Cigar::*;
        let path = CigarString(vec![
            HardClip(8),
            SoftClip(3),
            Match(8),
            Ins(2),
            Del(5),
            RefSkip(40),
            Pad(1),
            Equal(4),
            Diff(1),
            HardClip(2),
        ]);
        let mut r = Record::new();
        r.set(b"r", Some(&path), &[b'A'; 18], &[40; 18]);
        r.set_pos(123);
        let borrowed = Runs::checked(r.raw_cigar()).unwrap();
        assert!(borrowed.iter().eq(r.cigar().iter().copied()));
        let owned = borrowed.retain();
        assert_eq!(owned.reference_span(), r.cigar().end_pos() - r.pos());
        drop(r);
        assert_eq!(owned.iter().collect::<Vec<_>>(), path.0);
    }

    #[test]
    fn only_stored_bases_are_soft_clips() {
        let ops = [(10 << 4) | 5, (20 << 4) | 4, 80 << 4, (30 << 4) | 5];
        assert_eq!(soft_clip(ops.iter().copied()), 20);
        assert_eq!(soft_clip(ops.iter().rev().copied()), 0);
    }

    #[test]
    fn reserved_operations_fail_before_decoding() {
        for op in 9..=15 {
            assert!(Runs::checked(&[160, 16 | op]).is_err());
        }
        assert_eq!(Runs::checked(&[]).unwrap().reference_span(), 0);
        assert_eq!(
            Runs::checked(&[0xffff_fff8]).unwrap().iter().next(),
            Some(Cigar::Diff(0x0fff_ffff))
        );
    }

    #[test]
    fn single_pass_counts_stored_and_projected_bases_separately() -> Result<()> {
        use Cigar::*;
        let path = CigarString(vec![
            HardClip(30),
            SoftClip(7),
            Match(19),
            Ins(3),
            Del(13),
            RefSkip(5),
            Equal(12),
            Diff(4),
            Pad(1),
            SoftClip(6),
            HardClip(9),
        ]);
        let mut r = Record::new();
        r.set(b"r", Some(&path), &[b'A'; 51], &[40; 51]);
        r.unset_unmapped();
        assert_eq!(
            summarize(&r)?,
            Summary {
                span: 53,
                gaps: 16,
                left: 7,
                right: 6
            }
        );
        let runs = Runs::checked(r.raw_cigar())?;
        assert_eq!(runs.terminal_clips(), (37, 15));
        r.set(b"r", Some(&path), &[b'A'; 50], &[40; 50]);
        assert!(summarize(&r).is_err());
        r.set(b"r", Some(&path), &[], &[]);
        assert_eq!(summarize(&r)?.span, 53);
        r.set(b"r", None, b"ACT", &[40; 3]);
        r.set_unmapped();
        assert_eq!(summarize(&r)?, Summary::default());
        Ok(())
    }

    #[test]
    fn clip_sides_follow_the_aligned_interval_even_with_leading_hard_clips() {
        use Cigar::*;
        for (path, expected) in [
            (vec![HardClip(300), SoftClip(440), Match(90)], (740, 0)),
            (
                vec![HardClip(100), Match(100), SoftClip(28), HardClip(12)],
                (100, 40),
            ),
            (vec![Match(100)], (0, 0)),
            (vec![SoftClip(20), Match(100), SoftClip(12)], (20, 12)),
        ] {
            let mut r = Record::new();
            r.set(b"r", Some(&CigarString(path)), &[], &[]);
            assert_eq!(
                Runs::checked(r.raw_cigar()).unwrap().terminal_clips(),
                expected
            );
        }
    }
}
