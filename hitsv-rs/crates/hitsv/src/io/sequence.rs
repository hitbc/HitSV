//! Resolve BAM SEQ code zero against the read's aligned reference.
//! This is distinct from the CIGAR '=' operation. Soft clips and inserted
//! bases have no reference position and cannot supply a missing allele.
use super::CigarRuns;
use crate::dna::BAM_CODES;
use anyhow::{Result, ensure};
use rust_htslib::bam::{
    Record,
    record::{Cigar, Seq},
};

/// A zero nibble represents '='. Subtracting one in each nibble sets
/// its top bit only if it was zero or an earlier zero caused a borrow.
/// The latter also proves presence. Ignore odd-length padding.
fn contains_equals(seq: Seq<'_>) -> bool {
    let n = seq.len() / 2;
    let (chunks, tail) = seq.encoded[..n].as_chunks::<8>();
    chunks.iter().any(|&block| {
        let x = u64::from_ne_bytes(block);
        x.wrapping_sub(0x1111_1111_1111_1111) & !x & 0x8888_8888_8888_8888 != 0
    }) || tail.iter().any(|&v| v < 16 || v & 15 == 0)
        || (!seq.len().is_multiple_of(2) && seq.encoded[n] < 16)
}

/// Return the BAM-packed sequence unchanged in the usual case. Only a
/// record with '=' needs the reusable buffer. Reference may be a local
/// slice with a nonzero origin, as in the cohort genotyper.
pub(crate) fn aligned_seq<'a>(
    r: &'a Record,
    reference: &[u8],
    origin: usize,
    buf: &'a mut Vec<u8>,
) -> Result<Seq<'a>> {
    resolve_at(r, r.pos() - origin as i64, buf, |pos| {
        Ok(usize::try_from(pos)
            .ok()
            .and_then(|i| reference.get(i))
            .copied())
    })
}

/// Swapped TL records store their original position in MPOS. Use the
/// supplied start and request only aligned, missing bases. In particular,
/// large CIGAR N operations do not require fetching an entire intron.
pub(crate) fn resolve_at<'a>(
    r: &'a Record,
    start: i64,
    buf: &'a mut Vec<u8>,
    mut base_at: impl FnMut(i64) -> Result<Option<u8>>,
) -> Result<Seq<'a>> {
    let mut seq = r.seq();
    if !contains_equals(seq) {
        return Ok(seq);
    }
    let mut q = 0;
    let mut t = start;
    buf.clear();
    buf.extend_from_slice(seq.encoded);
    let mut fill = |n: usize, first: Option<i64>| -> Result<()> {
        ensure!(
            n <= seq.len() - q,
            "CIGAR exceeds read while resolving BAM '='"
        );
        for j in 0..n {
            let i = q + j;
            if seq.encoded_base(i) != 0 {
                continue;
            }
            let base = match first {
                Some(pos) => base_at(pos + j as i64)?,
                None => None,
            };
            let code = base
                .map(|b| BAM_CODES[b as usize])
                .filter(|c| (1..=15).contains(c))
                .unwrap_or(15);
            buf[i / 2] |= code << (4 * (1 - i % 2));
        }
        q += n;
        Ok(())
    };
    if r.is_unmapped() {
        fill(seq.len(), None)?;
    } else {
        for op in CigarRuns::checked(r.raw_cigar())?.iter() {
            let n = op.len();
            match op {
                Cigar::Match(_) | Cigar::Equal(_) | Cigar::Diff(_) => {
                    fill(n as usize, Some(t))?;
                    t += i64::from(n);
                }
                Cigar::Ins(_) | Cigar::SoftClip(_) => fill(n as usize, None)?,
                Cigar::Del(_) | Cigar::RefSkip(_) => t += i64::from(n),
                Cigar::HardClip(_) | Cigar::Pad(_) => {}
            }
        }
        ensure!(
            q == seq.len(),
            "CIGAR does not cover read while resolving BAM '='"
        );
    }
    seq.encoded = buf;
    Ok(seq)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::record::CigarString;

    #[test]
    fn packed_zero_detection_ignores_the_padding_nibble() {
        let mut r = Record::new();
        for n in 1..=67 {
            let mut read = b"ACMGRSVTWYHKDBN".repeat(5);
            read.truncate(n);
            let qualities = vec![37; n];
            r.set(b"r", None, &read, &qualities);
            assert!(!contains_equals(r.seq()), "length {n}");
            for i in 0..n {
                let original = std::mem::replace(&mut read[i], b'=');
                r.set(b"r", None, &read, &qualities);
                assert!(contains_equals(r.seq()), "length {n} index {i}");
                read[i] = original;
            }
        }
    }

    #[test]
    fn swapped_mate_uses_original_start_and_skips_unaligned_bases() -> Result<()> {
        use Cigar::*;
        let mut r = Record::new();
        let path = CigarString(vec![
            HardClip(7),
            SoftClip(2),
            Match(3),
            RefSkip(100_000),
            Equal(2),
        ]);
        r.set(b"mate", Some(&path), b"=T=C===", &[40; 7]);
        r.set_pos(90);
        r.set_mpos(30);
        r.unset_unmapped();
        let mut positions = vec![];
        let seq = resolve_at(&r, r.mpos(), &mut vec![], |pos| {
            positions.push(pos);
            Ok(Some(b'A'))
        })?
        .as_bytes();
        assert_eq!(positions, [30, 32, 100_033, 100_034]);
        assert_eq!(seq, b"NTACAAA");
        r.set(b"mate", Some(&path), b"TTACGCA", &[40; 7]);
        let seq = resolve_at(&r, r.mpos(), &mut vec![], |_| unreachable!())?.as_bytes();
        assert_eq!(seq, b"TTACGCA");
        Ok(())
    }

    #[test]
    fn resolves_mapped_bases_across_indels_clips_and_skips() -> Result<()> {
        use Cigar::*;
        let mut r = Record::new();
        let path = CigarString(vec![
            HardClip(2),
            SoftClip(2),
            Match(3),
            Ins(1),
            Del(2),
            Equal(2),
            RefSkip(1),
            Pad(1),
            Diff(2),
            SoftClip(1),
        ]);
        r.set(b"r", Some(&path), b"=T=C=======", &[40; 11]);
        r.set_pos(50);
        r.unset_unmapped();
        let mut scratch = vec![];
        let resolved = aligned_seq(&r, b"ACGTTAGCCC", 50, &mut scratch)?;
        assert_eq!(resolved.as_bytes(), b"NTACGNAGCCN");
        let clipped = aligned_seq(&r, b"GTTAG", 52, &mut scratch)?;
        assert_eq!(clipped.as_bytes(), b"NTNCGNAGNNN");
        assert_eq!(r.seq().as_bytes(), b"=T=C=======");
        r.set_unmapped();
        assert_eq!(
            aligned_seq(&r, b"", 0, &mut scratch)?.as_bytes(),
            b"NTNCNNNNNNN"
        );
        Ok(())
    }
}
