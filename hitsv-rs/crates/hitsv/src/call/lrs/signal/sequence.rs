//! Long reads are scanned once for events. The assembler later extracts
//! a few short windows from each read. Keep the packed BAM bytes between
//! those stages and decode only the selected query coordinates.
use crate::dna::{append_encoded, append_encoded_range};
use rust_htslib::bam::record::Seq;
use std::{borrow::Cow, ops::Range};

pub(super) enum Sequence {
    Packed { data: Box<[u8]>, len: usize },
    Resolved(Vec<u8>),
}

impl Sequence {
    /// A literal BAM '=' can mean different bases at different positions.
    /// Retain the resolved sequence in that case. All other symbols round
    /// trip exactly from BAM's two nibbles per byte.
    pub(super) fn keep(seq: Seq<'_>, decoded: &mut Vec<u8>, has_equals: bool) -> Self {
        if has_equals {
            Self::Resolved(std::mem::take(decoded))
        } else {
            Self::Packed {
                data: seq.encoded.into(),
                len: seq.len(),
            }
        }
    }

    pub(super) fn len(&self) -> usize {
        match self {
            Self::Packed { len, .. } => *len,
            Self::Resolved(bases) => bases.len(),
        }
    }

    pub(super) fn append(&self, range: Range<usize>, dst: &mut Vec<u8>) {
        debug_assert!(range.start <= range.end && range.end <= self.len());
        if range.is_empty() {
            return;
        }
        match self {
            Self::Resolved(seq) => dst.extend_from_slice(&seq[range]),
            Self::Packed { data, .. } => append_encoded_range(data, range, dst),
        }
    }

    /// ONT gap validation needs unique anchors over the complete read.
    pub(super) fn whole(&self) -> Cow<'_, [u8]> {
        match self {
            Self::Resolved(seq) => Cow::Borrowed(seq),
            Self::Packed { data, len } => {
                let mut bases = Vec::with_capacity(*len);
                append_encoded(data, *len, &mut bases);
                Cow::Owned(bases)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::Record;

    #[test]
    fn arbitrary_slices_preserve_all_bam_symbols_and_prefix() {
        let mut rec = Record::new();
        let all = b"ACMGRSVTWYHKDBN".repeat(4);
        for n in [1, 2, 3, 59, 60] {
            let bases = &all[..n];
            rec.set(b"r", None, bases, &vec![30; n]);
            let mut scratch = bases.to_vec();
            let seq = Sequence::keep(rec.seq(), &mut scratch, false);
            assert_eq!(&*seq.whole(), bases);
            for end in 0..=n {
                for start in 0..=end {
                    let mut dst = vec![b'A'];
                    seq.append(start..end, &mut dst);
                    assert_eq!(&dst[1..], &bases[start..end]);
                    assert_eq!(dst[0], b'A');
                }
            }
        }
    }

    #[test]
    fn equals_uses_resolved_bases_even_at_an_odd_offset() {
        let mut rec = Record::new();
        rec.set(b"r", None, b"A==GC", &[30; 5]);
        let mut scratch = b"ACGGC".to_vec();
        let seq = Sequence::keep(rec.seq(), &mut scratch, true);
        assert!(scratch.is_empty());
        assert_eq!(&*seq.whole(), b"ACGGC");
        seq.append(1..4, &mut scratch);
        assert_eq!(scratch, b"CGG");
    }
}
