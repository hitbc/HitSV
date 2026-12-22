//! Lossless reference sharing for high-depth short reads. Store two packed
//! phases of the segment so that either parity of read start compares
//! directly to BAM SEQ. Together they cost one byte per reference base.
use crate::dna;
use rust_htslib::bam::record::Seq;

pub(super) const PATCH_LIMIT: usize = 8;
pub(super) type Patches = [u8; 2 * PATCH_LIMIT];

#[derive(Default)]
pub(super) struct Reference {
    origin: usize,
    phases: Vec<u8>,
}

impl Reference {
    pub(super) fn reset(&mut self, bases: &[u8], origin: usize) {
        self.origin = origin;
        super::reuse(&mut self.phases, bases.len());
        for seq in [bases, bases.get(1..).unwrap_or_default()] {
            for pair in seq.chunks(2) {
                let high = dna::BAM_CODES[pair[0] as usize];
                let low = if let Some(&b) = pair.get(1) {
                    dna::BAM_CODES[b as usize]
                } else {
                    0
                };
                if (high | low) > 15 {
                    // Non-BAM reference alphabet. Keep every read verbatim
                    // to avoid changing any input symbol.
                    self.phases.clear();
                    return;
                }
                self.phases.push((high << 4) | low);
            }
        }
        debug_assert_eq!(self.phases.len(), bases.len());
    }

    /// A read starting at an odd zero-based offset uses phase one.
    /// Its final low nibble may belong to the next reference position.
    fn window(&self, pos: usize, len: usize) -> Option<&[u8]> {
        let delta = pos.checked_sub(self.origin)?;
        if delta.checked_add(len)? > self.phases.len() {
            return None;
        }
        let start = delta / 2 + (delta & 1) * self.phases.len().div_ceil(2);
        Some(&self.phases[start..start + len.div_ceil(2)])
    }

    pub(super) fn decode(&self, pos: usize, len: usize, dst: &mut Vec<u8>) {
        let packed = self
            .window(pos, len)
            .expect("read stored relative to this segment");
        dna::append_encoded(packed, len, dst);
    }

    /// NM is only an inexpensive eligibility hint. Compare every nibble,
    /// including ambiguity codes, before sharing a read with the reference.
    pub(super) fn differences(
        &self,
        pos: usize,
        seq: Seq<'_>,
        patches: &mut Patches,
    ) -> Option<u8> {
        let n = seq.len();
        let reference = self.window(pos, n)?;
        let query = &seq.encoded[..n.div_ceil(2)];
        let pairs = n / 2;
        let odd = !n.is_multiple_of(2) && (reference[pairs] ^ query[pairs]) & 0xf0 != 0;
        if !odd && reference[..pairs] == query[..pairs] {
            return Some(0);
        }
        // Offsets occupy one byte. Keep raw BAM if patches would tie or
        // exceed the cost of storing the entire packed read.
        if n > 256 {
            return None;
        }
        let limit = PATCH_LIMIT.min((query.len() - 1) / 2);
        let mut count = 0;
        let mut add = |offset: usize, base: u8| {
            if count >= limit {
                return None;
            }
            patches[count * 2] = offset as u8;
            patches[count * 2 + 1] = base;
            count += 1;
            Some(())
        };
        let mut pair = |i: usize| {
            let diff = query[i] ^ reference[i];
            let symbols = dna::BAM_PAIRS[query[i] as usize];
            if diff & 0xf0 != 0 {
                add(2 * i, symbols[0])?;
            }
            if diff & 0x0f != 0 {
                add(2 * i + 1, symbols[1])?;
            }
            Some(())
        };
        let (a, tail) = query[..pairs].as_chunks::<8>();
        let b = reference[..pairs].as_chunks::<8>().0;
        for (block, (&x, &y)) in a.iter().zip(b).enumerate() {
            for j in dna::different_bytes(x, y) {
                pair(block * 8 + j)?;
            }
        }
        for (j, &x) in tail.iter().enumerate() {
            let i = a.len() * 8 + j;
            if x != reference[i] {
                pair(i)?;
            }
        }
        if odd {
            add(n - 1, dna::BAM_PAIRS[query[pairs] as usize][0])?;
        }
        Some(count as u8)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::Record;

    #[test]
    fn both_phases_match_every_full_byte_and_ignore_the_padding_nibble() {
        let bases = b"=ACMGRSVTWYHKDBN".repeat(20);
        let mut r = Reference::default();
        let mut record = Record::new();
        for len in [319, 320] {
            r.reset(&bases[..len], 113);
            for start in 0..len {
                for n in [1, 2, 15, 16, 17, 149, 150, 151, 256, 257, len - start] {
                    if start + n > len {
                        continue;
                    }
                    let q = &bases[start..start + n];
                    record.set(b"read", None, q, &vec![30; n]);
                    assert_eq!(
                        r.differences(113 + start, record.seq(), &mut [0; 16]),
                        Some(0)
                    );
                    let mut seq = Vec::new();
                    r.decode(113 + start, n, &mut seq);
                    assert_eq!(seq, q);
                }
            }
        }
        r.reset(b"ACGTU", 0);
        assert_eq!(r.window(0, 4), None);
    }
}
