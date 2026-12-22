//! Reference and read sequences are ASCII in reference orientation.
//! Keep their case and ambiguity semantics separate from sw_lib's NT4 scoring.
use rust_htslib::bam::record::Seq;

// The assembly graph has always split at everything except uppercase ACGT.
// In particular an ambiguous base is not an extra valid 2-bit symbol.
const WORD_CODE: [u8; 256] = {
    let mut table = sw_lib::NT4;
    let mut i = 0;
    while i < 4 {
        table[b"acgt"[i] as usize] = 4;
        i += 1;
    }
    table
};

#[inline]
pub(crate) fn word_code(b: u8) -> u8 {
    WORD_CODE[b as usize]
}

const COMPLEMENT: [u8; 256] = {
    let alphabet = b"ACGTRYSWKMBDHVN";
    let paired = b"TGCAYRSWMKVHDBN";
    let mut table = [b'N'; 256];
    let mut i = 0;
    while i < alphabet.len() {
        table[alphabet[i] as usize] = paired[i];
        table[alphabet[i].to_ascii_lowercase() as usize] = paired[i];
        i += 1;
    }
    table
};

#[inline]
pub fn complement(base: u8) -> u8 {
    COMPLEMENT[base as usize]
}

pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter().rev().map(|&b| complement(b)).collect()
}

/// Reverse-complement an owned fragment without allocating a second buffer.
pub fn revcomp_in_place(seq: &mut [u8]) {
    let (left, rest) = seq.split_at_mut(seq.len() / 2);
    let (middle, right) = rest.split_at_mut(rest.len() - left.len());
    for (a, b) in left.iter_mut().zip(right.iter_mut().rev()) {
        (*a, *b) = (complement(*b), complement(*a));
    }
    if let [b] = middle {
        *b = complement(*b);
    }
}

// BAM SEQ stores the first base in the high nibble. Preserve all sixteen
// symbols (including '='), even when an alignment later maps them to NT4.
const BAM_ALPHABET: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

/// Inverse of the BAM decode table. An unmatched byte is not encodable.
pub(crate) const BAM_CODES: [u8; 256] = {
    let mut table = [u8::MAX; 256];
    let mut i = 0;
    while i < BAM_ALPHABET.len() {
        table[BAM_ALPHABET[i] as usize] = i as u8;
        i += 1;
    }
    table
};

pub(crate) const BAM_PAIRS: [[u8; 2]; 256] = {
    let alphabet = BAM_ALPHABET;
    let mut table = [[0; 2]; 256];
    let mut i = 0;
    while i < table.len() {
        table[i] = [alphabet[i >> 4], alphabet[i & 15]];
        i += 1;
    }
    table
};

/// Append one decoded BAM or CRAM sequence to a shared segment buffer.
pub fn append_bam(seq: Seq<'_>, dst: &mut Vec<u8>) {
    append_encoded(seq.encoded, seq.len(), dst);
}

/// Decode just the selected half-open query interval, including an
/// unaligned first or last base. The caller bounds it by the read length.
pub(crate) fn append_encoded_range(
    encoded: &[u8],
    range: std::ops::Range<usize>,
    dst: &mut Vec<u8>,
) {
    debug_assert!(range.start <= range.end && range.end.div_ceil(2) <= encoded.len());
    let mut lo = range.start;
    if lo < range.end && !lo.is_multiple_of(2) {
        dst.push(BAM_PAIRS[encoded[lo / 2] as usize][1]);
        lo += 1;
    }
    append_encoded(&encoded[lo / 2..], range.end - lo, dst);
}

pub(crate) fn append_encoded(encoded: &[u8], len: usize, dst: &mut Vec<u8>) {
    debug_assert!(len.div_ceil(2) <= encoded.len());
    let start = dst.len();
    dst.resize(start + len, 0);
    let (pairs, last) = dst[start..].as_chunks_mut::<2>();
    for (pair, &packed) in pairs.iter_mut().zip(encoded) {
        *pair = BAM_PAIRS[packed as usize];
    }
    if let [b] = last {
        *b = BAM_PAIRS[encoded[pairs.len()] as usize][0];
    }
}

pub(crate) fn decode_bam(seq: Seq<'_>) -> Vec<u8> {
    let mut dst = Vec::new();
    append_bam(seq, &mut dst);
    dst
}

/// Used by the upstream contig padding and de Bruijn assembly.
pub struct Generator(pub u64);
impl Generator {
    pub fn advance(&mut self) -> u64 {
        self.0 = (self.0 >> 2)
            .wrapping_mul(1_103_515_245)
            .wrapping_add(48_561);
        self.0
    }
}

/// Position and exact oriented 2-bit word. Ambiguities break a run, so
/// matches never cross unknown bases. The high pair represents the left base.
pub fn words(seq: &[u8], k: usize) -> impl Iterator<Item = (usize, u64)> + '_ {
    assert!((1..=32).contains(&k));
    let mask = u64::MAX >> (64 - 2 * k);
    let (mut key, mut matched) = (0u64, 0);
    seq.iter().enumerate().filter_map(move |(i, &b)| {
        let code = word_code(b);
        if code == 4 {
            matched = 0;
            return None;
        }
        // After a break the old prefix shifts out before any key is emitted.
        key = (key << 2 | u64::from(code)) & mask;
        matched += 1;
        (matched >= k).then(|| (i + 1 - k, key))
    })
}

/// Long-read correction and overlap seeds use all 80 bits. Dropping the
/// leading eight bases would create false anchors in repetitive sequence.
pub fn words40(seq: &[u8]) -> impl Iterator<Item = (usize, u128)> + '_ {
    let (mut key, mut matched) = (0u128, 0);
    seq.iter().enumerate().filter_map(move |(i, &b)| {
        let code = word_code(b);
        if code == 4 {
            matched = 0;
            return None;
        }
        key = ((key << 2) | u128::from(code)) & ((1 << 80) - 1);
        matched += 1;
        (matched >= 40).then(|| (i + 1 - 40, key))
    })
}

/// Visit discordant byte offsets in increasing order. The explicit
/// little-endian loads keep the earliest base in the low byte on every
/// architecture. Each step clears all eight bits of exactly one byte.
#[inline]
pub(crate) fn different_bytes(a: [u8; 8], b: [u8; 8]) -> impl Iterator<Item = usize> {
    let mut diff = u64::from_le_bytes(a) ^ u64::from_le_bytes(b);
    std::iter::from_fn(move || {
        if diff == 0 {
            return None;
        }
        let offset = diff.trailing_zeros() / 8;
        diff &= !(0xffu64 << (offset * 8));
        Some(offset as usize)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mismatch_bytes_are_emitted_once_in_offset_order() {
        let mut rng = Generator(5140);
        for mask in 0..256 {
            let a = rng.advance().to_le_bytes();
            let mut b = a;
            let mut expected = Vec::new();
            for (j, base) in b.iter_mut().enumerate() {
                if mask & (1 << j) != 0 {
                    *base ^= (rng.advance() as u8).max(1);
                    expected.push(j);
                }
            }
            assert_eq!(different_bytes(a, b).collect::<Vec<_>>(), expected);
        }
    }

    #[test]
    fn complement_roundtrip() {
        let s = b"ACGTRYSWKMBDHVN";
        assert_eq!(revcomp(&revcomp(s)), s);
        assert_eq!(revcomp(b"ActG"), b"CAGT");
        for b in 0..=255u8 {
            let expected = s
                .iter()
                .position(|&a| a == b.to_ascii_uppercase())
                .map_or(b'N', |i| b"TGCAYRSWMKVHDBN"[i]);
            assert_eq!(complement(b), expected);
            assert_eq!(
                word_code(b),
                b"ACGT".iter().position(|&x| x == b).unwrap_or(4) as u8
            );
        }
        let seq: Vec<_> = (0..=255u8).collect();
        for n in 0..=256 {
            let mut copy = seq[..n].to_vec();
            revcomp_in_place(&mut copy);
            assert_eq!(copy, revcomp(&seq[..n]));
        }
    }

    #[test]
    fn bam_pair_table_agrees_with_htslib() {
        let mut rec = rust_htslib::bam::Record::new();
        let alphabet = b"=ACMGRSVTWYHKDBN";
        let mut all = Vec::new();
        for &a in alphabet {
            for &b in alphabet {
                all.extend([a, b]);
            }
        }
        for len in [0, 1, 2, 3, 149, 150, 151, 511, 512] {
            rec.set(b"r", None, &all[..len], &vec![30; len]);
            let mut dst = b"tag".to_vec();
            append_bam(rec.seq(), &mut dst);
            assert_eq!(&dst[..3], b"tag");
            assert_eq!(&dst[3..], rec.seq().as_bytes());
            assert_eq!(decode_bam(rec.seq()), &all[..len]);
        }
    }

    #[test]
    fn rolling_words_agree_with_independent_windows() {
        let seq = [
            b"TACCGGCA".repeat(9),
            b"Nna".to_vec(),
            b"ACGT".repeat(12),
            (0..=255).collect(),
            b"G".repeat(40),
        ]
        .concat();
        let windows = |k| {
            seq.windows(k).enumerate().filter_map(|(pos, window)| {
                window
                    .iter()
                    .try_fold(0u128, |key, b| {
                        b"ACGT"
                            .iter()
                            .position(|a| a == b)
                            .map(|v| (key << 2) | v as u128)
                    })
                    .map(|key| (pos, key))
            })
        };
        for k in 1..=32 {
            assert!(
                words(&seq, k)
                    .map(|(p, w)| (p, u128::from(w)))
                    .eq(windows(k))
            );
        }
        assert!(words40(&seq).eq(windows(40)));

        // These anchors collide if a 40-mer loses its leading eight bases.
        let a = [b'A'; 40];
        let mut b = a;
        b[0] = b'C';
        assert_ne!(words40(&a).next().unwrap().1, words40(&b).next().unwrap().1);
    }
}
