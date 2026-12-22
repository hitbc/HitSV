//! Compact backing store for a short-read segment. Keep the original
//! BAM sequence and the three quality predicates used after signal extraction.
//! Tests comparing against raw qualities cover all boundary values.
use super::reference::{PATCH_LIMIT, Reference};
use crate::dna;
use rust_htslib::bam::record::Seq;

const QUALITY: [u8; 256] = {
    let mut table = [0; 256];
    let mut i = 0;
    while i < table.len() {
        table[i] = match i {
            0..=2 => 0,  // masked in both compact and greedy assembly
            3..=5 => 1,  // masked in greedy assembly only
            6..=12 => 2, // ignored by the mismatch shortcut
            _ => 3,
        };
        i += 1;
    }
    table
};

const EXPAND: [[u8; 4]; 256] = {
    let mut table = [[0; 4]; 256];
    let mut i = 0;
    while i < table.len() {
        let mut j = 0;
        while j < 4 {
            table[i][j] = [0, 3, 6, 13][(i >> (2 * j)) & 3];
            j += 1;
        }
        i += 1;
    }
    table
};

#[derive(Clone, Copy, Debug, Default)]
enum Bases {
    #[default]
    Bam,
    Reference(u8),
}

impl Bases {
    fn bytes(self, len: usize) -> usize {
        match self {
            Self::Bam => len.div_ceil(2),
            Self::Reference(n) => n as usize * 2,
        }
    }
}

/// These fields fit in the read descriptor's alignment padding. Bases and
/// quality categories are independent: an exact match can have low qualities.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Encoding {
    bases: Bases,
    pub high: bool,
}

impl Encoding {
    pub fn shared(self) -> bool {
        matches!(self.bases, Bases::Reference(0))
    }
    pub fn patched(self) -> bool {
        matches!(self.bases, Bases::Reference(1..))
    }
}

#[derive(Default)]
pub(super) struct Store {
    data: super::pages::Pages,
    reference: Reference,
}

impl Store {
    pub fn reset(&mut self, reference: &[u8], origin: usize, bases: usize) {
        self.data.reset((bases / 2).min(256 << 20));
        self.reference.reset(reference, origin);
    }

    pub fn push(
        &mut self,
        pos: usize,
        may_share: bool,
        seq: Seq<'_>,
        quality: &[u8],
    ) -> (usize, Encoding) {
        debug_assert_eq!(seq.len(), quality.len());
        let mut patches = [0; PATCH_LIMIT * 2];
        let bases = if may_share {
            self.reference
                .differences(pos, seq, &mut patches)
                .map_or(Bases::Bam, Bases::Reference)
        } else {
            Bases::Bam
        };
        let encoding = Encoding {
            bases,
            high: quality.iter().copied().min().is_none_or(|q| q > 12),
        };
        let n = bases.bytes(seq.len());
        let levels = if encoding.high {
            0
        } else {
            quality.len().div_ceil(4)
        };
        if n + levels == 0 {
            return (0, encoding); // Exact reference match and all Q > 12 need no payload.
        }
        let (offset, dst) = self.data.reserve(n + levels);
        match bases {
            Bases::Bam => dst.extend_from_slice(&seq.encoded[..n]),
            Bases::Reference(_) => dst.extend_from_slice(&patches[..n]),
        }
        if !encoding.high {
            pack_quality(quality, dst);
        }
        (offset, encoding)
    }

    pub fn sequence(&self, r: &super::ReadInfo, dst: &mut Vec<u8>) {
        dst.clear();
        match r.encoding.bases {
            Bases::Bam => dna::append_encoded(self.data.get(r.offset), r.len(), dst),
            Bases::Reference(n) => {
                self.reference.decode(r.pos, r.len(), dst);
                if n != 0 {
                    let data = &self.data.get(r.offset)[..n as usize * 2];
                    for &[pos, base] in data.as_chunks::<2>().0 {
                        dst[pos as usize] = base;
                    }
                }
            }
        }
    }

    /// VNTR uses add_read_bin_compact(minQUAL=3). Mask only the
    /// individual low bases, preserving short runs between them.
    pub fn repeat_sequence(&self, r: &super::ReadInfo) -> Vec<u8> {
        let mut bases = Vec::with_capacity(r.len());
        self.sequence(r, &mut bases);
        if !r.encoding.high {
            let start = r.encoding.bases.bytes(r.len());
            for (chunk, &byte) in bases.chunks_mut(4).zip(&self.data.get(r.offset)[start..]) {
                for (base, q) in chunk.iter_mut().zip(EXPAND[byte as usize]) {
                    if q < 3 {
                        *base = b'N';
                    }
                }
            }
        }
        bases
    }

    /// Representatives 0, 3, 6 and 13. Never use these for quality averages.
    pub fn levels(&self, r: &super::ReadInfo, dst: &mut Vec<u8>) {
        dst.clear();
        if r.encoding.high {
            dst.resize(r.len(), 13);
            return;
        }
        let start = r.encoding.bases.bytes(r.len());
        let packed = &self.data.get(r.offset)[start..start + r.len().div_ceil(4)];
        dst.resize(r.len(), 0);
        let (groups, tail) = dst.as_chunks_mut::<4>();
        for (out, &key) in groups.iter_mut().zip(packed) {
            *out = EXPAND[key as usize];
        }
        if !tail.is_empty() {
            tail.copy_from_slice(&EXPAND[packed[groups.len()] as usize][..tail.len()]);
        }
    }
}

fn pack_quality(quality: &[u8], dst: &mut Vec<u8>) {
    let (groups, tail) = quality.as_chunks::<4>();
    let encode = |&[a, b, c, d]: &[u8; 4]| {
        QUALITY[a as usize]
            | (QUALITY[b as usize] << 2)
            | (QUALITY[c as usize] << 4)
            | (QUALITY[d as usize] << 6)
    };
    dst.extend(groups.iter().map(encode));
    if !tail.is_empty() {
        let mut last = [0; 4];
        last[..tail.len()].copy_from_slice(tail);
        dst.push(encode(&last));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::Record;

    use super::super::ReadInfo;

    fn save(store: &mut Store, pos: usize, seq: &[u8], qual: &[u8]) -> ReadInfo {
        let mut record = Record::new();
        record.set(b"read", None, seq, qual);
        let (offset, encoding) = store.push(pos, true, record.seq(), record.qual());
        ReadInfo {
            pos,
            offset,
            encoding,
            layout: super::super::layout::Geometry {
                len: seq.len() as u32,
                ..Default::default()
            }
            .into(),
            ..ReadInfo::default()
        }
    }

    #[test]
    fn reusing_store_starts_a_fresh_segment() {
        let mut store = Store::default();
        let mut dst = vec![];
        for x in [b"ACTGCT".as_slice(), b"T", b"NNNAAA"] {
            store.reset(&[], 1000, 10);
            let r = save(&mut store, 1000, x, &vec![20; x.len()]);
            assert_eq!(r.offset, 0);
            assert!(r.encoding.high && !r.encoding.shared());
            store.sequence(&r, &mut dst);
            assert_eq!(dst, x);
        }
    }

    #[test]
    fn exact_reference_sharing_is_independent_of_quality_and_segment_local() {
        let mut store = Store::default();
        let mut dst = Vec::new();
        let seq = b"ACGTNC";
        let good = [13, 21, 255, 19, 13, 27];
        store.reset(b"TGACGTNC", 200, 1500);
        let perfect = save(&mut store, 202, seq, &good);
        assert!(perfect.encoding.shared() && perfect.encoding.high);
        for pos in [199, 201, 203, usize::MAX] {
            let other = save(&mut store, pos, seq, &good);
            assert!(!other.encoding.shared());
            store.sequence(&other, &mut dst);
            assert_eq!(dst, seq);
        }
        let mut low = good;
        low[3] = 12;
        let noisy = save(&mut store, 202, seq, &low);
        assert!(noisy.encoding.shared() && !noisy.encoding.high);
        store.sequence(&perfect, &mut dst);
        assert_eq!(dst, seq);
        store.sequence(&noisy, &mut dst);
        assert_eq!(dst, seq);
        store.levels(&perfect, &mut dst);
        assert_eq!(dst, vec![13; 6]);
        store.levels(&noisy, &mut dst);
        assert_eq!(dst, vec![13, 13, 13, 6, 13, 13]);
        store.reset(b"TGACGTCN", 200, 1500);
        assert!(!save(&mut store, 202, seq, &good).encoding.shared());
    }

    #[test]
    fn reference_patches_are_lossless_at_block_and_read_boundaries() {
        let mut store = Store::default();
        let mut dst = vec![];
        let mut genome = vec![b'A'; 330];
        genome[15] = b'N';
        store.reset(&genome, 90, 1000);
        for n in [15, 16, 17, 19, 20, 75, 100, 150, 151, 256, 257, 313] {
            let mut q = vec![20; n];
            q[n - 1] = 5;
            for i in 0..n {
                let mut seq = genome[..n].to_vec();
                seq[i] = b"=CTGRSVTWYHKDB"[i % 14];
                let r = save(&mut store, 90, &seq, &q);
                assert_eq!(r.encoding.patched(), n <= 256);
                store.sequence(&r, &mut dst);
                assert_eq!(dst, seq);
                store.levels(&r, &mut dst);
                assert_eq!(&dst[..n - 1], vec![13; n - 1]);
                assert_eq!(dst[n - 1], 3);
            }
        }
        let mut seq = genome[..151].to_vec();
        for i in 0..=PATCH_LIMIT {
            seq[3 + i * 17] = b'C';
            let r = save(&mut store, 90, &seq, &[255; 151]);
            assert_eq!(r.encoding.patched(), i < PATCH_LIMIT);
            store.sequence(&r, &mut dst);
            assert_eq!(dst, seq);
        }
        assert!(size_of::<ReadInfo>() <= 48);
    }

    #[test]
    fn packed_records_keep_symbols_lengths_masks_and_scoring_predicates() {
        let mut store = Store::default();
        let mut items = Vec::new();
        for n in (1..=259).chain([1024, 151, 2, 1]) {
            let seq: Vec<u8> = (0..n).map(|i| b"=ACMGRSVTWYHKDBN"[(i + n) % 16]).collect();
            let q: Vec<u8> = (0..n).map(|i| ((i * 71 + n) % 256) as u8).collect();
            let record = save(&mut store, 0, &seq, &q);
            assert_eq!(record.encoding.high, q.iter().all(|&x| x > 12));
            assert!(!record.encoding.shared());
            items.push((record, seq, q));
        }
        let (mut bases, mut levels) = (vec![0; 111], vec![0; 159]);
        for (record, seq, q) in items.into_iter().rev() {
            store.sequence(&record, &mut bases);
            store.levels(&record, &mut levels);
            assert_eq!(bases, seq);
            assert_eq!(levels.len(), seq.len());
            assert!(
                levels
                    .iter()
                    .zip(&q)
                    .all(|(&a, &b)| (a < 3, a < 6, a > 12) == (b < 3, b < 6, b > 12))
            );
            assert_eq!(
                store.repeat_sequence(&record),
                seq.iter()
                    .zip(&q)
                    .map(|(&x, &v)| if v < 3 { b'N' } else { x })
                    .collect::<Vec<_>>()
            );
            assert_eq!(
                super::super::mask(bases.clone(), &levels),
                super::super::mask(seq, &q)
            );
        }
    }
}
