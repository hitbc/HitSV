//! Keep short reads compressed between signal detection and local assembly.
//! Positions remain zero based. Raw qualities are consumed before packing.
mod filter;
mod index;
mod layout;
mod load;
mod pages;
mod reference;
mod store;
use super::signal::{Pair, Span};
use crate::dna;
use rust_htslib::bam::{self, record::Aux};
use std::ops::Range;

pub fn integer(read: &bam::Record, key: &[u8]) -> Option<i64> {
    match read.aux(key).ok()? {
        Aux::U8(x) => Some(x.into()),
        Aux::U16(x) => Some(x.into()),
        Aux::U32(x) => Some(x.into()),
        Aux::I8(x) => Some(x.into()),
        Aux::I16(x) => Some(x.into()),
        Aux::I32(x) => Some(x.into()),
        _ => None,
    }
}

/// Frequently queried, fixed-size metadata. Sequence and quality bytes live
/// in a separate packed store. Only gap-supporting reads keep a CIGAR.
#[derive(Debug, Clone, Default)]
pub struct ReadInfo {
    pub pos: usize,
    pub end: usize,
    layout: layout::Layout,
    pub flags: u16,
    pub mapq: u8,
    offset: usize,
    encoding: store::Encoding,
    /// Full-query reference DP score plus one, or zero when unset. A
    /// read belongs to just one segment and chromosome worker. Reset
    /// together with the record before reusing a metadata page.
    pub(super) reference_score: std::cell::Cell<u16>,
}
impl ReadInfo {
    pub fn len(&self) -> usize {
        self.layout.get().len as usize
    }
    pub fn left(&self) -> usize {
        self.layout.get().left as usize
    }
    pub fn right(&self) -> usize {
        self.layout.get().right as usize
    }
    pub fn mate(&self) -> Option<(u32, usize)> {
        let g = self.layout.get();
        (g.mate_tid >= 0).then_some((g.mate_tid as u32, g.mate_pos))
    }
    pub fn insert(&self) -> i64 {
        self.layout.get().insert
    }
    pub fn reverse(&self) -> bool {
        self.flags & 16 != 0
    }
    pub fn mate_reverse(&self) -> bool {
        self.flags & 32 != 0
    }
    pub fn unmapped(&self) -> bool {
        self.flags & 4 != 0
    }
    pub fn start(&self) -> usize {
        self.pos.saturating_sub(self.left())
    }
    pub fn middle(&self) -> usize {
        self.len().saturating_sub(self.left() + self.right())
    }
}

#[derive(Default)]
pub struct Segment {
    pub tid: u32,
    reads: index::ReadIndex,
    pub depth: f64,
    pub pairs: Vec<Pair>,
    store: store::Store,
    cigar: Vec<u32>,
    gapped_reads: Vec<(usize, Range<usize>)>,
    signal_ids: Vec<usize>,
    unmapped: Vec<usize>,
    trans: Vec<usize>,
    coverage: Vec<u32>,
    origin: usize,
    expected: usize,
}

#[derive(Debug, Clone)]
pub struct Fragment {
    pub seq: Vec<u8>,
    /// Reference origin implied by a read before any bases are clipped.
    pub start: Option<usize>,
    pub(super) remote: Option<super::mates::Remote>,
}

/// Greedy assembly masks bases below Q6 and runs of fewer than four
/// bases between low-quality positions. VNTR uses its own Q3 rule.
pub(super) fn mask(mut seq: Vec<u8>, qual: &[u8]) -> Vec<u8> {
    let mut last = 0;
    for (i, &x) in qual.iter().enumerate() {
        if x < 6 {
            let begin = if i - last < 4 { last } else { i };
            seq[begin..=i].fill(b'N');
            last = i + 1;
        }
    }
    seq
}

/// Keep one working set per chromosome and release exceptional peak-depth
/// allocations once capacity exceeds twice the estimate for the next block.
fn reuse<T>(buf: &mut Vec<T>, hint: usize) {
    if buf.capacity() > hint.saturating_mul(2) {
        *buf = Vec::new();
    } else {
        buf.clear();
    }
    let _ = buf.try_reserve_exact(hint);
}

impl Segment {
    pub(super) fn normal_depth(&self, s: Span) -> bool {
        let bin =
            |pos: usize| ((pos.saturating_sub(self.origin)) >> 5).min(self.coverage.len() - 1);
        let slice = &self.coverage[bin(s.lo)..=bin(s.hi)];
        let max = self.expected * 15;
        slice.iter().all(|&x| x as usize <= max)
            && (slice.iter().map(|&x| x as usize).sum::<usize>() <= slice.len() * self.expected * 5)
    }

    pub(super) fn repeat_sequence(&self, r: &ReadInfo) -> Vec<u8> {
        self.store.repeat_sequence(r)
    }
    pub fn seq(&self, r: &ReadInfo) -> Vec<u8> {
        let mut bases = Vec::new();
        self.decode(r, &mut bases);
        bases
    }
    pub fn decode(&self, r: &ReadInfo, dst: &mut Vec<u8>) {
        self.store.sequence(r, dst);
    }
    pub(super) fn levels(&self, r: &ReadInfo, dst: &mut Vec<u8>) {
        self.store.levels(r, dst);
    }
    pub(super) fn len(&self) -> usize {
        self.reads.len()
    }

    pub(super) fn read(&self, id: usize) -> &ReadInfo {
        &self.reads[id]
    }

    /// Mapped alignments that may support a spanned insertion or deletion.
    pub(super) fn gapped(&self) -> impl Iterator<Item = (&ReadInfo, &[u32])> {
        self.gapped_reads
            .iter()
            .map(|(id, span)| (&self.reads[*id], &self.cigar[span.clone()]))
    }

    pub fn overlap(&self, range: Range<usize>) -> impl Iterator<Item = &ReadInfo> {
        self.reads.overlap(range)
    }

    fn ids<'a>(
        &'a self,
        ids: &'a [usize],
        lo: usize,
        hi: usize,
    ) -> impl Iterator<Item = &'a ReadInfo> {
        let first = ids.partition_point(|&id| self.reads[id].pos < lo);
        ids[first..]
            .iter()
            .map(|&id| &self.reads[id])
            .take_while(move |r| r.pos <= hi)
            .take(1000)
    }
    pub(super) fn fragment(&self, r: &ReadInfo) -> Fragment {
        let mut levels = Vec::new();
        self.levels(r, &mut levels);
        let mut seq = mask(self.seq(r), &levels);
        if r.unmapped() && !r.mate_reverse() {
            dna::revcomp_in_place(&mut seq);
        }
        Fragment {
            seq,
            start: (!r.unmapped()).then_some(r.start()),
            remote: None,
        }
    }
    pub fn remote_anchors(&self, range: Range<usize>) -> &[usize] {
        let idx = |p| self.trans.partition_point(|&i| self.reads[i].pos < p);
        &self.trans[idx(range.start)..idx(range.end)]
    }
    pub fn assemble_reads(&self, a: Span, b: Span) -> Vec<Fragment> {
        let mut first = a;
        if a.overlaps(b) {
            first.merge(b);
        }
        let mut reads: Vec<_> = self
            .ids(&self.signal_ids, first.lo, first.hi)
            .map(|r| self.fragment(r))
            .collect();
        if !a.overlaps(b) {
            reads.extend(
                self.ids(&self.signal_ids, b.lo, b.hi)
                    .map(|r| self.fragment(r)),
            );
        }
        reads.extend(
            self.ids(
                &self.unmapped,
                first.lo.saturating_sub(1000),
                first.hi + 1000,
            )
            .map(|r| self.fragment(r)),
        );
        reads
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn keep_normal_capacity_and_release_an_exceptional_peak() {
        let mut buf = Vec::<u32>::with_capacity(1024);
        buf.extend(0..700);
        reuse(&mut buf, 800);
        assert!(buf.is_empty());
        assert_eq!(buf.capacity(), 1024);
        buf.extend(0..100);
        reuse(&mut buf, 32);
        assert!(buf.is_empty());
        assert!(buf.capacity() >= 32 && buf.capacity() < 1024);
    }
}
