//! Remote mates used by the short-read insertion assembler. With -L the
//! read alignment and mate coordinates have been exchanged at extraction.
//! Without it, group reciprocal queries by remote chromosome and position.
use super::super::input::Targets;
use super::{
    reads::{self, Fragment, Segment},
    signal::{Kind, Span},
};
use crate::{dna, io};
use anyhow::{Context, Result};
use rust_htslib::bam::{self, Read};
use rustc_hash::FxHashSet;
use std::ops::Range;

#[derive(Debug, Clone, Copy)]
pub(super) struct Remote {
    pub tid: u32,
    pub start: usize,
    pub reversed: bool,
}

#[derive(Default)]
pub(super) struct Mates(Vec<(usize, Fragment)>);
type Key = (u32, usize, usize);

fn local_bounds(mut a: Span, b: Span) -> Range<usize> {
    if a.overlaps(b) {
        a.merge(b);
    }
    a.lo.saturating_sub(1000)..a.hi + 1001
}

/// Decode in the read's original orientation before mask and reverse
/// complement. A normal SEQ needs zero reference lookups. If BAM uses '='
/// keep at most one read-sized slice and refill it beyond long gaps.
fn mate_bases(
    read: &bam::Record,
    tid: u32,
    start: usize,
    reference: &Targets,
    packed: &mut Vec<u8>,
) -> Result<Vec<u8>> {
    let mut origin = start;
    let mut window = Vec::new();
    let seq = io::resolve_at(read, start as i64, packed, |pos| {
        let pos = pos as usize;
        if pos - origin >= window.len() {
            let (name, len) = reference
                .short_target(tid)
                .context("missing remote mate target")?;
            let end = (pos + read.seq_len()).min(len);
            if pos >= end {
                return Ok(None);
            }
            window = reference.fetch(name, pos..end)?;
            origin = pos;
        }
        Ok(window.get(pos - origin).copied())
    })?;
    Ok(dna::decode_bam(seq))
}

/// A -L file has one local query with swapped positions. Indexed
/// queries of the original file are split by remote alignment start.
/// HTSlib fetches any overlapping record, so a read spanning two
/// queries belongs only to the one containing its start.
#[derive(Clone, Copy)]
enum Source {
    Swapped,
    Direct { first: i64, last: i64 },
}

impl Source {
    fn limit(self) -> usize {
        match self {
            Self::Swapped => usize::MAX,
            Self::Direct { .. } => 3000,
        }
    }

    fn key(self, rec: &bam::Record, tid: u32) -> Option<Key> {
        let (local, anchor, t, p) = match self {
            Self::Swapped => (rec.tid(), rec.pos(), rec.mtid(), rec.mpos()),
            Self::Direct { first, last } if (first..=last).contains(&rec.pos()) => {
                (rec.mtid(), rec.mpos(), rec.tid(), rec.pos())
            }
            Self::Direct { .. } => return None,
        };
        (local == tid as i32 && t >= 0 && p >= 0 && anchor >= 0).then_some((
            t as u32,
            p as usize,
            anchor as usize,
        ))
    }
}

impl Mates {
    /// Gather mate coordinates for candidate read pairs once per segment.
    /// The swapped index takes one local query. Direct queries batch starts
    /// on each remote chromosome in windows up to 20 kb across.
    pub fn load(
        seg: &Segment,
        primary: &mut bam::IndexedReader,
        swapped: Option<&mut bam::IndexedReader>,
        reference: &Targets,
        read_len: usize,
    ) -> Result<Self> {
        let mut indexes = FxHashSet::<Key>::default();
        for p in &seg.pairs {
            if !matches!(p.kind, Kind::Split | Kind::Del) {
                continue;
            }
            let (a, b) = p.read_starts(read_len);
            let anchors = seg.remote_anchors(local_bounds(a, b));
            if anchors.len() > 1000 || swapped.is_none() && anchors.len() <= 3 {
                continue;
            }
            for &i in anchors {
                let a = seg.read(i);
                if let Some((tid, mpos)) = a.mate() {
                    indexes.insert((tid, mpos, a.pos));
                }
            }
        }
        if indexes.is_empty() {
            return Ok(Self::default());
        }
        let mut result = Self::default();
        let mut queries = 0;
        if let Some(input) = swapped {
            let mut bounds = indexes.iter().map(|x| x.2);
            let first = bounds.next().unwrap();
            let (lo, hi) = bounds.fold((first, first), |(lo, hi), x| (lo.min(x), hi.max(x)));
            input.fetch((seg.tid, lo as i64, (hi + 1) as i64))?;
            result.collect(input, Source::Swapped, &indexes, seg.tid, reference)?;
            queries += 1;
        } else {
            let mut targets: Vec<_> = indexes.iter().map(|&(t, p, _)| (t, p)).collect();
            targets.sort_unstable();
            let mut start = 0;
            while start < targets.len() {
                let (tid, lo) = targets[start];
                let n = targets[start..].partition_point(|&(t, p)| t == tid && p <= lo + 20_000);
                let hi = targets[start + n - 1].1;
                primary.fetch((tid, lo as i64, (hi + 1) as i64))?;
                result.collect(
                    primary,
                    Source::Direct {
                        first: lo as i64,
                        last: hi as i64,
                    },
                    &indexes,
                    seg.tid,
                    reference,
                )?;
                queries += 1;
                start += n;
            }
        }
        result
            .0
            .sort_by_key(|(pos, r)| (*pos, r.remote.map(|m| (m.tid, m.start))));
        tracing::debug!(
            anchors = indexes.len(),
            queries,
            found = result.0.len(),
            "loaded remote mates"
        );
        Ok(result)
    }
    /// Interpret the two possible coordinate orders before looking up
    /// the anchor. The packed bases still describe the remote alignment,
    /// even when the stored POS is local.
    fn collect(
        &mut self,
        input: &mut bam::IndexedReader,
        source: Source,
        keys: &FxHashSet<Key>,
        tid: u32,
        reference: &Targets,
    ) -> Result<()> {
        let mut rec = bam::Record::new();
        let mut packed = Vec::new();
        for _ in 0..source.limit() {
            let Some(r) = input.read(&mut rec) else {
                break;
            };
            r.context("decode remote mate")?;
            if !io::primary(&rec) || rec.is_unmapped() || rec.seq_len() == 0 {
                continue;
            }
            let Some(key @ (t, p, anchor)) = source.key(&rec, tid) else {
                continue;
            };
            if !keys.contains(&key) {
                continue;
            }
            let bases = mate_bases(&rec, t, p, reference, &mut packed)?;
            let mut seq = reads::mask(bases, rec.qual());
            let reversed = rec.is_reverse() == rec.is_mate_reverse();
            if reversed {
                dna::revcomp_in_place(&mut seq);
            }
            let left = io::alignment_summary(&rec)?.left;
            self.0.push((
                anchor,
                Fragment {
                    seq,
                    start: None,
                    remote: Some(Remote {
                        tid: t,
                        start: p.saturating_sub(left),
                        reversed,
                    }),
                },
            ));
        }
        Ok(())
    }
    pub fn extend(&self, reads: &mut Vec<Fragment>, a: Span, b: Span) {
        let range = local_bounds(a, b);
        let begin = self.0.partition_point(|&(p, _)| p < range.start);
        reads.extend(
            self.0[begin..]
                .iter()
                .take_while(|(p, _)| *p < range.end)
                .take(1000)
                .map(|(_, r)| r.clone()),
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use bam::record::{Cigar, CigarString};

    /// The remote windows are disjoint in start coordinates but adjacent
    /// on disk. Both indexed queries actually decode the same 150M read.
    #[test]
    fn overlapping_fetches_count_remote_alignment_once() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("mates.bam");
        let mut header = bam::Header::new();
        for name in ["local", "remote"] {
            header.push_record(
                bam::header::HeaderRecord::new(b"SQ")
                    .push_tag(b"SN", name)
                    .push_tag(b"LN", 50_000),
            );
        }
        let mut r = bam::Record::new();
        r.set(
            b"cross",
            Some(&CigarString(vec![Cigar::Match(150)])),
            &[b'A'; 150],
            &[32; 150],
        );
        r.set_flags(1);
        r.set_tid(1);
        r.set_pos(21_000);
        r.set_mtid(0);
        r.set_mpos(501);
        {
            let mut writer = bam::Writer::from_path(&path, &header, bam::Format::Bam)?;
            writer.write(&r)?;
        }
        bam::index::build(&path, None, bam::index::Type::Bai, 1)?;
        let mut input = bam::IndexedReader::from_path(&path)?;
        let mut accepted = vec![];
        let mut decoded = 0;
        for (first, last) in [(1_000, 21_000), (21_001, 21_010)] {
            input.fetch((1u32, first, last + 1))?;
            for record in input.records() {
                decoded += 1;
                accepted.extend(Source::Direct { first, last }.key(&record?, 0));
            }
        }
        assert_eq!(decoded, 2);
        assert_eq!(accepted, [(1, 21_000, 501)]);
        r.set_tid(0);
        r.set_pos(501);
        r.set_mtid(1);
        r.set_mpos(21_000);
        assert_eq!(Source::Swapped.key(&r, 0), Some(accepted[0]));
        assert_eq!(Source::Swapped.key(&r, 1), None);
        Ok(())
    }
}
