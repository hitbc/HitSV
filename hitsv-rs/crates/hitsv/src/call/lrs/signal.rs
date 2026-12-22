//! Long-read signal collection and the two-stage HitSV region clustering.
mod asm;
mod scan;
mod sequence;
use crate::cli::Call;
use crate::dense::DenseWindow;
use anyhow::{Context, Result};
use rust_htslib::bam::{self, Read, record::Cigar};
use scan::{Outcome, scan};
use sequence::Sequence;
use std::ops::Range;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Signal {
    pub start: usize,
    pub end: usize,
    pub support: usize,
    pub replacement: bool,
}

impl Signal {
    pub fn new(start: usize, end: usize, replacement: bool) -> Self {
        Self {
            start,
            end,
            support: 1,
            replacement,
        }
    }
    fn nearby(self, b: Self) -> bool {
        self.start.abs_diff(b.start) < 300
            || self.end.abs_diff(b.end) < 300
            || self.start.abs_diff(b.end) < 300
            || self.end.abs_diff(b.start) < 300
            || (self.start <= b.start && self.end >= b.end)
    }
}

fn collapse(
    mut v: Vec<Signal>,
    accept: impl Fn(Signal, Signal) -> bool,
    min: usize,
) -> Vec<Signal> {
    v.sort_by_key(|v| v.start);
    let mut n = 0;
    for i in 0..v.len() {
        let b = v[i];
        if n != 0 && accept(v[n - 1], b) {
            let a = &mut v[n - 1];
            a.end = a.end.max(b.end);
            a.support += b.support;
        } else {
            v[n] = b;
            n += 1;
        }
    }
    v.truncate(n);
    v.retain(|a| a.support >= min);
    v
}

#[derive(Default)]
struct Signals {
    large: Vec<Signal>,
    small: Vec<Signal>,
    dense: DenseWindow,
}

impl Signals {
    /// Several independent clusters from one read can seed assembly, even
    /// when -v 0 suppresses small-variant records in the final output.
    fn small_event(&mut self, pos: usize, len: usize) {
        if let Some((first, last)) = self.dense.push(pos, len) {
            self.small.push(Signal::new(first, last, true));
        }
    }
    fn cluster(self, depth: f32) -> Vec<Signal> {
        let min = ((depth * 0.1) as usize).max(1);
        let small = collapse(
            self.small,
            |a, b| a.start.abs_diff(b.start) < 20 && a.end.abs_diff(b.end) < 20,
            min.max(2),
        );
        let mut all = collapse(self.large, Signal::nearby, min);
        all.extend(small);
        collapse(all, |a, b| a.end + 1200 >= b.start, 1)
    }
}

pub struct AlignedRead {
    start: usize,
    end: usize,
    seq: Sequence,
    cigar: crate::io::CigarRuns<Box<[u32]>>,
    left: usize,
    right: usize,
    supplementary: bool,
    primary_vote: bool,
    mapq: u8,
    split_name: Option<Vec<u8>>,
    other_mappings: Vec<(Vec<u8>, i64)>,
    reverse: bool,
}

#[derive(Clone, Debug)]
pub struct Fragment {
    pub mapq: u8,
    pub seq: Vec<u8>,
    pub full_left: bool,
    pub full_right: bool,
    pub clip_left: usize,
    pub clip_right: usize,
}

/// A Hybrid segment serves both local assembly and the short-read VNTR
/// graph. Its long-read fragments have different clipping and length rules.
#[derive(Clone, Copy, PartialEq, Eq)]
enum FragmentUse {
    Local,
    Vntr,
}

impl FragmentUse {
    fn accepts(self, supplementary: bool, mapq: u8, (left, right): (usize, usize)) -> bool {
        (!supplementary || mapq >= 20) && (self == Self::Vntr || left <= 200 || right <= 200)
    }
}

impl AlignedRead {
    /// Project a reference interval onto the read. The count-only path
    /// for hybrid support uses exactly the same clipping decisions as
    /// the assembler, without ever allocating the extracted bases.
    fn visit(
        &self,
        region: &Range<usize>,
        usage: FragmentUse,
        mut add: impl FnMut(Range<usize>),
    ) -> bool {
        if self.start > region.end
            || self.end < region.start
            || !usage.accepts(self.supplementary, self.mapq, (self.left, self.right))
        {
            return false;
        }
        let (mut q, mut t) = (0, self.start);
        for op in self.cigar.iter() {
            let n = op.len() as usize;
            match op {
                Cigar::Ins(_) | Cigar::SoftClip(_) => {
                    let take = if matches!(op, Cigar::Ins(_)) {
                        region.contains(&t)
                    } else {
                        region.start <= t
                            && t <= region.end
                            && (n < 100_000 || usage == FragmentUse::Vntr)
                    };
                    if take {
                        add(q..q + n);
                    }
                    q += n;
                }
                Cigar::Match(_) | Cigar::Equal(_) | Cigar::Diff(_) => {
                    let lo = region.start.saturating_sub(t).min(n);
                    let hi = region.end.saturating_sub(t).min(n);
                    add(q + lo..q + hi);
                    q += n;
                    t += n;
                }
                Cigar::Del(_) | Cigar::RefSkip(_) => t += n,
                Cigar::HardClip(_) | Cigar::Pad(_) => {}
            }
            if t > region.end {
                break;
            }
        }
        true
    }

    fn covered(&self, region: &Range<usize>) -> usize {
        let mut len = 0;
        self.visit(region, FragmentUse::Local, |part| len += part.len());
        len
    }

    fn fragment(&self, region: &Range<usize>, usage: FragmentUse) -> Option<Fragment> {
        let mut seq = Vec::new();
        let eligible = self.visit(region, usage, |part| {
            if !part.is_empty() {
                if seq.capacity() == 0 {
                    seq.reserve(region.len().min(self.seq.len()));
                }
                self.seq.append(part, &mut seq);
            }
        });
        let min_len = match usage {
            FragmentUse::Local => 800.min(region.len()),
            FragmentUse::Vntr => 100,
        };
        if !eligible || seq.len() < min_len {
            return None;
        }
        Some(Fragment {
            seq,
            mapq: self.mapq,
            full_left: self.start <= region.start,
            full_right: self.end >= region.end,
            clip_left: self.left,
            clip_right: self.right,
        })
    }
}

pub struct Segment {
    pub depth: f32,
    pub signals: Vec<Signal>,
    reads: Vec<AlignedRead>,
    prefix_end: Vec<usize>,
}

/// Insertions belong to their right-hand coordinate. Deletions and
/// reference skips contribute only the bases inside the half-open span.
fn gap_bases(mut pos: usize, ops: impl Iterator<Item = Cigar>, span: &Range<usize>) -> usize {
    let mut bases = 0;
    for op in ops {
        if pos >= span.end {
            break;
        }
        let n = op.len() as usize;
        match op {
            Cigar::Ins(_) if span.contains(&pos) => bases += n,
            Cigar::Del(_) | Cigar::RefSkip(_) => {
                bases += span.end.min(pos + n).saturating_sub(pos.max(span.start));
                pos += n;
            }
            Cigar::Match(_) | Cigar::Equal(_) | Cigar::Diff(_) => pos += n,
            _ => {}
        }
    }
    bases
}

impl Segment {
    /// Conservative evidence for a reference-spanning long read, using the
    /// extracted query length even if the alignment contains deletions.
    pub fn spanning(&self, bp: usize) -> usize {
        let range = bp.saturating_sub(500)..bp + 500;
        let lo = self.prefix_end.partition_point(|&end| end < range.start);
        self.reads[lo..]
            .iter()
            .take_while(|r| r.start <= range.end)
            .filter(|r| r.covered(&range) > 950)
            .count()
    }

    fn primary(&self, region: Range<usize>) -> impl Iterator<Item = &AlignedRead> {
        let lo = self.prefix_end.partition_point(|&end| end < region.end);
        self.reads[lo..]
            .iter()
            .take_while(move |r| r.start <= region.start)
            .filter(move |r| r.primary_vote && r.end >= region.end)
    }

    pub(super) fn spanning_primary(
        &self,
        region: Range<usize>,
    ) -> impl Iterator<Item = (usize, bool, std::borrow::Cow<'_, [u8]>)> {
        self.primary(region)
            .map(|r| (r.start, r.reverse, r.seq.whole()))
    }

    /// A primary read must align across the entire interval. Summing
    /// absolute gap sizes prevents compensating insertions and deletions
    /// from looking like a continuous reference alignment.
    pub(super) fn primary_gaps(
        &self,
        region: Range<usize>,
    ) -> impl Iterator<Item = (usize, bool, usize)> {
        self.primary(region.clone()).map(move |r| {
            let gaps = gap_bases(r.start, r.cigar.iter(), &region);
            (r.start, r.reverse, gaps)
        })
    }

    pub fn local_fragments(&self, window: &Range<usize>, limit: usize) -> Vec<Fragment> {
        self.fragments(window, FragmentUse::Local, limit)
    }

    pub fn vntr_fragments(&self, window: &Range<usize>, limit: usize) -> Vec<Fragment> {
        self.fragments(window, FragmentUse::Vntr, limit)
    }

    fn fragments(&self, window: &Range<usize>, usage: FragmentUse, limit: usize) -> Vec<Fragment> {
        let lo = self.prefix_end.partition_point(|&end| end < window.start);
        self.reads[lo..]
            .iter()
            .take_while(|r| r.start <= window.end)
            .filter_map(|r| r.fragment(window, usage))
            .take(limit + 1)
            .collect()
    }

    /// Scan one interval, discarding partial signals from rejected reads.
    /// Primary sequence lengths estimate depth. Long supplementary pieces
    /// can supply breakpoint evidence without increasing that estimate.
    pub fn load(
        input: &mut bam::IndexedReader,
        tid: u32,
        region: Range<usize>,
        cfg: &Call,
        genome: &[u8],
    ) -> Result<Self> {
        input.fetch((tid, region.start as i64, region.end as i64))?;
        let mut rec = bam::Record::new();
        let mut signals = Signals::default();
        let mut scratch = Vec::new();
        let mut reads = Vec::new();
        let mut prefix_end = Vec::new();
        let mut signals_only = 0usize;
        let (mut n, mut len, mut right) = (0usize, 0usize, 0);
        while let Some(next) = input.read(&mut rec) {
            next.context("decoding long-read record")?;
            if rec.is_unmapped()
                || rec.is_secondary()
                || rec.mapq() < 1
                || rec.seq_len() == 0
                || (rec.is_supplementary() && rec.seq_len() < 1200)
            {
                continue;
            }
            let prior = (signals.large.len(), signals.small.len());
            let r = match scan(&rec, cfg, genome, &mut signals, &mut scratch)
                .with_context(|| format!("long read at {}:{}", rec.tid(), rec.pos()))?
            {
                Outcome::Rejected => {
                    signals.large.truncate(prior.0);
                    signals.small.truncate(prior.1);
                    continue;
                }
                Outcome::SignalsOnly => {
                    signals_only += 1;
                    continue;
                }
                Outcome::Retain(read) => read,
            };
            if !r.supplementary {
                len += r.seq.len();
                n += 1;
            }
            right = right.max(r.end);
            prefix_end.push(right);
            reads.push(r);
        }
        let depth = len as f32 / (region.len() as f32 + len as f32 / n.max(1) as f32);
        let signals = signals.cluster(depth);
        tracing::debug!(
            primary = n,
            reads = reads.len() + signals_only,
            signals_only,
            depth,
            clusters = signals.len(),
            "long-read signals"
        );
        Ok(Self {
            depth,
            signals,
            reads,
            prefix_end,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    /// Supplementary reads still vote for a signal before the cache filter.
    /// Cover both clip/MAPQ boundaries and a failure after a large insertion.
    #[test]
    fn signal_only_supplementaries_preserve_votes_depth_and_scaffolds() -> Result<()> {
        use crate::cli::{Cli, Command, Platform};
        use bam::record::CigarString;
        use clap::Parser;
        let Command::Call(mut cfg) = Cli::try_parse_from([
            "hitsv",
            "call",
            "-r",
            "ref",
            "-l",
            "bam",
            "-p",
            "ERR_PRONE",
            "-m",
            "20",
        ])?
        .command
        else {
            unreachable!()
        };
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("supplementary.bam");
        let mut header = bam::Header::new();
        header.push_record(
            bam::header::HeaderRecord::new(b"SQ")
                .push_tag(b"SN", "ref")
                .push_tag(b"LN", 1600),
        );
        {
            let mut writer = bam::Writer::from_path(&path, &header, bam::Format::Bam)?;
            for (flags, mapq, clip, base) in [
                (0x800, 19, 0, b'A'),
                (0x800, 20, 0, b'A'),
                (0x800, 60, 200, b'A'),
                (0x800, 60, 201, b'A'),
                (0, 60, 201, b'A'),
                (0x800, 19, 0, b'C'),
            ] {
                let mut ops = vec![Cigar::Match(50), Cigar::Ins(50), Cigar::Match(1150)];
                if clip != 0 {
                    ops.insert(0, Cigar::SoftClip(clip));
                    ops.push(Cigar::SoftClip(clip));
                }
                let length = 1250 + 2 * clip as usize;
                let mut r = bam::Record::new();
                r.set(
                    b"read",
                    Some(&CigarString(ops)),
                    &vec![base; length],
                    &vec![30; length],
                );
                r.set_flags(flags);
                r.set_mapq(mapq);
                r.set_tid(0);
                r.set_pos(0);
                writer.write(&r)?;
            }
        }
        bam::index::build(&path, None, bam::index::Type::Bai, 1)?;
        let mut input = bam::IndexedReader::from_path(&path)?;
        for platform in [Platform::ErrorProne, Platform::Ont, Platform::Hifi] {
            cfg.platform = platform;
            let seg = Segment::load(&mut input, 0, 0..1600, &cfg, &[b'A'; 1600])?;
            assert_eq!(seg.signals.len(), 1);
            assert_eq!(seg.signals[0].support, 5);
            assert_eq!(seg.depth, 1652.0 / (1600.0 + 1652.0));
            assert_eq!(seg.reads.len(), 3);
            assert_eq!(seg.prefix_end, [1200; 3]);
            assert_eq!(seg.local_fragments(&(0..1200), 100).len(), 2);
            assert_eq!(seg.spanning(600), 2);
            assert_eq!(seg.primary(100..1100).count(), 1);

            // Hybrid VNTR assembly also visits both long double-clipped
            // alignments. They cannot vote for local reference support.
            cfg.srs = Some("short.bam".into());
            let hybrid = Segment::load(&mut input, 0, 0..1600, &cfg, &[b'A'; 1600])?;
            assert_eq!(hybrid.depth, seg.depth);
            assert_eq!(hybrid.signals[0].support, seg.signals[0].support);
            assert_eq!(hybrid.spanning(600), seg.spanning(600));
            assert_eq!(hybrid.local_fragments(&(0..1200), 100).len(), 2);
            let repeats = hybrid.vntr_fragments(&(0..1200), 100);
            let lengths: Vec<_> = repeats.iter().map(|f| f.seq.len()).collect();
            assert_eq!(lengths, [1250, 1650, 1652, 1652]);
            cfg.srs = None;
        }
        cfg.platform = Platform::Assembly;
        let seg = Segment::load(&mut input, 0, 0..1600, &cfg, &[b'A'; 1600])?;
        assert_eq!(seg.reads.len(), 6);
        assert_eq!(seg.signals[0].support, 6);
        Ok(())
    }

    #[test]
    fn clustering_respects_both_distance_tests_and_support() {
        let mut s = Signals::default();
        for (a, b) in [(500, 550), (501, 554), (4000, 4060)] {
            s.small.push(Signal::new(a, b, true))
        }
        for (a, b) in [(1754, 1900), (1800, 1905), (7000, 7030)] {
            s.large.push(Signal::new(a, b, false))
        }
        let v = s.cluster(20.);
        assert_eq!(v.len(), 1);
        assert_eq!((v[0].start, v[0].end, v[0].support), (500, 1905, 4));
    }
    #[test]
    fn absolute_gaps_count_only_the_spanned_interval() {
        use Cigar::*;
        let ops = [
            SoftClip(4),
            Equal(15),
            Ins(35),
            Del(35),
            Diff(1),
            Match(49),
            Ins(100),
            RefSkip(20),
            HardClip(3),
        ];
        let gaps = |span| gap_bases(100, ops.into_iter(), &span);
        assert_eq!(gaps(100..115), 0);
        assert_eq!(gaps(115..150), 70);
        assert_eq!(gaps(130..200), 20);
        assert_eq!(gaps(200..210), 110);
        assert_eq!(gaps(210..220), 10);
    }

    #[test]
    fn small_signals_reset_and_expire() {
        let mut signals = Signals::default();
        for p in [1, 2, 250, 252, 254] {
            signals.small_event(p, 12);
        }
        assert_eq!(signals.small, vec![Signal::new(250, 254, true)]);
    }
}
