//! Short-read split/alignment and discordant pair signals. Endpoints are
//! inclusive here, matching RefRegion's point and overlap operations.
use crate::stats::Stats;
use rust_htslib::bam::Record;
use std::collections::BTreeMap;

#[derive(Debug, PartialEq, Eq, PartialOrd, Ord, Clone, Copy)]
pub enum Kind {
    Split,
    Repeat,
    Del,
    Dup,
    InvForward,
    InvReverse,
    Tra,
    TraInv,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    Begin,
    End,
    Both,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Span {
    pub tid: u32,
    pub lo: usize,
    pub hi: usize,
}
impl Span {
    fn centered(tid: u32, pos: usize, radius: usize) -> Self {
        Self {
            tid,
            lo: pos.saturating_sub(radius),
            hi: pos + radius,
        }
    }
    pub fn overlaps(self, r: Self) -> bool {
        self.tid == r.tid && self.lo <= r.hi && self.hi >= r.lo
    }
    pub fn merge(&mut self, r: Self) {
        self.lo = self.lo.min(r.lo);
        self.hi = self.hi.max(r.hi);
    }
    pub fn mid(self) -> usize {
        (self.lo + self.hi) / 2
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Pair {
    pub a: Span,
    pub b: Span,
    pub kind: Kind,
    pub side: Side,
    pub support: usize,
    pub score: usize,
}
impl Pair {
    /// Read starts up to a full read length before either breakpoint
    /// can cover it. Use identical bounds for local and remote mates.
    pub(super) fn read_starts(self, read_len: usize) -> (Span, Span) {
        let expand = |s: Span| Span {
            lo: s.lo.saturating_sub(read_len),
            ..s
        };
        (expand(self.a), expand(self.b))
    }

    pub fn repeat(tid: u32, lo: usize, window: usize) -> Self {
        let a = Span {
            tid,
            lo,
            hi: lo + window,
        };
        Self {
            a,
            b: a,
            kind: Kind::Repeat,
            side: Side::Both,
            support: 198,
            score: 198,
        }
    }
    fn merge(&mut self, r: Self) {
        self.a.merge(r.a);
        self.b.merge(r.b);
        if self.side != r.side {
            self.side = Side::Both;
        }
        self.support += r.support;
        self.score += r.score;
    }
}

#[derive(Default)]
pub struct Signals(BTreeMap<Kind, Vec<Pair>>);

impl Signals {
    fn push(&mut self, pair: Pair) {
        self.0.entry(pair.kind).or_default().push(pair);
    }
    pub fn clip(&mut self, tid: u32, pos: usize, right: bool, mapq: u8) {
        let a = if right {
            Span {
                tid,
                lo: pos,
                hi: pos + 10,
            }
        } else {
            Span {
                tid,
                lo: pos.saturating_sub(10),
                hi: pos,
            }
        };
        self.push(Pair {
            a,
            b: a,
            kind: Kind::Split,
            side: if right { Side::Begin } else { Side::End },
            support: 1,
            score: mapq.min(15) as usize,
        });
    }
    pub fn mismatches(&mut self, tid: u32, pos: usize, mapq: u8) {
        let lo = pos - pos % 200;
        let a = Span {
            tid,
            lo,
            hi: lo + 200,
        };
        self.push(Pair {
            a,
            b: a,
            kind: Kind::Split,
            side: Side::Begin,
            support: 1,
            score: mapq.min(3) as usize,
        });
    }
    /// Classify a pair by chromosome, orientation and fragment size. The
    /// insert-size model gives the search interval on each strand. Preserve
    /// the side of origin when ordering both breakpoints for clustering.
    pub fn discordant(&mut self, rec: &Record, middle: usize, stats: &Stats) {
        if rec.is_mate_unmapped() || rec.mtid() < 0 || rec.mpos() < 0 || !rec.is_paired() {
            return;
        }
        let (tid, mtid) = (rec.tid() as u32, rec.mtid() as u32);
        let (pos, mpos) = (rec.pos() as usize, rec.mpos() as usize);
        let (fw, mfw) = (!rec.is_reverse(), !rec.is_mate_reverse());
        let size = rec.insert_size().unsigned_abs() as usize;
        let (kind, begin) = if tid != mtid {
            (if fw != mfw { Kind::Tra } else { Kind::TraInv }, tid < mtid)
        } else if fw == mfw {
            (
                if fw {
                    Kind::InvForward
                } else {
                    Kind::InvReverse
                },
                rec.insert_size() > 0,
            )
        } else if size < 50_000 {
            let normal = if fw { pos <= mpos } else { pos >= mpos };
            if !normal || size < stats.min_insert {
                (Kind::Dup, fw)
            } else if size > stats.max_insert {
                (Kind::Del, fw)
            } else {
                return;
            }
        } else {
            return;
        };
        let width = stats
            .max_insert
            .saturating_sub(2 * stats.analysis_read_length)
            .max(1);
        let span = |tid, pos: usize, fwd: bool, len| {
            let lo = if fwd {
                pos + len
            } else {
                pos.saturating_sub(width)
            };
            Span {
                tid,
                lo,
                hi: lo + width,
            }
        };
        let mut a = span(tid, pos, fw, middle);
        let mut b = span(mtid, mpos, mfw, rec.seq_len());
        if if fw != mfw {
            !fw
        } else {
            (a.tid, a.lo) > (b.tid, b.lo)
        } {
            std::mem::swap(&mut a, &mut b);
        }
        self.push(Pair {
            a,
            b,
            kind,
            side: if begin { Side::Begin } else { Side::End },
            support: 1,
            score: rec.mapq().min(15) as usize,
        });
    }
    pub fn cluster(self, stats: &Stats, depth: f64) -> Vec<Pair> {
        let dr = stats.breakpoint_weights();
        // The split-read kernel is the descending sequence of squared
        // weights. The normalization is sum(i², i=1..10) = 385.
        let sh: [f64; 10] = std::array::from_fn(|i| ((10 - i) * (10 - i)) as f64 / 385.);
        let mut calls = vec![];
        for (kind, raw) in self.0 {
            let split = kind == Kind::Split;
            let weights: &[f64] = if split { &sh } else { &dr };
            let mut peaks = peaks(raw, kind, depth, weights);
            let scale = if split || kind == Kind::Del { 1.0 } else { 1.5 };
            // SV_core.hpp reset_depth applies floors before the
            // event-specific scaling in the second clustering pass.
            let score = ((depth * 0.08).floor().max(2.) * scale) as usize;
            let count = ((depth * 0.1).floor().max(3.) * scale) as usize;
            combine_ends(&mut peaks, score, count);
            if split {
                combine_duplicates(&mut peaks);
            }
            tracing::debug!(?kind, clusters = peaks.len(), "short-read peaks");
            calls.extend(peaks);
        }
        calls
    }
}

/// Estimate a breakpoint by adding the appropriate oriented probability
/// kernel for every overlapping interval. Repeated offsets are counted once.
fn peak(
    span: Span,
    members: &[usize],
    raw: &[Pair],
    first: bool,
    forward: bool,
    weights: &[f64],
) -> (usize, f64) {
    let mut freq = vec![0usize; span.hi - span.lo + 2];
    for &i in members {
        let x = if first { raw[i].a } else { raw[i].b };
        let offset = if forward { x.lo } else { x.hi };
        freq[offset - span.lo] += 1;
    }
    let mut scores = vec![0.; freq.len()];
    for (i, &n) in freq.iter().enumerate() {
        if n == 0 {
            continue;
        }
        if forward {
            for (v, w) in scores[i..].iter_mut().zip(weights) {
                *v += *w * n as f64;
            }
        } else {
            for (v, w) in scores[..=i].iter_mut().rev().zip(weights) {
                *v += *w * n as f64;
            }
        }
    }
    let idx = (1..scores.len()).fold(0, |best, i| if scores[i] > scores[best] { i } else { best });
    (span.lo + idx, scores[idx])
}

/// Group observations with overlapping endpoint intervals on the same
/// side. Score each end using the supplied weights. Release observations
/// outside the accepted peak so another seed can recruit them.
fn peaks(mut raw: Vec<Pair>, kind: Kind, depth: f64, weights: &[f64]) -> Vec<Pair> {
    // SV_core.hpp reset_depth clamps step-one support to [16, 29].
    let required = (depth * 0.4).clamp(16., 29.) as usize;
    let reach = if kind == Kind::Split {
        8
    } else {
        weights.len()
    };
    let threshold = 2. * weights.iter().copied().fold(0., f64::max);
    let mut used = vec![false; raw.len()];
    let mut members = Vec::new();
    let mut peaks = Vec::new();
    raw.sort_by_key(|p| (p.a.tid, p.a.lo));
    for (i, seed) in raw.iter().enumerate() {
        if used[i] {
            continue;
        }
        members.clear();
        let (mut a, mut b) = (seed.a, seed.b);
        let mut sum = 0;
        for j in i..raw.len() {
            let p = raw[j];
            if !a.overlaps(p.a) {
                break;
            }
            if used[j] || p.side != seed.side || !b.overlaps(p.b) {
                continue;
            }
            used[j] = true;
            members.push(j);
            a.merge(p.a);
            b.merge(p.b);
            sum += p.score;
        }
        if members.len() < 3 || sum <= required || a.hi - a.lo >= 5000 || b.hi - b.lo >= 5000 {
            continue;
        }
        let (pos1, s1) = peak(a, &members, &raw, true, kind != Kind::InvReverse, weights);
        let (pos2, s2) = peak(b, &members, &raw, false, kind == Kind::InvForward, weights);
        if s1.max(s2) < threshold {
            continue;
        }
        let mut support = 0;
        for &j in &members {
            let left = raw[j].a.lo <= pos1 && pos1 - raw[j].a.lo <= reach;
            let right = raw[j].b.hi >= pos2 && raw[j].b.hi - pos2 <= reach;
            let accept = if kind != Kind::Split {
                left && right
            } else if seed.side == Side::Begin {
                left
            } else {
                right
            };
            if accept {
                support += 1
            } else {
                used[j] = false;
            }
        }
        let score = (s1.max(s2) * 2. / threshold) as usize;
        if score >= 2 {
            peaks.push(Pair {
                a: Span::centered(a.tid, pos1, 200),
                b: Span::centered(b.tid, pos2, 200),
                kind,
                side: seed.side,
                support,
                score,
            });
        }
    }
    peaks
}

fn combine_ends(v: &mut Vec<Pair>, min_score: usize, min_reads: usize) {
    v.sort_by_key(|p| (p.a.tid, p.a.lo));
    let mut used = vec![false; v.len()];
    let mut n = 0;
    for i in 0..v.len() {
        if used[i] {
            continue;
        }
        let mut p = v[i];
        for j in i + 1..v.len() {
            if !p.a.overlaps(v[j].a) {
                break;
            }
            if used[j] || p.side == v[j].side || !p.b.overlaps(v[j].b) {
                continue;
            }
            p.merge(v[j]);
            used[j] = true;
            break;
        }
        let scale = if p.side == Side::Both { 1 } else { 2 };
        if p.score >= scale * min_score && p.support >= scale * min_reads {
            v[n] = p;
            n += 1;
        }
    }
    v.truncate(n);
}

pub fn combine_duplicates(v: &mut Vec<Pair>) {
    v.sort_by_key(|p| (p.a.tid, p.a.lo));
    let mut used = vec![false; v.len()];
    let mut n = 0;
    for i in 0..v.len() {
        if used[i] {
            continue;
        }
        let mut p = v[i];
        for j in i + 1..v.len() {
            if !p.a.overlaps(v[j].a) {
                break;
            }
            if used[j] || !p.b.overlaps(v[j].b) {
                continue;
            }
            p.merge(v[j]);
            used[j] = true;
        }
        v[n] = p;
        n += 1;
    }
    v.truncate(n);
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn paired_split_peaks_and_read_thresholds() {
        let mut s = Signals::default();
        for _ in 0..3 {
            s.clip(0, 1500, true, 60);
            s.clip(0, 1503, false, 60);
        }
        let weights: Vec<_> = (1..=10).rev().map(|i| (i * i) as f64 / 385.).collect();
        let mut p = peaks(
            s.0.remove(&Kind::Split).unwrap(),
            Kind::Split,
            30.,
            &weights,
        );
        assert_eq!(p.len(), 2);
        combine_ends(&mut p, 2, 3);
        assert_eq!(p.len(), 1);
        assert_eq!(p[0].support, 6);
        assert_eq!(p[0].side, Side::Both);
    }
}
