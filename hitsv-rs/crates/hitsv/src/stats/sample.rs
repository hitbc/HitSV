//! Streaming library estimates. Keep one sequence cursor per contig, not
//! the alignments already visited. New fetches never pair across regions.
use super::{Distribution, Signature, converged};
use crate::io::{indexed, primary, sequential};
use anyhow::{Context, Result, ensure};
use rust_htslib::bam::{Read, Record};
use std::{collections::HashSet, path::Path};

const BATCH: usize = 1_000;
const CHECK_INTERVAL: usize = 100_000;
const MAX_OBSERVATIONS: usize = 5_000_000;

/// StatsTracker counts all qualifying pair orientations in the denominator
/// but only inward-facing fragments contribute insert-size observations.
#[derive(Default)]
struct Sampler {
    distribution: Distribution,
    lengths: Vec<usize>,
    batch_pairs: usize,
    accepted_pairs: usize,
    previous: Option<Signature>,
}

#[derive(Debug, PartialEq, Eq)]
enum Step {
    Read,
    SkipRegion,
    NextContig,
    Finished,
}

impl Sampler {
    fn flush(&mut self) -> bool {
        let accepted = self.distribution.accept(&self.lengths);
        if accepted {
            self.accepted_pairs += self.batch_pairs;
        }
        self.lengths.clear();
        self.batch_pairs = 0;
        accepted
    }

    fn add(&mut self, size: usize) -> Step {
        self.batch_pairs += 1;
        if size == 0 {
            return Step::Read;
        }
        self.lengths.push(size);
        if self.lengths.len() < BATCH {
            return Step::Read;
        }
        if !self.flush() {
            return Step::SkipRegion;
        }
        let n = self.distribution.total;
        if !n.is_multiple_of(CHECK_INTERVAL) {
            return Step::Read;
        }
        let probe = self.distribution.signature();
        if self
            .previous
            .as_ref()
            .is_some_and(|old| converged(old, &probe))
            || n > MAX_OBSERVATIONS
        {
            return Step::Finished;
        }
        self.previous = Some(probe);
        Step::NextContig
    }
}

pub(super) struct Library {
    pub distribution: Distribution,
    pub high_confidence: usize,
    pub depth: f64,
}

/// Begin one fifth of the way into each target. Cycle through contigs
/// until the quantile and CDF checks converge or the input is exhausted.
/// A failed 1,000-fragment batch advances the cursor by one percent.
/// Very small libraries fall back to depth over the spans actually seen.
pub(super) fn fragments(reference: &Path, bam: &Path) -> Result<Library> {
    let mut reads = indexed(bam, reference)?;
    let mut spans = (0..reads.header().target_count())
        .map(|tid| {
            let len = reads.header().target_len(tid).unwrap_or_default() as i64;
            (tid, len, len / 5 + 1)
        })
        .collect::<Vec<_>>();
    let mut sampler = Sampler {
        lengths: Vec::with_capacity(BATCH),
        ..Default::default()
    };
    let mut pairs = Pairs::default();
    let mut depths = vec![];
    let mut total_bases = 0;
    let mut total_width = 0;
    let mut record = Record::new();
    'round: loop {
        let mut active = false;
        for &mut (tid, length, ref mut next) in &mut spans {
            if *next >= length {
                continue;
            }
            active = true;
            let start = *next;
            *next = length;
            reads.fetch((tid, start, length))?;
            pairs.reset();
            let mut bases = 0u64;
            let mut last = start;
            while let Some(result) = reads.read(&mut record) {
                result.with_context(|| format!("sample {} at reference #{tid}", bam.display()))?;
                let pos = record.pos();
                if pos < start || !primary(&record) {
                    continue;
                }
                last = pos;
                bases += record.seq_len() as u64;
                let Some(size) = pairs.sample(&record) else {
                    continue;
                };
                match sampler.add(size) {
                    Step::Read => continue,
                    Step::SkipRegion => *next = pos + (length / 100).max(1) + 1,
                    step => {
                        depths.push(bases as f64 / (pos - start).max(1) as f64);
                        if step == Step::Finished {
                            break 'round;
                        }
                        *next = pos + 1;
                    }
                }
                break;
            }
            total_bases += bases;
            total_width += last - start + 1;
        }
        if !active {
            break;
        }
    }
    sampler.flush();
    ensure!(
        sampler.distribution.total > 0,
        "no reliable inward-facing read pairs in {}. Check the input or supply -T",
        bam.display()
    );
    if sampler.distribution.total < 100 {
        tracing::warn!(
            pairs = sampler.distribution.total,
            "limited observations for insert-size statistics"
        );
    }
    let depth = if depths.is_empty() {
        total_bases as f64 / total_width.max(1) as f64
    } else {
        depths.iter().sum::<f64>() / depths.len() as f64
    };
    Ok(Library {
        distribution: sampler.distribution,
        high_confidence: sampler.accepted_pairs,
        depth,
    })
}

/// As in bam_stat.hpp, favor a read length with strictly over 60 percent
/// support, otherwise use the integer part of the mean. Count all retained
/// records in the mean, including observations past the mode.
pub(super) fn read_lengths(reference: &Path, bam: &Path) -> Result<(usize, f64)> {
    let mut reads = sequential(bam, reference)?;
    let mut hist = [0usize; 1000];
    let mut count = 0;
    let mut record = Record::new();
    while let Some(result) = reads.read(&mut record) {
        result?;
        if !primary(&record) || !(1..hist.len()).contains(&record.seq_len()) {
            continue;
        }
        hist[record.seq_len()] += 1;
        count += 1;
        if count >= 100_000 {
            break;
        }
    }
    ensure!(count != 0, "no usable short reads in {}", bam.display());
    let mean = hist.iter().enumerate().map(|(n, c)| n * c).sum::<usize>() as f64 / count as f64;
    Ok((
        hist.iter()
            .position(|&n| n * 5 > count * 3)
            .unwrap_or(mean as usize),
        mean,
    ))
}

#[derive(Default)]
struct Pairs {
    names: HashSet<Vec<u8>>,
    last: Option<i64>,
}

impl Pairs {
    fn reset(&mut self) {
        self.names.clear();
        self.last = None;
    }
    /// Some(0) counts an accepted pair of another orientation.
    fn sample(&mut self, r: &Record) -> Option<usize> {
        if !r.is_paired()
            || r.is_unmapped()
            || r.is_mate_unmapped()
            || r.is_quality_check_failed()
            || r.tid() != r.mtid()
            || r.mapq() == 0
            || r.insert_size() == 0
            || r.aux(b"SA").is_ok()
        {
            return None;
        }
        let mut skip = 0;
        let mut matched = false;
        let ops = r.raw_cigar();
        for i in 0..ops.len() {
            let op = ops[if r.is_reverse() { ops.len() - i - 1 } else { i }];
            match op & 15 {
                0 | 7 | 8 => matched = true,
                3 if skip == 0 => skip = (op >> 4) as usize,
                4 if i + 1 == ops.len() => (),
                _ => return None,
            }
        }
        if !matched {
            return None;
        }
        if r.pos() >= r.mpos() {
            if self.names.remove(r.qname()) {
                if !(r.is_reverse() && !r.is_mate_reverse()
                    || (r.pos() == r.mpos() && r.is_reverse() != r.is_mate_reverse()))
                {
                    return Some(0);
                }
                let mut size = (r.insert_size().unsigned_abs() as usize).checked_sub(skip)?;
                let mut scale = 1;
                while size > 1000 {
                    size /= 10;
                    scale *= 10;
                }
                return Some(size * scale);
            }
            if r.pos() > r.mpos() {
                return None;
            }
        }
        if self.last == Some(r.pos()) || skip > 0 {
            return None;
        }
        self.last = Some(r.pos());
        if self.names.len() > 100_000 {
            self.names.clear();
        }
        self.names.insert(r.qname().to_owned());
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn abnormal_batches_do_not_contribute_even_to_the_denominator() {
        let mut s = Sampler::default();
        for _ in 0..7 {
            assert_eq!(s.add(0), Step::Read);
        }
        for _ in 0..990 {
            assert_eq!(s.add(310), Step::Read);
        }
        for _ in 0..9 {
            assert_eq!(s.add(5000), Step::Read);
        }
        assert_eq!(s.add(5000), Step::SkipRegion);
        assert_eq!((s.accepted_pairs, s.distribution.total), (0, 0));
        for _ in 0..3 {
            s.add(0);
        }
        for _ in 0..991 {
            s.add(310);
        }
        for _ in 0..9 {
            assert_eq!(s.add(5000), Step::Read);
        }
        assert_eq!((s.accepted_pairs, s.distribution.total), (1003, 1000));
        s.add(0);
        s.add(311);
        assert!(s.flush());
        assert_eq!((s.accepted_pairs, s.distribution.total), (1005, 1001));
    }

    #[test]
    fn convergence_requires_two_complete_consistent_slices() {
        let mut s = Sampler::default();
        let mut slice = |size| {
            for _ in 1..CHECK_INTERVAL {
                assert_eq!(s.add(size), Step::Read);
            }
            s.add(size)
        };
        assert_eq!(slice(400), Step::NextContig);
        assert_eq!(slice(401), Step::NextContig);
        assert_eq!(slice(401), Step::NextContig);
        assert_eq!(slice(400), Step::NextContig);
        // Independent fresh tracker with an unchanged empirical distribution.
        let mut stable = Sampler::default();
        for _ in 0..CHECK_INTERVAL * 2 - 1 {
            stable.add(300);
        }
        assert_eq!(stable.add(300), Step::Finished);
    }
}
