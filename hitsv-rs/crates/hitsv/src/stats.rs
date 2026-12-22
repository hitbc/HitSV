//! Paired-end insert-size statistics, compatible with -T and srs_bam_stat.
mod sample;
use crate::io::reader;
use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};
use std::{collections::BTreeMap, path::Path};

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Stats {
    #[serde(rename = "minInsertLen")]
    pub min_insert: usize,
    #[serde(rename = "middleInsertLen")]
    pub median_insert: usize,
    #[serde(rename = "maxInsertLen")]
    pub max_insert: usize,
    /// Probability by fragment length over [min_insert, max_insert).
    /// The mass can be below one after excluding tails and other orientations.
    pub isize_distribution: Vec<f64>,
    /// Representative read length used to translate ends to breakpoint spans.
    pub analysis_read_length: usize,
    pub ave_read_len: f64,
    /// Expected mapped bases per reference base, used by coverage filters.
    pub ave_read_depth: f64,
}

impl Stats {
    pub fn load(path: &Path) -> Result<Self> {
        let s: Self = serde_json::from_reader(reader(path)?)
            .with_context(|| format!("parse BAM statistics {}", path.display()))?;
        s.validate()
            .with_context(|| format!("check BAM statistics {}", path.display()))?;
        Ok(s)
    }
    fn validate(&self) -> Result<()> {
        ensure!(
            self.min_insert <= self.median_insert
                && self.median_insert <= self.max_insert
                && self.max_insert - self.min_insert == self.isize_distribution.len(),
            "inconsistent fragment length bounds in short-read statistics"
        );
        // -T is external data. Bound signed BAM widths and the per-bin
        // depth before integer conversion and span / coverage arithmetic.
        ensure!(
            self.max_insert <= i32::MAX as usize
                && (1..=i32::MAX as usize).contains(&self.analysis_read_length)
                && self.ave_read_depth <= u32::MAX as f64
                && self.ave_read_len <= i32::MAX as f64
                && self.ave_read_depth.is_finite()
                && self.ave_read_depth >= 0.
                && self.ave_read_len.is_finite()
                && self.ave_read_len > 0.
                && self
                    .isize_distribution
                    .iter()
                    .all(|v| v.is_finite() && (0.0..=1.0).contains(v)),
            "invalid short-read statistics"
        );
        Ok(())
    }

    /// Infer insert-size quantiles and depth once for the library, before
    /// scheduling any chromosome. Results have the same schema as -T.
    pub fn estimate(reference: &Path, bam: &Path) -> Result<Self> {
        tracing::info!(input=%bam.display(),"estimating short-read statistics");
        let (analysis_read_length, ave_read_len) = sample::read_lengths(reference, bam)?;
        let sample::Library {
            distribution: mut samples,
            high_confidence,
            depth: ave_read_depth,
        } = sample::fragments(reference, bam)?;
        // Match SizeDistribution's thousand-bin CDF before clipping outliers.
        // The serialized histogram excludes the upper endpoint, even when
        // a single fragment length accounts for the entire sample.
        let cap = samples.quantile(1.0).0;
        samples.counts.retain(|&size, _| size <= cap);
        samples.total = samples.counts.values().sum();
        let min_insert = samples.quantile(0.01).0;
        let median_insert = samples.quantile(0.5).0;
        let max_insert = samples.quantile(0.99).0;
        ensure!(
            max_insert - min_insert <= 1_000_000,
            "abnormal insert size range {min_insert}..{max_insert}"
        );
        let isize_distribution = (min_insert..max_insert)
            .map(|k| {
                samples.counts.get(&k).copied().unwrap_or(0) as f64 / (high_confidence + 1) as f64
            })
            .collect();
        let result = Self {
            min_insert,
            median_insert,
            max_insert,
            isize_distribution,
            analysis_read_length,
            ave_read_len,
            ave_read_depth,
        };
        result.validate()?;
        tracing::info!(
            analysis_read_length,
            min_insert,
            median_insert,
            max_insert,
            ave_read_depth,
            pairs = high_confidence,
            "short-read statistics"
        );
        Ok(result)
    }

    /// Per-position discordant-read breakpoint weights. Each possible gap
    /// contributes its probability divided by its size to the entire prefix.
    pub fn breakpoint_weights(&self) -> Vec<f64> {
        let offset = self.analysis_read_length * 2;
        let len = self.max_insert.saturating_sub(offset);
        if len <= 1 || len > 1_000_000 {
            return vec![1.];
        }
        let mut p = vec![0.; len];
        let mut sum = 0.;
        for i in (1..len).rev() {
            if i + offset >= self.min_insert {
                sum += self.isize_distribution[i + offset - self.min_insert] / i as f64;
            }
            p[i - 1] = sum;
        }
        let total = p.iter().sum::<f64>();
        if total == 0. {
            return vec![1.];
        }
        for x in &mut p {
            *x /= total;
        }
        p
    }
}

#[derive(Default)]
struct Distribution {
    counts: BTreeMap<usize, usize>,
    total: usize,
}

type Signature = [(usize, f64); 10];

fn converged(previous: &Signature, current: &Signature) -> bool {
    previous
        .iter()
        .zip(current)
        .all(|(&(a, x), &(b, y))| a == b && (x - y).abs() < 0.001)
}

impl Distribution {
    /// Drop a region's whole batch when at least 1% of inward-facing
    /// fragments span 5 kb or more. Preserve the threshold at equality.
    fn accept(&mut self, batch: &[usize]) -> bool {
        if batch.is_empty() || batch.iter().filter(|&&x| x >= 5000).count() * 100 >= batch.len() {
            return false;
        }
        for &size in batch {
            *self.counts.entry(size).or_default() += 1;
        }
        self.total += batch.len();
        true
    }
    fn quantile(&self, p: f64) -> (usize, f64) {
        let mut n = 0;
        for (&size, &count) in &self.counts {
            n += count;
            let cdf = n as f64 / self.total as f64;
            // SizeDistribution populates 1,000 equally spaced quantile bins.
            if (cdf * 1000.).round_ties_even() >= (p * 1000.).round() {
                return (size, cdf);
            }
        }
        (0, 0.)
    }
    /// Compare the 5th, 15th, ..., 95th percentiles and their CDFs after
    /// every 100,000 new observations. All bins must settle for convergence.
    fn signature(&self) -> Signature {
        std::array::from_fn(|i| self.quantile(0.05 + 0.10 * i as f64))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn distribution_and_outliers() {
        let mut d = Distribution::default();
        assert!(!d.accept(&[6000, 100, 102]));
        assert!(d.accept(&(1..=1000).collect::<Vec<_>>()));
        assert_eq!(d.quantile(0.01).0, 10);
        assert_eq!(d.quantile(0.99).0, 990);
        assert!(converged(&d.signature(), &d.signature()));
    }

    #[test]
    fn breakpoint_tail_sum_matches_explicit_prefixes() {
        for min in [260, 300, 305, 331] {
            let density: Vec<f64> = (min..334).map(|i| ((i * 13) % 7) as f64 / 300.).collect();
            let s = Stats {
                min_insert: min,
                median_insert: (min + 334) / 2,
                max_insert: 334,
                isize_distribution: density,
                analysis_read_length: 150,
                ave_read_len: 150.,
                ave_read_depth: 35.,
            };
            let mut expected = [0.; 34];
            for gap in min.saturating_sub(300).max(1)..34 {
                for p in &mut expected[..gap] {
                    *p += s.isize_distribution[300 + gap - min] / gap as f64;
                }
            }
            let total: f64 = expected.iter().sum();
            let result = s.breakpoint_weights();
            assert_eq!(result.len(), expected.len());
            for (a, b) in result.iter().zip(expected) {
                assert!((a - b / total).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn weights_are_normalized_and_decreasing() {
        let s = Stats {
            min_insert: 301,
            median_insert: 302,
            max_insert: 304,
            isize_distribution: vec![0.3, 0.5, 0.2],
            analysis_read_length: 150,
            ave_read_len: 150.,
            ave_read_depth: 30.,
        };
        let w = s.breakpoint_weights();
        assert!((w.iter().sum::<f64>() - 1.).abs() < 1e-8);
        assert!(w.windows(2).all(|pair| pair[0] >= pair[1]));
    }
}
