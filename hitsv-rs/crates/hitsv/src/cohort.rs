//! Short-read cohort support. The tabular intermediate mirrors
//! NGS_merging.hpp, including the zero-based reference and sample IDs.
mod force;
mod merge;
pub use force::force;
pub use merge::{check_merge_log, merge};

use crate::{io, reference::Reference, vcf};
use anyhow::{Context, Result, ensure};
use std::{io::BufRead, path::Path};

#[derive(Debug)]
struct Sample {
    id: usize,
    gt: [u32; 2],
    qual: i16,
}

impl Sample {
    /// Validate one SA tuple. The force caller needs only the site after
    /// validation, so no per-sample arrays survive the input line.
    fn parse(entry: &str) -> Result<Self> {
        let mut terms = entry.strip_prefix("SA:").unwrap_or(entry).split(':');
        let mut next = || terms.next().context("incomplete support field");
        let sample = Self {
            id: next()?.parse()?,
            gt: [next()?.parse()?, next()?.parse()?],
            qual: next()?.parse()?,
        };
        ensure!(terms.next().is_none(), "invalid support field {entry}");
        Ok(sample)
    }
}

#[derive(Debug)]
struct Site {
    tid: usize,
    pos: usize,
    len: i64,
    reference: String,
    alt: String,
}

/// Reference and record selection for one cohort command. The optional mask
/// is indexed by the original FASTA ID used in both merged TSV and repeats.
/// Consuming the command keeps the exclusion count local to each invocation.
pub struct Cohort<'a> {
    path: &'a Path,
    genome: Reference,
    selected: Option<Vec<bool>>,
    skipped: usize,
}

impl<'a> Cohort<'a> {
    /// With no list, accept every FASTA sequence without allocating a mask.
    pub fn open(reference: &'a Path, contig_list: Option<&Path>) -> Result<Self> {
        let genome = Reference::open(reference)?;
        let selected = genome.selection(contig_list)?;
        Ok(Self {
            path: reference,
            genome,
            selected,
            skipped: 0,
        })
    }

    fn includes(&mut self, tid: usize) -> Result<bool> {
        // TSV IDs come from outside the process. Check before indexing the
        // mask, even if the caller requested only a subset of the reference.
        ensure!(
            tid < self.genome.sequences().len(),
            "unknown merged contig ID {tid}"
        );
        if self.selected.as_ref().is_some_and(|mask| !mask[tid]) {
            self.skipped += 1;
            return Ok(false);
        }
        Ok(true)
    }

    fn report(&self) {
        if let Some(mask) = &self.selected {
            tracing::info!(
                selected = mask.iter().filter(|&&keep| keep).count(),
                skipped = self.skipped,
                "filtered cohort records by --contig-list"
            );
        }
    }

    fn site(&mut self, r: &vcf::Record<'_>) -> Result<Option<Site>> {
        let tid = self.genome.id(r.chrom)?;
        if !self.includes(tid)? {
            return Ok(None);
        }
        if r.info("SVTYPE") == Some("BND") || matches!(r.alternate, "." | "*") {
            return Ok(None);
        }
        let alt = r.alternate;
        ensure!(
            !alt.contains(','),
            "split multiallelic records before cohort analysis"
        );
        ensure!(
            r.pos < self.genome.len_of(r.chrom)?,
            "site outside {}",
            r.chrom
        );
        Ok(Some(Site {
            tid,
            pos: r.pos,
            len: r.length()?,
            reference: r.reference.to_owned(),
            alt: alt.to_owned(),
        }))
    }
}

impl Site {
    /// Parse the remaining TSV fields after selecting by the FASTA ID prefix.
    fn parse_merged(tid: usize, s: &str) -> Result<Self> {
        let mut fields = s.trim_end().split('\t');
        let mut next = || fields.next().context("incomplete cohort-merge TSV record");
        let pos = next()?.parse()?;
        let len = next()?.parse()?;
        let reference = next()?;
        let alt = next()?;
        ensure!(!reference.is_empty() && !alt.is_empty(), "empty allele");
        let first = next()?;
        ensure!(first.starts_with("SA:"), "expected SA support");
        for entry in std::iter::once(first).chain(fields) {
            Sample::parse(entry)?;
        }
        Ok(Self {
            tid,
            pos,
            len,
            reference: reference.into(),
            alt: alt.into(),
        })
    }
}

impl Cohort<'_> {
    fn sites(&mut self, path: &Path) -> Result<Vec<Site>> {
        let first = io::reader(path)?
            .lines()
            .find(|s| s.as_ref().is_err() || s.as_ref().is_ok_and(|x| !x.trim().is_empty()))
            .transpose()?;
        let mut result = vec![];
        let Some(first) = first else {
            // A valid selection with no matching records produces a zero-byte
            // merged TSV. Keep rejecting empty inputs in unfiltered runs.
            ensure!(self.selected.is_some(), "empty cohort input");
            tracing::warn!(input = %path.display(), "empty cohort input with --contig-list, writing only the VCF header");
            self.report();
            return Ok(result);
        };
        if first.starts_with('#') {
            vcf::visit(path, |r| {
                if matches!(r.filter, "PASS" | ".")
                    && let Some(v) = self.site(r)?
                {
                    // Preserve genotype validation for every supplied sample.
                    // The new GT is computed from this BAM's reads, not copied.
                    for value in r.sample_values("GT").flatten() {
                        merge::encode(value)?;
                    }
                    result.push(v);
                }
                Ok(())
            })?;
        } else {
            for (n, line) in io::reader(path)?.lines().enumerate() {
                let line = line?;
                if line.trim().is_empty() {
                    continue;
                }
                let row = || format!("{}:{}", path.display(), n + 1);
                // Avoid decoding the sample columns for excluded contigs.
                let (id, rest) = line
                    .split_once(':')
                    .context("expected tid:position")
                    .with_context(row)?;
                let tid = id.parse().with_context(row)?;
                if self.includes(tid).with_context(row)? {
                    result.push(Site::parse_merged(tid, rest).with_context(row)?);
                }
            }
        }
        self.report();
        result.sort_by_key(|v| (v.tid, v.pos, v.len));
        Ok(result)
    }
}
