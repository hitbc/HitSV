//! One worker per active chromosome. Chromosome-level tasks own their
//! alignment workspace and take exclusive ownership of a set of HTS cursors.
//! The coordinator emits records in header order and assigns global VCF IDs.
mod annotate;
mod hybrid;
mod input;
mod lrs;
mod order;
mod quality;
mod schedule;
mod srs;
mod variant;
use crate::{
    alignment::{Aligner, ScoreAudit},
    cli::{Call, Format},
    io, vcf,
};
use anyhow::{Context, Result};
use input::{Chromosome, Dataset, Readers};
use std::time::Instant;
pub(crate) use variant::{Genotype, Support, Variant, VariantKind};

/// Non-overlapping scheduling blocks match the upstream 5 Mb signal windows.
/// A worker may fetch flanks outside a block, and deduplicates before output.
const SEGMENT: usize = 5_000_000;

#[derive(Default)]
struct Batch {
    long: Vec<Variant>,
    short: Vec<Variant>,
    pure: Vec<u8>,
}
#[derive(Default)]
struct Output {
    calls: Vec<Variant>,
    pure: Vec<u8>,
    regions: usize,
}

struct Worker<'a> {
    sample: &'a Dataset<'a>,
    chromosome: &'a Chromosome,
    genome: Vec<u8>,
    readers: &'a mut Readers,
    aligner: Aligner,
}

impl<'a> Worker<'a> {
    fn new(
        sample: &'a Dataset<'a>,
        chromosome: &'a Chromosome,
        readers: &'a mut Readers,
    ) -> Result<Self> {
        let n = sample.targets.len_of(&chromosome.name)?;
        let genome = sample.targets.fetch(&chromosome.name, 0..n)?;
        let mut aligner = Aligner::new(sample.budget)?;
        aligner.audit = sample.audit;
        Ok(Self {
            sample,
            chromosome,
            genome,
            readers,
            aligner,
        })
    }
    /// Keep long and short evidence from the same 5 Mb core together.
    /// Only the local reader cursors and alignment workspace are mutable
    /// across segments. Finish all ordering decisions before annotation.
    fn process(mut self) -> Result<Output> {
        let c = self.chromosome;
        let span = tracing::info_span!("chromosome",chr=%c.name,tid=c.tid);
        let _guard = span.enter();
        tracing::info!(start = c.range.start, end = c.range.end, "calling");
        let start = Instant::now();
        let mut out = Output::default();
        let mut short = self
            .readers
            .short
            .is_some()
            .then(srs::reads::Segment::default);
        for lo in c.range.clone().step_by(SEGMENT) {
            let block = lo..(lo + SEGMENT).min(c.range.end);
            let targets = self.sample.forced(&c.name, &block);
            if self.sample.imported.is_none() && targets.is_some_and(<[_]>::is_empty) {
                continue;
            }
            let mut batch = Batch::default();
            let begin = Instant::now();
            // Standalone -Y replays the imported GT and SR without read
            // evidence. Hybrid still needs the short reads for polishing
            // and genotyping long calls, including in an imported block.
            if let Some(segment) = short.as_mut()
                && (self.sample.imported.is_none() || self.readers.long.is_some())
            {
                self.load_short(block.clone(), segment)
                    .with_context(|| format!("short reads {}:{}..{}", c.name, lo, block.end))?;
            }
            let short_input = begin.elapsed();
            let long = if self.readers.long.is_some() {
                self.call_long(
                    block.clone(),
                    &mut batch,
                    &mut out.regions,
                    short.as_ref(),
                    targets,
                )
                .with_context(|| format!("long reads {}:{}..{}", c.name, lo, block.end))?
            } else {
                None
            };
            let after_long = begin.elapsed();
            if let Some(short) = short.as_ref() {
                if let Some(imported) = self.sample.imported.as_ref() {
                    batch.short = imported.region(&c.name, block.clone(), &self.genome)?;
                } else if targets.is_none() && self.sample.cfg.format == Format::Vcf {
                    self.call_short(block.clone(), short, long.as_ref(), &mut batch)
                        .with_context(|| format!("short reads {}:{}..{}", c.name, lo, block.end))?;
                }
                if let Some(long) = long.as_ref() {
                    self.hybrid(&mut batch, short, long)?;
                }
            }
            for calls in [&mut batch.long, &mut batch.short] {
                // Flanking sequence used for assembly can extend past an
                // explicit coordinate range, but emitted anchors cannot.
                calls.retain(|v| v.gt != Genotype::Ref && c.range.contains(&v.pos));
            }
            tracing::info!(
                lo,
                end = block.end,
                long = batch.long.len(),
                short = batch.short.len(),
                short_input_ms = short_input.as_millis(),
                long_ms = (after_long - short_input).as_millis(),
                short_and_hybrid_ms = (begin.elapsed() - after_long).as_millis(),
                elapsed_ms = begin.elapsed().as_millis(),
                "segment complete"
            );
            for mut calls in [batch.long, batch.short] {
                for v in &mut calls {
                    v.phase_offset = out.calls.len();
                }
                out.calls.append(&mut calls);
            }
            out.pure.append(&mut batch.pure);
        }
        drop(short);
        let duplicates = order::finish(&mut out.calls);
        if !self.sample.cfg.no_annotation {
            annotate::apply(
                &self.genome,
                &mut out.calls,
                self.sample.cfg.annotation_min_len.get(),
            );
        }
        tracing::info!(
            duplicates,
            regions = out.regions,
            seconds = start.elapsed().as_secs_f64(),
            "chromosome complete"
        );
        Ok(out)
    }
}

/// Call the selected intervals on at most one worker per chromosome.
/// The byte budget covers a single alignment. Reference, assembly
/// graphs and buffered VCF data consume additional memory.
pub fn run(cfg: &Call, threads: usize, budget: usize) -> Result<()> {
    run_with_score_audit(cfg, threads, budget, None)
}

/// Used by the standalone downstream validation executable. No C code is
/// linked into the caller or required by its normal alignment path.
#[doc(hidden)]
pub fn run_with_score_audit(
    cfg: &Call,
    threads: usize,
    budget: usize,
    audit: Option<ScoreAudit>,
) -> Result<()> {
    let start = Instant::now();
    let input::Prepared {
        mode,
        dataset,
        readers,
        jobs,
    } = input::prepare(cfg, budget, audit)?;
    let workers = threads.min(jobs.len()).max(1);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(workers)
        .thread_name(|i| format!("hitsv-{i}"))
        .build()?;
    tracing::info!(?mode,workers,chromosomes=jobs.len(),?cfg.platform,?cfg.preset,budget,"begin call");
    let first = schedule::ahead(&jobs, workers, || readers.long_workload());
    for &index in &first {
        tracing::info!(tid = jobs[index].tid, chr = %jobs[index].name, "prioritizing high-coverage reference");
    }
    let mut counter = vcf::CallWriter::new(cfg.phase == 1, !cfg.no_annotation);
    let write = |writer: &mut dyn std::io::Write| {
        if !cfg.no_header && cfg.format == Format::Vcf {
            counter.header(writer, &dataset.targets.dictionary)?;
        }
        schedule::ordered(
            &pool,
            &jobs,
            &first,
            |job| job.range.len(),
            |job| readers.with(|inputs| Worker::new(&dataset, job, inputs)?.process()),
            |job, data| {
                if cfg.format == Format::PureStr {
                    writer.write_all(&data.pure)?;
                } else {
                    counter.batch(writer, &job.name, &data.calls)?;
                }
                counter.regions += data.regions;
                Ok(())
            },
        )
    };
    match cfg.format {
        Format::Vcf => vcf::output(&cfg.output, write)?,
        Format::PureStr => io::output(&cfg.output, write)?,
    }
    // A buffered write or a final rename can still fail after all workers
    // finish. Report success only once the requested destination is ready.
    tracing::info!(
        records = counter.id,
        regions = counter.regions,
        elapsed_ms = start.elapsed().as_millis(),
        "call complete"
    );
    Ok(())
}
