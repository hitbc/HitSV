//! Dispatch analysis and sequence utilities using the same reference and
//! alignment settings as the caller. Each utility owns its input validation.
mod context;
mod density;
pub mod joint;
mod regions;
pub use regions::check_split_log;
mod sequence;

use crate::{cli::Tool, dna, reference::Reference};
use anyhow::Result;
use std::io::Write;

/// Run one utility. The alignment scratch allowance is in bytes per worker.
pub fn run(tool: &Tool, budget: usize, out: &mut dyn Write) -> Result<()> {
    match tool {
        Tool::CsvRegion500w {
            vcf,
            distance,
            min_sv_len,
        } => regions::csv(vcf, *distance, *min_sv_len, out),
        Tool::ContigFileSplit {
            list,
            work_dir,
            reference,
        } => regions::split(list, work_dir, reference),
        Tool::SmallVarDen {
            regions,
            reference,
            bam,
        } => density::density(regions, reference, bam, out),
        Tool::EntropyAnalysis {
            regions,
            reference,
            truth,
            bam,
            min_sv_len,
        } => density::entropy(regions, reference, truth, bam, *min_sv_len, out),
        Tool::ContextAnno {
            reference,
            vcfs,
            vntr,
            confidence,
            contig_list,
        } => context::annotate(
            reference,
            vcfs,
            vntr,
            confidence,
            contig_list.as_deref(),
            out,
        ),
        Tool::ContextLrs(args) => context::analyze(args, true, out),
        Tool::ContextSrs(args) => context::analyze(args, false, out),
        Tool::AlignSeq(args) => sequence::align_seq(args, budget, out),
        Tool::GetRefRegion { reference, region } => {
            let r = Reference::open(reference)?;
            out.write_all(&r.region(region)?)?;
            writeln!(out)?;
            Ok(())
        }
        Tool::DumpRefByRegion { reference, regions } => sequence::dump(reference, regions, out),
        Tool::RefSplit { input, output_dir } => sequence::split(input, output_dir, out),
        Tool::Reverse { sequence } => {
            out.write_all(&dna::revcomp(sequence.as_bytes()))?;
            writeln!(out)?;
            Ok(())
        }
        Tool::Joint {
            contigs,
            repeat_masker,
            trf,
            platform,
        } => joint::run(contigs, repeat_masker, trf, platform, budget, out),
    }
}
