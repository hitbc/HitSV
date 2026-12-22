//! Command definitions. Keep one parser for current names and legacy scripts.
mod call;
mod cohort;
mod help;
mod tools;

pub use call::{Call, Format, Mode, Platform};
pub use cohort::CohortArgs;
pub use tools::{AlignSeq, BlockAnalysis, DisplayMode, Tool};

use clap::{Args, CommandFactory, Parser, Subcommand};
use std::{num::NonZeroUsize, path::PathBuf};

#[derive(Debug, Args)]
#[command(
    version,
    about = "Germline structural variant calling from short and long reads"
)]
pub struct Cli {
    #[arg(
        global = true,
        short = 't',
        long,
        value_name = "N",
        default_value = "1",
        help_heading = "Execution",
        help = "Call workers or extraction CPUs.",
        long_help = "Maximum chromosome workers for call, or total CPU budget for\nsrs-extract-pairs. One chromosome uses one calling worker."
    )]
    pub threads: NonZeroUsize,
    #[arg(
        global = true,
        long,
        value_name = "N",
        default_value = "64",
        help_heading = "Execution",
        help = "MiB of scratch per alignment.",
        long_help = "Working memory per alignment in MiB. Inputs, results and retained\nbuffers also use memory. This is not a limit on process memory."
    )]
    pub alignment_memory_mib: NonZeroUsize,
    #[arg(global = true, long, value_name = "LEVEL", help_heading = "Logging",
        help = "Log filter. Overrides RUST_LOG (default info).", long_help = help::LOG_LEVEL)]
    pub log_level: Option<String>,
    #[arg(
        global = true,
        long,
        value_name = "FILE",
        help_heading = "Logging",
        help = "Append logs to FILE (default stderr).",
        long_help = "Append logs to FILE instead of stderr. Results stay separate.\nFatal command errors are still printed to stderr, even with off."
    )]
    pub log_file: Option<PathBuf>,
    #[command(subcommand)]
    pub command: Command,
}

// Apply the same grouped menus to the binary, Cli::try_parse_from and help
// rendered by library users. All matching and validation remain in clap.
impl Parser for Cli {}
impl CommandFactory for Cli {
    fn command() -> clap::Command {
        help::configure(Self::augment_args(clap::Command::new("hitsv")))
    }
    fn command_for_update() -> clap::Command {
        help::configure(Self::augment_args_for_update(clap::Command::new("hitsv")))
    }
}

#[derive(Debug, Subcommand)]
pub enum Command {
    /// Call SVs from short reads, long reads or both.
    #[command(override_usage = call::USAGE, long_about = call::MODES, after_long_help = call::EXAMPLES)]
    Call(Box<Call>),

    /// Estimate depth, read length and insert sizes.
    #[command(name = "srs-stats", aliases = ["ngs_bam_stat", "srs_bam_stat"],
        after_long_help = "Write JSON to stdout for call -T. Reuse it only for the same input.\nIf -T is omitted, call estimates statistics from the short reads.\n\n  hitsv srs-stats ref.fa short.bam > stats.json")]
    NgsBamStat {
        /// Reference FASTA matching the alignments.
        reference: PathBuf,
        /// Paired short reads in BAM or CRAM.
        #[arg(value_name = "BAM/CRAM")]
        bam: PathBuf,
    },
    /// Build the local repeat index required by call -I.
    #[command(name = "srs-index-repeats", aliases = ["srs_fa_stat", "fa_stat"],
        after_long_help = "Write the HitSV repeat index to stdout. Reuse it for samples with the\nsame reference and FASTA order. A .fai or repeat-bed file cannot replace it.\n\n  hitsv srs-index-repeats ref.fa > ref.idx")]
    SrsFaStat {
        /// Reference FASTA used for calling.
        reference: PathBuf,
    },
    /// Extract distant pairs by mate position for call -L.
    #[command(
        name = "srs-extract-pairs",
        alias = "srs_trans_reads",
        after_long_help = "Output records use mate coordinates. Sort and index the BAM before call -L.\nThe full scan keeps eligible pairs with TLEN zero or |TLEN| above 5,000 bp.\nUse --mate-chr only for targeted extraction from indexed input.\n\n  hitsv srs-extract-pairs -t 8 ref.fa short.bam pairs.bam\n  samtools sort -o pairs.sorted.bam pairs.bam\n  samtools index pairs.sorted.bam"
    )]
    SrsTransReads {
        /// Reference FASTA matching the alignments.
        reference: PathBuf,
        /// Paired short reads in BAM or CRAM.
        #[arg(value_name = "BAM/CRAM")]
        bam: PathBuf,
        /// Destination BAM, before sorting and indexing.
        output: PathBuf,
        #[arg(
            long = "mate-chr",
            value_name = "NAME",
            help = "Select distant mates on one contig (indexed input).",
            long_help = "Restrict output to the named mate contig. Indexed mode also requires\nreciprocal positions on different contigs or over 200 kb apart.\nOmit this option for a whole-genome scan."
        )]
        mate_chr: Option<String>,
    },

    #[command(name = "cohort-merge", alias = "ngs_merging",
        about = "Merge sample calls on all FASTA contigs by default",
        after_long_help = cohort::MERGE_EXAMPLES)]
    NgsMerging {
        #[command(flatten)]
        targets: CohortArgs,
        /// Joint VCF header defining the sample order.
        joint_vcf: PathBuf,
        /// Directory of per-sample VCFs, named by sample.
        sample_dir: PathBuf,
    },
    #[command(name = "cohort-genotype",
        override_usage = "hitsv cohort-genotype [OPTIONS] <REFERENCE> <VCF_OR_TSV>\n              <BAM/CRAM> <REPEAT_INDEX> <SAMPLE_ID>", alias = "ngs_fc",
        about = "Genotype one sample on all FASTA contigs by default",
        after_long_help = cohort::FORCE_EXAMPLES)]
    NgsFc {
        #[command(flatten)]
        targets: CohortArgs,
        /// Candidate VCF or cohort-merge TSV in the same FASTA order.
        #[arg(value_name = "VCF_OR_TSV")]
        vcf: PathBuf,
        /// Indexed short reads with every retained contig present by name.
        #[arg(value_name = "BAM/CRAM")]
        bam: PathBuf,
        /// Index from srs-index-repeats in the same FASTA order.
        #[arg(value_name = "REPEAT_INDEX")]
        local_repeat: PathBuf,
        /// Zero-based sample ID used to label the output VCF.
        sample_id: usize,
    },

    /// Export local repeat windows in BED format.
    #[command(
        name = "repeat-bed",
        alias = "fa_stat_bed",
        after_long_help = "Columns are contig, start, end and repeat length. Coordinates are zero-based\nwith an exclusive end. Use srs-index-repeats for call -I.\n\n  hitsv repeat-bed ref.fa > repeats.bed"
    )]
    FaStatBed {
        /// Reference FASTA to scan.
        reference: PathBuf,
    },
    /// Sequence, complex SV, alignment and window tools.
    #[command(subcommand)]
    Tools(Tool),
}

#[cfg(test)]
mod tests;
