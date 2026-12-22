//! Auxiliary programs retain their original positional argument order.
use clap::{Args, Subcommand, ValueEnum};
use std::{num::NonZeroUsize, path::PathBuf};

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
#[value(rename_all = "UPPER")]
pub enum DisplayMode {
    Full,
    Aln,
    Cigar,
}

#[derive(Debug, Args)]
pub struct AlignSeq {
    /// Target DNA sequence as text.
    pub target: String,
    /// Query DNA sequence as text.
    pub query: String,
    /// Match reward (1 to 32767).
    #[arg(value_parser = clap::value_parser!(i32).range(1..=32767))]
    pub reward: i32,
    /// Mismatch penalty.
    pub mismatch: i32,
    /// First gap-open penalty.
    pub open: i32,
    /// First gap-extension penalty.
    pub extend: i32,
    /// Second gap-open penalty.
    pub open2: i32,
    /// Second gap-extension penalty.
    pub extend2: i32,
    /// Output style.
    #[arg(value_enum)]
    pub display: DisplayMode,
}

#[derive(Debug, Args)]
pub struct BlockAnalysis {
    /// Reference FASTA defining the window order.
    #[arg(value_name = "FASTA")]
    pub reference: PathBuf,
    /// Read alignments in BAM or CRAM.
    #[arg(value_name = "READS")]
    pub bam: PathBuf,
    /// Window size in bases.
    #[arg(value_name = "WIDTH")]
    pub block: NonZeroUsize,
    /// Distance between window starts in bases.
    pub step: NonZeroUsize,
    #[arg(long, value_name = "FILE", help = "One FASTA name per line. Default: all contigs.", long_help = SELECTION)]
    pub contig_list: Option<PathBuf>,
}

const SELECTION: &str = "\
Use one case-sensitive FASTA name per line. Empty lines and
duplicates are ignored. An empty list or unknown name is an error.
Keep the original FASTA order, contig IDs and window coordinates.";

const WINDOWS: &str = "\
All FASTA contigs are included by default. To select the first 24 as before,
run 'head -n 24 ref.fa.fai | cut -f1 > first24.txt' for this reference and
append --contig-list first24.txt. Empty windows are included in the TSV.";

#[derive(Debug, Subcommand)]
pub enum Tool {
    /// Fetch a single reference interval.
    #[command(
        name = "get-ref-region",
        alias = "get_ref_region",
        after_long_help = "  hitsv tools get-ref-region ref.fa chr20:60001-60500"
    )]
    GetRefRegion {
        /// Reference FASTA.
        reference: PathBuf,
        /// Region such as chr20:60001-60500 (one-based, inclusive).
        region: String,
    },
    /// Extract multiple reference intervals as FASTA.
    #[command(name = "dump-ref-by-region", alias = "dump_ref_by_region")]
    DumpRefByRegion {
        /// Reference FASTA.
        reference: PathBuf,
        /// Tab-separated contig, start and end (one-based, inclusive).
        regions: PathBuf,
    },
    /// Write one FASTA file per sequence.
    #[command(name = "split-fasta", alias = "ref_split")]
    RefSplit {
        /// Multi-sequence FASTA, plain or gzipped.
        input: PathBuf,
        /// Directory for the split files.
        #[arg(short = 'o', long, default_value = ".", value_name = "DIR")]
        output_dir: PathBuf,
    },
    /// Reverse-complement a DNA sequence.
    #[command(
        name = "reverse-complement",
        alias = "getReverseStr",
        after_long_help = "  hitsv tools reverse-complement ACGTAA"
    )]
    Reverse {
        /// DNA bases as text.
        sequence: String,
    },
    /// Align two DNA strings with dual-affine scoring.
    #[command(
        name = "align-seq",
        override_usage = "hitsv tools align-seq [OPTIONS] <TARGET> <QUERY>\n              <REWARD> <MISMATCH> <OPEN> <EXTEND> <OPEN2> <EXTEND2> <DISPLAY>",
        alias = "align_seq",
        after_long_help = "  hitsv tools align-seq ACGTA ACGTCTG 2 6 24 2 32 1 CIGAR"
    )]
    AlignSeq(AlignSeq),

    /// Report nearby SVs by haplotype and 500 bp window.
    #[command(
        name = "complex-sv-regions",
        alias = "csv_region_500w",
        long_about = "Find SVs with nearby endpoints on the same haplotype of the first sample.\nEach selected SV yields a TRUE_POS interval and its covering 500W windows.\nDISTANCE controls endpoint proximity. Output windows are always 500 bp."
    )]
    CsvRegion500w {
        /// VCF with genotypes for at least one sample.
        vcf: PathBuf,
        /// Maximum distance between nearby endpoints in bases.
        distance: usize,
        /// Minimum SV length in bases.
        min_sv_len: usize,
    },
    /// Group whole contigs into per-region FASTA files.
    #[command(
        name = "group-contigs-by-region",
        alias = "contig_file_split",
        long_about = "Group whole contigs from PURE_STR files by their reference interval.\nWrite one FASTA per region with the reference and sample sequences."
    )]
    ContigFileSplit {
        /// List of cohort PURE_STR input files.
        list: PathBuf,
        /// Directory for per-region FASTA files.
        #[arg(value_name = "OUT_DIR")]
        work_dir: PathBuf,
        /// Reference FASTA.
        #[arg(value_name = "FASTA")]
        reference: PathBuf,
    },
    /// Compare contigs and cluster SVs in one region.
    #[command(
        name = "joint-contig-analysis",
        override_usage = "hitsv tools joint-contig-analysis [OPTIONS] <CONTIGS> <REPEAT_MASKER>\n              <TRF> <PLATFORM>",
        alias = "FC_joint_ana",
        long_about = "Compare assembled contigs and cluster SVs for one reference region.\nSupply RepeatMasker and Tandem Repeats Finder (TRF) results for the contigs.",
        after_long_help = "Writes multiple reports with fixed names in the current directory.\nUse a separate directory for each run."
    )]
    Joint {
        /// Contig FASTA for one region.
        contigs: PathBuf,
        /// RepeatMasker .out file.
        repeat_masker: PathBuf,
        /// Tandem Repeats Finder output in -ngs format.
        trf: PathBuf,
        /// Analysis preset.
        #[arg(value_parser = ["HPRC", "ONT"])]
        platform: String,
    },

    /// Compare breakpoint support with truth genotypes.
    #[command(
        name = "breakpoint-divergence",
        override_usage = "hitsv tools breakpoint-divergence [OPTIONS] <BED> <FASTA>\n              <TRUTH> <READS> <MIN_SV_LEN>",
        alias = "entropy_analysis",
        long_about = "Compare observed breakpoint support in 10 bp windows with the support\nexpected from the first truth sample's GT. For each BED interval, report\nthe sum of the smoothed divergence scores and the number of windows."
    )]
    EntropyAnalysis {
        /// BED intervals to evaluate.
        #[arg(value_name = "BED")]
        regions: PathBuf,
        /// Reference FASTA.
        #[arg(value_name = "FASTA")]
        reference: PathBuf,
        /// Genotyped truth VCF.
        truth: PathBuf,
        /// Indexed read alignments in BAM or CRAM.
        #[arg(value_name = "READS")]
        bam: PathBuf,
        /// Minimum SV length in bases.
        min_sv_len: usize,
    },
    /// Count read mismatches and indels per BED interval.
    #[command(
        name = "alignment-difference-stats",
        alias = "small_var_den",
        long_about = "Summarize read-to-reference mismatches, indels and identity for each BED\ninterval (R_FULL) and its interior after trimming 500 bp per end (R_PART).\nCounts include sequencing errors and repeated observations of the same site."
    )]
    SmallVarDen {
        /// BED intervals to evaluate.
        #[arg(value_name = "BED")]
        regions: PathBuf,
        /// Reference FASTA.
        #[arg(value_name = "FASTA")]
        reference: PathBuf,
        /// Indexed read alignments in BAM or CRAM.
        #[arg(value_name = "READS")]
        bam: PathBuf,
    },

    /// Count short-read signals per window.
    #[command(name = "window-signals-srs", alias = "genomic_contest_Analysis_SRS",
        long_about = "Write a TSV of short-read signals per window. Count gaps or split reads,\nclipping, discordant pairs and clusters of alignment differences.",
        after_help = WINDOWS)]
    ContextSrs(BlockAnalysis),
    /// Count long-read signals per window.
    #[command(name = "window-signals-lrs", alias = "genomic_contest_Analysis_LRS",
        long_about = "Write a TSV of long-read signals per window. Count large indel breakpoints,\nsoft clips and clusters of small differences. The pair count stays zero.",
        after_help = WINDOWS)]
    ContextLrs(BlockAnalysis),
    /// Label windows with SVs, repeats and confidence.
    #[command(name = "annotate-windows",
        override_usage = "hitsv tools annotate-windows [OPTIONS] <REFERENCE> <VCFS>\n              <REPEAT_INDEX> <CONFIDENCE_BED>",
        alias = "genomic_contest_Analysis_ANNO",
        long_about = "Write a TSV with INS/DEL labels, repeat levels and confidence flags.\nThe repeat index defines window size and step. Input VCFs stay unchanged.",
        after_help = WINDOWS)]
    ContextAnno {
        /// Reference FASTA defining the window order.
        reference: PathBuf,
        /// Comma-separated list of VCF files.
        vcfs: String,
        /// Repeat index from srs-index-repeats.
        #[arg(value_name = "REPEAT_INDEX")]
        vntr: PathBuf,
        /// High-confidence intervals in BED format.
        #[arg(value_name = "CONFIDENCE_BED")]
        confidence: PathBuf,
        #[arg(long, value_name = "FILE", help = "One FASTA name per line. Default: all contigs.", long_help = SELECTION)]
        contig_list: Option<PathBuf>,
    },
}
