//! The same Call value is used for current and historical flag spellings.
use crate::alignment::Preset;
use anyhow::{Result, ensure};
use clap::{Args, ValueEnum};
use std::{num::NonZeroUsize, path::PathBuf, str::FromStr};

pub(super) const USAGE: &str = "\
hitsv call -r <FASTA> -l <LONG> [OPTIONS]
       hitsv call -r <FASTA> -n <SHORT> -I <INDEX> [OPTIONS]
       hitsv call -r <FASTA> -l <LONG> -n <SHORT> -I <INDEX> [OPTIONS]";

pub(super) const MODES: &str = "\
Call SVs from coordinate-sorted, indexed BAM or CRAM files.
Use -l for long reads (LRS), -n -I for short reads (SRS), or both for hybrid.";

pub(super) const EXAMPLES: &str = r#"Examples:
  HiFi and ONT
    hitsv call -r ref.fa -l hifi.bam -p HIFI -t 8 -o hifi.vcf
    hitsv call -r ref.fa -l ont.bam -p ONT_Q20 -t 8 -o ont.vcf

  Short reads and hybrid
    hitsv srs-index-repeats ref.fa > ref.idx
    hitsv srs-stats ref.fa short.bam > stats.json
    hitsv srs-extract-pairs -t 8 ref.fa short.bam pairs.bam
    samtools sort -o pairs.sorted.bam pairs.bam
    samtools index pairs.sorted.bam
    hitsv call -r ref.fa -n short.bam -I ref.idx -T stats.json \
        -L pairs.sorted.bam -t 8 -o short.vcf
    hitsv call -r ref.fa -n short.bam -I ref.idx -T stats.json \
        -L pairs.sorted.bam -l hifi.bam -p HIFI -k 9mer_profile \
        -t 8 -o hybrid.vcf

  One contig or a subregion (zero-based inclusive coordinates)
    hitsv call -r ref.fa -l hifi.bam -p HIFI -S 0 -E 0 -o first.vcf
    hitsv call -r ref.fa -l hifi.bam -p HIFI -S 0 -E 0 -s 100000 -F 200000 \
        -o region.vcf.gz --log-level info --log-file region.log"#;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Platform {
    Ont,
    Hifi,
    Assembly,
    ErrorProne,
}

impl FromStr for Platform {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        match s.to_ascii_uppercase().as_str() {
            "ONT_Q20" => Ok(Self::Ont),
            "HIFI" | "CCS" => Ok(Self::Hifi),
            "ASM" => Ok(Self::Assembly),
            "ERR_PRONE" => Ok(Self::ErrorProne),
            _ => Err(format!(
                "unknown LRS preset '{s}' (expected ONT_Q20, HIFI, CCS, ASM or ERR_PRONE)"
            )),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
#[value(rename_all = "SCREAMING_SNAKE_CASE")]
pub enum Format {
    Vcf,
    PureStr,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    Short,
    Long,
    Hybrid,
}

#[derive(Debug, Args, PartialEq, Eq)]
pub struct Call {
    /// Reference shared by all alignments.
    #[arg(short = 'r', long, value_name = "FASTA", help_heading = "Input")]
    pub reference: PathBuf,
    /// Indexed long reads. Add -n -I for hybrid.
    #[arg(
        short = 'l',
        long = "long-reads",
        alias = "LRS_BAM",
        value_name = "BAM/CRAM",
        required_unless_present = "srs",
        help_heading = "Input"
    )]
    pub lrs: Option<PathBuf>,
    /// Indexed paired short reads. Requires -I.
    #[arg(
        short = 'n',
        long = "short-reads",
        alias = "SRS_BAM",
        value_name = "BAM/CRAM",
        required_unless_present = "lrs",
        requires = "ref_idx",
        help_heading = "Input"
    )]
    pub srs: Option<PathBuf>,

    #[arg(short = 'I', long = "repeat-index", alias = "ref_idx", value_name = "FILE",
        help_heading = SHORT, help = "Local repeat index, required with -n.",
        long_help = "Required with -n. Generate with srs-index-repeats using this FASTA\nand its original sequence order. The FASTA .fai is a separate file.")]
    pub ref_idx: Option<PathBuf>,
    #[arg(short = 'T', long = "short-read-stats", alias = "status", value_name = "JSON",
        help_heading = SHORT, help = "Library statistics (estimated if omitted).",
        long_help = "Use srs-stats on the same short reads to estimate depth, read length\nand insert sizes. If omitted, call estimates these at startup.")]
    pub status: Option<PathBuf>,
    #[arg(short = 'L', long = "distant-pairs", alias = "TL_BAM", value_name = "BAM",
        help_heading = SHORT, help = "Sorted, indexed mate-coordinate BAM.",
        long_help = "Optional mate-coordinate BAM from srs-extract-pairs. Includes\ndistant pairs on the same contig as well as pairs across contigs.\nSort and index before use. See hitsv srs-extract-pairs --help.")]
    pub tl_bam: Option<PathBuf>,

    #[arg(short = 'p', long = "long-read-preset", alias = "LRS_preset", value_name = "PRESET",
        default_value = "ONT_Q20", help_heading = LONG, help = "ONT_Q20/HIFI/ASM/ERR_PRONE",
        long_help = "ONT_Q20 for high-accuracy ONT, HIFI (or CCS) for PacBio HiFi,\nASM for assemblies or ERR_PRONE for noisier long reads.\nERR_PRONE disables small-variant output.")]
    pub platform: Platform,
    /// Optional k-mer profile for hybrid polishing.
    #[arg(short = 'k', long = "kmer-profile", alias = "KMER_PROFILE", value_name = "FILE",
        help_heading = LONG)]
    pub kmer_profile: Option<PathBuf>,

    /// First alignment header ID.
    #[arg(short = 'S', long = "start-contig-id", alias = "st_chr_ID", value_name = "ID",
        default_value_t = 0, help_heading = REGION)]
    pub first: usize,
    /// Last alignment header ID.
    #[arg(short = 'E', long = "end-contig-id", alias = "ed_chr_ID", value_name = "ID",
        default_value_t = 50_000_000, help_heading = REGION)]
    pub last: usize,
    /// First base on the start contig.
    #[arg(short = 's', long = "start-pos", alias = "st_pos", value_name = "POS",
        default_value_t = 0, help_heading = REGION)]
    pub start: usize,
    #[arg(short = 'F', long = "end-pos", alias = "ed_pos", value_name = "POS",
        default_value_t = 1_000_000_000, help_heading = REGION,
        help = "Last base on -E contig.",
        long_help = "Last base on the contig specified by -E, inclusive. To bound both\nends on one contig, use the same ID for -S and -E.")]
    pub end: usize,

    /// Minimum reported SV length in bases.
    #[arg(short = 'm', long = "min-sv-len", alias = "MIN_SV_len", value_name = "BP",
        default_value = "25", help_heading = CALLING)]
    pub min_sv_len: NonZeroUsize,
    /// Small variants near long-read SVs (except ERR_PRONE).
    #[arg(short = 'v', long = "emit-small-variants", alias = "Small_var", value_name = "0|1",
        default_value_t = 1, value_parser = clap::value_parser!(u8).range(0..=1), help_heading = CALLING)]
    pub small: u8,
    #[arg(short = 'P', long = "contig-alignment-preset", alias = "Contig_aln_preset",
        default_value = "asm5", value_name = "PRESET", help_heading = CALLING,
        help = "Realignment scoring (asm5, asm10, asm20, m2).",
        long_help = "Use asm5 for close matches (including human), asm10 for moderate\ndivergence or asm20 for higher divergence. Use m2 to reproduce\nthe HitSV six-parameter scoring profile 1,15,18,3,65,1.")]
    pub preset: Preset,

    #[arg(
        long,
        help_heading = "Annotation",
        help = "Disable DUP/INV candidate tags.",
        long_help = "By default, add HITSV_CAND=DUP or HITSV_CAND=INV to INFO for\ncandidate events. SVTYPE, REF, ALT and GT stay unchanged. This\noption omits the tag and its header declaration."
    )]
    pub no_annotation: bool,
    /// Minimum length for annotation.
    #[arg(
        long,
        default_value = "50",
        value_name = "BP",
        help_heading = "Annotation"
    )]
    pub annotation_min_len: NonZeroUsize,

    #[arg(
        short = 'o',
        long,
        default_value = "stdout",
        value_name = "FILE",
        help_heading = "Output",
        help = "Use .vcf.gz for BGZF.",
        long_help = "VCF paths ending in .gz, .bgz or .bgzf use BGZF. No index is\ncreated. stdout, shell redirection and PURE_STR use plain text."
    )]
    pub output: PathBuf,
    #[arg(
        short = 'B',
        long = "output-format",
        alias = "output_format",
        value_name = "FORMAT",
        value_enum,
        hide_possible_values = true,
        default_value = "VCF",
        help = "VCF or PURE_STR.",
        long_help = "Write variants as VCF or local assembly sequences as PURE_STR.\nPURE_STR requires long reads (-l). Use group-contigs-by-region\nunder hitsv tools to collect sequences across samples.",
        help_heading = "Output"
    )]
    pub format: Format,
    #[arg(short = 'f', long = "emit-phased-gt", alias = "random_phasing", value_name = "0|1",
        default_value_t = 1, value_parser = clap::value_parser!(u8).range(0..=1), help_heading = "Output",
        help = "Write GT with | (1) or / (0).",
        long_help = "Use 0 for unphased GT (0/1). With 1, GT uses | (0|1 or 1|0).\nA deterministic fallback can assign allele order when local phase\nevidence is missing. The separator alone cannot establish phase\nacross sites.")]
    pub phase: u8,
    /// Omit the VCF header.
    #[arg(short = 'H', long, help_heading = "Output")]
    pub no_header: bool,

    #[arg(
        short = 'b',
        long = "force-assembly-bed",
        alias = "FC_BED",
        value_name = "BED",
        help = "Force assembly in BED intervals (-l).",
        long_help = "Use BED intervals in place of long-read signal discovery. Requires\n-l. In hybrid mode, this also skips short-read discovery. Imported\nshort-read candidates (-Y) are still used.",
        help_heading = "Advanced"
    )]
    pub fc_bed: Option<PathBuf>,
    #[arg(
        short = 'Y',
        long = "short-read-candidates",
        alias = "INNER_TEST",
        value_name = "VCF",
        help_heading = "Advanced",
        help = "Reuse short-read calls with -n.",
        long_help = "With -n, replace short-read discovery with biallelic HitSV calls\nfrom a plain or compressed VCF. Uses the first sample's GT and SR.\nHybrid calling still uses short reads for evidence."
    )]
    pub inner_test: Option<PathBuf>,
}

const SHORT: &str = "Short-read inputs (SRS and Hybrid)";
const LONG: &str = "Long-read and hybrid options";
const REGION: &str = "Region (zero-based, inclusive)";
const CALLING: &str = "Variant calling";

impl Call {
    pub fn mode(&self) -> Result<Mode> {
        ensure!(
            self.first < self.last || (self.first == self.last && self.start <= self.end),
            "reversed chromosome or coordinate range"
        );
        match (&self.lrs, &self.srs) {
            (Some(_), Some(_)) => Ok(Mode::Hybrid),
            (Some(_), None) => Ok(Mode::Long),
            (None, Some(_)) => Ok(Mode::Short),
            _ => anyhow::bail!("provide at least one of -l and -n"),
        }
    }
    pub fn emit_small(&self) -> bool {
        self.small != 0 && self.platform != Platform::ErrorProne
    }
}
