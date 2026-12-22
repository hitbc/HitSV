//! Shared reference selection for cohort merging and genotyping.
use clap::Args;
use std::path::PathBuf;

pub(super) const MERGE_EXAMPLES: &str = "\
Read samples in joint VCF header order and write a TSV to stdout.
FASTA and sample IDs start at zero. Filtering never renumbers them.

  hitsv cohort-merge ref.fa joint.vcf samples/ > merged.tsv

To reproduce the previous limit of the first 24 FASTA entries for VCF input,
use the .fai for the same reference.

  head -n 24 ref.fa.fai | cut -f1 > first24.txt
  hitsv cohort-merge ref.fa joint.vcf samples/ \\
      --contig-list first24.txt > merged.tsv";

pub(super) const FORCE_EXAMPLES: &str = "\
Recompute genotypes from one sample's short reads and write a VCF to stdout.
The sample ID labels the output. Previous GT values do not contribute votes.
The VCF header lists all FASTA contigs even when records are filtered.

  hitsv cohort-genotype ref.fa merged.tsv short.bam ref.idx 0 > sample0.vcf

To select the first 24 FASTA entries as in earlier cohort VCF processing,
use the .fai for the same reference.

  head -n 24 ref.fa.fai | cut -f1 > first24.txt
  hitsv cohort-genotype ref.fa sites.vcf short.bam ref.idx 0 \\
      --contig-list first24.txt > sample0.vcf";

#[derive(Debug, Args)]
pub struct CohortArgs {
    /// FASTA defining contig names, order and zero-based IDs.
    pub reference: PathBuf,
    #[arg(
        long,
        value_name = "FILE",
        help = "One FASTA name per line. No 24-contig limit.",
        long_help = "\
By default all FASTA contigs are eligible, including scaffolds
and decoys. Supply one case-sensitive FASTA name per line.
Blank lines and duplicates are ignored. An empty list or an
unknown name is an error.

Filtering keeps the original FASTA order and IDs in VCF and TSV.
Use --log-level info for selected contig and skipped record counts."
    )]
    pub contig_list: Option<PathBuf>,
}
