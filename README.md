# Structural variant detection across sequencing technologies (HitSV v3)

HitSV detects and genotypes germline structural variants (SVs) from long reads, paired short reads, genome assemblies or a combination of long and short reads. It uses local assembly to reconstruct variant alleles, including inserted sequences, and can export local haplotypes for population studies of complex SVs.

**30× PacBio HiFi in under 4 minutes on 8 CPU cores.** In the HG002 whole-genome benchmark, the pre-release Rust caller for HitSV 3.0.0 detected and genotyped SVs from aligned reads in **197.8 seconds** with **3.15 GiB** peak RSS.

HitSV 3.0.0 processes chromosomes in parallel and writes one VCF in reference order. Run the whole genome with up to eight workers.

```bash
hitsv call -r ref.fa -l sample.hifi.bam -p HIFI -t 8 -o sample.vcf.gz
```

### What's new in 3.0.0

**Whole-genome runtime on 8 CPU cores.** Calling took **3 min 18 s for 30× HiFi** and **5 min 2 s for 30× ONT**. Both hybrid runs finished calling in about six minutes. The HG002 benchmark used aligned reads and the pre-release Rust caller.

| Input | Calling (min:sec) | Prep (min:sec) | First run (min:sec) | Peak RSS (GiB) |
| --- | ---: | ---: | ---: | ---: |
| HiFi 30× | 3:18 | — | 3:18 | 3.15 |
| ONT 30× | 5:02 | — | 5:02 | 3.24 |
| SRS 30× | 4:38 | 6:57 | 11:34 | 3.58 |
| SRS 60× | 11:11 | 10:38 | 21:48 | 5.15 |
| SRS 30× + HiFi 4× | 6:09 | 6:57 | 13:06 | 3.89 |
| SRS 30× + ONT 4× | 5:39 | 6:57 | 12:36 | 4.11 |

First-run estimates add separately timed short-read preparation to calling before rounding to the nearest second. Reuse the same preparation files for runs with the same short-read library. Peak memory covers calling only. A dash means no short-read preparation was needed.

- **Call quality.** Recall, precision, F1 and genotype concordance improved in all six HG002 whole-genome comparisons. At 30× short-read coverage, HitSV recovered 526 more true variants with 182 fewer false positives. Across six other species, F1 improved in 48 of 49 conditions, including 38 of 39 with complete historical logs.
- **Variant interpretation.** New DUP and INV candidate tags preserve the original VCF alleles and genotypes. The release also improves repeat-region calling, breakpoint placement and logging.

[Detailed comparison with HitSV 2.0.4, including benchmark conditions and all 49 multi-species results](IMPROVEMENTS-v3.0.0.md)

Upgrading from 2.0.4? See [Multithreading](#multithreading) and [Migrating from 2.0.4](#migrating-from-204) before reusing a shell script. To try HitSV with the bundled data, start with the [HG002 demo](#hg002-demo).

## Contents

- [Overview](#overview)
- [Installation](#installation)
- [Usage](#usage)
  - [Long reads and assemblies](#long-reads-and-assemblies)
  - [Short reads](#short-reads)
  - [Hybrid calling](#hybrid-calling)
  - [Multithreading](#multithreading)
  - [Chromosomes and regions](#chromosomes-and-regions)
- [Calling options and output](#calling-options-and-output)
- [Local assembly for specified intervals](#local-assembly-for-specified-intervals)
- [Population analysis](#population-analysis)
- [HG002 demo](#hg002-demo)
- [Migrating from 2.0.4](#migrating-from-204)
- [Changelog](#changelog) · [License](#license) · [Publications](#publications) · [Contact](#contact)

## Overview

| Input | Examples | Required arguments to `hitsv call` |
| --- | --- | --- |
| Long-read sequencing (LRS) | Oxford Nanopore (ONT), PacBio HiFi | `-r ref.fa -l long.bam` |
| Assembly (ASM) | Genome or T2T assembly aligned to the reference | `-r ref.fa -l asm.bam -p ASM` |
| Short-read sequencing (SRS) | Paired-end Illumina or BGI-T7 | `-r ref.fa -n short.bam -I ref.idx` |
| Hybrid | Short reads and low-depth long reads from the same sample | `-r ref.fa -n short.bam -I ref.idx -l long.bam` |

HitSV can use long reads at coverage below 5×. Where paired short reads are also available, hybrid calling combines their evidence with the long reads in a single run.

The [HitSV call results repository](https://github.com/hitbc/HitSV_call_results) contains results for HG002–HG007, the 1000 Genomes Project and six other species, including macaque, mouse, zebrafish, fruit fly, Arabidopsis and soybean. Check the version associated with each dataset when comparing results.

## Installation

### Precompiled static binary

For Linux x86-64, use the static binary from the [HitSV releases page](https://github.com/hitbc/HitSV/releases). No Rust installation is needed to run it. The examples below use the executable name `hitsv`. From the directory containing the downloaded binary, adjust the source filename if necessary.

```bash
mkdir -p "$HOME/.local/bin"
install -m 755 ./hitsv-3.0.0 "$HOME/.local/bin/hitsv"
export PATH="$HOME/.local/bin:$PATH"
hitsv --version
hitsv --help
hitsv call --help
```

For this release, `hitsv --version` prints `hitsv 3.0.0`. In a local build tree, the versioned static binary is available at `bin/musl/hitsv-3.0.0`.

### Anaconda

Install HitSV via [Anaconda](https://anaconda.org/fengheli/hitsv) on Linux x86-64 with a single command:

```bash
conda install -c fengheli hitsv
```

### Building from source

Building requires Rust 1.89 or later (edition 2024), Cargo, a C compiler, CMake and libclang. The precompiled alignment library (`sw_lib`) is included in the repository. Cargo automatically downloads the required dependencies during compilation.

From the directory containing both projects, build a native executable with Cargo.

```bash
cd hitsv-rs
cargo build --release --locked -p hitsv
./target/release/hitsv --version
```

For a static Linux x86-64 build, install `musl-gcc`, musl headers and `readelf`. From `hitsv-rs/`, with the locked Cargo dependencies cached locally, run

```bash
rustup target add x86_64-unknown-linux-musl
bash scripts/build-musl.sh test
./target/x86_64-unknown-linux-musl/release/hitsv --version
```

If your distribution includes `build.sh` and `extras/cargo-vendor.tar.gz`, run `bash build.sh musl-test` from their parent project directory to use the bundled Cargo dependencies. The script tests the workspace and checks the static executable for dynamic dependencies.

## Usage

Use coordinate-sorted, indexed BAM or CRAM files aligned to the same reference FASTA. Keep sequence names, lengths and order consistent across the FASTA, alignment headers and repeat index. Prepare missing indexes with `samtools faidx ref.fa` and `samtools index sample.bam` (or the corresponding CRAM filename).

### Long reads and assemblies

Choose the long-read preset with `-p`. Each command below is an independent whole-genome example.

```bash
# PacBio HiFi
hitsv call -r ref.fa -l sample.hifi.bam -p HIFI -t 8 -o hifi.vcf.gz

# High-accuracy ONT
hitsv call -r ref.fa -l sample.ont.cram -p ONT_Q20 -t 8 -o ont.vcf.gz

# Noisier long reads
hitsv call -r ref.fa -l sample.noisy.bam -p ERR_PRONE -t 8 -o noisy.vcf.gz

# Assembly aligned to the reference
hitsv call -r ref.fa -l sample.asm.bam -p ASM -t 8 -o asm.vcf.gz
```

### Short reads

Build the local repeat index once per reference FASTA. Every call with `-n` requires this index through `-I`. The FASTA index `ref.fa.fai` serves a separate purpose.

```bash
hitsv srs-index-repeats ref.fa > ref.idx
hitsv call -r ref.fa -n short.bam -I ref.idx -t 8 -o short.vcf.gz
```

For repeated analyses of the same sample, you can save the short-read statistics and prepare a BAM of distant pairs. This includes pairs on different chromosomes and distant pairs on the same chromosome. Sort and index the extracted BAM before passing it to `-L`.

```bash
hitsv srs-stats ref.fa short.bam > short.stats.json
hitsv srs-extract-pairs -t 8 ref.fa short.bam pairs.bam
samtools sort -o pairs.sorted.bam pairs.bam
samtools index pairs.sorted.bam

hitsv call -r ref.fa -n short.bam -I ref.idx \
    -T short.stats.json -L pairs.sorted.bam -t 8 -o short.prepared.vcf.gz
```

Without `-T`, HitSV estimates depth, read length and insert sizes at startup. For a small regional BAM, supply statistics estimated from the corresponding full library. Reuse `-T` and `-L` only with the matching short-read data.

### Hybrid calling

Provide both alignment files in the same command. The repeat index is required. The statistics and distant-pair BAM from [Short reads](#short-reads) are optional.

```bash
hitsv call -r ref.fa -l sample.hifi.bam -p HIFI \
    -n short.bam -I ref.idx -T short.stats.json -L pairs.sorted.bam \
    -t 8 -o hybrid.vcf.gz --log-file hybrid.log
```

Use `-k FILE` to supply a compatible k-mer profile for hybrid polishing. To reuse previously discovered short-read candidates, add `-Y short.vcf.gz` with `-n`. HitSV reads the first sample's `GT` and `SR` from biallelic HitSV records and still uses the short reads for hybrid evidence.

### Multithreading

Use **`hitsv call -t N`** or **`--threads N`** for LRS, ASM, SRS and hybrid calling. The default is 1. Choose a positive integer within your CPU allocation.

| Command or scope | What `-t 8` does |
| --- | --- |
| `hitsv call` on a whole genome | Processes up to eight reference sequences concurrently |
| `hitsv call -S 0 -E 2` | Uses at most three calling workers for those three header IDs |
| `hitsv call -S 0 -E 0` | Uses one calling worker, even for a large chromosome |
| `hitsv srs-extract-pairs` | Sets the total CPU budget for pair extraction to eight |

HitSV assigns each chromosome or reference contig to one worker. It can start expensive chromosomes early and writes results in reference order through a single writer. One invocation produces one output file. You can retire the per-chromosome loop, `-H` and manual VCF concatenation from the 2.x workflow.

```bash
# One job allocated 16 CPUs, with a separate progress log
hitsv call -r ref.fa -l sample.hifi.bam -p HIFI \
    --threads 16 --log-level info --log-file sample.log -o sample.vcf.gz
```

When running several samples concurrently, divide the available CPUs among jobs. For example, on 16 allocated CPUs, start with two samples at `-t 8` each. More workers can increase memory and I/O demand. Reduce `-t` if memory is limited. `--alignment-memory-mib` defaults to 64 MiB of working space **per alignment**. Total memory also includes reads, results and retained buffers.

### Chromosomes and regions

Omit region options for a whole-genome call. `-S` and `-E` select the first and last **zero-based alignment header IDs**. `-s` and `-F` are **zero-based, inclusive** positions on the first and last selected sequences. To restrict both ends to one chromosome, always set `-S` and `-E` to the same ID.

```bash
# List zero-based IDs and sequence names in alignment header order
samtools view -H sample.hifi.bam | awk '$1 == "@SQ" {print i+0, $2; i++}'

# First sequence in the header
hitsv call -r ref.fa -l sample.hifi.bam -p HIFI -S 0 -E 0 -o first.vcf

# Positions 11,500,000 through 18,500,000 on the second sequence
hitsv call -r ref.fa -l sample.hifi.bam -p HIFI \
    -S 1 -E 1 -s 11500000 -F 18500000 -o region.vcf

# Short reads on chrX, assuming chrX has header ID 22
hitsv call -r ref.fa -n short.bam -I ref.idx \
    -S 22 -E 22 -s 11500000 -F 18500000 -o region.short.vcf
```

For example, the first million bases correspond to `-s 0 -F 999999`. VCF `POS` uses one-based coordinates.

## Calling options and output

### Long-read and contig alignment presets

Use `-p` (`--long-read-preset`) to describe the **input reads or assembly**. Use `-P` (`--contig-alignment-preset`) to describe the **expected divergence between assembled contigs and the reference**. These choices are independent.

| Option | Use |
| --- | --- |
| `-p ONT_Q20` | High-accuracy ONT reads (default) |
| `-p HIFI` | PacBio HiFi reads, also accepted as `CCS` |
| `-p ERR_PRONE` | Noisier long reads. Disables nearby small-variant output |
| `-p ASM` | Aligned assembly sequences |
| `-P asm5` | Closely matching sequences, including typical human samples (default) |
| `-P asm10` | Moderate sample-to-reference divergence |
| `-P asm20` | Higher sample-to-reference divergence |
| `-P m2` | HitSV scoring profile `1,15,18,3,65,1` |

### Output and logging

| Option | Default | Description |
| --- | --- | --- |
| `-o, --output FILE` | stdout | Write results to a file. VCF filenames ending in `.gz`, `.bgz` or `.bgzf` enable BGZF compression |
| `-B, --output-format FORMAT` | `VCF` | VCF v4.2 or `PURE_STR` local assembly text with `-l` |
| `-m, --min-sv-len BP` | 25 | Minimum reported SV length. Use `-m 50` for a 50 bp SV threshold |
| `-v, --emit-small-variants 0\|1` | 1 | Emit nearby small variants associated with long-read SVs, except in `ERR_PRONE` |
| `-f, --emit-phased-gt 0\|1` | 1 | Emit phased GT notation. Use `-f 0` for unphased genotypes |
| `-H, --no-header` | off | Omit the VCF header |
| `--log-level LEVEL` | `info` unless set by `RUST_LOG` | Choose `off`, `error`, `warn`, `info`, `debug` or `trace`. Use `debug` to inspect scheduling |
| `--log-file FILE` | stderr | Append logs to a separate file. Fatal command errors still go to stderr |

With `-f 1`, HitSV can assign allele order deterministically when local phase evidence is missing. A phased separator alone does not establish phase between sites.

Use `-o sample.vcf.gz` for compressed output. Shell redirection such as `> sample.vcf.gz` writes plain text. HitSV does not create a VCF index. If needed, index a coordinate-sorted BGZF VCF separately with `tabix -p vcf sample.vcf.gz`.

### DUP and INV candidate annotations

By default, HitSV marks candidate adjacent duplications and in-place inversions with `HITSV_CAND=DUP` or `HITSV_CAND=INV` in VCF INFO. A record carrying both `SVTYPE=INS` and `HITSV_CAND=DUP` remains an insertion. Annotation preserves the original coordinates, alleles, genotypes and record order. Several records may describe one event.

The annotation threshold is **50 bp** by default. Adjust it with `--annotation-min-len` or disable annotation with `--no-annotation`. The independent `-m` threshold controls SV reporting.

## Local assembly for specified intervals

Use `-b, --force-assembly-bed` with long reads or aligned assemblies to replace long-read signal discovery with specified intervals. Supply chromosome name, start and end in the first three BED columns. Use the same reference names across samples.

```bash
# Report variants in VCF
hitsv call -r ref.fa -l sample.hifi.bam -p HIFI -b regions.bed -o forced.vcf

# Export assembled sequences for population analysis
mkdir -p sampleA
hitsv call -r ref.fa -l sample.hifi.bam -p HIFI -b regions.bed \
    -B PURE_STR -o sampleA/contigs.txt
```

Both `-b` and `PURE_STR` require `-l`. In hybrid mode, `-b` also skips short-read discovery. Candidates supplied with `-Y` are still used. For ordinary regional discovery, use [chromosome and position options](#chromosomes-and-regions).

## Population analysis

### Comparing local haplotypes and complex SVs

1. Call each sample and identify regions of interest. Use `hitsv tools complex-sv-regions --help` for the haplotype-specific 500 bp window analysis.
2. Run the same BED intervals on each sample with `-B PURE_STR`. Save each sample in its own named directory.
3. List one contig file per line in `contigs.list`, for example `sampleA/contigs.txt` and `sampleB/contigs.txt`. Group sequences by interval.
4. Annotate each region FASTA with RepeatMasker and Tandem Repeats Finder (TRF, `-ngs` format). Compare local haplotypes and examine clustered and nested variants.

```bash
hitsv tools group-contigs-by-region contigs.list regions/ ref.fa
# For one annotated region, substitute the actual filenames and platform (HPRC or ONT)
hitsv tools joint-contig-analysis region.fa region.fa.out region.trf HPRC
```

For mobile element and tandem repeat (MEI–TR) arrays, run the [single-region Python script](py/mei_tr_array_single_region_detection.py) with both annotation files.

```bash
python3 py/mei_tr_array_single_region_detection.py -f region.fa.out region.trf
```

### Merging calls and genotyping samples

`hitsv cohort-merge` uses the joint VCF header to determine sample order and reads per-sample VCFs from a directory. `hitsv cohort-genotype` genotypes one short-read sample against a candidate VCF or the merged TSV. The final argument is a zero-based sample ID.

```bash
hitsv cohort-merge ref.fa joint.vcf sample_vcfs/ > cohort.tsv
hitsv cohort-genotype ref.fa cohort.tsv short.bam ref.idx 0 > sample0.vcf
```

Both commands process all FASTA sequences by default. Use `--contig-list FILE` with one FASTA sequence name per line to limit the analysis.

## HG002 demo

Run the following commands from the project root with `hitsv` on your PATH. The [demo directory](demo/) contains a 1 Mb reference segment, a PacBio HiFi subset around position 869,000 on chromosome 1 (approximately 10×) and paired Illumina reads (approximately 60×). The supplied JSON provides library statistics that are difficult to estimate from a small subset.

```bash
mkdir -p demo-results
ref=demo/hs37d5_1_0_1000000.fa
long=demo/LRS_HG002_1_869000_870000_10X_demo.bam
short=demo/SRS_HG002_1_0_1000000_60X_demo.bam
stats=demo/SRS_HG002_stat.json

hitsv srs-index-repeats "$ref" > demo-results/ref.idx

hitsv call -r "$ref" -S 0 -E 0 -s 0 -F 999999 \
    -l "$long" -p HIFI -o demo-results/lrs.vcf

hitsv call -r "$ref" -S 0 -E 0 -s 0 -F 999999 \
    -n "$short" -I demo-results/ref.idx -T "$stats" -o demo-results/srs.vcf

hitsv call -r "$ref" -S 0 -E 0 -s 0 -F 999999 \
    -l "$long" -p HIFI -n "$short" -I demo-results/ref.idx -T "$stats" \
    -o demo-results/hybrid.vcf

grep -vc '^#' demo-results/*.vcf
```

With the bundled inputs and HitSV 3.0.0, the example produces 14 LRS, 21 SRS and 33 hybrid VCF records. These counts include any emitted small variants. The demo covers only one reference sequence, so it uses one calling worker at any thread setting.

## Migrating from 2.0.4

Replace the old `HitSV_multy_process.sh` workflow with a direct `hitsv call`. The wrapper's options and the caller's options have different meanings.

| 2.x wrapper | 3.0.0 equivalent |
| --- | --- |
| `LRS`, `SRS` or `Hybrid` mode | Select inputs with `-l`, `-n -I` or both |
| `-t /path/to/HitSV` | Invoke `/path/to/hitsv call` directly |
| `-m 8` for eight processes | Use `-t 8` for up to eight chromosome workers. Caller `-m` sets SV length in bp |
| `-i ref.stat.txt` | Use uppercase `-I ref.idx` with the matching repeat index |
| `-c 23` | Use `-S 0 -E 23` for the first 24 header entries, or omit both for all sequences |
| `-w work/` | Create the directory and set `-o work/sample.vcf.gz --log-file work/sample.log` |

For short reads, the old wrapper also prepared auxiliary files. Run [short-read preparation](#short-reads) explicitly when reusing statistics or distant pairs.

| Legacy command or option | Preferred spelling in 3.0.0 |
| --- | --- |
| `srs_fa_stat` | `srs-index-repeats` |
| `srs_bam_stat` | `srs-stats` |
| `srs_trans_reads` | `srs-extract-pairs` |
| `--LRS_preset` | `--long-read-preset` |
| `--Contig_aln_preset` | `--contig-alignment-preset` |
| `--FC_BED` | `--force-assembly-bed` |
| `--random_phasing` | `--emit-phased-gt` |

The spellings in the left column remain available as aliases. Remove `call -e` (`--MAX_read_ERR_RATE`) and `-R` from old commands. Version 3.0.0 supports germline calling only. Somatic calling and its dedicated options have been removed.

## Changelog

### v3.0.0 (2026-12-22)

- **Under 4 minutes on 8 cores for 30× HiFi.** The pre-release Rust caller completed HG002 whole-genome SV calling in 197.8 seconds with 3.15 GiB peak RSS. The 30× ONT run took 5 min 2 s.
- Reimplemented germline SV calling in Rust with chromosome-level parallelism and ordered output.
- Improved repeat-region candidate selection, breakpoint placement and genotype evidence review.
- Added DUP and INV candidate annotations, BGZF output by filename and configurable logging.
- Updated command names, help and cohort processing across reference sequences. See the [full performance and feature comparison](IMPROVEMENTS-v3.0.0.md) for datasets, build versions and limitations.

### v2.0.4 (2026-06-24)

Added contig polishing for lower-accuracy long reads and alternative realignment presets for datasets with greater sample-to-reference divergence.

### v2.0.2 (2026-04-09)

Added a check for the required local repeat index when processing short reads.

## License

HitSV is licensed under the [GNU General Public License v3.0](hitsv-rs/LICENSE). See [third-party notices](hitsv-rs/NOTICE.md) for dependency information.

## Publications

### APA

Li, G., Liu, Y., Zhang, A., Lin, X., Hu, Z., Liu, B., ... & Wang, Y. (2026). Structural variant detection across sequencing technologies. *Nature Biotechnology*, 1–13. https://doi.org/10.1038/s41587-026-03332-9

### BibTeX

```bibtex
@article{li2026structural,
  title     = {Structural variant detection across sequencing technologies},
  author    = {Li, Gaoyang and Liu, Yadong and Zhang, Anqi and Lin, Xiaoyi and Hu, Zheng and Liu, Bo and Qian, Long and Wang, Yadong},
  journal   = {Nature Biotechnology},
  pages     = {1--13},
  year      = {2026},
  publisher = {Nature Publishing Group US, New York},
  doi       = {10.1038/s41587-026-03332-9}
}
```

## Contact

**Gaoyang Li (李高阳)**  
Email: [harryrosellegustav@gmail.com](mailto:harryrosellegustav@gmail.com)  
WeChat: fenghe728
