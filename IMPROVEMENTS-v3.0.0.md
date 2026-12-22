# HitSV 3.0.0 compared with 2.0.4

[Back to the README](README.md) · [HG002](#hg002) · [Six species](#six-species) · [Implementation](#implementation) · [DUP and INV](#dup-and-inv-candidate-annotations) · [All 49 conditions](#all-49-conditions)

**The Rust caller processed 30× PacBio HiFi alignments for HG002 in 197.8 seconds on eight CPU cores**, with 3.15 GiB peak resident memory. That is 3 minutes 18 seconds to call and genotype SVs across chromosomes 1–22, X and Y. Timing starts from aligned reads and excludes read mapping and truth-set evaluation.

On the same eight-core allocation, 30× ONT took 5 min 2 s. Calling took 4 min 38 s for 30× short reads and 11 min 11 s for 60× short reads. With the 30× short-read files prepared, the HiFi and ONT hybrid runs took 6 min 9 s and 5 min 39 s, respectively.

### Which builds were measured?

The server benchmarks used pre-release builds of the 3.0.0 implementation. Rust 0.2.0 supplied the HG002 results and four multi-species reruns. The full multi-species series used Rust 0.1.0. Version 0.2.1 cleaned up CLI aliases. The final 3.0.0 executable has no separate full server measurement in this dataset. Timing varies with hardware, storage load, coverage and reference composition.

The tables give **2.0.4 → Rust** values. Recall measures sensitivity against the truth set. Precision measures the fraction of calls matching truth. F1 is their harmonic mean. GT concordance measures genotype agreement among matched records, so the set of records can change between runs. Differences are in percentage points, computed before rounding.

## HG002

### Whole-genome detection and genotyping

Each input was evaluated against 28,188 HG002 Q100 v1.1 truth variants in GRCh38 high-confidence regions on chr1–22, X and Y. Truvari 5.4.0 used SINGLE matching with `--passonly --dup-to-ins -p 0 -P 0.7`. Historical 2.0.4 revisions were r21 for short reads, r49 for long reads and r55 for hybrid inputs. HG002 also contributed to development and regression testing.

| Input | Recall (%) | Precision (%) | F1 (%) | GT concordance (%) |
| --- | ---: | ---: | ---: | ---: |
| SRS 30× | 29.825 → 31.691 | 90.985 → 93.207 | 44.924 → 47.300 | 81.611 → 84.574 |
| SRS 60× | 36.164 → 37.846 | 91.772 → 92.316 | 51.883 → 53.684 | 80.901 → 84.655 |
| HiFi 30× | 86.090 → 86.122 | 95.412 → 95.496 | 90.511 → 90.567 | 93.918 → 93.986 |
| ONT 30× | 92.468 → 92.557 | 94.868 → 94.921 | 93.653 → 93.724 | 94.725 → 94.895 |
| SRS 30× + HiFi 4× | 66.493 → 67.823 | 92.819 → 93.236 | 77.481 → 78.525 | 81.108 → 82.843 |
| SRS 30× + ONT 4× | 70.005 → 71.598 | 93.252 → 93.687 | 79.973 → 81.166 | 81.929 → 83.614 |

All 24 metrics increased. The largest F1 gain was **+2.376 points** for 30× short reads, with 526 more true positives and 182 fewer false positives. At 60×, short-read GT concordance gained 3.755 points, although recall remained below 38%. Adding low-depth long reads gave much higher recall than short reads alone. The two hybrid comparisons against 2.0.4 gained 1.330 and 1.593 recall points. Long-read-only F1 changed by less than 0.1 point for both platforms.

### Eight-core whole-genome runs

| Input | 2.0.4 job (s) | Rust call (s) | Prep (s) | First run (s) | 2.0.4 job (GiB) | Rust RSS (GiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SRS 30× | 3700 | 277.6 | 416.8 | 694.3 | 6.87 | 3.58 |
| SRS 60× | 7472 | 670.5 | 637.9 | 1308.4 | 10.51 | 5.15 |
| HiFi 30× | 991 | 197.8 | 0.0 | 197.8 | 8.05 | 3.15 |
| ONT 30× | 1252 | 302.3 | 0.0 | 302.3 | 10.57 | 3.24 |
| SRS 30× + HiFi 4× | 4361 | 369.0 | 416.8 | 785.8 | 6.87 | 3.89 |
| SRS 30× + ONT 4× | 4132 | 338.8 | 416.8 | 755.5 | 7.18 | 4.11 |

**Planning a first run.** Add the separately measured preparation and calling times before rounding. For example, 30× SRS takes about 11 min 34 s including preparation. The same preparation files can serve both hybrid runs. With those files available, use the Rust call column to estimate the additional time.

The historical r21 jobs covered 25 reference IDs and included wrapper overhead. Rust covered 24 and reused short-read files. Preparation times were measured separately and can be shared across runs using the same library. The historical ONT input paths also differed. Slurm job memory and caller peak RSS cover different processes. These figures help plan resources, but the 991 s and 197.8 s HiFi measurements cannot establish a controlled whole-genome speedup.

## Six species

The study covered Arabidopsis, fruit fly, mouse, crab-eating macaque, zebrafish and soybean. The 27 `asm10` and 22 `asm20` conditions partly reuse sequencing inputs. Each condition carries equal weight. Assembly-derived truth sets were evaluated with Truvari MULTI and `--passonly --dup-to-ins -p 0 -P 0.7 --sizemax 50000`. One record can participate in multiple matches. Direct comparisons with HG002 scores are therefore limited.

| Metric | Improved | Unchanged | Lower | Median change (points) | Median change in 39 complete runs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Recall | 41 | 1 | 7 | +0.176 | +0.080 |
| Precision | 37 | 0 | 12 | +0.112 | +0.165 |
| F1 | 48 | 0 | 1 | +0.371 | +0.277 |
| GT concordance | 38 | 0 | 11 | +0.947 | +0.541 |

Ten historical r55 logs showed an aborted child process or lacked a completion marker. Excluding them, F1 improved in 38 of 39 comparisons. Fruit fly ONT with `asm10` had the only F1 decrease (0.027 points). Genotyping did not always follow F1. Arabidopsis ONT with `asm20` lost 1.606 GT points.

### Runtime and memory across species

In 38 of 39 complete historical comparisons, Rust 0.1.0 calling took less time than the 2.0.4 r55 wrapper. Mouse ONT was the exception. Four eight-core Rust 0.2.0 reruns reproduced the earlier VCFs and evaluation summaries. Mouse ONT read time varied considerably, so the full time difference cannot be attributed to code changes.

| Input | 2.0.4 r55 script (s) | Rust 0.1.0 → 0.2.0 (s) | 2.0.4 r21 job (GiB) | Rust 0.1.0 → 0.2.0 RSS (GiB) |
| --- | ---: | ---: | ---: | ---: |
| asm10 Mouse ONT | 1400 | 2068.5 → 531.9 | 69.02 | 3.65 → 3.84 |
| asm10 Macaque ONT | 3776 | 1314.3 → 1208.1 | 127.89 | 6.13 → 6.29 |
| asm20 Arabidopsis SRS | 1765 | 117.1 → 119.3 | — | 1.81 → 1.80 |
| asm20 Soybean SRS + HiFi | 3734 | 542.6 → 302.3 | — | 2.17 → 3.01 |

The r55 scripts included preparation where applicable, per-chromosome calling and merging. Rust used eight cores and existing auxiliary files. The only paired historical memory data came from separate 16-core r21 jobs for `asm10`. A dash indicates unavailable data. The [full tables](#all-49-conditions) keep the different measurement scopes separate.

## Implementation

HitSV 3.0.0 moves the germline caller from C/C++ to Rust. Both versions extract breakpoint signals, assemble local haplotypes, realign candidate alleles and genotype them using read evidence. The rewrite changed several stages together. The benchmarks measure their combined effect and do not isolate the contribution of the programming language.

- **Chromosome scheduling.** One process uses a fixed worker pool. It can start high-cost contigs early and writes results in reference order. This avoids repeated process initialization and manual merging.
- **Sequence processing.** Lookup tables handle base decoding and reverse complementation. Rolling k-mers and integer keys reduce repeated sequence scans and temporary strings during assembly.
- **Alignment and memory.** The caller reuses alignment workspaces and uses blockwise traceback for long windows. It retains read information on demand and releases buffers between stages.
- **Data access.** Workers reuse reference indexes and nearby intervals. Buffered reads, writes and compressed output reduce I/O overhead. Storage throughput and cache state still affect elapsed time.

### Calling changes and fixes

The new implementation revises sequence correction and candidate path selection in repeats, refines breakpoint placement and reviews allele support across short-read, long-read and hybrid inputs. These changes can affect which candidates survive and how nearby events are represented.

Fixes cover alignment boundaries and traceback, reference and index consistency, breakpoint orientation, genotype and phase handling, and VCF allele representation. Regression tests cover these areas. The benchmark cannot assign individual gains to particular fixes.

## DUP and INV candidate annotations

HitSV now checks whether a called allele can be explained by an adjacent duplication or an in-place inversion. This step runs after genotyping, filtering, merging and deduplication. It adds an INFO declaration and a candidate tag while preserving the original coordinates, REF, ALT, SVTYPE, SVLEN, FILTER, GT, record count and order.

### Adjacent duplication (DUP)

After removing the VCF anchor, HitSV compares the inserted sequence with the sequence immediately to the left and right of the breakpoint. A single reference copy is sufficient. For example, inserting `AGTC` at `AGTC|GGAA` produces `AGTCAGTCGGAA`. This short example illustrates the rule below the default 50 bp threshold.

- When a breakpoint lies inside an equivalent duplication interval, the insertion suffix can match the left flank and the prefix can match the right flank. Together they must account for the entire insertion.
- For periodic repeats, the continuous match must span at least one full period and at least 20 bp.
- If the sample differs slightly from the reference, the same assembled contig must contain identical adjacent copies. HitSV also checks the ungapped donor sequence, both flanks and the allowed reference differences.

For example, an 80 bp insertion may carry `SVTYPE=INS;SVLEN=80;HITSV_CAND=DUP`. It remains available for ordinary INS evaluation and can also be selected as a duplication candidate.

### In-place inversion (INV)

For an equal-length replacement, the alternate segment must be the complete reverse complement of the reference segment. Unchanged and palindromic sequences are excluded. When the alignment represents an inversion as INS and DEL records, HitSV checks the same assembled contig for a consistent alignment path, equal reference and sample spans, full reverse complementation and matching flanks on both sides.

A reverse-oriented insertion or a single breakpoint alone is insufficient. When both interpretations qualify, a complete inversion takes precedence over duplication. The existing short-read inversion caller remains available independently of these tags.

### Controls and validation

Use `--annotation-min-len` to adjust the default 50 bp annotation threshold and `--no-annotation` to disable tagging. The separate `-m` option controls the minimum reported SV length.

| HG002 input | DUP records | INV records |
| --- | ---: | ---: |
| SRS 30× | 484 | 14 |
| SRS 60× | 582 | 14 |
| HiFi 30× | 1364 | 4 |
| ONT 30× | 1450 | 10 |
| SRS 30× + HiFi 4× | 849 | 14 |
| SRS 30× + ONT 4× | 1094 | 16 |
| Total | 5,823 | 72 |

These are record counts across six runs. One event can contribute more than one record or appear in several runs. After removing the annotation header and tags, VCF records were byte-identical in the on/off comparison. Q100 INS/DEL matching and genotyping were unchanged. Measuring the accuracy of DUP and INV interpretations requires independent truth sets.

## Command line and logging

Run `hitsv call -t 8` for up to eight chromosome workers (default 1). For `srs-extract-pairs`, `-t` controls the total CPU budget. Use `hitsv -h` for a task list and `hitsv call --help` for options, aliases and examples.

Progress and summaries go to stderr at `info` level by default. Use `--log-level debug` for scheduling details or `--log-file sample.log` to append logs separately. Explicit levels override `RUST_LOG`. VCF output paths ending in `.gz`, `.bgz` or `.bgzf` select BGZF compression.

Cohort and window commands now cover all reference sequences by default. Use `--contig-list` to restrict them. Somatic calling and the old `call -e` and `-R` options were removed. See the [migration guide](README.md#migrating-from-204).

## All 49 conditions

The figures show changes in recall, precision, F1 and genotype concordance (GT) alongside absolute calling time and peak RSS. Teal indicates an increase and orange a decrease. Read each signed value in percentage points. A dagger (†) marks a historical run with an incomplete or abnormal log.

[Download the full benchmark data (TSV)](extras/multispecies.tsv) for absolute quality scores, historical CPU allocations, elapsed times and memory measurements. The two plots use the same scales. SRS+HiFi and SRS+ONT denote hybrid inputs.

### asm10

![Whole-genome quality changes, calling time and peak memory for 27 asm10 conditions](public/asm10-whole-genome.svg)

### asm20

![Whole-genome quality changes, calling time and peak memory for 22 asm20 conditions](public/asm20-whole-genome.svg)
