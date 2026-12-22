//! Fixed compatibility inventory, independent of the production clap definitions.
use super::{Result, run};
use clap::{CommandFactory, Parser};
use hitsv::cli::{Call, Cli, Command};

// Short form, current long form, original long form and a non-default value.
const OPTIONS: &[(&str, &str, &str, &str)] = &[
    ("-r", "reference", "reference", "r.fa"),
    ("-l", "long-reads", "LRS_BAM", "long.bam"),
    ("-n", "short-reads", "SRS_BAM", "short.bam"),
    ("-I", "repeat-index", "ref_idx", "index"),
    ("-S", "start-contig-id", "st_chr_ID", "2"),
    ("-E", "end-contig-id", "ed_chr_ID", "3"),
    ("-s", "start-pos", "st_pos", "123"),
    ("-F", "end-pos", "ed_pos", "456"),
    ("-B", "output-format", "output_format", "PURE_STR"),
    ("-f", "emit-phased-gt", "random_phasing", "0"),
    ("-m", "min-sv-len", "MIN_SV_len", "64"),
    ("-v", "emit-small-variants", "Small_var", "0"),
    ("-o", "output", "output", "variants.txt"),
    ("-H", "no-header", "no-header", ""),
    ("-p", "long-read-preset", "LRS_preset", "HIFI"),
    (
        "-P",
        "contig-alignment-preset",
        "Contig_aln_preset",
        "asm10",
    ),
    ("-L", "distant-pairs", "TL_BAM", "pairs.bam"),
    ("-T", "short-read-stats", "status", "stats.json"),
    ("-k", "kmer-profile", "KMER_PROFILE", "profile"),
    ("-b", "force-assembly-bed", "FC_BED", "forced.bed"),
    ("-Y", "short-read-candidates", "INNER_TEST", "sites.vcf"),
];

fn parse(options: Vec<String>) -> Result<Box<Call>> {
    let Command::Call(call) = Cli::try_parse_from(options)?.command else {
        unreachable!()
    };
    Ok(call)
}

#[test]
fn short_new_and_original_call_options_produce_the_same_config() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let brief = run(tmp.path(), &["call", "-h"])?;
    let full = run(tmp.path(), &["call", "--help"])?;
    let mut short = vec!["hitsv".to_owned(), "call".to_owned()];
    let mut current = short.clone();
    let mut legacy = short.clone();
    let app = Cli::command();
    let call = app.find_subcommand("call").unwrap();
    for &(flag, name, old, value) in OPTIONS {
        let arg = call
            .get_arguments()
            .find(|a| a.get_long() == Some(name))
            .unwrap();
        assert_eq!(arg.get_short(), flag.chars().nth(1), "{name}");
        assert!(brief.contains(&format!("{flag}, --{name}")), "{name}");
        assert_eq!(
            arg.get_all_aliases(),
            (name != old).then_some(vec![old]),
            "{name}"
        );
        if name != old {
            assert!(!brief.contains(&format!("--{old}")), "{old}");
            assert!(full.contains(&format!("[alias: --{old}]")), "{old}");
        }
        short.push(flag.to_owned());
        current.push(format!("--{name}"));
        legacy.push(format!("--{old}"));
        if !value.is_empty() {
            for args in [&mut short, &mut current, &mut legacy] {
                args.push(value.to_owned());
            }
        }
    }
    let expected = parse(short)?;
    assert_eq!(parse(current)?, expected);
    assert_eq!(parse(legacy)?, expected);
    Ok(())
}

const MAIN: &[(&str, &[&str])] = &[
    ("call", &[]),
    ("srs-stats", &["ngs_bam_stat", "srs_bam_stat"]),
    ("srs-index-repeats", &["srs_fa_stat", "fa_stat"]),
    ("srs-extract-pairs", &["srs_trans_reads"]),
    ("cohort-merge", &["ngs_merging"]),
    ("cohort-genotype", &["ngs_fc"]),
    ("repeat-bed", &["fa_stat_bed"]),
    ("tools", &[]),
];
const TOOLS: &[(&str, &[&str])] = &[
    ("get-ref-region", &["get_ref_region"]),
    ("dump-ref-by-region", &["dump_ref_by_region"]),
    ("split-fasta", &["ref_split"]),
    ("reverse-complement", &["getReverseStr"]),
    ("align-seq", &["align_seq"]),
    ("complex-sv-regions", &["csv_region_500w"]),
    ("group-contigs-by-region", &["contig_file_split"]),
    ("joint-contig-analysis", &["FC_joint_ana"]),
    ("breakpoint-divergence", &["entropy_analysis"]),
    ("alignment-difference-stats", &["small_var_den"]),
    ("window-signals-srs", &["genomic_contest_Analysis_SRS"]),
    ("window-signals-lrs", &["genomic_contest_Analysis_LRS"]),
    ("annotate-windows", &["genomic_contest_Analysis_ANNO"]),
];

#[test]
fn every_old_command_reaches_the_new_page_and_only_long_help_lists_aliases() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    let app = Cli::command();
    for (prefix, inventory) in [(&[][..], MAIN), (&["tools"][..], TOOLS)] {
        let parent = prefix
            .first()
            .map_or(&app, |name| app.find_subcommand(name).unwrap());
        let menu = run(dir, &[prefix, &["-h"]].concat())?;
        let details = run(dir, &[prefix, &["--help"]].concat())?;
        for &(name, old) in inventory {
            let command = parent.find_subcommand(name).unwrap();
            assert_eq!(command.get_name(), name);
            assert_eq!(command.get_all_aliases().collect::<Vec<_>>(), old, "{name}");
            assert!(
                menu.lines()
                    .any(|line| line.split_whitespace().next() == Some(name)),
                "{name}"
            );
            let page = |name: &str, flag: &str| run(dir, &[prefix, &[name, flag]].concat());
            let brief = page(name, "-h")?;
            let full = page(name, "--help")?;
            for text in [&brief, &full] {
                assert!(
                    text.contains("Usage:") && text.contains("Logging:"),
                    "{name}"
                );
                for line in text.lines() {
                    assert!(line.chars().count() <= 80, "{name} {line}");
                }
            }
            for alias in old {
                assert!(!menu.contains(alias) && !brief.contains(alias), "{alias}");
                assert!(details.contains(alias) && full.contains(alias), "{alias}");
                assert_eq!(page(alias, "--help")?, full, "{alias}");
                assert_eq!(page(alias, "-h")?, brief, "{alias}");
            }
        }
    }
    Ok(())
}

#[test]
fn intermediate_rust_spellings_are_not_hidden_aliases() {
    for name in [
        "split-contigs",
        "entropy-analysis",
        "small-variant-density",
        "context-srs",
        "context-lrs",
        "context-annotate",
    ] {
        let error = Cli::try_parse_from(["hitsv", "tools", name, "--help"]).unwrap_err();
        assert_eq!(
            error.kind(),
            clap::error::ErrorKind::InvalidSubcommand,
            "{name}"
        );
    }
    for (command, name) in [
        ("call", "--translocation-reads"),
        ("call", "--phased-gt"),
        ("call", "--candidate-vcf"),
        ("srs-extract-pairs", "--mate_chr"),
    ] {
        let error = Cli::try_parse_from(["hitsv", command, name, "0"]).unwrap_err();
        assert_eq!(
            error.kind(),
            clap::error::ErrorKind::UnknownArgument,
            "{name}"
        );
    }
}
