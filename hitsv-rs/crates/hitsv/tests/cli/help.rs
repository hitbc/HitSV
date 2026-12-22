use super::{Result, run};
use clap::Parser;
use hitsv::cli::Cli;

#[test]
fn workflow_headings_modes_log_levels_and_examples() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    let main = run(dir, &["--help"])?;
    let tools = run(dir, &["tools", "--help"])?;
    let call = run(dir, &["call", "--help"])?;
    for heading in [
        "Variant calling:",
        "Short-read preparation (SRS and Hybrid):",
        "Cohort analysis:",
        "Utilities:",
        "Execution:",
        "Logging:",
        "General:",
    ] {
        assert!(main.contains(heading), "{heading}");
    }
    for heading in [
        "Sequence utilities:",
        "Complex variant analysis:",
        "Alignment analysis:",
        "Genomic windows (all FASTA contigs by default):",
    ] {
        assert!(tools.contains(heading), "{heading}");
    }
    for phrase in [
        "Short-read inputs (SRS and Hybrid):",
        "Long-read and hybrid options:",
        "Region (zero-based, inclusive):",
        "Annotation:",
        "Advanced:",
        "HITSV_CAND",
        "srs-index-repeats",
        "srs-stats",
        "srs-extract-pairs",
        "samtools index",
        "BGZF",
        "same contig",
        "separator alone",
        "replace short-read discovery",
    ] {
        assert!(call.contains(phrase), "{phrase}");
    }
    for page in [&main, &call, &tools] {
        for level in ["off", "error", "warn", "info", "debug", "trace"] {
            assert!(
                page.lines()
                    .any(|line| line.split_whitespace().next() == Some(level)),
                "{level}"
            );
        }
        assert!(page.contains("--log-level overrides RUST_LOG"));
    }
    assert_eq!(call, run(dir, &["help", "call"])?);
    let mut examples = 0;
    for page in [&main, &call] {
        for line in page
            .split_once("Examples:")
            .unwrap()
            .1
            .replace("\\\n", " ")
            .lines()
            .map(str::trim_start)
        {
            if line.starts_with("hitsv ") {
                let args = line.split_whitespace().take_while(|s| *s != ">");
                Cli::try_parse_from(args)?;
                examples += 1;
            }
        }
    }
    assert!(examples >= 10);
    Ok(())
}

#[test]
fn cohort_help_explains_default_scope_and_previous_selection() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    for command in ["cohort-merge", "cohort-genotype"] {
        for flag in ["-h", "--help"] {
            let help = run(tmp.path(), &[command, flag])?;
            assert!(help.contains("--contig-list <FILE>"), "{help}");
            assert!(help.contains("all FASTA contigs"), "{help}");
            if flag == "--help" {
                for phrase in [
                    "case-sensitive",
                    "first 24",
                    "cut -f1",
                    "--contig-list first24.txt",
                ] {
                    assert!(help.contains(phrase), "{help}");
                }
            }
        }
    }
    Ok(())
}

#[test]
fn window_help_explains_all_contigs_and_legacy_selection() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    for name in [
        "window-signals-srs",
        "window-signals-lrs",
        "annotate-windows",
    ] {
        for flag in ["-h", "--help"] {
            let help = run(tmp.path(), &["tools", name, flag])?;
            for phrase in [
                "All FASTA contigs",
                "--contig-list <FILE>",
                "first 24",
                "--contig-list first24.txt",
            ] {
                assert!(help.contains(phrase), "{help}");
            }
        }
    }
    Ok(())
}
