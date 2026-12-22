//! Exercise scheduling through the CLI, including cursor reuse and empty targets.
use super::{Event, base_args, call, dataset, records};
use crate::{command::checked, cram};
use anyhow::Result;
use std::{fs, path::Path, process::Output};

const NAMES: [&str; 7] = ["z", "a", "chr20", "chr2", "u", "x", "r"];

fn seven(dir: &Path) -> Result<()> {
    dataset(
        dir,
        &NAMES.map(|name| (name, if name == "z" { Event::Dup } else { Event::Del })),
    )
}

fn invoke(dir: &Path, input: &str, threads: &str, extra: &[&str]) -> Result<Output> {
    let mut args = base_args(input);
    args.extend(["-t", threads, "-v", "0", "--log-level", "debug"]);
    args.extend_from_slice(extra);
    checked(dir, &args)
}

#[test]
fn bam_and_cram_reuse_readers_and_preserve_order() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    seven(dir)?;
    cram(dir, "long")?;
    let plain = call(dir, &["-v", "0"])?;
    let rows = records(&plain)?;
    assert_eq!(rows.len(), NAMES.len());
    for (i, (name, row)) in NAMES.iter().zip(&rows).enumerate() {
        let cols: Vec<_> = row.split('\t').collect();
        assert_eq!(cols[0], *name);
        assert!(cols[2].starts_with(&format!("{}_", i + 1)));
        assert!(cols[9].starts_with("1|0:") || cols[9].starts_with("0|1:"));
    }
    for input in ["long.bam", "long.cram"] {
        for t in ["1", "2", "3", "8"] {
            let out = invoke(dir, input, t, &[])?;
            assert_eq!(out.stdout, plain, "{input} {t}");
            let log = String::from_utf8(out.stderr)?;
            let opened = log.matches("opening chromosome readers").count();
            assert!(
                (1..=t.parse::<usize>()?).contains(&opened),
                "{input} {t} {opened}"
            );
        }
    }
    let expected = rows
        .join("\n")
        .replace("0|1:", "0/1:")
        .replace("1|0:", "0/1:")
        + "\n";
    assert_eq!(
        call(dir, &["-v", "0", "-H", "-f", "0"])?,
        expected.as_bytes()
    );
    let pure = call(dir, &["-v", "0", "-B", "PURE_STR"])?;
    assert!(!pure.is_empty());
    assert_eq!(pure, call(dir, &["-v", "0", "-B", "PURE_STR", "-t", "3"])?);
    Ok(())
}

#[test]
fn sparse_and_empty_bed_skip_unrequested_chromosomes() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    seven(dir)?;
    fs::write(
        dir.join("force.bed"),
        "chr2\t2499\t2580\nz\t2499\t2500\nz\t2499\t2500\n",
    )?;
    for (form, count) in [("VCF", 2), ("PURE_STR", 4)] {
        let opts = ["-b", "force.bed", "-B", form];
        let serial = invoke(dir, "long.bam", "1", &opts)?;
        let pooled = invoke(dir, "long.bam", "3", &opts)?;
        assert_eq!(serial.stdout, pooled.stdout);
        assert_eq!(
            std::str::from_utf8(&pooled.stdout)?
                .lines()
                .filter(|s| !s.starts_with('#'))
                .count(),
            count
        );
        assert_eq!(
            String::from_utf8(pooled.stderr)?
                .matches("chromosome complete")
                .count(),
            2
        );
    }
    fs::write(dir.join("force.bed"), "")?;
    let empty = invoke(dir, "long.bam", "3", &["-b", "force.bed"])?;
    assert!(records(&empty.stdout)?.is_empty());
    assert!(!String::from_utf8(empty.stderr)?.contains("chromosome complete"));
    Ok(())
}

#[test]
fn late_heavy_target_is_prioritized_only_with_a_bam_index_and_multiple_workers() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    let empty: Vec<_> = (0..520).map(|i| format!("empty{i}")).collect();
    let mut cases = vec![("z", Event::Dup)];
    cases.extend(empty.iter().map(|n| (n.as_str(), Event::Empty)));
    cases.push(("r", Event::Del));
    dataset(dir, &cases)?;
    cram(dir, "long")?;
    let mut baseline = None;
    for (input, t, priority) in [
        ("long.bam", "1", 0),
        ("long.bam", "2", 1),
        ("long.cram", "2", 0),
    ] {
        let result = invoke(dir, input, t, &["-E", "2000"])?;
        let rows = records(&result.stdout)?;
        assert_eq!(
            rows.iter()
                .map(|r| r.split('\t').next().unwrap())
                .collect::<Vec<_>>(),
            ["z", "r"]
        );
        assert_eq!(
            String::from_utf8(result.stderr)?
                .matches("prioritizing high-coverage reference")
                .count(),
            priority
        );
        if let Some(ref expected) = baseline {
            assert_eq!(expected, &result.stdout);
        } else {
            baseline = Some(result.stdout);
        }
    }
    Ok(())
}
