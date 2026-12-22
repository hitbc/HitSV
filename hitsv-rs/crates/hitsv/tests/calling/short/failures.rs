//! File identity and error propagation through the compiled CLI.
use super::{BASE, prepare};
use crate::{command::reject, write_bam};
use anyhow::Result;
use std::fs;

#[test]
fn failures_preserve_inputs_indexes_and_existing_outputs() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    prepare(dir)?;
    for file in ["short.bam", "short.bam.bai", "ref.fa", "ref.fa.fai"] {
        let path = dir.join(file);
        let before = fs::read(&path)?;
        let alias = format!("{file}.alias");
        fs::hard_link(&path, dir.join(&alias))?;
        for dest in [file, &alias] {
            for flag in ["-o", "--log-file"] {
                reject(dir, &[BASE, &[flag, dest]].concat(), 1)?;
                assert_eq!(fs::read(&path)?, before);
            }
        }
    }
    let dest = dir.join("protected.vcf.gz");
    fs::write(&dest, b"preserve me")?;
    let args = [BASE, &["-o", "protected.vcf.gz"]].concat();
    let stats = fs::read(dir.join("stats.json"))?;
    for (key, value) in [
        ("ave_read_depth", serde_json::json!(1e41)),
        ("analysis_read_length", serde_json::json!(u64::MAX)),
        ("analysis_read_length", serde_json::json!(0)),
        ("isize_distribution", serde_json::json!([1.5])),
    ] {
        let mut data: serde_json::Value = serde_json::from_slice(&stats)?;
        data[key] = value;
        fs::write(dir.join("stats.json"), data.to_string())?;
        reject(dir, &args, 1)?;
        assert_eq!(fs::read(&dest)?, b"preserve me");
    }
    fs::write(dir.join("stats.json"), stats)?;
    write_bam(&dir.join("wrong.bam"), &["test"], 70_001, vec![])?;
    for opts in [["-L", "wrong.bam"], ["--log-file", "protected.vcf.gz"]] {
        reject(dir, &[&args[..], &opts].concat(), 1)?;
        assert_eq!(fs::read(&dest)?, b"preserve me");
    }
    let log = dir.join("failures.log");
    let logging = [&args[..], &["--log-file", "failures.log", "--log-level"]].concat();
    reject(dir, &[&logging[..], &["invalid["]].concat(), 1)?;
    assert!(!log.exists());
    reject(
        dir,
        &[&logging[..], &["info", "-Y", "missing.vcf"]].concat(),
        1,
    )?;
    let message = fs::read_to_string(log)?;
    assert!(
        message.contains("command failed")
            && message.contains("missing.vcf")
            && !message.contains("call complete")
    );
    assert_eq!(fs::read(dest)?, b"preserve me");
    Ok(())
}
