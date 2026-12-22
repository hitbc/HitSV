//! Verify the executable's filter precedence without changing the parent process.
use super::{Result, command, fs};

#[test]
fn levels_environment_overrides_module_filters_and_off() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    fs::write(dir.join("ref.fa"), ">a\nACTG\n")?;
    let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n";
    fs::write(dir.join("joint.vcf"), header)?;
    fs::write(
        dir.join("s.vcf"),
        format!("{header}a\t1\t.\tA\tAT\t40\tPASS\tSVTYPE=INS;SVLEN=1\tGT\t0/1\n"),
    )?;
    let args = ["cohort-merge", "ref.fa", "joint.vcf", "."];
    let baseline = command::checked(dir, &args)?;
    assert!(String::from_utf8(baseline.stderr)?.contains("merged sample"));
    assert!(!baseline.stdout.is_empty());
    let quiet = command::process(dir, &args)
        .env("RUST_LOG", "warn")
        .output()?;
    assert!(quiet.status.success() && quiet.stderr.is_empty());
    for (level, info, debug) in [
        ("off", false, false),
        ("error", false, false),
        ("warn", false, false),
        ("info", true, false),
        ("debug", true, true),
        ("trace", true, true),
        ("warn,hitsv::cohort=info", true, false),
    ] {
        let out = command::process(dir, &args)
            .env("RUST_LOG", "error")
            .args(["--log-level", level])
            .output()?;
        assert!(out.status.success(), "{level}");
        assert_eq!(out.stdout, baseline.stdout);
        let logs = String::from_utf8(out.stderr)?;
        assert_eq!(logs.contains("merged sample"), info, "{level} {logs}");
        assert_eq!(logs.contains("elapsed_ms="), debug, "{level} {logs}");
    }
    let error = command::reject(
        dir,
        &[
            "--log-level",
            "off",
            "srs-stats",
            "missing.fa",
            "missing.bam",
        ],
        1,
    )?;
    assert!(error.contains("missing.fa"), "{error}");
    Ok(())
}
