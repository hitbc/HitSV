//! Process-level CLI compatibility, tools, and cohort I/O.
use anyhow::Result;
use flate2::{Compression, write::GzEncoder};
use std::{fs, io::Write, path::Path};
#[path = "cli/aliases.rs"]
mod aliases;
#[path = "support/command.rs"]
mod command;
#[path = "cli/help.rs"]
mod help;
#[path = "cli/logging.rs"]
mod logging;

fn run(dir: &Path, args: &[&str]) -> Result<String> {
    Ok(String::from_utf8(command::run(dir, args)?)?)
}

#[test]
fn help_removed_flags_and_reference_tools() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    for args in [&["--help"][..], &["call", "--help"], &["tools", "--help"]] {
        assert!(run(dir, args)?.contains("Usage:"));
    }
    for flag in ["-X", "-x", "-R", "-e", "--MAX_read_ERR_RATE", "--r_BAM"] {
        assert!(command::reject(dir, &["call", flag, "1"], 2)?.contains(flag));
    }
    fs::write(dir.join("ref.fa"), ">chr1\r\nACGT\r\nTaCA\r\nGG\r\n")?;
    assert_eq!(
        run(dir, &["tools", "get_ref_region", "ref.fa", "chr1:4-6"])?,
        "TTa\n"
    );
    assert_eq!(run(dir, &["tools", "getReverseStr", "ACGTaN"])?, "NTACGT\n");
    Ok(())
}

#[test]
fn merge_uses_joint_sample_order_and_named_gt() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    fs::write(dir.join("ref.fa"), format!(">test\n{}\n", "A".repeat(2000)))?;
    let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
    fs::write(dir.join("joint.vcf"), format!("{header}\tsecond\tfirst\n"))?;
    for (name, gt) in [("first", "1/1"), ("second", "0|1")] {
        let file = fs::File::create(dir.join(format!("{name}.vcf.gz")))?;
        let mut writer = GzEncoder::new(file, Compression::default());
        writeln!(writer, "{header}\t{name}")?;
        writeln!(
            writer,
            "test\t301\t.\tA\tA{}\t40.9\tPASS\tSVTYPE=INS;SVLEN=80\tDP:GT\t18:{gt}",
            "G".repeat(80)
        )?;
        writer.finish()?;
    }
    let output = run(dir, &["ngs_merging", "ref.fa", "joint.vcf", "."])?;
    let row: Vec<_> = output.trim().split('\t').collect();
    assert_eq!(&row[0..2], ["0:300", "80"]);
    assert_eq!(&row[4..], ["SA:0:2:5:40", "1:4:4:40"]);
    // The second implicit sample path must be checked before opening
    // a log even when the supplied name is a hard link.
    let source = dir.join("first.vcf.gz");
    fs::hard_link(&source, dir.join("alias.log"))?;
    let old = fs::read(&source)?;
    command::reject(
        dir,
        &[
            "ngs_merging",
            "ref.fa",
            "joint.vcf",
            ".",
            "--log-file",
            "alias.log",
            "--log-level",
            "info",
        ],
        1,
    )?;
    assert_eq!(fs::read(source)?, old);
    Ok(())
}
