//! Exercise auxiliary commands through their public input and output formats.
#[path = "support/command.rs"]
mod command;
#[path = "tools/context.rs"]
mod context;
#[path = "tools/joint.rs"]
mod joint;
#[path = "support/reads.rs"]
mod reads;

use anyhow::Result;
use command::{reject, run};
use flate2::{Compression, write::GzEncoder};
use std::{fs, io::Write, path::Path};

fn tool(dir: &Path, args: &[&str]) -> Result<String> {
    let argv = [&["tools"][..], args].concat();
    Ok(String::from_utf8(run(dir, &argv)?)?)
}

fn gzip(path: &Path, bytes: &[u8]) -> Result<()> {
    let mut writer = GzEncoder::new(fs::File::create(path)?, Compression::default());
    writer.write_all(bytes)?;
    writer.finish()?;
    Ok(())
}

#[test]
fn reference_dump_split_and_path_validation() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    let seq = "ACGT".repeat(20);
    let text = format!(">a description\n{seq}\n>b\nTAG\nCGT\n");
    fs::write(dir.join("ref.fa"), &text)?;
    fs::write(dir.join("intervals.tsv"), "#header\nb\t2\t4\na\t2\t72\n")?;
    let out = tool(dir, &["dump_ref_by_region", "ref.fa", "intervals.tsv"])?;
    assert_eq!(
        out,
        format!(
            ">b_2_4 len_3_0_3\nAGC\n>a_2_72 len_71_1_1\n{}\n{}\n",
            &seq[1..71],
            &seq[71..72]
        )
    );
    gzip(&dir.join("compressed.fa.gz"), text.as_bytes())?;
    assert_eq!(
        tool(dir, &["ref_split", "compressed.fa.gz", "-o", "parts"])?,
        ">a description\n>b\n"
    );
    assert_eq!(
        fs::read_to_string(dir.join("parts/a.fa"))?,
        format!(">a description\n{}\n{}\n", &seq[..70], &seq[70..])
    );
    assert_eq!(fs::read_to_string(dir.join("parts/b.fa"))?, ">b\nTAGCGT\n");
    fs::write(dir.join("unsafe.fa"), ">../outside\nACGT\n")?;
    reject(dir, &["tools", "ref_split", "unsafe.fa", "-o", "parts"], 1)?;
    assert!(!dir.join("outside.fa").exists());
    Ok(())
}

#[test]
fn fa_stat_bed_reports_the_same_repeat_windows_as_the_index() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    fs::write(
        dir.join("ref.fa"),
        format!(">rep\n{}\n", "ACGT".repeat(227)),
    )?;
    let idx = String::from_utf8(run(dir, &["fa_stat", "ref.fa"])?)?;
    let bed = String::from_utf8(run(dir, &["fa_stat_bed", "ref.fa"])?)?;
    let mut rows = idx.lines();
    assert_eq!(rows.next(), Some("600\t300\t0"));
    let expected: Vec<_> = rows
        .map(|s| {
            let fields: Vec<_> = s.split('\t').collect();
            assert_eq!(fields[0], "0");
            let start = fields[1].parse::<usize>().unwrap();
            format!("rep\t{start}\t{}\t{}", (start + 600).min(908), fields[2])
        })
        .collect();
    assert!(expected.len() >= 3);
    assert_eq!(bed.lines().collect::<Vec<_>>(), expected);
    Ok(())
}

#[test]
fn custom_alignment_respects_target_query_order_and_display_modes() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    for (mode, expected) in [
        ("CIGAR", "7M1D2X1M1X3M1I2M\n"),
        ("ALN", "ACGTACG-ggTtACGTTA\n"),
        (
            "FULL",
            "7M1D2X1M1X3M1I2M\nACGTACG-GGTTACGTA\n=======-XX=X=====\n\n\n",
        ),
    ] {
        assert_eq!(
            tool(
                dir,
                &[
                    "align_seq",
                    "ACGTACGTACTGACGTA",
                    "ACGTACGGGTTACGTTA",
                    "2",
                    "4",
                    "4",
                    "2",
                    "24",
                    "1",
                    mode
                ]
            )?,
            expected
        );
    }
    reject(
        dir,
        &[
            "tools",
            "align_seq",
            "ACA",
            "AXA",
            "2",
            "4",
            "4",
            "2",
            "24",
            "1",
            "CIGAR",
        ],
        1,
    )?;
    Ok(())
}
