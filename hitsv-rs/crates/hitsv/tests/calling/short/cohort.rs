//! Cohort selection uses the FASTA dictionary, even with a reordered subset BAM.
use crate::{
    command::{checked, reject, run},
    records, write_bam,
};
use anyhow::Result;
use std::fs;
use tempfile::TempDir;

const MERGE: &[&str] = &["ngs_merging", "ref.fa", "joint.vcf", "."];
const LIST: &[&str] = &["--contig-list", "names.txt"];

fn force(sites: &str) -> [&str; 6] {
    ["ngs_fc", "ref.fa", sites, "reads.bam", "ref.idx", "1"]
}

fn fixture() -> Result<TempDir> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    let sequence = "A".repeat(1000);
    let mut reference = String::new();
    for name in (1..=25)
        .map(|i| format!("c{i}"))
        .chain(["scaffold_X.1".to_string()])
    {
        reference.push_str(&format!(">{name}\n{sequence}\n"));
    }
    fs::write(dir.join("ref.fa"), reference)?;
    write_bam(
        &dir.join("reads.bam"),
        &["scaffold_X.1", "c25", "c24"],
        sequence.len(),
        vec![],
    )?;
    // The repeat is on c25 (FASTA ID 24, BAM ID 1).
    fs::write(dir.join("ref.idx"), "600\t300\t0\n24\t0\t45\n")?;
    let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n";
    fs::write(dir.join("joint.vcf"), header)?;
    let mut vcf = header.to_owned();
    for (name, pos) in [
        ("scaffold_X.1", 150),
        ("c25", 450),
        ("c24", 150),
        ("c25", 150),
    ] {
        vcf.push_str(&format!(
            "{name}\t{pos}\t.\tA\tA{}\t40\tPASS\tSVTYPE=INS;SVLEN=80\tGT\t0/1\n",
            "C".repeat(80)
        ));
    }
    fs::write(dir.join("s.vcf"), vcf)?;
    Ok(tmp)
}

#[test]
fn cohort_default_keeps_late_contigs_and_their_vcf_headers() -> Result<()> {
    let tmp = fixture()?;
    let dir = tmp.path();
    let merged = String::from_utf8(run(dir, MERGE)?)?;
    let ids: Vec<_> = merged
        .lines()
        .map(|l| l.split_once('\t').unwrap().0)
        .collect();
    assert_eq!(ids, ["23:149", "24:149", "24:449", "25:149"]);
    fs::write(dir.join("all.tsv"), merged)?;
    let vcf = run(dir, &force("s.vcf"))?;
    assert_eq!(vcf, run(dir, &force("all.tsv"))?);
    let text = std::str::from_utf8(&vcf)?;
    assert_eq!(text.matches("##contig=").count(), 26);
    assert!(text.contains("##contig=<ID=scaffold_X.1,length=1000>"));
    let rows = records(&vcf)?;
    assert_eq!(rows.len(), 4);
    for (row, name) in rows.iter().zip(["c24", "c25", "c25", "scaffold_X.1"]) {
        assert_eq!(row.split_once('\t').unwrap().0, name);
        assert_eq!(row.contains(";VNTR"), name == "c25");
    }
    Ok(())
}

#[test]
fn cohort_list_is_consistent_for_vcf_and_tsv_without_renumbering() -> Result<()> {
    let tmp = fixture()?;
    let dir = tmp.path();
    fs::write(dir.join("all.tsv"), run(dir, MERGE)?)?;
    fs::write(dir.join("names.txt"), "scaffold_X.1\r\n\r\nc25\r\nc25\r\n")?;
    let selected = |args: &[&str]| -> Result<Vec<u8>> {
        let out = checked(dir, &[args, LIST].concat())?;
        let log = String::from_utf8(out.stderr)?;
        assert_eq!(log.matches("filtered cohort records").count(), 1, "{log}");
        assert!(
            log.contains("selected=2") && log.contains("skipped=1"),
            "{log}"
        );
        Ok(out.stdout)
    };
    let merged = String::from_utf8(selected(MERGE)?)?;
    let ids: Vec<_> = merged
        .lines()
        .map(|l| l.split_once('\t').unwrap().0)
        .collect();
    assert_eq!(ids, ["24:149", "24:449", "25:149"]);
    fs::write(dir.join("selected.tsv"), merged)?;
    // The excluded contig need not be present in the BAM.
    write_bam(
        &dir.join("reads.bam"),
        &["scaffold_X.1", "c25"],
        1000,
        vec![],
    )?;
    let vcf = selected(&force("s.vcf"))?;
    assert_eq!(vcf, selected(&force("all.tsv"))?);
    assert_eq!(vcf, run(dir, &force("selected.tsv"))?);
    assert_eq!(std::str::from_utf8(&vcf)?.matches("##contig=").count(), 26);
    assert_eq!(records(&vcf)?.len(), 3);
    fs::write(dir.join("names.txt"), "c1\n")?;
    let empty = run(dir, &[MERGE, LIST].concat())?;
    assert!(empty.is_empty());
    fs::write(dir.join("empty.tsv"), empty)?;
    let no_matches = run(dir, &[&force("s.vcf")[..], LIST].concat())?;
    assert!(records(&no_matches)?.is_empty());
    assert_eq!(
        no_matches,
        run(dir, &[&force("empty.tsv")[..], LIST].concat())?
    );
    assert!(reject(dir, &force("empty.tsv"), 1)?.contains("empty cohort input"));
    Ok(())
}

#[test]
fn cohort_list_rejects_invalid_inputs_before_output() -> Result<()> {
    let tmp = fixture()?;
    let dir = tmp.path();
    let list = dir.join("names.txt");
    let commands = [[MERGE, LIST].concat(), [&force("s.vcf")[..], LIST].concat()];
    for args in &commands {
        fs::write(&list, "\n  \n")?;
        assert!(reject(dir, args, 1)?.contains("empty --contig-list"));
        fs::write(&list, "c24\nC25\n")?;
        let log = reject(dir, args, 1)?;
        assert!(log.contains("names.txt:2") && log.contains("C25"), "{log}");
    }
    fs::write(&list, "c24\n")?;
    fs::hard_link(&list, dir.join("alias.log"))?;
    for args in &commands {
        reject(
            dir,
            &[args.as_slice(), &["--log-file", "alias.log"]].concat(),
            1,
        )?;
        assert_eq!(fs::read_to_string(&list)?, "c24\n");
    }
    fs::write(dir.join("bad.tsv"), "26:150\t1\tA\tAT\tSA:0:2:4:40\n")?;
    let log = reject(dir, &[&force("bad.tsv")[..], LIST].concat(), 1)?;
    assert!(log.contains("unknown merged contig ID 26"), "{log}");
    let sample = dir.join("s.vcf");
    fs::write(
        &sample,
        fs::read_to_string(&sample)?.replace("c25", "unknown"),
    )?;
    for args in &commands {
        assert!(reject(dir, args, 1)?.contains("missing reference sequence 'unknown'"));
    }
    Ok(())
}

#[test]
fn cohort_missing_late_bam_target_fails_before_vcf_header() -> Result<()> {
    let tmp = fixture()?;
    let dir = tmp.path();
    write_bam(&dir.join("reads.bam"), &["c24", "c25"], 1000, vec![])?;
    let log = reject(dir, &force("s.vcf"), 1)?;
    assert!(log.contains("missing BAM chromosome scaffold_X.1"), "{log}");
    Ok(())
}
