//! Exercise the emitted mate coordinates and flags, ordered compression,
//! and the reciprocal query that feeds the -L input of a short-read call.
use super::{command::reject, cram, record, run, write_bam};
use anyhow::Result;
use rust_htslib::bam::{
    self, Read, Record,
    record::{Aux, Cigar::Match},
};
use std::{fs, path::Path};

fn data(dir: &Path) -> Result<()> {
    let seq = "ACGT".repeat(100_000);
    fs::write(dir.join("ref.fa"), format!(">A\n{seq}\n>B\n{seq}\n"))?;
    let mut reads = vec![];
    for (name, tid, x, y, size, flag) in [
        ("trans", 1, 100, 101, 0, 0),
        ("trans2", 1, 800, 103, 0, 0),
        ("trans3", 1, 910, 65_000, 0, 0),
        ("same", 0, 305_001, 55_001, 250_100, 0),
        ("dup", 1, 102, 30_000, 0, 1024),
        ("secondary", 1, 116, 910, 0, 256),
        ("supp", 1, 550, 10_000, 0, 2048),
        ("proper", 0, 10000, 14900, 5000, 0),
        ("middle", 0, 15000, 19901, 5001, 0),
    ] {
        for (a, p, b, q, flags, len) in [(0, x, tid, y, 97, size), (tid, y, 0, x, 145, -size)] {
            let mut r = record(name, p, b"CAGT".repeat(25).as_slice(), vec![Match(100)]);
            r.set_tid(a);
            r.set_mtid(b);
            r.set_mpos(q as i64);
            r.set_insert_size(len);
            r.set_flags(flags | flag);
            r.push_aux(b"XX", Aux::String("retain"))?;
            reads.push(r);
        }
    }
    write_bam(&dir.join("input.bam"), &["A", "B"], 400_000, reads)?;
    cram(dir, "input")
}

fn extract(dir: &Path, input: &str, threads: &str, scoped: bool) -> Result<Vec<Record>> {
    let mut args = vec![
        if threads == "1" {
            "srs_trans_reads"
        } else {
            "srs-extract-pairs"
        },
        "-t",
        threads,
        "ref.fa",
        input,
        "result.bam",
    ];
    if scoped {
        args.extend(["--mate-chr", "A"]);
    }
    run(dir, &args)?;
    Ok(bam::Reader::from_path(dir.join("result.bam"))?
        .records()
        .collect::<Result<_, _>>()?)
}

#[test]
fn swap_mate_coordinates_preserve_flags_tags_and_record_order() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    data(dir)?;
    let before = bam::Reader::from_path(dir.join("input.bam"))?
        .records()
        .collect::<Result<Vec<_>, _>>()?;
    let expected: Vec<_> = before
        .iter()
        .filter(|r| {
            matches!(
                r.qname(),
                b"trans" | b"trans2" | b"trans3" | b"middle" | b"same"
            )
        })
        .collect();
    assert_eq!(expected.len(), 10);
    for input in ["input.bam", "input.cram"] {
        let all = extract(dir, input, "1", false)?;
        assert_eq!(all.len(), expected.len());
        for (a, b) in expected.iter().zip(&all) {
            assert_eq!(
                (b.tid(), b.pos(), b.mtid(), b.mpos()),
                (a.mtid(), a.mpos(), a.tid(), a.pos())
            );
            assert_eq!(
                (a.qname(), a.flags(), a.insert_size()),
                (b.qname(), b.flags(), b.insert_size())
            );
            assert_eq!(a.seq().as_bytes(), b.seq().as_bytes());
            assert_eq!(a.qual(), b.qual());
            assert_eq!(a.raw_cigar(), b.raw_cigar());
            assert_eq!(b.aux(b"XX")?, Aux::String("retain"));
        }
        let scoped = extract(dir, input, "1", true)?;
        // The restricted index only includes reciprocal interchromosomal
        // or >200 kb pairs, even though the streaming cutoff is 5000 bp.
        let subset: Vec<_> = all
            .iter()
            .filter(|r| r.tid() == 0 && r.qname() != b"middle")
            .cloned()
            .collect();
        assert_eq!(subset.len(), 5);
        assert_eq!(scoped, subset);
        for threads in ["2", "4"] {
            assert_eq!(extract(dir, input, threads, false)?, all);
            assert_eq!(extract(dir, input, threads, true)?, scoped);
        }
    }
    Ok(())
}

#[test]
fn scoped_extraction_requires_an_index_but_streaming_does_not() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    data(dir)?;
    fs::rename(dir.join("input.bam.bai"), dir.join("saved.bai"))?;
    assert_eq!(extract(dir, "input.bam", "1", false)?.len(), 10);
    let before = fs::read(dir.join("result.bam"))?;
    reject(
        dir,
        &[
            "srs_trans_reads",
            "ref.fa",
            "input.bam",
            "result.bam",
            "--mate-chr",
            "A",
        ],
        1,
    )?;
    assert_eq!(fs::read(dir.join("result.bam"))?, before);
    Ok(())
}
