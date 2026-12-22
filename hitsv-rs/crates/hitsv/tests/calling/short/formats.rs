//! The same diploid calls can be read from several alignment and VCF encodings.
use super::{BASE, prepare};
use crate::{cram, records, run, write_bam};
use anyhow::Result;
use flate2::{Compression, write::GzEncoder};
use rust_htslib::bam::{
    self, Read,
    record::Cigar::{Match, SoftClip},
};
use std::{fs, io::Write, path::Path};

/// Encode aligned matches as BAM nibble zero. Clipped bases remain literal.
fn equal_bam(dir: &Path) -> Result<()> {
    let mut src = bam::Reader::from_path(dir.join("short.bam"))?;
    let mut reads = vec![];
    let reference = hitsv::reference::Reference::open(&dir.join("ref.fa"))?.region("test")?;
    for item in src.records() {
        let mut read = item?;
        let mut seq = read.seq().as_bytes();
        let (mut i, mut pos) = (0, read.pos() as usize);
        let cigar = read.cigar().take();
        for op in &cigar.0 {
            match *op {
                Match(n) => {
                    let len = n as usize;
                    assert_eq!(&seq[i..i + len], &reference[pos..pos + len]);
                    seq[i..i + len].fill(b'=');
                    pos += len;
                    i += len;
                }
                SoftClip(n) => i += n as usize,
                _ => panic!("unexpected simulated CIGAR {op:?}"),
            }
        }
        let name = read.qname().to_vec();
        let qual = read.qual().to_vec();
        read.set(&name, Some(&cigar), &seq, &qual);
        reads.push(read);
    }
    write_bam(&dir.join("equal.bam"), &["test"], reference.len(), reads)
}

#[test]
fn cram_and_bam_equal_encoding_preserve_vcf_and_statistics() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    prepare(dir)?;
    cram(dir, "short")?;
    equal_bam(dir)?;
    let stats = run(dir, &["ngs_bam_stat", "ref.fa", "short.cram"])?;
    assert_eq!(stats, fs::read(dir.join("stats.json"))?);
    for extra in [&[][..], &["-l", "long.bam", "-p", "HIFI"]] {
        let mut args = [BASE, extra].concat();
        let index = args.iter().position(|s| *s == "short.bam").unwrap();
        let expected = run(dir, &args)?;
        assert_eq!(records(&expected)?.len(), 4);
        for input in ["equal.bam", "short.cram"] {
            args[index] = input;
            assert_eq!(run(dir, &args)?, expected, "{input} {extra:?}");
        }
    }
    Ok(())
}

#[test]
fn legacy_options_import_compression_and_log_append() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    prepare(dir)?;
    let plain = run(dir, BASE)?;
    let source = records(&plain)?;
    let current = run(
        dir,
        &[
            "call",
            "--reference",
            "ref.fa",
            "--short-reads",
            "short.bam",
            "--repeat-index",
            "ref.idx",
            "--short-read-stats",
            "stats.json",
            "--emit-small-variants",
            "0",
        ],
    )?;
    assert_eq!(current, plain);
    let legacy = [
        "call",
        "--reference",
        "ref.fa",
        "--SRS_BAM",
        "short.bam",
        "--ref_idx",
        "ref.idx",
        "--status",
        "stats.json",
        "-v",
        "0",
        "--log-file",
        "run.log",
        "--log-level",
        "info",
    ];
    assert_eq!(plain, run(dir, &legacy)?);
    let first = fs::read_to_string(dir.join("run.log"))?;
    assert!(first.contains("segment complete") && first.contains("call complete"));
    let body = run(dir, &[&legacy[..], &["-H"]].concat())?;
    assert_eq!(body, format!("{}\n", source.join("\n")).as_bytes());
    let appended = fs::read_to_string(dir.join("run.log"))?;
    assert!(
        appended
            .strip_prefix(&first)
            .unwrap()
            .contains("call complete")
    );
    fs::write(dir.join("calls.vcf"), &plain)?;
    let mut zip = GzEncoder::new(
        fs::File::create(dir.join("gzip.vcf.gz"))?,
        Compression::default(),
    );
    zip.write_all(&plain)?;
    zip.finish()?;
    run(dir, &[BASE, &["-o", "bgzf.vcf.gz"]].concat())?;
    for extra in [&[][..], &["-l", "long.bam", "-p", "HIFI"]] {
        let expected = run(dir, &[BASE, extra, &["--INNER_TEST", "calls.vcf"]].concat())?;
        let rows = records(&expected)?;
        assert_eq!(rows.len(), 4);
        let body = format!("{}\n", rows.join("\n"));
        for path in ["calls.vcf", "gzip.vcf.gz", "bgzf.vcf.gz"] {
            let args = [BASE, extra, &["-Y", path]].concat();
            assert_eq!(run(dir, &args)?, expected);
            let headerless = run(dir, &[&args[..], &["-H"]].concat())?;
            assert_eq!(headerless, body.as_bytes(), "{extra:?} {path}");
        }
        if extra.is_empty() {
            for (row, original) in rows.iter().zip(&source) {
                let a: Vec<_> = row.split('\t').collect();
                let b: Vec<_> = original.split('\t').collect();
                assert_eq!(&a[..2], &b[..2]);
                assert_eq!(&a[3..5], &b[3..5]);
                assert_eq!(a[9].split(':').next(), b[9].split(':').next());
            }
        }
    }
    Ok(())
}

/// HitSV emits literal inversions up to 2 kb and symbolic ones above it.
/// Neither equal-length alleles nor the '<INV>' string encode the SV type
/// through a length difference. The original type must survive import.
#[test]
fn imported_inversions_keep_type_span_and_alleles() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    let (genome, _) = prepare(dir)?;
    let reference = std::str::from_utf8(&genome[4999..5099])?;
    let alt = String::from_utf8(crate::revcomp(reference.as_bytes()))?;
    let anchor = std::str::from_utf8(&genome[5999..6000])?;
    let cases = [
        (5000, reference, alt.as_str(), 100),
        (6000, anchor, "<INV>", 2100),
    ];
    let mut input = String::from(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsample\n",
    );
    for (pos, r, a, n) in cases {
        input.push_str(&format!(
            "test\t{pos}\t.\t{r}\t{a}\t60\tPASS\tSVTYPE=INV;SVLEN={n};END={}\tGT:SR\t0/1:10,9,0\n",
            pos + n - 1
        ));
    }
    fs::write(dir.join("inv.vcf"), input)?;
    for extra in [&[][..], &["-l", "long.bam", "-p", "HIFI"]] {
        let data = run(
            dir,
            &[
                BASE,
                extra,
                &["-Y", "inv.vcf", "-f", "0", "--no-annotation"],
            ]
            .concat(),
        )?;
        let rows = records(&data)?;
        for (pos, r, a, n) in cases {
            let prefix = format!("test\t{pos}\t");
            let row = rows
                .iter()
                .find(|row| row.starts_with(&prefix))
                .expect("missing imported inversion");
            let cols: Vec<_> = row.split('\t').collect();
            assert_eq!(&cols[3..5], [r, a]);
            let info: Vec<_> = cols[7].split(';').collect();
            assert!(info.contains(&"SVTYPE=INV"), "{row}");
            assert!(info.contains(&format!("SVLEN={n}").as_str()), "{row}");
            assert!(
                info.contains(&format!("END={}", pos + n - 1).as_str()),
                "{row}"
            );
            assert!(cols[9].starts_with("0/1:"), "{row}");
        }
    }
    Ok(())
}
