//! End-to-end caller checks. No upstream checkout, Python, or study data needed.
use anyhow::Result;
use noodles_vcf as vcf;
use rust_htslib::bam::{self, Read};
use std::path::Path;

#[path = "support/command.rs"]
mod command;
#[path = "support/reads.rs"]
mod reads;
use command::run;
use reads::{dna, record, write_bam};

#[path = "calling/long.rs"]
mod long;
#[path = "calling/rearrange.rs"]
mod rearrange;
#[path = "calling/short.rs"]
mod short;
#[path = "calling/trans.rs"]
mod trans;

/// Build and verify simulated alleles independently of the caller's
/// lookup table. The synthetic chromosomes use only these four bases.
fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|base| match base {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => panic!("unexpected simulated base"),
        })
        .collect()
}

/// Re-encode the exact same records and use the on-disk CRAI for queries.
/// The local FASTA is shared by the writer and the executable under test.
fn cram(dir: &Path, stem: &str) -> Result<()> {
    let reference = dir.join("ref.fa");
    if !dir.join("ref.fa.fai").exists() {
        rust_htslib::faidx::build(&reference)
            .map_err(|e| anyhow::anyhow!("build fixture index: {e}"))?;
    }
    let mut input = bam::Reader::from_path(dir.join(format!("{stem}.bam")))?;
    let path = dir.join(format!("{stem}.cram"));
    // Writer::from_path writes @SQ immediately, before set_reference.
    // Supply UR at that point so HTSlib computes M5 from the local FASTA
    // and does not fall back to embedding a synthetic reference in CRAM.
    let mut header = bam::Header::new();
    for (tid, name) in input.header().target_names().iter().enumerate() {
        header.push_record(
            bam::header::HeaderRecord::new(b"SQ")
                .push_tag(b"SN", std::str::from_utf8(name)?)
                .push_tag(b"LN", input.header().target_len(tid as u32).unwrap())
                .push_tag(b"UR", reference.display().to_string()),
        );
    }
    {
        let mut output = bam::Writer::from_path(&path, &header, bam::Format::Cram)?;
        output.set_reference(&reference)?;
        for r in input.records() {
            output.write(&r?)?;
        }
    }
    bam::index::build(&path, None, bam::index::Type::Bai, 1)?;
    Ok(())
}

/// Parse typed INFO and FORMAT fields independently of HitSV's reader.
/// Also return complete text rows for comparison of the original spelling.
fn records(bytes: &[u8]) -> Result<Vec<&str>> {
    let mut reader = vcf::io::Reader::new(bytes);
    let header = reader.read_header()?;
    assert_eq!(header.sample_names().len(), 1);
    let mut record = vcf::variant::RecordBuf::default();
    let mut n = 0;
    while reader.read_record_buf(&header, &mut record)? != 0 {
        assert!(record.variant_start().is_some());
        assert!(!record.reference_bases().is_empty());
        n += 1;
    }
    let rows: Vec<_> = std::str::from_utf8(bytes)?
        .lines()
        .filter(|s| !s.starts_with('#'))
        .collect();
    assert_eq!(rows.len(), n);
    Ok(rows)
}
