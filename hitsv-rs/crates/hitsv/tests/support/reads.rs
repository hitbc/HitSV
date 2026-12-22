//! Deterministic inputs shared by independent caller and tool test binaries.
use anyhow::Result;
use hitsv::dna::Generator;
use rust_htslib::bam::{
    self,
    record::{Cigar, CigarString},
};
use std::path::Path;

pub fn dna(rng: &mut Generator, len: usize) -> Vec<u8> {
    (0..len)
        .map(|_| b"ACGT"[(rng.advance() >> 17) as usize % 4])
        .collect()
}

pub fn record(name: &str, pos: usize, seq: &[u8], ops: Vec<Cigar>) -> bam::Record {
    let mut read = bam::Record::new();
    read.set(
        name.as_bytes(),
        Some(&CigarString(ops)),
        seq,
        &vec![38; seq.len()],
    );
    read.set_tid(0);
    read.set_pos(pos as i64);
    read.set_mapq(60);
    read.set_flags(0);
    read
}

pub fn write_bam(path: &Path, names: &[&str], len: usize, reads: Vec<bam::Record>) -> Result<()> {
    let targets: Vec<_> = names.iter().map(|&n| (n, len)).collect();
    indexed(path, &targets, reads)
}

pub fn indexed(path: &Path, targets: &[(&str, usize)], mut reads: Vec<bam::Record>) -> Result<()> {
    let mut header = bam::Header::new();
    for &(name, len) in targets {
        header.push_record(
            bam::header::HeaderRecord::new(b"SQ")
                .push_tag(b"SN", name)
                .push_tag(b"LN", len as i64),
        );
    }
    reads.sort_by_key(|r| (r.tid(), r.pos()));
    let mut writer = bam::Writer::from_path(path, &header, bam::Format::Bam)?;
    for read in reads {
        writer.write(&read)?;
    }
    drop(writer);
    bam::index::build(path, None, bam::index::Type::Bai, 1)?;
    Ok(())
}
