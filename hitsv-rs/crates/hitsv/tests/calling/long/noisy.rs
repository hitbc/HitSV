//! Low-depth bases may be masked in the alignment input. An emitted
//! insertion must instead reproduce one of the observed, unmasked alleles.
use super::{record, records, write_bam};
use anyhow::Result;
use hitsv::reference::Reference;
use rust_htslib::bam::record::Cigar::{Ins, Match};
use std::fs;

#[test]
fn error_prone_replays_literal_alleles_across_masking_depths() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    // Exact input to check-lrs.py::check_noisy (Python Random(2407),
    // choices("ACGT", k=6200), then k=120). The mask lengths depend on
    // the bases at the four sites. Keep the FAI out of the source tree.
    let source = dir.join("source.fa");
    fs::write(&source, include_bytes!("../../fixtures/noisy.fa"))?;
    let fixture = Reference::open(&source)?;
    let genome = fixture.region("reference")?;
    let insert = fixture.region("insert")?;
    assert_eq!((genome.len(), insert.len()), (6200, 120));
    // Total depth, alternate depth, and spacing of four substitution sites.
    let cases = [
        (4, 2, 0),
        (5, 3, 0),
        (6, 3, 0),
        (8, 4, 0),
        (12, 4, 0),
        (8, 3, 3),
        (6, 2, 6),
        (12, 6, 3),
        (9, 2, 7),
        (16, 5, 14),
        (24, 8, 2),
        (30, 12, 10),
    ];
    let names: Vec<_> = (1..=cases.len()).map(|i| format!("unit{i}")).collect();
    let names: Vec<_> = names.iter().map(String::as_str).collect();
    let (mut reads, mut fasta, mut bed, mut truth) = (vec![], vec![], String::new(), vec![]);
    for (tid, (depth, alt_count, spacing)) in cases.into_iter().enumerate() {
        let name = names[tid];
        fasta.extend_from_slice(format!(">{name}\n").as_bytes());
        fasta.extend_from_slice(&genome);
        fasta.push(b'\n');
        bed.push_str(&format!("{name}\t2999\t3000\n"));
        let mut haplotypes = vec![];
        for i in 0..depth {
            let mut seq = genome[500 + i..3000].to_vec();
            let ops = if i < alt_count {
                let mut alt = insert.clone();
                alt[60 + spacing * (i % 4)] = b"ACGT"[i % 4];
                haplotypes.push([&genome[..3000], &alt, &genome[3000..]].concat());
                seq.extend_from_slice(&alt);
                vec![Match((2500 - i) as u32), Ins(120), Match(2500)]
            } else {
                vec![Match((5000 - i) as u32)]
            };
            seq.extend_from_slice(&genome[3000..5500]);
            let mut r = record(&format!("r{tid}_{i}"), 500 + i, &seq, ops);
            r.set_tid(tid as i32);
            if i % 2 == 1 {
                r.set_reverse();
            }
            reads.push(r);
        }
        truth.push(haplotypes);
    }
    fs::write(dir.join("ref.fa"), fasta)?;
    fs::write(dir.join("noisy.bed"), bed)?;
    write_bam(&dir.join("long.bam"), &names, genome.len(), reads)?;
    let out = super::run(
        dir,
        &[
            "call",
            "-r",
            "ref.fa",
            "-l",
            "long.bam",
            "-p",
            "ERR_PRONE",
            "-v",
            "0",
            "-f",
            "0",
            "-b",
            "noisy.bed",
        ],
    )?;
    let rows = records(&out)?;
    assert_eq!(rows.len(), cases.len());
    let mut masks = vec![];
    for (i, row) in rows.iter().enumerate() {
        let cols: Vec<_> = row.split('\t').collect();
        assert_eq!(cols[0], names[i]);
        assert_eq!(cols[4].len(), cols[3].len() + 120);
        assert!(!cols[4].contains('N'));
        let start = cols[1].parse::<usize>()? - 1;
        let end = start + cols[3].len();
        assert_eq!(cols[3].as_bytes(), &genome[start..end]);
        let actual = [&genome[..start], cols[4].as_bytes(), &genome[end..]].concat();
        assert!(truth[i].contains(&actual), "{}", names[i]);
        let contig = cols[7]
            .split(';')
            .find_map(|item| item.strip_prefix("CONTIG="))
            .unwrap();
        masks.push(contig.matches('N').count());
    }
    assert_eq!(masks, [10, 10, 10, 70, 70, 73, 10, 70, 77, 70, 70, 0]);
    Ok(())
}
