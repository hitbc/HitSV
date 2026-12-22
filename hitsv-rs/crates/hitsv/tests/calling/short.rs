//! Diploid reads with a novel insertion, two deletions and a local duplication.
//! Compare the alternate haplotype rather than insisting on a particular
//! placement of a breakpoint in a repeat.
use super::{dna, record, records, run, write_bam};
use anyhow::Result;
use flate2::{Compression, write::GzEncoder};
use hitsv::dna::Generator;
use rust_htslib::bam::{
    Record,
    record::{
        Aux,
        Cigar::{Del, Ins, Match, SoftClip},
    },
};
use std::io::Write;
use std::{fs, path::Path};

#[path = "short/cohort.rs"]
mod cohort;
#[path = "short/failures.rs"]
mod failures;
#[path = "short/formats.rs"]
mod formats;

const READ: usize = 150;

struct Allele {
    pos: usize,
    removed: usize,
    added: usize,
    bases: Vec<u8>,
}

impl Allele {
    fn mate(&self, id: &str, start: usize) -> Result<Record> {
        let end = start + READ;
        let left = self.pos.saturating_sub(start);
        let right = end.saturating_sub(self.pos + self.added);
        let (pos, ops) = if self.added + self.removed == 0 || end <= self.pos {
            (start, vec![Match(READ as u32)])
        } else if start >= self.pos + self.added {
            (start + self.removed - self.added, vec![Match(READ as u32)])
        } else if left >= right {
            (
                start,
                vec![Match(left as u32), SoftClip((READ - left) as u32)],
            )
        } else {
            (
                self.pos + self.removed,
                vec![SoftClip((READ - right) as u32), Match(right as u32)],
            )
        };
        let mut r = record(id, pos, &self.bases[start..end], ops);
        r.push_aux(b"NM", Aux::U8(0))?;
        r.push_aux(b"MQ", Aux::U8(60))?;
        Ok(r)
    }

    fn reads(
        &self,
        hap: usize,
        rng: &mut Generator,
        short: &mut Vec<Record>,
        long: &mut Vec<Record>,
    ) -> Result<()> {
        for start in (self.pos - 4700..self.pos + 4700).step_by(10) {
            let start = start + 4 * hap;
            let id = format!("pair{}_{}_{}", self.pos, start, hap);
            let span = 380 + (rng.advance() >> 17) as usize % 101;
            let mut a = self.mate(&id, start)?;
            let mut b = self.mate(&id, start + span - READ)?;
            let template = b.cigar().end_pos() - a.pos();
            a.set_mpos(b.pos());
            b.set_mpos(a.pos());
            for (mut r, flags, len) in [(a, 99, template), (b, 147, -template)] {
                r.set_flags(flags);
                r.set_mtid(0);
                r.set_insert_size(len);
                short.push(r);
            }
        }
        for i in 0..2 {
            let id = format!("long{}_{}_{}", self.pos, hap, i);
            let ops = if self.removed > 0 {
                vec![Match(2000), Del(self.removed as u32), Match(2000)]
            } else if self.added > 0 {
                vec![Match(2000), Ins(self.added as u32), Match(2000)]
            } else {
                vec![Match(4000)]
            };
            let start = self.pos - 2000;
            long.push(record(
                &id,
                start,
                &self.bases[start..self.pos + 2000 + self.added],
                ops,
            ));
        }
        Ok(())
    }
}

fn data(dir: &Path) -> Result<(Vec<u8>, Vec<Vec<u8>>)> {
    let mut rng = Generator(9985);
    let genome = dna(&mut rng, 70_000);
    fs::write(
        dir.join("ref.fa"),
        [b">test\n", genome.as_slice(), b"\n"].concat(),
    )?;
    let (mut short, mut long, mut truth) = (vec![], vec![], vec![]);
    for (pos, removed, insert) in [
        (10_000, 0, dna(&mut rng, 80)),
        (25_000, 120, vec![]),
        (43_000, 700, vec![]),
        (57_000, 0, genome[56_925..57_000].to_vec()),
    ] {
        let reference = Allele {
            pos,
            removed: 0,
            added: 0,
            bases: genome.clone(),
        };
        let alt = Allele {
            pos,
            removed,
            added: insert.len(),
            bases: [&genome[..pos], &insert, &genome[pos + removed..]].concat(),
        };
        reference.reads(0, &mut rng, &mut short, &mut long)?;
        alt.reads(1, &mut rng, &mut short, &mut long)?;
        truth.push(alt.bases);
    }
    write_bam(&dir.join("short.bam"), &["test"], genome.len(), short)?;
    write_bam(&dir.join("long.bam"), &["test"], genome.len(), long)?;
    Ok((genome, truth))
}

const BASE: &[&str] = &[
    "call",
    "-r",
    "ref.fa",
    "-n",
    "short.bam",
    "-I",
    "ref.idx",
    "-T",
    "stats.json",
    "-v",
    "0",
];

fn prepare(dir: &Path) -> Result<(Vec<u8>, Vec<Vec<u8>>)> {
    let inputs = data(dir)?;
    fs::write(dir.join("ref.idx"), run(dir, &["fa_stat", "ref.fa"])?)?;
    fs::write(
        dir.join("stats.json"),
        run(dir, &["ngs_bam_stat", "ref.fa", "short.bam"])?,
    )?;
    Ok(inputs)
}

#[test]
fn paired_read_stats_hybrid_and_forced_genotypes() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    let (genome, truth) = prepare(dir)?;
    assert_eq!(
        fs::read(dir.join("ref.idx"))?,
        run(dir, &["srs_fa_stat", "ref.fa"])?
    );
    let stats = fs::read(dir.join("stats.json"))?;
    assert_eq!(stats, run(dir, &["srs_bam_stat", "ref.fa", "short.bam"])?);
    assert_eq!(
        serde_json::from_slice::<serde_json::Value>(&stats)?["analysis_read_length"],
        READ
    );
    assert_eq!(stats, run(dir, &["srs-stats", "ref.fa", "short.bam"])?);
    assert_eq!(
        fs::read(dir.join("ref.idx"))?,
        run(dir, &["srs-index-repeats", "ref.fa"])?
    );
    let mut args = BASE.to_vec();
    for hybrid in [false, true] {
        if hybrid {
            args.extend(["-l", "long.bam", "-p", "HIFI"]);
        }
        let output = run(dir, &args)?;
        let rows = records(&output)?;
        assert_eq!(rows.len(), truth.len(), "hybrid={hybrid}");
        for (row, haplotype) in rows.iter().zip(&truth) {
            let cols: Vec<_> = row.split('\t').collect();
            let pos = cols[1].parse::<usize>()? - 1;
            let end = pos + cols[3].len();
            assert_eq!(&genome[pos..end], cols[3].as_bytes());
            assert!([&genome[..pos], cols[4].as_bytes(), &genome[end..]].concat() == *haplotype);
            // Derive the signed length from the simulated genomes, independent
            // of VCF anchoring and of the caller's REF/ALT representation.
            let length = haplotype.len() as i64 - genome.len() as i64;
            let lengths = cols[7]
                .split(';')
                .filter_map(|field| field.strip_prefix("SVLEN="))
                .collect::<Vec<_>>();
            assert_eq!(lengths, [length.to_string()], "hybrid={hybrid} {row}");
            assert!(matches!(
                cols[9].split(':').next(),
                Some("1|0" | "0|1" | "0/1" | "1/0")
            ));
        }
        assert!(rows[3].contains("HITSV_CAND=DUP"));
        assert!(rows[..3].iter().all(|s| !s.contains("HITSV_CAND")));
        if !hybrid {
            fs::write(dir.join("calls.vcf"), output)?;
            let forced = run(
                dir,
                &["ngs_fc", "ref.fa", "calls.vcf", "short.bam", "ref.idx", "2"],
            )?;
            let gt = records(&forced)?;
            assert_eq!(gt.len(), truth.len());
            assert!(
                gt.iter()
                    .all(|row| row.split('\t').nth(9).unwrap().starts_with("0/1:"))
            );
        }
    }
    Ok(())
}

#[test]
fn merging_and_direct_vcf_produce_identical_forced_calls() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    let (genome, truth) = prepare(dir)?;
    let source = run(dir, BASE)?;
    let rows = records(&source)?;
    let header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
    fs::write(dir.join("joint.vcf"), format!("{header}\tsecond\tfirst\n"))?;
    for (name, gt) in [("second", "0|1"), ("first", "1/1")] {
        let path = dir.join(format!("{name}_sv_spa.sort.vcf.gz"));
        let mut writer = GzEncoder::new(fs::File::create(path)?, Compression::default());
        writeln!(writer, "##fileformat=VCFv4.2\n{header}\t{name}")?;
        for row in &rows {
            let cols: Vec<_> = row.split('\t').collect();
            writeln!(
                writer,
                "{}\t40.9\tPASS\t{}\tGT\t{gt}",
                cols[..5].join("\t"),
                cols[7]
            )?;
        }
        writer.finish()?;
    }
    let merged = String::from_utf8(run(dir, &["ngs_merging", "ref.fa", "joint.vcf", "."])?)?;
    assert_eq!(
        merged.as_bytes(),
        run(dir, &["cohort-merge", "ref.fa", "joint.vcf", "."])?
    );
    assert_eq!(merged.lines().count(), truth.len());
    assert_eq!(rows.len(), truth.len());
    for ((site, row), haplotype) in merged.lines().zip(&rows).zip(&truth) {
        let fields: Vec<_> = site.trim_end().split('\t').collect();
        let cols: Vec<_> = row.split('\t').collect();
        assert_eq!(fields[0], format!("0:{}", cols[1].parse::<usize>()? - 1));
        assert_eq!(
            fields[1].parse::<i64>()?,
            haplotype.len() as i64 - genome.len() as i64
        );
        assert_eq!(&fields[2..4], &cols[3..5]);
        assert_eq!(&fields[4..], ["SA:0:2:5:40", "1:4:4:40"]);
    }
    fs::write(dir.join("merged.tsv"), merged)?;
    let force = |sites: &str| {
        run(
            dir,
            &["ngs_fc", "ref.fa", sites, "short.bam", "ref.idx", "2"],
        )
    };
    let output = force("merged.tsv")?;
    assert_eq!(
        output,
        run(
            dir,
            &[
                "cohort-genotype",
                "ref.fa",
                "merged.tsv",
                "short.bam",
                "ref.idx",
                "2"
            ]
        )?
    );
    assert_eq!(output, force("first_sv_spa.sort.vcf.gz")?);
    let rows = records(&output)?;
    assert_eq!(rows.len(), 4);
    for row in rows {
        assert!(
            row.contains("METHOD=HAP") && row.contains("\tGT:SR\t0/1:"),
            "{row}"
        );
    }
    Ok(())
}
