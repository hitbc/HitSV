//! Exercise the compiled caller across the long-read cache and the two assemblers.
use anyhow::Result;
use hitsv::dna::Generator;
use rust_htslib::bam::{
    self,
    record::{Cigar, CigarString},
};
use std::{fs, path::Path, process::Command};

const BP: usize = 3000;
const INSERT: usize = 200;

fn write_bam(
    path: &Path,
    mut reads: Vec<(usize, &[u8], Vec<Cigar>)>,
    flags: u16,
    mapq: u8,
) -> Result<()> {
    let mut header = bam::Header::new();
    header.push_record(
        bam::header::HeaderRecord::new(b"SQ")
            .push_tag(b"SN", "test")
            .push_tag(b"LN", 6000),
    );
    let mut out = bam::Writer::from_path(path, &header, bam::Format::Bam)?;
    reads.sort_by_key(|r| r.0);
    for (i, (start, bases, ops)) in reads.into_iter().enumerate() {
        let mut r = bam::Record::new();
        r.set(
            format!("r{i}").as_bytes(),
            Some(&CigarString(ops)),
            bases,
            &vec![37; bases.len()],
        );
        r.set_tid(0);
        r.set_pos(start as i64);
        r.set_mapq(mapq);
        r.set_flags(flags);
        out.write(&r)?;
    }
    drop(out);
    bam::index::build(path, None, bam::index::Type::Bai, 1)?;
    Ok(())
}

#[test]
fn double_clipped_supplementary_reads_can_complete_a_hybrid_repeat() -> Result<()> {
    use Cigar::{Ins, Match, SoftClip};
    let temp = tempfile::tempdir()?;
    let dir = temp.path();
    let mut rng = Generator(441);
    let mut dna = |n| -> Vec<u8> {
        (0..n)
            .map(|_| b"ACGT"[(rng.advance() >> 17) as usize % 4])
            .collect()
    };
    let reference = dna(6000);
    let inserted = dna(INSERT);
    let alt = [&reference[..BP], &inserted, &reference[BP..]].concat();
    let fasta = dir.join("ref.fa");
    fs::write(&fasta, [b">test\n", reference.as_slice(), b"\n"].concat())?;
    // Supply a single candidate window directly to isolate VNTR assembly
    // from repeat discovery. The short reads span the two ends separately.
    fs::write(dir.join("idx"), "600\t300\t0\n0\t2700\t60\n")?;
    let stats = serde_json::json!({
        "minInsertLen": 360, "middleInsertLen": 430, "maxInsertLen": 500,
        "isize_distribution": vec![1.0 / 140.0; 140],
        "analysis_read_length": 150, "ave_read_len": 150, "ave_read_depth": 30,
    });
    fs::write(dir.join("stats"), stats.to_string())?;
    let mut short = Vec::new();
    for start in (BP - 1300..BP + 1200).step_by(10) {
        let r = (start, &reference[start..start + 150], vec![Match(150)]);
        short.push(r.clone());
        if start + 150 <= BP || start >= BP {
            short.push(r);
            continue;
        }
        let left = (BP - start) as u32;
        if left >= 60 {
            short.push((
                start,
                &alt[start..start + 150],
                vec![Match(left), SoftClip(150 - left)],
            ));
        }
        if left <= 90 {
            let begin = start + INSERT;
            short.push((
                BP,
                &alt[begin..begin + 150],
                vec![SoftClip(left), Match(150 - left)],
            ));
        }
    }
    write_bam(&dir.join("short.bam"), short, 0, 60)?;

    // At 201 bp on both ends the local assembler excludes the read.
    // The repeat assembler may still use it at MAPQ 20 and above.
    for (clip, mapq) in [(201_u32, 20), (201, 19), (200, 20)] {
        let ops = vec![
            SoftClip(clip),
            Match(1000),
            Ins(INSERT as u32),
            Match(1000),
            SoftClip(clip),
        ];
        let flank = 1000 + clip as usize;
        let seq = &alt[BP - flank..BP + INSERT + flank];
        write_bam(
            &dir.join("long.bam"),
            vec![(BP - 1000, seq, ops); 7],
            0x800,
            mapq,
        )?;
        let name = format!("clip-{clip}-mq-{mapq}.vcf");
        let call = |reference: &str, index: &str| -> Result<String> {
            let output = Command::new(env!("CARGO_BIN_EXE_hitsv"))
                .current_dir(dir)
                .args([
                    "call",
                    "-r",
                    reference,
                    "-n",
                    "short.bam",
                    "-I",
                    index,
                    "-T",
                    "stats",
                    "-l",
                    "long.bam",
                    "-p",
                    "HIFI",
                ])
                .output()?;
            assert!(
                output.status.success(),
                "{}",
                String::from_utf8_lossy(&output.stderr)
            );
            Ok(String::from_utf8(output.stdout)?)
        };
        let vcf = call("ref.fa", "idx")?;
        if clip == 201 && mapq == 20 {
            // fa_stat numbers windows by FASTA order. Adding an unused
            // contig changes that index but leaves both BAM TIDs untouched.
            fs::write(
                dir.join("extra.fa"),
                [b">other\nACGT\n>test\n", reference.as_slice(), b"\n"].concat(),
            )?;
            fs::write(dir.join("extra.idx"), "600\t300\t0\n1\t2700\t60\n")?;
            assert_eq!(
                call("extra.fa", "extra.idx")?,
                vcf,
                "FASTA order altered a repeat call"
            );
        }
        let calls: Vec<_> = vcf.lines().filter(|r| !r.starts_with('#')).collect();
        if mapq < 20 {
            assert!(calls.is_empty(), "{name}");
            continue;
        }
        assert_eq!(calls.len(), 1, "{name}");
        let fields: Vec<_> = calls[0].split('\t').collect();
        assert_eq!(&fields[..2], &["test", "3000"]);
        assert_eq!(fields[3].as_bytes(), &reference[BP - 1..BP]);
        assert_eq!(fields[4].as_bytes(), &alt[BP - 1..BP + INSERT]);
        let info: Vec<_> = fields[7].split(';').collect();
        assert!(info.contains(&"SVTYPE=INS"));
        assert_eq!(info.contains(&"VNTR"), clip > 200, "{name}");
        if clip > 200 {
            assert_eq!(fields[8].split(':').next(), Some("GT"));
            assert_eq!(fields[9].split(':').next(), Some("1|0"));
        }
    }
    Ok(())
}
