//! Non-lexical dictionary order, local duplication, simple deletion, and
//! an inverted replacement represented by the original INS and DEL pair.
use super::{dna, record, records, run, write_bam};
use crate::revcomp;
use anyhow::Result;
use flate2::read::MultiGzDecoder;
use hitsv::dna::Generator;
use rust_htslib::bam::record::Cigar::{Del, Ins, Match};
use std::{fs, io::Read, path::Path};

#[path = "long/annotation.rs"]
mod annotation;
#[path = "long/noisy.rs"]
mod noisy;
#[path = "long/scheduling.rs"]
mod scheduling;

/// One simulated locus per chromosome. Each ALT has four supporting reads
/// and four reference reads. The replacement is encoded as adjacent I/D.
#[derive(Clone, Copy)]
enum Event {
    Empty,
    Dup,
    Del,
    Reverse {
        len: usize,
        delete: bool,
        mutate: bool,
    },
}

fn dataset(dir: &Path, cases: &[(&str, Event)]) -> Result<()> {
    let mut rng = Generator(5277);
    let mut fasta = vec![];
    let mut reads = vec![];
    for (tid, (name, event)) in cases.iter().enumerate() {
        let g = dna(&mut rng, 5500);
        fasta.extend_from_slice(format!(">{name}\n").as_bytes());
        fasta.extend_from_slice(&g);
        fasta.push(b'\n');
        let (insert, removed) = match *event {
            Event::Empty => continue,
            Event::Dup => (g[2420..2500].to_vec(), 0),
            Event::Del => (vec![], 80),
            Event::Reverse {
                len,
                delete,
                mutate,
            } => {
                let mut alt = revcomp(&g[2500..2500 + len]);
                if mutate {
                    alt[len / 2] = if alt[len / 2] == b'A' { b'C' } else { b'A' };
                }
                (alt, if delete { len } else { 0 })
            }
        };
        let alt = [&g[500..2500], &insert, &g[2500 + removed..4500]].concat();
        let mut cigar = vec![Match(2000)];
        if !insert.is_empty() {
            cigar.push(Ins(insert.len() as u32));
        }
        if removed > 0 {
            cigar.push(Del(removed as u32));
        }
        cigar.push(Match((2000 - removed) as u32));
        for i in 0..8 {
            let id = format!("read{tid}_{i}");
            let mut read = if i < 4 {
                record(&id, 500, &alt, cigar.clone())
            } else {
                record(&id, 500, &g[500..4500], vec![Match(4000)])
            };
            read.set_tid(tid as i32);
            reads.push(read);
        }
    }
    let names: Vec<_> = cases.iter().map(|(n, _)| *n).collect();
    fs::write(dir.join("ref.fa"), fasta)?;
    write_bam(&dir.join("long.bam"), &names, 5500, reads)
}

fn data(dir: &Path) -> Result<()> {
    dataset(
        dir,
        &[
            ("z", Event::Dup),
            ("a", Event::Del),
            (
                "inv",
                Event::Reverse {
                    len: 200,
                    delete: true,
                    mutate: false,
                },
            ),
        ],
    )
}

fn base_args(input: &str) -> Vec<&str> {
    vec!["call", "-r", "ref.fa", "-l", input, "-p", "HIFI"]
}

fn call(dir: &Path, options: &[&str]) -> Result<Vec<u8>> {
    let mut args = base_args("long.bam");
    args.extend_from_slice(options);
    run(dir, &args)
}

#[test]
fn annotation_only_changes_info_and_parallel_order_is_stable() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    data(dir)?;
    let tagged = call(dir, &["-t", "1"])?;
    assert_eq!(tagged, call(dir, &["-t", "3"])?);
    let rows = records(&tagged)?;
    let names: Vec<_> = rows
        .iter()
        .map(|row| row.split('\t').next().unwrap())
        .collect();
    assert_eq!(names, ["z", "a", "inv", "inv"]);
    let info: Vec<_> = rows.iter().map(|r| r.split('\t').nth(7).unwrap()).collect();
    assert!(info[0].contains("SVTYPE=INS") && info[0].contains("HITSV_CAND=DUP"));
    assert!(info[1].contains("SVTYPE=DEL") && !info[1].contains("HITSV_CAND"));
    for kind in ["SVTYPE=DEL", "SVTYPE=INS"] {
        assert!(
            info[2..]
                .iter()
                .any(|s| s.contains(kind) && s.contains("HITSV_CAND=INV"))
        );
    }
    let text = std::str::from_utf8(&tagged)?;
    let untagged: String = text
        .split_inclusive('\n')
        .filter(|s| !s.starts_with("##INFO=<ID=HITSV_CAND,"))
        .collect();
    assert_eq!(
        untagged
            .replace(";HITSV_CAND=DUP", "")
            .replace(";HITSV_CAND=INV", "")
            .as_bytes(),
        call(dir, &["--no-annotation"])?
    );
    assert_eq!(
        text.replace(";HITSV_CAND=DUP", "").as_bytes(),
        call(dir, &["--annotation-min-len", "100"])?
    );
    Ok(())
}

#[test]
fn compressed_headers_body_and_plain_formats_round_trip() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    data(dir)?;
    let plain = call(dir, &[])?;
    let body = call(dir, &["-H"])?;
    assert_eq!(
        body,
        format!("{}\n", records(&plain)?.join("\n")).as_bytes()
    );
    for path in ["calls.vcf.gz", "calls.bgz", "calls.bgzf"] {
        let headerless = path.ends_with(".bgz");
        let mut opts = vec!["-o", path];
        if headerless {
            opts.push("-H");
        }
        assert!(call(dir, &opts)?.is_empty());
        let bytes = fs::read(dir.join(path))?;
        assert_eq!(&bytes[12..16], b"BC\x02\x00");
        let mut decoded = vec![];
        MultiGzDecoder::new(&bytes[..]).read_to_end(&mut decoded)?;
        assert_eq!(&decoded, if headerless { &body } else { &plain });
    }
    call(dir, &["-o", "calls.vcf"])?;
    assert_eq!(plain, fs::read(dir.join("calls.vcf"))?);
    let pure = call(dir, &["-B", "PURE_STR"])?;
    assert!(!pure.is_empty());
    call(dir, &["-B", "PURE_STR", "-o", "pure.gz"])?;
    assert_eq!(pure, fs::read(dir.join("pure.gz"))?);
    Ok(())
}

/// Exercise the public preset names against known haplotypes. Breakpoint
/// shifts at a repeated base are allowed if the rebuilt sequence is exact.
#[test]
fn platform_and_scoring_presets_reconstruct_the_same_simple_alleles() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    dataset(dir, &[("z", Event::Dup), ("a", Event::Del)])?;
    let reference = hitsv::reference::Reference::open(&dir.join("ref.fa"))?;
    let hifi = call(dir, &["-v", "0"])?;
    for (platform, preset) in [
        ("CCS", "asm5"),
        ("HIFI", "asm10"),
        ("HIFI", "asm20"),
        ("HIFI", "m2"),
        ("ONT_Q20", "asm5"),
        ("ASM", "asm5"),
    ] {
        let out = run(
            dir,
            &[
                "call", "-r", "ref.fa", "-l", "long.bam", "-p", platform, "-P", preset, "-v", "0",
            ],
        )?;
        if platform == "CCS" {
            assert_eq!(out, hifi);
        }
        let rows = records(&out)?;
        assert_eq!(rows.len(), 2, "{platform} {preset}");
        for (row, name) in rows.into_iter().zip(["z", "a"]) {
            let cols: Vec<_> = row.split('\t').collect();
            assert_eq!(cols[0], name);
            let seq = reference.region(name)?;
            let expected = match name {
                "z" => [&seq[..2500], &seq[2420..2500], &seq[2500..]].concat(),
                _ => [&seq[..2500], &seq[2580..]].concat(),
            };
            let start = cols[1].parse::<usize>()? - 1;
            let end = start + cols[3].len();
            assert_eq!(&seq[start..end], cols[3].as_bytes());
            let actual = [&seq[..start], cols[4].as_bytes(), &seq[end..]].concat();
            assert!(actual == expected, "{platform} {preset} {name}");
        }
    }
    Ok(())
}

#[test]
fn multiblock_bgzf_reference_and_calls_match_plain_files() -> Result<()> {
    use rust_htslib::bgzf;
    use std::io::Write;
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    let names: Vec<_> = (0..86).map(|i| format!("ctg{i:03}")).collect();
    let cases: Vec<_> = names.iter().map(|n| (n.as_str(), Event::Dup)).collect();
    dataset(dir, &cases)?;
    {
        let mut file = bgzf::Writer::from_path(dir.join("ref.fa.gz"))?;
        file.write_all(&fs::read(dir.join("ref.fa"))?)?;
        file.flush()?;
    }
    let plain = call(dir, &["-t", "1", "-v", "0", "-E", "1000"])?;
    assert!(plain.len() > 65536);
    assert_eq!(records(&plain)?.len(), names.len());
    let stdout = run(
        dir,
        &[
            "call",
            "-t",
            "2",
            "-r",
            "ref.fa.gz",
            "-l",
            "long.bam",
            "-p",
            "HIFI",
            "-v",
            "0",
            "-E",
            "1000",
            "-o",
            "calls.vcf.gz",
        ],
    )?;
    assert!(stdout.is_empty());
    let mut actual = Vec::new();
    MultiGzDecoder::new(fs::File::open(dir.join("calls.vcf.gz"))?).read_to_end(&mut actual)?;
    assert_eq!(actual, plain);
    Ok(())
}
