//! A heterozygous inversion and reciprocal translocation across two
//! chromosomes. Simulate paired reads in haplotype space and project each
//! mate back onto its longest reference overlap, including soft clips.
use super::{command::reject, dna, reads::indexed, record, records, run, write_bam};
use crate::revcomp;
use anyhow::Result;
use hitsv::dna::Generator;
use rust_htslib::bam::{
    Record,
    record::{
        Aux,
        Cigar::{Match, SoftClip},
    },
};
use std::{collections::BTreeMap, fs, path::Path};

const LEN: usize = 50_000;
const READ: usize = 150;
const A: usize = 21_000;
const B: usize = 22_100;
const X: usize = 38_000;
const Y: usize = 16_000;
const ARGS: &[&str] = &[
    "call",
    "-r",
    "ref.fa",
    "-n",
    "reads.bam",
    "-T",
    "stats.json",
    "-I",
    "ref.idx",
    "-f",
    "0",
];

struct Span {
    tid: usize,
    offset: usize,
    lo: usize,
    hi: usize,
    reverse: bool,
}

fn mate(hap: &[u8], spans: &[Span], name: &str, start: usize, second: bool) -> Result<Record> {
    let end = start + READ;
    let mut longest = 0;
    let mut best = None;
    for span in spans {
        let lo = start.max(span.offset);
        let hi = end.min(span.offset + span.hi - span.lo);
        if hi.saturating_sub(lo) > longest {
            longest = hi - lo;
            best = Some((span, lo, hi));
        }
    }
    let (s, lo, hi) = best.unwrap();
    let (mut left, mut right) = (lo - start, end - hi);
    let mut seq = hap[start..end].to_vec();
    let pos = if s.reverse {
        seq = revcomp(&seq);
        std::mem::swap(&mut left, &mut right);
        s.hi - (hi - s.offset)
    } else {
        s.lo + (lo - s.offset)
    };
    let mut ops = vec![];
    if left > 0 {
        ops.push(SoftClip(left as u32));
    }
    ops.push(Match(longest as u32));
    if right > 0 {
        ops.push(SoftClip(right as u32));
    }
    let mut read = record(name, pos, &seq, ops);
    read.set_tid(s.tid as i32);
    read.set_flags(1 | if second { 128 } else { 64 } | if second != s.reverse { 16 } else { 0 });
    read.push_aux(b"NM", Aux::U8(0))?;
    read.push_aux(b"MQ", Aux::U8(60))?;
    Ok(read)
}

fn pair(r: &mut Record, other: &Record) {
    r.set_mtid(other.tid());
    r.set_mpos(other.pos());
    if other.is_reverse() {
        r.set_mate_reverse();
    }
    if r.tid() == other.tid() {
        let span = r.cigar().end_pos().max(other.cigar().end_pos()) - r.pos().min(other.pos());
        r.set_insert_size(if r.pos() <= other.pos() { span } else { -span });
        if span < 600 && r.is_reverse() != other.is_reverse() {
            r.set_proper_pair();
        }
    }
}

fn data(dir: &Path, unique_cuts: bool) -> Result<[Vec<u8>; 2]> {
    let mut rng = Generator(4203);
    let mut refs = [dna(&mut rng, LEN), dna(&mut rng, LEN)];
    // The original random flanks end with A opposite T on both sides.
    // Make one case unambiguous, retaining the equivalent-cut case as well.
    if unique_cuts {
        refs[0][B - 1] = b'C';
        refs[0][B] = b'C';
    }
    fs::write(
        dir.join("ref.fa"),
        [&b">seq0\n"[..], &refs[0], b"\n>seq1\n", &refs[1], b"\n"].concat(),
    )?;
    let chromosomes = [
        vec![(0, 0, LEN, false)],
        vec![(1, 0, LEN, false)],
        vec![
            (0, 0, A, false),
            (0, A, B, true),
            (0, B, X, false),
            (1, Y, LEN, false),
        ],
        vec![(1, 0, Y, false), (0, X, LEN, false)],
    ];
    let mut reads = vec![];
    for (chrom, blocks) in chromosomes.into_iter().enumerate() {
        let (mut hap, mut spans) = (vec![], vec![]);
        for (tid, lo, hi, reverse) in blocks {
            spans.push(Span {
                tid,
                lo,
                hi,
                reverse,
                offset: hap.len(),
            });
            let bases = &refs[tid][lo..hi];
            if reverse {
                hap.extend(revcomp(bases));
            } else {
                hap.extend_from_slice(bases);
            }
        }
        for start in (250 + 3 * chrom..hap.len() - 750).step_by(12) {
            let name = format!("{chrom}_{start}");
            let size = 385 + (rng.advance() >> 17) as usize % 91;
            let mut r1 = mate(&hap, &spans, &name, start, false)?;
            let mut r2 = mate(&hap, &spans, &name, start + size - READ, true)?;
            pair(&mut r1, &r2);
            pair(&mut r2, &r1);
            reads.extend([r1, r2]);
        }
    }
    write_bam(&dir.join("reads.bam"), &["seq0", "seq1"], LEN, reads)?;
    fs::write(dir.join("ref.idx"), run(dir, &["fa_stat", "ref.fa"])?)?;
    fs::write(
        dir.join("stats.json"),
        run(dir, &["ngs_bam_stat", "ref.fa", "reads.bam"])?,
    )?;
    Ok(refs)
}

fn breakends(refs: &[Vec<u8>; 2]) -> BTreeMap<(&'static str, usize), String> {
    let (a, b) = (&refs[0], &refs[1]);
    BTreeMap::from([
        (
            ("seq0", X - 1),
            format!("{}[seq1:{}[", a[X - 1] as char, Y + 1),
        ),
        (("seq0", X), format!("]seq1:{Y}]{}", a[X] as char)),
        (
            ("seq1", Y - 1),
            format!("{}[seq0:{}[", b[Y - 1] as char, X + 1),
        ),
        (("seq1", Y), format!("]seq0:{X}]{}", b[Y] as char)),
    ])
}

#[test]
fn native_inversion_and_four_breakends_preserve_genotypes_and_orientation() -> Result<()> {
    check_rearrangement(true)
}

#[test]
fn complementary_flanks_allow_equivalent_cuts_but_not_a_changed_haplotype() -> Result<()> {
    check_rearrangement(false)
}

fn check_rearrangement(unique_cuts: bool) -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    let refs = data(dir, unique_cuts)?;
    let output = run(dir, ARGS)?;
    let rows = records(&output)?;
    assert_eq!(rows.len(), 5);
    let mut ends = BTreeMap::new();
    let mut inversions = 0;
    for row in rows {
        let cols: Vec<_> = row.split('\t').collect();
        let tid = match cols[0] {
            "seq0" => 0,
            "seq1" => 1,
            name => panic!("unknown contig {name}"),
        };
        let start = cols[1].parse::<usize>()? - 1;
        assert_eq!(cols[3].as_bytes(), &refs[tid][start..start + cols[3].len()]);
        assert!(cols[9].starts_with("0/1:"), "{}", cols[9]);
        if cols[7].contains("SVTYPE=INV") {
            inversions += 1;
            let end = start + cols[3].len();
            assert_eq!(tid, 0);
            if unique_cuts {
                assert_eq!((start, end), (A, B));
            }
            assert_eq!(cols[4].as_bytes(), revcomp(&refs[0][start..end]));
            let expected = [&refs[0][..A], &revcomp(&refs[0][A..B]), &refs[0][B..]].concat();
            let actual = [&refs[0][..start], cols[4].as_bytes(), &refs[0][end..]].concat();
            assert!(actual == expected, "incorrect inversion at {start}..{end}");
            assert!(cols[7].contains("HITSV_CAND=INV"));
        } else {
            assert!(cols[7].contains("SVTYPE=BND"));
            ends.insert((cols[0], start), cols[4].to_owned());
        }
    }
    assert_eq!(inversions, 1);
    assert_eq!(ends, breakends(&refs));
    let normalized: String = std::str::from_utf8(&output)?
        .split_inclusive('\n')
        .filter(|s| !s.starts_with("##INFO=<ID=HITSV_CAND,"))
        .map(|s| s.replace(";HITSV_CAND=INV", ""))
        .collect();
    assert_eq!(
        normalized.as_bytes(),
        run(dir, &[ARGS, &["--no-annotation"]].concat())?
    );
    Ok(())
}

#[test]
fn hybrid_remote_mates_follow_names_even_if_reference_order_differs() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let dir = tmp.path();
    let refs = data(dir, true)?;
    let mut expected = breakends(&refs);
    expected.retain(|&(name, _), _| name == "seq0");
    let args = [
        ARGS,
        &["-S", "0", "-E", "0", "-l", "mixed.bam", "-p", "HIFI"],
    ]
    .concat();
    let path = dir.join("mixed.bam");
    indexed(&path, &[("seq0", LEN), ("seq1", LEN - 1)], vec![])?;
    let err = reject(dir, &[&args[..], &["-o", "bad.vcf"]].concat(), 1)?;
    assert!(err.contains("lengths disagree for seq1"), "{err}");
    assert!(!dir.join("bad.vcf").exists());
    for names in [&["seq0", "decoy", "seq1"][..], &["seq0", "decoy"]] {
        write_bam(&path, names, LEN, vec![])?;
        let out = run(dir, &args)?;
        let header: Vec<_> = std::str::from_utf8(&out)?
            .lines()
            .filter_map(|l| l.strip_prefix("##contig=<ID="))
            .map(|s| s.split(',').next().unwrap())
            .collect();
        assert_eq!(header, ["seq0", "decoy", "seq1"]);
        let mut actual = BTreeMap::new();
        for row in records(&out)? {
            let cols: Vec<_> = row.split('\t').collect();
            if cols[7].contains("SVTYPE=BND") {
                actual.insert((cols[0], cols[1].parse::<usize>()? - 1), cols[4].to_owned());
            }
        }
        assert_eq!(actual, expected);
        let err = reject(dir, &[&args[..], &["-L", "mixed.bam"]].concat(), 1)?;
        assert!(err.contains("TL_BAM"), "{err}");
    }
    Ok(())
}
