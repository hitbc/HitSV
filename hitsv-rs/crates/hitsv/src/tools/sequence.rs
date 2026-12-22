//! Pairwise alignment, extraction from indexed FASTA and streaming FASTA splitting.
use crate::{
    alignment::{Aligner, Op},
    cli::{AlignSeq, DisplayMode},
    io,
    reference::Reference,
};
use anyhow::{Context, Result, ensure};
use sw_lib::Scoring;
use std::{
    collections::HashSet,
    fs,
    io::{BufRead, BufWriter, Write},
    path::{Component, Path},
};

/// Apply the requested dual-affine scoring to two literal strings.
/// Display the resulting path in the selected text or CIGAR format.
/// The alignment workspace limit is shared with the caller CLI.
pub fn align_seq(args: &AlignSeq, budget: usize, out: &mut dyn Write) -> Result<()> {
    let scoring = Scoring::try_new(
        args.reward,
        args.mismatch,
        args.open,
        args.extend,
        args.open2,
        args.extend2,
    )?;
    let query = args.query.to_ascii_uppercase();
    let target = args.target.to_ascii_uppercase();
    ensure!(
        query
            .bytes()
            .chain(target.bytes())
            .all(|b| b"ACGTN".contains(&b)),
        "target and query may only contain A, C, G, T and N"
    );
    let max_len = query.len().max(target.len());
    let alignment = Aligner::new(budget)?.align(
        query.as_bytes(),
        target.as_bytes(),
        scoring,
        max_len,
        u16::try_from(max_len).context("alignment Z-drop exceeds 65,535 bases")?,
    )?;
    if args.display != DisplayMode::Aln {
        writeln!(out, "{}", alignment.path)?
    }
    if args.display == DisplayMode::Cigar
        || (args.display == DisplayMode::Full && alignment.path.0.is_empty())
    {
        return Ok(());
    }
    let mut seq = String::new();
    let mut marker = String::new();
    let mut i = 0;
    let mut j = 0;
    let mut long = String::new();
    for r in &alignment.path.0 {
        let end = i + r.query();
        let n = r.len;
        if r.paired() {
            let s = &query[i..end];
            if r.op == Op::Diff && args.display == DisplayMode::Aln {
                seq.push_str(&s.to_ascii_lowercase());
            } else {
                seq.push_str(s)
            }
            marker.extend(std::iter::repeat_n(
                if r.op == Op::Diff { 'X' } else { '=' },
                n,
            ));
        } else {
            let kind = if r.op == Op::Ins { "INS" } else { "DEL" };
            let tag = args.display == DisplayMode::Aln && n > 10;
            if tag {
                seq.push_str(&format!("<{kind}-{n}-BG>{i}"));
            }
            if r.op == Op::Del {
                seq.extend(std::iter::repeat_n('-', n));
                marker.extend(std::iter::repeat_n('-', n));
            } else if args.display == DisplayMode::Aln {
                seq.push_str(&query[i..end]);
            }
            if tag {
                seq.push_str(&format!("{end}<{kind}-{n}-ED>"));
            }
            if n >= 50 {
                if long.is_empty() {
                    long.push_str("Long SV detected:")
                }
                let label = if r.op == Op::Ins {
                    "Insertion"
                } else {
                    "Deletion"
                };
                long.push_str(&format!("{label}: Start 0:{j}; length {n}: "));
            }
        }
        i = end;
        j += r.target();
    }
    writeln!(out, "{seq}")?;
    if args.display == DisplayMode::Full {
        writeln!(out, "{marker}\n{long}\n")?
    }
    Ok(())
}

fn wrapped(out: &mut dyn Write, seq: &[u8]) -> Result<()> {
    for line in seq.chunks(70) {
        out.write_all(line)?;
        out.write_all(b"\n")?;
    }
    Ok(())
}

pub fn dump(reference: &Path, regions: &Path, out: &mut dyn Write) -> Result<()> {
    let reference = Reference::open(reference)?;
    for (row, line) in io::reader(regions)?.lines().enumerate() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let mut f = line.split_ascii_whitespace();
        let (Some(chrom), Some(start), Some(end)) = (f.next(), f.next(), f.next()) else {
            anyhow::bail!(
                "expected three columns at {}:{}",
                regions.display(),
                row + 1
            )
        };
        let seq = reference.region(&format!("{chrom}:{start}-{end}"))?;
        let n = seq.len();
        writeln!(out, ">{chrom}_{start}_{end} len_{n}_{}_{}", n / 70, n % 70)?;
        wrapped(out, &seq)?;
    }
    Ok(())
}

pub fn valid_filename(name: &str) -> Result<()> {
    let mut c = Path::new(name).components();
    ensure!(
        matches!(c.next(), Some(Component::Normal(_))) && c.next().is_none() && !name.contains('/'),
        "invalid FASTA file stem {name:?}"
    );
    Ok(())
}

/// Split one sequence at a time, including gzipped input.
pub fn split(input: &Path, dir: &Path, out: &mut dyn Write) -> Result<()> {
    fs::create_dir_all(dir)?;
    let mut names = HashSet::new();
    let write = |out: &mut dyn Write, header: &str, seq: &[u8]| -> Result<()> {
        let name = header
            .split_ascii_whitespace()
            .next()
            .context("blank FASTA name")?;
        valid_filename(name)?;
        let path = dir.join(format!("{name}.fa"));
        io::check_output(&path, &[input])?;
        let mut temp = io::temp_for(&path)?;
        {
            let mut f = BufWriter::new(temp.as_file_mut());
            writeln!(f, ">{header}")?;
            wrapped(&mut f, seq)?;
            f.flush()?;
        }
        temp.persist(&path)?;
        writeln!(out, ">{header}")?;
        Ok(())
    };
    let mut header = None;
    let mut seq = Vec::new();
    for line in io::reader(input)?.lines() {
        let line = line?;
        if let Some(h) = line.strip_prefix('>') {
            let name = h
                .split_ascii_whitespace()
                .next()
                .context("empty FASTA name")?;
            ensure!(
                names.insert(name.to_owned()),
                "duplicate FASTA record {name}"
            );
            if let Some(previous) = header.replace(h.to_owned()) {
                write(out, &previous, &seq)?;
                seq.clear();
            }
        } else if !line.trim().is_empty() {
            ensure!(header.is_some(), "expected FASTA header");
            seq.extend_from_slice(line.trim().as_bytes());
        }
    }
    write(out, &header.context("empty FASTA")?, &seq)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn path_traversal_is_rejected() {
        for invalid in ["", "../chr", "..", "chr/hap", "/tmp/foo"] {
            assert!(valid_filename(invalid).is_err());
        }
        assert!(valid_filename("chr2_KI270728v1_random").is_ok());
    }
    #[test]
    fn user_supplied_scores() -> Result<()> {
        let mut args = AlignSeq {
            query: "ACGTACGGGTTACGTTA".into(),
            target: "ACGTACGTACTGACGTA".into(),
            reward: 2,
            mismatch: 4,
            open: 4,
            extend: 2,
            open2: 24,
            extend2: 1,
            display: DisplayMode::Cigar,
        };
        for (display, expected) in [
            (DisplayMode::Cigar, "7M1D2X1M1X3M1I2M\n"),
            (DisplayMode::Aln, "ACGTACG-ggTtACGTTA\n"),
            (
                DisplayMode::Full,
                "7M1D2X1M1X3M1I2M\nACGTACG-GGTTACGTA\n=======-XX=X=====\n\n\n",
            ),
        ] {
            let mut data = vec![];
            args.display = display;
            align_seq(&args, 64 << 20, &mut data)?;
            assert_eq!(data, expected.as_bytes());
        }
        Ok(())
    }
}
