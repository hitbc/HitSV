//! Classify evidence one read at a time. A long-read indel contributes
//! at each reference boundary. Short-read summaries use the read centre.
use super::{CIGAR, CLIP, DENSE, DRP, Windows};
use crate::{dense::DenseWindow, io};
use anyhow::{Result, ensure};
use rust_htslib::bam::{self, record::Aux};

fn passes_clip(r: &bam::Record, seq: &[u8], alignment: &io::CigarSummary) -> bool {
    let (a, b) = (alignment.left, alignment.right);
    if a + b < 30
        || a + b + 20 > seq.len()
        || seq.windows(2).filter(|x| x[0] != x[1]).take(7).count() < 7
    {
        return false;
    }
    let end = seq.len() - b;
    let homopolymer = |w: &[u8]| {
        let tail = w.iter().rev().take_while(|&&c| c == w[19]).count();
        tail > 9
            && b"AT"
                .iter()
                .any(|c| w.iter().filter(|x| *x == c).count() > 15)
    };
    if (a > 0 && homopolymer(&seq[a..a + 20])) || (b > 0 && homopolymer(&seq[end - 20..end])) {
        return false;
    }
    let avg = |s: &[u8]| s.iter().map(|&q| q as u64).sum::<u64>() as f64 / s.len() as f64;
    let q = r.qual();
    let threshold = 0.6 * avg(&q[a..end]);
    (a > 0 && avg(&q[..=a]) >= threshold) || (b > 0 && avg(&q[end - 1..]) >= threshold)
}

fn split_read(read: &bam::Record, chrom: &str) -> bool {
    let Ok(Aux::String(sa)) = read.aux(b"SA") else {
        return false;
    };
    sa.split(';').filter(|line| !line.is_empty()).any(|line| {
        let mut f = line.split(',');
        let (Some(t), Some(pos), Some(_), Some(cigar), Some(mq)) =
            (f.next(), f.next(), f.next(), f.next(), f.next())
        else {
            return false;
        };
        t == chrom
            && mq.parse::<u8>().is_ok_and(|x| x > 10)
            && pos
                .parse::<i64>()
                .is_ok_and(|x| x > 0 && (x - 1).abs_diff(read.pos()) < 50_000)
            && cigar.contains(['S', 'H'])
    })
}

/// Accumulate the four evidence counts for one mapped primary read.
/// Long reads use reference breakpoints and dense event windows.
/// Short reads use clipping, gapped alignments and discordant mates.
pub(super) fn collect(
    r: &bam::Record,
    chr: &str,
    genome: &[u8],
    seq: &[u8],
    long: bool,
    bins: &mut Windows<'_>,
) -> Result<()> {
    let alignment = io::alignment_summary(r)?;
    let (mut q, mut t) = (0, r.pos() as usize);
    let mut small = DenseWindow::default();
    let mut prev = None;
    let mut events = 0;
    let mut gaps = 0;
    let mut independent = |first: usize, last: usize| {
        if prev.is_none_or(|p| first > p + 1) {
            events += 1;
        }
        prev = Some(last);
    };
    for &op in r.raw_cigar() {
        let n = (op >> 4) as usize;
        match op & 15 {
            0 | 7 | 8 => {
                ensure!(
                    t + n <= genome.len() && q + n <= seq.len(),
                    "alignment outside sequence at {chr}:{t}"
                );
                for j in 0..n {
                    if seq[q + j] == genome[t + j] {
                        continue;
                    }
                    if long {
                        if let Some((lo, hi)) = small.push(t + j, 1) {
                            bins.add(lo.midpoint(hi), DENSE)?;
                        }
                    } else if r.qual()[q + j] >= 20 {
                        independent(q + j, q + j);
                    }
                }
                q += n;
                t += n;
            }
            1 | 2 => {
                let deletion = op & 15 == 2;
                if long {
                    if n >= 30 {
                        bins.add(t, CIGAR)?;
                        if deletion {
                            bins.add(t + n, CIGAR)?;
                        }
                    } else if let Some((lo, hi)) = small.push(t, n) {
                        bins.add(lo.midpoint(hi), DENSE)?;
                    }
                } else {
                    gaps += n;
                    independent(q, if deletion { q } else { q + n.saturating_sub(1) });
                }
                if deletion {
                    t += n;
                } else {
                    q += n;
                }
            }
            3 => t += n,
            4 => {
                if long && n >= 200 {
                    bins.add(t, CLIP)?;
                }
                q += n;
            }
            _ => {}
        }
    }
    if !long {
        let pos = r.pos() as usize + seq.len().saturating_sub(1) / 2;
        if events >= 3 {
            bins.add(pos, DENSE)?;
        }
        if gaps >= 30 || split_read(r, chr) {
            bins.add(pos, CIGAR)?;
        }
        if r.mapq() > 10 {
            if passes_clip(r, seq, &alignment) {
                bins.add(pos, CLIP)?;
            }
            let mut a = r.is_reverse();
            let mut b = r.is_mate_reverse();
            if r.pos() > r.mpos() {
                std::mem::swap(&mut a, &mut b);
            }
            if r.is_mate_unmapped()
                || r.tid() != r.mtid()
                || r.insert_size().unsigned_abs() > 1000
                || a
                || !b
            {
                bins.add(pos, DRP)?;
            }
        }
    }
    Ok(())
}
