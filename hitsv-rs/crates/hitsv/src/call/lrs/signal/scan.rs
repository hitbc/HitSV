//! Validate one long alignment, resolve BAM '=' against the reference,
//! and collect both isolated indels and dense small-variant signals.
use super::{AlignedRead, FragmentUse, Sequence, Signal, Signals};
use crate::cli::{Call, Platform};
use anyhow::{Result, ensure};
use rust_htslib::bam::{self, record::Cigar};

/// Visit discordant bytes in increasing read order. XOR locates every
/// changed byte within an 8-base word. Explicit little-endian loads keep
/// the first base in the low byte on every architecture. Resolve '=' in
/// place without counting it as an error or emitting a mismatch signal.
fn compare(query: &mut [u8], target: &[u8], mut emit: impl FnMut(usize)) -> usize {
    debug_assert_eq!(query.len(), target.len());
    if query == target {
        return 0;
    }
    let mut errors = 0;
    let (chunks, tail) = query.as_chunks_mut::<8>();
    let (groups, rest) = target.as_chunks::<8>();
    for (i, (a, b)) in chunks.iter_mut().zip(groups).enumerate() {
        for j in crate::dna::different_bytes(*a, *b) {
            if a[j] == b'=' {
                a[j] = b[j];
            } else {
                emit(i * 8 + j);
                errors += 1;
            }
        }
    }
    for (i, (a, &b)) in tail.iter_mut().zip(rest).enumerate() {
        if *a == b'=' {
            *a = b;
        } else if *a != b {
            emit(chunks.len() * 8 + i);
            errors += 1;
        }
    }
    errors
}

/// Rejection rolls back all signals, including any collected before an
/// error-rate check failed. A signal-only record still contributes them.
pub(super) enum Outcome {
    Rejected,
    SignalsOnly,
    Retain(AlignedRead),
}

/// Check one alignment before deciding whether its bases need to outlive the scan.
pub(super) fn scan(
    rec: &bam::Record,
    cfg: &Call,
    genome: &[u8],
    all: &mut Signals,
    seq: &mut Vec<u8>,
) -> Result<Outcome> {
    let cigar = crate::io::CigarRuns::checked(rec.raw_cigar())?;
    seq.clear();
    crate::dna::append_bam(rec.seq(), seq);
    let has_equals = memchr::memchr(b'=', seq).is_some();
    all.dense.reset();
    // Forced intervals replace discovered signals. Still validate the
    // CIGAR, resolve '=' bases and apply the same read error filters.
    let discover = cfg.fc_bed.is_none();
    let small = discover && matches!(cfg.platform, Platform::Hifi | Platform::Ont);
    let min = cfg.min_sv_len.get();
    // The upstream error-rate filter counts only complete blocks of
    // 1,000 aligned pairs. Preserve any residual count across CIGAR
    // operations and ignore the final partial block for this filter.
    let (mut pending, mut errors, mut blocks, mut total) = (0usize, 0usize, 0usize, 0usize);
    let (mut q, mut t) = (0usize, usize::try_from(rec.pos())?);
    let (left, right) = cigar.terminal_clips();
    for op in cigar.iter() {
        let n = op.len() as usize;
        match op {
            Cigar::Match(_) | Cigar::Equal(_) | Cigar::Diff(_) => {
                ensure!(
                    t + n <= genome.len() && q + n <= seq.len(),
                    "CIGAR extends past sequence or reference"
                );
                let mut remaining = n;
                while remaining > 0 {
                    let step = remaining.min(1000 - pending);
                    let target = &genome[t..t + step];
                    let query = &mut seq[q..q + step];
                    errors += compare(query, target, |j| {
                        if small {
                            all.small_event(t + j, 1);
                        }
                    });
                    t += step;
                    q += step;
                    pending += step;
                    remaining -= step;
                    if pending == 1000 {
                        if errors > 200 && cfg.platform != Platform::Assembly {
                            return Ok(Outcome::Rejected);
                        }
                        blocks += 1;
                        total += errors;
                        pending = 0;
                        errors = 0;
                    }
                }
            }
            Cigar::Del(_) | Cigar::Ins(_) => {
                let del = matches!(op, Cigar::Del(_));
                if discover && n >= min {
                    all.large
                        .push(Signal::new(t, if del { t + n } else { t }, false));
                } else if small {
                    all.small_event(t, n);
                }
                if del {
                    t += n;
                } else {
                    q += n;
                }
                errors += 1;
            }
            Cigar::SoftClip(_) => {
                if discover && n > 1000 && cfg.platform != Platform::ErrorProne {
                    all.large.push(Signal::new(t, t, false));
                }
                q += n;
            }
            Cigar::HardClip(_) => {}
            Cigar::RefSkip(_) => t += n,
            Cigar::Pad(_) => {}
        }
    }
    ensure!(
        q == seq.len() && t <= genome.len(),
        "CIGAR consumption disagrees with input"
    );
    let allowed = if cfg.platform == Platform::ErrorProne {
        160
    } else {
        40
    };
    if cfg.platform != Platform::Assembly && total > blocks * allowed {
        return Ok(Outcome::Rejected);
    }
    // Keep the union of all fragment consumers after collecting signals.
    // Hybrid VNTR accepts double-clipped reads even when local assembly
    // cannot use them. Scaffold assembly also needs split names and SA.
    let usage = if cfg.srs.is_some() {
        FragmentUse::Vntr
    } else {
        FragmentUse::Local
    };
    let supplementary = rec.is_supplementary();
    if supplementary
        && cfg.platform != Platform::Assembly
        && !usage.accepts(supplementary, rec.mapq(), (left, right))
    {
        return Ok(Outcome::SignalsOnly);
    }
    let mut other_mappings = Vec::new();
    if cfg.platform == Platform::Assembly
        && let Ok(bam::record::Aux::String(sa)) = rec.aux(b"SA")
    {
        for hit in sa.split_terminator(';') {
            let mut f = hit.split(',');
            if let (Some(name), Some(pos)) =
                (f.next(), f.next().and_then(|s| s.parse::<i64>().ok()))
                && pos > 0
            {
                other_mappings.push((name.as_bytes().to_vec(), pos - 1));
            }
        }
    }
    Ok(Outcome::Retain(AlignedRead {
        other_mappings,
        start: rec.pos() as usize,
        end: t,
        seq: Sequence::keep(rec.seq(), seq, has_equals),
        cigar: cigar.retain(),
        left,
        right,
        supplementary,
        primary_vote: rec.flags() & 0xf04 == 0 && (20..255).contains(&rec.mapq()),
        mapq: rec.mapq(),
        split_name: (cfg.platform == Platform::Assembly).then(|| rec.qname().to_owned()),
        reverse: rec.is_reverse(),
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn packed_comparison_retains_every_ordered_mismatch_and_resolves_equals() {
        let mut g = crate::dna::Generator(771);
        let alphabet = b"ACGTRN=";
        for len in (0..=145).chain([999, 1000, 1001, 65537]) {
            let mut rand = || alphabet[(g.advance() >> 19) as usize % alphabet.len()];
            let reference = (0..len).map(|_| rand()).collect::<Vec<_>>();
            let mut query = (0..len).map(|_| rand()).collect::<Vec<_>>();
            let mut expected = query.clone();
            let mut indices = vec![];
            for (i, (a, &b)) in expected.iter_mut().zip(&reference).enumerate() {
                if *a == b'=' {
                    *a = b;
                }
                if *a != b {
                    indices.push(i);
                }
            }
            let mut observed = vec![];
            assert_eq!(
                compare(&mut query, &reference, |j| observed.push(j)),
                indices.len()
            );
            assert_eq!(query, expected);
            assert_eq!(observed, indices);
            let mut matching = reference.clone();
            assert_eq!(compare(&mut matching, &reference, |_| unreachable!()), 0);
        }
    }
}
