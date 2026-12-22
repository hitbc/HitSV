//! Open and validate shared inputs before running chromosome jobs.
mod targets;
use super::hybrid;
use crate::{
    alignment::ScoreAudit,
    cli::{Call, Format, Mode, Platform},
    io,
    reference::Reference,
    repeats,
    stats::Stats,
};
use anyhow::{Context, Result, ensure};
use rust_htslib::{
    bam::{IndexedReader, Read},
    htslib as hts,
};
use std::{collections::HashMap, io::BufRead, ops::Range, path::Path, sync::Mutex};
pub(super) use targets::Targets;

/// A zero-based BAM target and selected half-open interval.
pub(super) struct Chromosome {
    /// Alignment header ID for HTS fetches, read pairs and output order.
    pub tid: u32,
    /// fa_stat numbers repeat windows by FASTA order, which can differ
    /// from @SQ order even when all queried contigs have matching lengths.
    pub reference_id: usize,
    pub name: String,
    pub range: Range<usize>,
}

fn dictionary(bam: &IndexedReader) -> Result<Vec<(String, usize)>> {
    let h = bam.header();
    (0..h.target_count())
        .map(|tid| {
            let name = std::str::from_utf8(h.tid2name(tid))?.to_owned();
            let len = h.target_len(tid).context("missing target length")?;
            Ok((name, len.try_into()?))
        })
        .collect()
}

fn plan(cfg: &Call, reference: &Reference, dict: &[(String, usize)]) -> Result<Vec<Chromosome>> {
    ensure!(
        cfg.first < dict.len(),
        "first chromosome ID {} outside BAM header ({} sequences)",
        cfg.first,
        dict.len()
    );
    let mut jobs = vec![];
    for (idx, (name, len)) in dict
        .iter()
        .enumerate()
        .take(cfg.last.saturating_add(1))
        .skip(cfg.first)
    {
        let start = if idx == cfg.first { cfg.start } else { 0 };
        let end = if idx == cfg.last {
            (*len).min(cfg.end.saturating_add(1))
        } else {
            *len
        };
        let available = reference.len_of(name)?;
        ensure!(
            end <= available,
            "requested range on {name} ends at {end}, FASTA has {available} bases"
        );
        ensure!(
            start < end,
            "empty or out-of-bounds interval {name}:{start}..{end}"
        );
        jobs.push(Chromosome {
            tid: idx as u32,
            reference_id: reference.id(name)?,
            name: name.clone(),
            range: start..end,
        });
    }
    Ok(jobs)
}

type Intervals = HashMap<String, Vec<(usize, usize)>>;

/// Assign each forced event once to the block containing its start.
/// The event may end in a later block. Sorted starts allow two binary
/// searches even for a dense chromosome-wide BED file.
fn starts_in<'a>(intervals: &'a [(usize, usize)], block: &Range<usize>) -> &'a [(usize, usize)] {
    let lo = intervals.partition_point(|p| p.0 < block.start);
    let hi = intervals.partition_point(|p| p.0 < block.end);
    &intervals[lo..hi]
}

fn read_bed(path: &Path, reference: &Targets) -> Result<Intervals> {
    let mut by_name = Intervals::new();
    for (line_num, line) in io::reader(path)?.lines().enumerate() {
        let line = line?;
        let line = line.trim();
        if line.is_empty()
            || line.starts_with('#')
            || line.starts_with("track ")
            || line.starts_with("browser ")
        {
            continue;
        }
        let mut fields = line.split_whitespace();
        let name = fields.next().context("empty region")?;
        let start: usize = fields.next().context("missing BED start")?.parse()?;
        let end: usize = fields.next().context("missing BED end")?.parse()?;
        ensure!(
            start <= end && end <= reference.len_of(name)?,
            "invalid interval at {}:{}",
            path.display(),
            line_num + 1
        );
        by_name.entry(name.into()).or_default().push((start, end));
    }
    for v in by_name.values_mut() {
        v.sort_unstable();
        v.dedup();
    }
    Ok(by_name)
}

/// The repeat index and the library's fragment statistics must always be
/// available together for a short-read or hybrid job.
pub(super) struct ShortInputs {
    pub stats: Stats,
    pub repeats: repeats::Index,
}

/// Shared, immutable inputs. No mutable HTS cursor is reachable from here.
pub(super) struct Dataset<'a> {
    pub cfg: &'a Call,
    pub targets: Targets,
    bed: Option<Intervals>,
    pub short: Option<ShortInputs>,
    pub imported: Option<hybrid::Imported>,
    pub profile: Option<hybrid::Profile>,
    pub budget: usize,
    pub audit: Option<ScoreAudit>,
}

impl Dataset<'_> {
    /// None enables de novo discovery. An empty slice means no forced
    /// events in this block, including chromosomes absent from the BED.
    pub fn forced(&self, name: &str, block: &Range<usize>) -> Option<&[(usize, usize)]> {
        self.bed.as_ref().map(|bed| {
            let events = bed.get(name).map_or(&[][..], Vec::as_slice);
            starts_in(events, block)
        })
    }

    pub fn short_inputs(&self) -> Result<&ShortInputs> {
        self.short.as_ref().context("missing short-read inputs")
    }
}

/// Each worker has exclusive use of these indexed readers until the entire
/// chromosome is complete. Every subsequent region starts with a fresh fetch.
pub(super) struct Readers {
    pub long: Option<IndexedReader>,
    pub short: Option<IndexedReader>,
    pub trans: Option<IndexedReader>,
}

// Match the scanners' field use without changing the general I/O API.
// HTSlib ignores CRAM_OPT_REQUIRED_FIELDS for BAM. Retain query names in
// assembly mode (split contig lookup) and in all statistics/export readers.
const ALIGNED: hts::sam_fields = hts::sam_fields_SAM_FLAG
    | hts::sam_fields_SAM_RNAME
    | hts::sam_fields_SAM_POS
    | hts::sam_fields_SAM_MAPQ
    | hts::sam_fields_SAM_CIGAR
    | hts::sam_fields_SAM_SEQ;

// Short reads need unquantized QUAL and auxiliary NM/MQ plus both ends
// of the template. Pair association during calling uses coordinates.
const PAIRED: hts::sam_fields = ALIGNED
    | hts::sam_fields_SAM_QUAL
    | hts::sam_fields_SAM_RNEXT
    | hts::sam_fields_SAM_PNEXT
    | hts::sam_fields_SAM_TLEN
    | hts::sam_fields_SAM_AUX
    | hts::sam_fields_SAM_RGAUX;

impl Readers {
    fn open(cfg: &Call) -> Result<Self> {
        tracing::debug!("opening chromosome readers");
        let open = |p: &Path| io::indexed(p, &cfg.reference);
        let mut long = cfg.lrs.as_deref().map(open).transpose()?;
        let mut short = cfg.srs.as_deref().map(open).transpose()?;
        if let Some(reader) = &mut long
            && cfg.platform != Platform::Assembly
        {
            reader
                .set_cram_options(hts::hts_fmt_option_CRAM_OPT_REQUIRED_FIELDS, ALIGNED)
                .context("select long-read CRAM fields")?;
        }
        if let Some(reader) = &mut short {
            reader
                .set_cram_options(hts::hts_fmt_option_CRAM_OPT_REQUIRED_FIELDS, PAIRED)
                .context("select short-read CRAM fields")?;
        }
        Ok(Self {
            long,
            short,
            trans: cfg.tl_bam.as_deref().map(open).transpose()?,
        })
    }
}

/// Reopening an index for each of thousands of small scaffolds can dominate
/// I/O. The lock protects only checkout and return, never fetch or decoding.
/// At most one bundle per active worker is created. Discard failed cursors.
pub(super) struct ReaderPool<'a> {
    cfg: &'a Call,
    idle: Mutex<Vec<Readers>>,
}

impl ReaderPool<'_> {
    /// Return length and mapped-read count by target ID for a whole BAM.
    /// IndexedReader::index_stats falls back to a full scan on CRAM. Check
    /// the decompressed magic, including for files named with a .bam suffix.
    /// Counts are only scheduling hints. A missing hint leaves order unchanged.
    pub fn long_workload(&self) -> Option<Vec<(u64, u64)>> {
        use std::io::Read as _;
        let path = self.cfg.lrs.as_deref()?;
        if self.cfg.srs.is_some() || self.cfg.fc_bed.is_some() || !path.is_file() {
            return None;
        }
        let mut signature = [0; 4];
        io::reader(path).ok()?.read_exact(&mut signature).ok()?;
        if &signature != b"BAM\x01" {
            return None;
        }
        self.with(|readers| {
            let bam = readers.long.as_mut().context("missing long-read input")?;
            Ok(bam.index_stats().ok().map(|stats| {
                stats
                    .into_iter()
                    .take_while(|(tid, ..)| *tid >= 0)
                    .map(|(_, len, mapped, _)| (len, mapped))
                    .collect()
            }))
        })
        .ok()
        .flatten()
    }

    pub fn with<T>(&self, process: impl FnOnce(&mut Readers) -> Result<T>) -> Result<T> {
        let idle = || {
            self.idle
                .lock()
                .map_err(|_| anyhow::anyhow!("reader pool lock poisoned"))
        };
        let bundle = idle()?.pop();
        let mut bundle = match bundle {
            Some(readers) => readers,
            None => Readers::open(self.cfg)?,
        };
        let result = process(&mut bundle)?;
        idle()?.push(bundle);
        Ok(result)
    }
}

pub(super) struct Prepared<'a> {
    pub dataset: Dataset<'a>,
    pub readers: ReaderPool<'a>,
    pub jobs: Vec<Chromosome>,
    pub mode: Mode,
}

/// Validate paths, selected alignment dictionaries, intervals and optional
/// data before starting any worker or opening the result stream.
pub(super) fn prepare(
    cfg: &Call,
    budget: usize,
    audit: Option<ScoreAudit>,
) -> Result<Prepared<'_>> {
    let mode = cfg.mode()?;
    ensure!(
        cfg.lrs.is_some() || (cfg.fc_bed.is_none() && cfg.format != Format::PureStr),
        "BED assembly and PURE_STR require long reads"
    );
    if !io::is_stdout(&cfg.output) {
        let mut inputs = vec![cfg.reference.as_path()];
        inputs.extend(
            [
                &cfg.srs,
                &cfg.lrs,
                &cfg.tl_bam,
                &cfg.kmer_profile,
                &cfg.fc_bed,
                &cfg.ref_idx,
                &cfg.status,
                &cfg.inner_test,
            ]
            .into_iter()
            .filter_map(|p| p.as_deref()),
        );
        io::check_output(&cfg.output, &inputs)?;
    }
    let reference = Reference::open(&cfg.reference)?;
    let readers = Readers::open(cfg)?;
    let primary = readers
        .long
        .as_ref()
        .or(readers.short.as_ref())
        .context("no reads")?;
    let dict = dictionary(primary)?;
    let mut jobs = plan(cfg, &reference, &dict)?;
    let targets = Targets::new(reference, dict, &readers, &jobs)?;
    let bed = cfg
        .fc_bed
        .as_deref()
        .map(|path| read_bed(path, &targets))
        .transpose()?;
    let stats = match (&cfg.srs, &cfg.status) {
        (Some(_), Some(s)) => Some(Stats::load(s)?),
        (Some(b), None) => Some(Stats::estimate(&cfg.reference, b)?),
        _ => None,
    };
    let repeats = cfg
        .ref_idx
        .as_deref()
        .map(repeats::Index::open)
        .transpose()?;
    let short = stats
        .map(|stats| -> Result<ShortInputs> {
            Ok(ShortInputs {
                stats,
                repeats: repeats.context("missing local repeat index")?,
            })
        })
        .transpose()?;
    let dataset = Dataset {
        targets,
        cfg,
        bed,
        short,
        imported: cfg
            .inner_test
            .as_deref()
            .map(hybrid::Imported::load)
            .transpose()?,
        profile: cfg
            .kmer_profile
            .as_deref()
            .map(hybrid::Profile::load)
            .transpose()?,
        budget,
        audit,
    };

    // Imported short calls are emitted even without a forced long-read
    // event. Otherwise avoid loading entire chromosomes with no targets.
    if dataset.imported.is_none() {
        jobs.retain(|job| {
            dataset
                .forced(&job.name, &job.range)
                .is_none_or(|s| !s.is_empty())
        });
    }

    Ok(Prepared {
        mode,
        dataset,
        jobs,
        readers: ReaderPool {
            cfg,
            idle: Mutex::new(vec![readers]),
        },
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn forced_intervals_belong_to_exactly_one_block() {
        let items = [(0, 5), (3, 3), (3, 15), (4, 8), (12, 13)];
        assert_eq!(starts_in(&items, &(0..4)), &items[..3]);
        assert_eq!(starts_in(&items, &(4..8)), &items[3..4]);
        assert!(starts_in(&items, &(8..12)).is_empty());
        assert_eq!(starts_in(&items, &(12..20)), &items[4..]);
        assert!(starts_in(&[], &(0..3)).is_empty());
    }
}
