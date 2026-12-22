//! Long reads: collect signals, assemble haplotypes, realign, then genotype.
mod alleles;
mod assembly;
mod bridge;
mod clip;
mod graph;
mod paths;
mod relocate;
mod runs;
mod signal;
use super::{
    Batch, Worker,
    hybrid::Profile,
    srs::reads::Segment as ShortSegment,
    variant::{Contig, Local, Support, Variant},
};
use crate::{
    alignment::Aligner,
    cli::{Call, Format, Platform},
};
use anyhow::{Context, Result};
use paths::Haplotype;
use rust_htslib::bam;
pub(super) use signal::Segment;
use signal::Signal;
use std::{
    cell::OnceCell,
    io::Write,
    ops::Range,
    sync::Arc,
    time::{Duration, Instant},
};

impl Worker<'_> {
    /// Process one 5 Mb scheduling block. Forced BED targets replace
    /// discovered signals but still use the same alignment and depth filters.
    /// Keep the segment for subsequent Hybrid votes only when needed.
    pub(super) fn call_long(
        &mut self,
        block: Range<usize>,
        batch: &mut Batch,
        regions: &mut usize,
        short: Option<&ShortSegment>,
        bed: Option<&[(usize, usize)]>,
    ) -> Result<Option<Segment>> {
        let cfg = self.sample.cfg;
        let ch = self.chromosome;
        let name = &ch.name;
        let edge = self
            .sample
            .short
            .as_ref()
            .map_or(0, |s| s.stats.analysis_read_length);
        let mut fetch = block.clone();
        if let Some(targets) = bed {
            if targets.is_empty() {
                return Ok(None);
            }
            fetch.start = targets[0].0.saturating_sub(500 + edge);
            fetch.end = (targets.iter().map(|x| x.1).max().unwrap() + 500).min(self.genome.len());
        }
        let begin = Instant::now();
        let input = self.readers.long.as_mut().context("no long reads")?;
        let mut seg = Segment::load(input, ch.tid, fetch, cfg, &self.genome)?;
        if let Some(bed) = bed {
            seg.signals = bed
                .iter()
                .map(|&(start, end)| Signal {
                    start,
                    end,
                    support: 1000,
                    replacement: true,
                })
                .collect();
        }
        let loaded = begin.elapsed();

        let mut caller = RegionCaller {
            name,
            cfg,
            edge,
            block: &block,
            genome: &self.genome,
            polish: self.sample.profile.as_ref().zip(short),
            input,
            aligner: &mut self.aligner,
            index: OnceCell::new(),
            times: Timings::default(),
        };
        for &sig in &seg.signals {
            if sig.end >= block.start && sig.start < block.end {
                caller.process(&seg, sig, batch, regions)?;
            }
        }
        alleles::combine(&mut batch.long);
        if matches!(cfg.platform, Platform::Hifi | Platform::Ont) {
            for v in &mut batch.long {
                let min = cfg.min_sv_len.get();
                // In Hybrid, short reads can independently validate a singleton.
                // Let the joint voter see the original long-read genotype.
                if short.is_none() {
                    bridge::check_singleton(v, &seg, min);
                }
                if cfg.platform == Platform::Ont {
                    bridge::confirm(v, &seg, min);
                }
            }
        }
        let Timings {
            fragments,
            assembly,
            realign,
            peak_assembly,
            peak_start,
            n_assembled,
            n_aligned,
        } = caller.times;
        tracing::info!(
            lo = block.start,
            signals = seg.signals.len(),
            n_assembled,
            n_aligned,
            input_ms = loaded.as_millis(),
            extract_ms = fragments.as_millis(),
            assembly_ms = assembly.as_millis(),
            realign_ms = realign.as_millis(),
            peak_ms = peak_assembly.as_millis(),
            peak_start,
            elapsed_ms = begin.elapsed().as_millis(),
            "long-read stages"
        );
        Ok(short.is_some().then_some(seg))
    }
}

#[derive(Default)]
struct Timings {
    fragments: Duration,
    assembly: Duration,
    realign: Duration,
    peak_assembly: Duration,
    peak_start: Option<usize>,
    n_assembled: usize,
    n_aligned: usize,
}

/// A single block borrows the worker's input cursor and alignment scratch.
/// The remote index is built once, only for clip-dominated contigs.
struct RegionCaller<'a> {
    name: &'a str,
    cfg: &'a Call,
    genome: &'a [u8],
    block: &'a Range<usize>,
    edge: usize,
    polish: Option<(&'a Profile, &'a ShortSegment)>,
    input: &'a mut bam::IndexedReader,
    aligner: &'a mut Aligner,
    index: OnceCell<relocate::Index>,
    times: Timings,
}

impl RegionCaller<'_> {
    /// Assemble one supported signal interval and realign each selected
    /// haplotype. Carry the opposing path's support into genotype voting
    /// and retain selection order for FORMAT/IF.
    fn process(
        &mut self,
        seg: &Segment,
        sig: Signal,
        batch: &mut Batch,
        regions: &mut usize,
    ) -> Result<()> {
        let (cfg, name, edge) = (self.cfg, self.name, self.edge);
        // Read one more than the depth-scaled cap to detect overflow.
        // Reject the whole region on overflow.
        let limit = ((seg.depth * 5.) as usize).clamp(100, 1000);
        let pure = cfg.format == Format::PureStr;
        let failed = |batch: &mut Batch, reason: &str| -> Result<()> {
            if pure {
                writeln!(
                    batch.pure,
                    "REF_REGION={name}:{}-{}\tSTAT={reason}",
                    sig.start, sig.end
                )?;
            }
            Ok(())
        };
        if sig.support < (seg.depth * 0.1) as usize {
            return failed(batch, "NO_ENOUGH_READ_SUPPORT");
        }
        let window = sig.start.saturating_sub(500 + edge)
            ..(sig.end + 500 + usize::from(sig.end - sig.start + edge >= 10_000))
                .min(self.genome.len());
        let timer = Instant::now();
        let reads = if cfg.platform == Platform::Assembly {
            seg.scaffold(&window, self.input)?
        } else {
            seg.local_fragments(&window, limit)
        };
        self.times.fragments += timer.elapsed();
        tracing::debug!(
            start = sig.start,
            end = sig.end,
            support = sig.support,
            reads = reads.len(),
            replacement = sig.replacement,
            "long-read assembly"
        );
        if reads.is_empty() || reads.len() > limit {
            return failed(batch, "ASSEMBLY_FAIL");
        }
        // The reference region is inclusive in the C caller. Its read
        // extraction loop, by contrast, stops before the right endpoint.
        let reference_end = (window.end + 1).min(self.genome.len());
        let timer = Instant::now();
        let reference = &self.genome[window.start..reference_end];
        let paths = assembly::assemble(&reads, reference, cfg.platform);
        let elapsed = timer.elapsed();
        self.times.n_assembled += 1;
        self.times.assembly += elapsed;
        if elapsed > self.times.peak_assembly {
            self.times.peak_assembly = elapsed;
            self.times.peak_start = Some(sig.start);
        }
        if paths.is_empty() {
            return failed(batch, "ASSEMBLY_FAIL");
        }
        // Allocate the region ID before testing per-path support.
        // The phased FORMAT/IF values depend on this ordering.
        *regions += 1;
        let ploidy = paths.len();
        let valid = paths.iter().filter(|h| h.support != 0).count();
        if valid == 0 {
            return failed(batch, "NO_CONTIG_SELECTED");
        }
        // Selection returns at most two paths. Retain both positions,
        // including a zero-support path, for the original haplotype IDs.
        debug_assert!(ploidy <= 2);
        let counts = [paths[0].support, paths.get(1).map_or(0, |p| p.support)];
        let mut ci = 0;
        for (hap, h) in paths.into_iter().enumerate() {
            if h.support == 0 {
                continue;
            }
            let counts = Support {
                reference: counts[hap ^ 1],
                alternate: h.support,
                unknown: 0,
            };
            if pure {
                write_pure(&mut batch.pure, name, &window, ci, valid, counts, &h)?;
                ci += 1;
                continue;
            }

            let local = Local {
                region: *regions,
                hap,
                ploidy,
                index: 0,
                count: 0,
            };
            let range = window.start..reference_end;
            self.realign(sig, range, h, counts, local, &mut batch.long)?;
        }
        Ok(())
    }

    /// Realign one supported haplotype. For a split reference, reject
    /// paths without an anchored deletion spanning the omitted interval.
    fn realign(
        &mut self,
        sig: Signal,
        range: Range<usize>,
        h: Haplotype,
        counts: Support,
        local: Local,
        calls: &mut Vec<Variant>,
    ) -> Result<()> {
        let (hap, name, edge, cfg) = (local.hap, self.name, self.edge, self.cfg);
        let timer = Instant::now();
        let target = if relocate::needs_remote(&h) {
            let index = self
                .index
                .get_or_init(|| relocate::Index::build(self.genome, self.block));
            let Some(remote) = index.locate(&h, range, self.genome.len()) else {
                tracing::debug!(
                    start = sig.start,
                    hap,
                    "clip-dominated contig has no supported reference interval"
                );
                return Ok(());
            };
            tracing::debug!(start = sig.start, hap, ?remote, "long-range contig target");
            remote
        } else {
            relocate::Target::one(range)
        };
        let target_bases = target.bases(self.genome);
        let reference = target_bases.as_ref();
        let mut bases = h.bases;
        // Only noisy paths need a second copy. Upstream masks bin_contig
        // for alignment and INFO/CONTIG but emits alleles from strContig.
        let mut literal = (!h.masked.is_empty()).then(|| bases.clone());
        for r in h.masked {
            bases[r].fill(b'N');
        }
        if let Some((profile, seg)) = self.polish {
            profile.polish(
                &mut bases,
                literal.as_mut(),
                seg,
                sig.start.saturating_sub(edge + 300)..sig.end + 300,
            );
        }
        let mut path = self
            .aligner
            .contig_path(&bases, reference, cfg.preset)
            .with_context(|| {
                format!(
                    "realign contig {name}:{}-{} haplotype {hap} ({} x {})",
                    sig.start,
                    sig.end,
                    bases.len(),
                    reference.len()
                )
            })?;
        self.times.realign += timer.elapsed();
        self.times.n_aligned += 1;
        let shift = path.adjust(15);
        if !target.expand_path(&mut path, shift) {
            tracing::debug!(
                start = sig.start,
                hap,
                "no deletion anchored across split reference"
            );
            return Ok(());
        }
        tracing::trace!(hap,?counts,bases=bases.len(),target=reference.len(),shift,%path,"contig alignment");
        let contig = Arc::new(Contig {
            start: target.span.start + shift,
            bases,
            path,
        });

        calls.extend(alleles::extract(
            self.genome,
            alleles::Query {
                alignment: &contig,
                literal: literal.as_deref().unwrap_or(&contig.bases),
            },
            counts,
            local,
            cfg,
            sig,
            target.span.end - 1,
        ));
        Ok(())
    }
}
fn write_pure(
    out: &mut Vec<u8>,
    name: &str,
    window: &Range<usize>,
    ci: usize,
    total: usize,
    counts: Support,
    h: &Haplotype,
) -> Result<()> {
    let gt = counts.long_genotype();
    let (q, gq) = counts.quality(gt, true);
    write!(
        out,
        "REF_REGION={name}:{}-{}\tSTAT=PASS\tGT:QU:GQ:GI:CI:CN={}:{q}:{gq}:{}:{ci}:{total}\tSUP_R:UNSUP_R:FULL_COVER_R:CLIP_AT_LEFT:CLIP_AT_RIGHT:IS_FINAL={}:{}:{}:{}:{}:1\tCONTIG_STR=",
        window.start,
        window.end,
        gt.text(None),
        gt as u8,
        counts.alternate,
        counts.reference,
        h.full,
        h.left,
        h.right
    )?;
    out.extend_from_slice(&h.bases);
    out.push(b'\n');
    Ok(())
}
