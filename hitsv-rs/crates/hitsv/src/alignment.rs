//! Strict Extd2 alignment. All callers pass oriented ASCII, query first.
mod oversize;
mod path;
mod read_cache;
use crate::dna::Generator;
use anyhow::{Context, Result, ensure};
pub use path::{Op, Path, Run};
use std::str::FromStr;
use std::sync::OnceLock;
use sw_lib::{
    Backend, NT4, Output, Profile, ResourceLimits, ScoredOptions, ScoredResult, Scoring,
    StopReason, Workspace,
};

pub const DEFAULT_BUDGET: usize = 64 << 20;
/// Preserve scaffold breakpoints and anchor choices, including synthetic
/// flanks. This HitSV routing threshold does not limit banded alignments.
pub(crate) const SCAFFOLD_AXIS: usize = 50_000;
/// Strict half-band for read voting. Score bounds must use this same radius.
pub(crate) const READ_RADIUS: usize = 30;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Preset {
    Asm5,
    Asm10,
    Asm20,
    M2,
    Joint,
    Genotype,
}

impl FromStr for Preset {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, String> {
        match s.to_ascii_lowercase().as_str() {
            "asm5" => Ok(Self::Asm5),
            "asm10" => Ok(Self::Asm10),
            "asm20" => Ok(Self::Asm20),
            "m2" => Ok(Self::M2),
            _ => Err(format!(
                "unsupported contig preset '{s}' (expected asm5, asm10, asm20 or m2)"
            )),
        }
    }
}

impl Preset {
    /// Extd2 takes reward, mismatch cost, and two (open, extend) pairs.
    /// The genotype values come from NovaSVRst.hpp's read aligner.
    pub fn scoring(self) -> Scoring {
        match self {
            Self::Asm5 => Profile::Asm5.into(),
            Self::Asm10 => Profile::Asm10.into(),
            Self::Asm20 => Profile::Asm20.into(),
            Self::M2 => Scoring::try_new(1, 15, 18, 3, 65, 1).expect("m2 scoring"),
            Self::Joint => Scoring::try_new(1, 4, 18, 3, 65, 1).expect("joint scoring"),
            Self::Genotype => Scoring::try_new(2, 6, 24, 2, 32, 1).expect("genotyping scoring"),
        }
    }
}

/// Keep the sw_lib tie and ambiguity policies identical for voting, contigs
/// and the independent C regression harness.
pub fn options(scoring: Scoring, radius: usize, zdrop: u16, output: Output) -> ScoredOptions {
    extd2_options(scoring, Some(radius), Some(zdrop), output)
}

fn extd2_options(
    scoring: Scoring,
    radius: Option<usize>,
    zdrop: Option<u16>,
    output: Output,
) -> ScoredOptions {
    ScoredOptions {
        scoring,
        radius,
        zdrop,
        output,
    }
}

/// Optional differential-validation hook. Arguments are NT4 query, NT4 target,
/// and the unclamped query-end score. The production caller never installs it.
pub type ScoreAudit = fn(&[u8], &[u8], Option<i32>) -> Result<i32>;

/// Workers own their buffers. Only immutable synthetic flanks are shared.
pub struct Aligner {
    cpu: Backend,
    work: Workspace,
    pub(crate) audit: Option<ScoreAudit>,
    budget: usize,
    query: Vec<u8>,
    target: Vec<u8>,
    scores: read_cache::Scores,
}

#[derive(Debug)]
pub struct Alignment {
    pub path: Path,
    pub stop: StopReason,
    pub score: i32,
}

impl Aligner {
    /// Select a SIMD backend once per worker and lazily grow the encoding,
    /// traceback and score-cache storage as real alignments arrive.
    pub fn new(budget: usize) -> Result<Self> {
        Ok(Self {
            cpu: Backend::detect()?,
            audit: None,
            work: Workspace::default(),
            budget,
            query: vec![],
            target: vec![],
            scores: read_cache::Scores::default(),
        })
    }

    fn prepare(&mut self, q: &[u8], t: &[u8], pad: usize) -> Result<()> {
        ensure!(
            !q.is_empty() && !t.is_empty(),
            "empty alignment input ({} x {})",
            q.len(),
            t.len()
        );
        fill(&mut self.query, q, pad);
        fill(&mut self.target, t, pad);
        Ok(())
    }

    fn run(&mut self, opts: ScoredOptions) -> Result<ScoredResult> {
        let (q, t) = (&self.query, &self.target);
        let (n, m) = (q.len(), t.len());
        // Apply the active-workspace budget to votes, custom scores and
        // paths. sw_lib plans once and selects direct or exact checkpoint
        // traceback. A budget failure must never narrow the band or alter GT.
        self.work
            .run_with_limits(q, t, self.cpu, opts, ResourceLimits::new(self.budget))
            .with_context(|| {
                format!(
                    "Extd2 alignment of {n} x {m} bp with {} bytes of workspace",
                    self.budget
                )
            })
    }

    pub(crate) fn score_reuse(&self) -> (u64, u64) {
        (self.scores.requests, self.scores.hits)
    }

    /// Best target endpoint after consuming the full read. Validation must
    /// still observe every invocation, including identical query/target pairs.
    pub fn read_score(&mut self, q: &[u8], t: &[u8]) -> Result<i32> {
        let slot = if self.audit.is_none() {
            read_cache::Scores::slot(q, t)
        } else {
            None
        };
        if let Some(idx) = slot
            && let Some(score) = self.scores.get(idx, q, t)
        {
            return Ok(score);
        }
        self.prepare(q, t, 0)?;
        let result = self.run(options(
            Preset::Genotype.scoring(),
            READ_RADIUS,
            62, // NovaSVRst.hpp uses the second gap open (32) + 30.
            Output::ScoreOnly,
        ))?;
        if let Some(audit) = self.audit {
            return audit(
                &self.query,
                &self.target,
                result.stats.and_then(|s| s.mqe).map(|p| p.score),
            );
        }
        let score = query_end_score(&result);
        if let Some(idx) = slot {
            self.scores.put(idx, q, t, score);
        }
        Ok(score)
    }

    pub fn force_alignment(&mut self, q: &[u8], t: &[u8]) -> Result<ScoredResult> {
        self.prepare(q, t, 0)?;
        self.run(options(Preset::Genotype.scoring(), 200, 232, Output::Cigar))
    }

    pub fn align(
        &mut self,
        q: &[u8],
        t: &[u8],
        scoring: Scoring,
        radius: usize,
        zdrop: u16,
    ) -> Result<Alignment> {
        self.prepare(q, t, 0)?;
        self.eqx(scoring, radius, zdrop)
    }

    fn eqx(&mut self, s: Scoring, radius: usize, zdrop: u16) -> Result<Alignment> {
        self.eqx_options(options(s, radius, zdrop, Output::Eqx))
    }

    fn eqx_options(&mut self, opts: ScoredOptions) -> Result<Alignment> {
        let r = self.run(opts)?;
        let path = Path::from_eqx(
            r.hit.cigar.as_deref().context("missing Extd2 traceback")?,
            &self.query,
            &self.target,
        )?;
        debug_assert_eq!(path.consumed(), (r.hit.query_end, r.hit.target_end));
        Ok(Alignment {
            path,
            stop: r.stop_reason,
            score: r.hit.score,
        })
    }

    /// Preserve the long-window trigger, missed-tail retry and padding limits
    /// from LRS_contig_realignment. A lost synthetic flank invalidates the path.
    pub fn realign(&mut self, q: &[u8], t: &[u8], preset: Preset) -> Result<Alignment> {
        let (n, m) = (q.len(), t.len());
        let diff = n.abs_diff(m);
        let both_long = n.min(m) > 10_000;
        let s = preset.scoring();
        if !both_long && diff * 2 <= n.min(m) * 3 {
            let a = self.align(q, t, s, 5000, 5000)?;
            let (i, j) = a.path.consumed();
            if i + 500 >= n && j + 500 >= m {
                return Ok(a);
            }
        }
        let pad = padding(n, m);
        self.prepare(q, t, pad)?;
        let mut a = self.eqx(s, 30_000, 30_000)?;
        if pad > 0 {
            ensure!(
                a.stop == StopReason::Completed,
                "padded alignment stopped early ({:?})",
                a.stop
            );
            a.path.unpad(pad)?;
            a.score -= 2 * pad as i32 * s.parameters()[0];
        }
        Ok(a)
    }
}

/// Read-voting score after consuming the full query. A positive local
/// peak before that endpoint cannot stand in for missing mqe evidence.
pub fn query_end_score(r: &ScoredResult) -> i32 {
    r.stats.and_then(|s| s.mqe).map_or(0, |p| p.score.max(0))
}

/// Synthetic bases on each end of each axis. Use the same calculation
/// for admission and alignment so a window at the 50,000-base boundary
/// cannot diverge between these two decisions. Keep integer truncation.
fn padding(query: usize, target: usize) -> usize {
    let mut extra = query.abs_diff(target) * 6 / 5;
    if query.min(target) > 10_000 {
        extra = extra.max(query.max(target) / 5);
    }
    extra.min(20_000) / 2
}

fn fill(dst: &mut Vec<u8>, seq: &[u8], pad: usize) {
    static FLANKS: OnceLock<Vec<u8>> = OnceLock::new();
    let flanks = if pad > 0 {
        FLANKS
            .get_or_init(|| {
                let mut rng = Generator(10086);
                (0..20200).map(|_| (rng.advance() & 3) as u8).collect()
            })
            .as_slice()
    } else {
        &[]
    };
    dst.clear();
    dst.reserve(seq.len() + 2 * pad);
    dst.extend_from_slice(&flanks[..pad]);
    dst.extend(seq.iter().map(|&base| NT4[base as usize]));
    if pad > 0 {
        dst.extend_from_slice(&flanks[10100..10100 + pad]);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strict_and_forced_scoring() -> Result<()> {
        let mut a = Aligner::new(DEFAULT_BUDGET)?;
        assert_eq!(a.read_score(b"ACGTA", b"ACGTCTG")?, 2);
        assert_eq!(a.read_score(b"AAAAA", b"CCCCC")?, 0);
        let forced = a.force_alignment(b"ACGTA", b"ACGTCTG")?;
        assert_eq!(query_end_score(&forced), 2);
        assert_eq!(sw_lib::cigar::text(&forced.hit.cigar.unwrap()), "3M2D2M");
        Ok(())
    }

    #[test]
    fn ambiguous_eqx_and_stop_reason() -> Result<()> {
        let mut a = Aligner::new(DEFAULT_BUDGET)?;
        let p = Preset::Asm5.scoring();
        let r = a.align(b"ACnGT", b"ACNGT", p, 600, 600)?;
        assert_eq!(r.path.to_string(), "5M");
        assert_eq!(r.score, 3);
        assert_eq!(
            a.align(b"ACGT", b"ACGTTTTT", p, 2, 600)?.stop,
            StopReason::BandExhausted
        );
        assert_eq!(
            a.align(b"ACGTA", b"ACGTC", p, 600, 10)?.stop,
            StopReason::ZDrop
        );
        Ok(())
    }

    #[test]
    fn bounded_long_windows() -> Result<()> {
        let seq = vec![b'A'; 25_001];
        let p = Preset::Asm5.scoring();
        let mut a = Aligner::new(DEFAULT_BUDGET)?;
        assert_eq!(a.align(&seq, &seq, p, 3, 62)?.path.to_string(), "25001M");
        assert!(
            Aligner::new(1024)?
                .align(&seq, &seq, p, 30000, 30000)
                .is_err()
        );
        let long = vec![b'A'; 100_000];
        let result = a.align(&long, &long, p, 8, 62)?;
        assert_eq!(result.stop, StopReason::Completed);
        assert_eq!(result.path.to_string(), "100000M");
        let result = a.align(&long, b"T", p, 5, 5)?;
        assert_eq!(result.stop, StopReason::ZDrop);
        let result = a.align(&long, b"T", p, 5, u16::MAX)?;
        assert_eq!(result.stop, StopReason::BandExhausted);
        Ok(())
    }

    #[test]
    fn padding_obeys_long_window_boundary_and_axis_symmetry() {
        for (n, m, expected) in [
            (10_000, 10_000, 0),
            (10_001, 10_001, 1000),
            (2200, 3077, 526),
            (38_643, 42_708, 4270),
            (50_000, 12_500, 10_000),
        ] {
            assert_eq!(padding(n, m), expected);
            assert_eq!(padding(m, n), expected);
        }
    }

    #[test]
    fn padding_is_removed_before_calling() -> Result<()> {
        let mut a = Aligner::new(DEFAULT_BUDGET)?;
        let mut q = b"ACGT".repeat(10);
        q.extend_from_slice(&[b'T'; 80]);
        let t = b"ACGT".repeat(10);
        let r = a.realign(&q, &t, Preset::Asm5)?;
        assert_eq!(r.path.consumed(), (q.len(), t.len()));
        // C oracle gives 87=80I49= including both 48 bp flanks. The terminal T ties.
        assert_eq!(r.path.to_string(), "39M80I1M");
        Ok(())
    }
}
