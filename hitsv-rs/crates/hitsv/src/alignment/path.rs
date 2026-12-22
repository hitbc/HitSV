//! CIGAR operations in the contig (query) and local reference (target) frames.
use anyhow::{Result, bail, ensure};
use std::fmt;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Op {
    Match,
    Diff,
    Ins,
    Del,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Run {
    pub op: Op,
    pub len: usize,
}

impl Run {
    pub fn query(self) -> usize {
        if self.op == Op::Del { 0 } else { self.len }
    }
    pub fn target(self) -> usize {
        if self.op == Op::Ins { 0 } else { self.len }
    }
    pub fn paired(self) -> bool {
        matches!(self.op, Op::Match | Op::Diff)
    }
}

#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct Path(pub Vec<Run>);

impl Path {
    /// In the VCF and the analysis commands HitSV prints '=' as 'M'.
    /// HitSV considers encoded N/N equal for CIGAR presentation only.
    pub(super) fn from_eqx(words: &[u32], q: &[u8], t: &[u8]) -> Result<Self> {
        let (mut i, mut j) = (0, 0);
        let mut path = Self(Vec::with_capacity(words.len()));
        for &word in words {
            let n = (word >> 4) as usize;
            match word & 15 {
                1 => {
                    path.push(Op::Ins, n);
                    i += n;
                }
                2 => {
                    path.push(Op::Del, n);
                    j += n;
                }
                7 => {
                    path.push(Op::Match, n);
                    i += n;
                    j += n;
                }
                8 => {
                    for _ in 0..n {
                        path.push(if q[i] == t[j] { Op::Match } else { Op::Diff }, 1);
                        i += 1;
                        j += 1;
                    }
                }
                _ => bail!("unexpected Extd2 EQX operation {}", word & 15),
            }
        }
        Ok(path)
    }

    pub fn push(&mut self, op: Op, len: usize) {
        if len == 0 {
            return;
        }
        if let Some(last) = self.0.last_mut()
            && last.op == op
        {
            last.len += len;
        } else {
            self.0.push(Run { op, len });
        }
    }

    pub fn consumed(&self) -> (usize, usize) {
        self.0
            .iter()
            .fold((0, 0), |(q, t), r| (q + r.query(), t + r.target()))
    }

    /// Remove the two identical synthetic flanks only if both are aligned.
    pub(super) fn unpad(&mut self, shift: usize) -> Result<()> {
        if shift == 0 {
            return Ok(());
        }
        for index in [0, self.0.len().saturating_sub(1)] {
            let Some(end) = self.0.get_mut(index) else {
                bail!("empty padded alignment")
            };
            ensure!(
                end.op == Op::Match && end.len >= shift,
                "unaligned contig flank ({shift} bases)"
            );
            end.len -= shift;
        }
        self.0.retain(|r| r.len > 0);
        Ok(())
    }

    /// HitSV cigar_adjust: move bases outside the first and last stable
    /// stretches into terminal insertions and return the reference shift.
    pub fn adjust(&mut self, threshold: usize) -> usize {
        let Some(left) = self.0.iter().position(|r| r.paired() && r.len > threshold) else {
            return 0;
        };
        let mut paired = 0;
        let right = self
            .0
            .iter()
            .rposition(|r| {
                if r.paired() {
                    paired += r.len
                }
                paired > threshold
            })
            .expect("first stable run exists");
        let shift = self.0[..left].iter().map(|r| r.target()).sum();
        let leading = self.0[..left].iter().map(|r| r.query()).sum();
        let trailing = self.0[right + 1..].iter().map(|r| r.query()).sum();
        self.0.truncate(right + 1);
        if left > 0 {
            self.0.drain(..left);
            if leading > 0 {
                self.0.insert(
                    0,
                    Run {
                        op: Op::Ins,
                        len: leading,
                    },
                );
            }
        }
        self.push(Op::Ins, trailing);
        shift
    }
}

impl fmt::Display for Path {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.0.is_empty() {
            return f.write_str("0M");
        }
        for r in &self.0 {
            let op = match r.op {
                Op::Match => 'M',
                Op::Diff => 'X',
                Op::Ins => 'I',
                Op::Del => 'D',
            };
            write!(f, "{}{op}", r.len)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn adjustment_preserves_query_and_shifts_target() {
        let mut path = Path::default();
        for (op, len) in [
            (Op::Ins, 5),
            (Op::Diff, 3),
            (Op::Del, 2),
            (Op::Match, 17),
            (Op::Ins, 5),
            (Op::Match, 20),
            (Op::Del, 4),
            (Op::Match, 2),
        ] {
            path.push(op, len);
        }
        let before = path.consumed();
        assert_eq!(path.adjust(15), 5);
        assert_eq!(path.to_string(), "8I17M5I20M2I");
        assert_eq!(before.0, path.consumed().0);
    }
}
