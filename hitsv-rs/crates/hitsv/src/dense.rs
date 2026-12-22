//! Shared long-read mismatch windows for discovery and genomic context.
//! For detection the full pair of endpoints is a candidate. For the
//! density tracks each candidate contributes once, at its midpoint.

const WIDTH: usize = 200;
const EVENTS: usize = 11;
const BASES: usize = 36;

/// A signal fires at 11 events or 36 affected bases in an inclusive
/// 200 bp span, then consumes those events. The eleventh event always
/// triggers a reset. At most ten events survive between calls.
#[derive(Default)]
pub(crate) struct DenseWindow {
    ring: [(usize, usize); EVENTS],
    head: usize,
    len: usize,
    bases: usize,
}

impl DenseWindow {
    /// Every read starts a new, independent coordinate stream.
    pub fn reset(&mut self) {
        self.head = 0;
        self.len = 0;
        self.bases = 0;
    }

    /// Positions are in ascending reference order. Multiple edits can have
    /// the same start. Return the inclusive extent, even for a single gap.
    #[inline]
    pub fn push(&mut self, pos: usize, weight: usize) -> Option<(usize, usize)> {
        while self.len > 0 && pos - self.ring[self.head].0 > WIDTH {
            self.bases -= self.ring[self.head].1;
            self.head = (self.head + 1) % EVENTS;
            self.len -= 1;
        }
        self.ring[(self.head + self.len) % EVENTS] = (pos, weight);
        self.len += 1;
        self.bases += weight;
        if self.len < EVENTS && self.bases < BASES {
            return None;
        }
        let first = self.ring[self.head].0;
        self.reset();
        Some((first, pos))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::VecDeque;

    #[test]
    fn thresholds_and_read_boundaries_are_inclusive() {
        let mut w = DenseWindow::default();
        assert_eq!(w.push(1, 17), None);
        assert_eq!(w.push(201, 18), None);
        assert_eq!(w.push(201, 1), Some((1, 201)));
        assert_eq!(w.push(201, 35), None);
        w.reset();
        for p in 0..10 {
            assert_eq!(w.push(p, 1), None);
        }
        assert_eq!(w.push(200, 1), Some((0, 200)));
        assert_eq!(w.push(201, 36), Some((201, 201)));
    }

    #[test]
    fn circular_window_matches_a_rescanned_queue() {
        let mut rng = crate::dna::Generator(30091);
        let mut actual = DenseWindow::default();
        let mut expected = VecDeque::new();
        for period in [1, 2, 15, 41, 54, 120, 201, 300] {
            let mut pos = 0usize;
            actual.reset();
            expected.clear();
            for i in 0..12500 {
                pos += (rng.advance() as usize >> 8) % period;
                let weight = if i % 9 == 0 {
                    1 + (rng.advance() as usize >> 8) % 38
                } else {
                    1
                };
                expected.push_back((pos, weight));
                while pos - expected[0].0 > 200 {
                    expected.pop_front();
                }
                let output =
                    if expected.len() > 10 || expected.iter().map(|x| x.1).sum::<usize>() > 35 {
                        let point = expected[0].0;
                        expected.clear();
                        Some((point, pos))
                    } else {
                        None
                    };
                assert_eq!(actual.push(pos, weight), output);
            }
        }
    }
}
