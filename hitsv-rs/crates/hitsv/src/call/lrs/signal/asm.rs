//! Assembly mode uses a single scaffold spanning both ends of a window.
//! Supplementary alignments may supply one end each. Endpoints then index
//! the original scaffold in the orientation of the local alignments.
use super::{AlignedRead, Fragment, Segment};
use crate::dna::complement;
use anyhow::Result;
use rust_htslib::bam::{self, Read, record::Cigar};
use std::{collections::BTreeMap, ops::Range};

impl AlignedRead {
    fn hard_left(&self) -> usize {
        if let Some(Cigar::HardClip(n)) = self.cigar.iter().next() {
            n as usize
        } else {
            0
        }
    }
    fn query_at(&self, pos: usize) -> Option<usize> {
        if pos < self.start || pos >= self.end {
            return None;
        }
        let (mut q, mut t) = (0, self.start);
        for op in self.cigar.iter() {
            let n = op.len() as usize;
            match op {
                Cigar::Equal(_) | Cigar::Match(_) | Cigar::Diff(_) => {
                    if pos < t + n {
                        return Some(q + (pos - t));
                    }
                    q += n;
                    t += n;
                }
                Cigar::Del(_) | Cigar::RefSkip(_) => {
                    if pos < t + n {
                        return Some(q);
                    }
                    t += n;
                }
                Cigar::Ins(_) | Cigar::SoftClip(_) | Cigar::HardClip(_) => q += n,
                Cigar::Pad(_) => {}
            }
        }
        None
    }
}

impl Segment {
    /// Join compatible segments by query name, strand and projected read
    /// coordinates. Extract from a record that actually contains the span.
    /// Hard-clipped bases may be recovered from a second alignment.
    pub fn scaffold(
        &self,
        window: &Range<usize>,
        input: &mut bam::IndexedReader,
    ) -> Result<Vec<Fragment>> {
        let mut groups: BTreeMap<&[u8], Vec<&AlignedRead>> = BTreeMap::new();
        for r in &self.reads {
            if r.start >= window.end {
                break;
            }
            if r.end > window.start
                && let Some(id) = r.split_name.as_deref()
            {
                groups.entry(id).or_default().push(r);
            }
        }
        let mut best = None;
        let mut best_span = 0;
        for (name, reads) in groups {
            for &l in &reads {
                let Some(start) = l.query_at(window.start) else {
                    continue;
                };
                for &r in &reads {
                    let Some(last) = r.query_at(window.end - 1) else {
                        continue;
                    };
                    let end = last + 1;
                    if l.reverse != r.reverse
                        || end <= start
                        || end - start > 3_000_000
                        || r.end - l.start <= best_span
                    {
                        continue;
                    }
                    let mut seq = None;
                    for &source in &reads {
                        if source.reverse == l.reverse && start >= source.hard_left() {
                            let offset = source.hard_left();
                            if end - offset <= source.seq.len() {
                                let mut bases = Vec::with_capacity(end - start);
                                source.seq.append(start - offset..end - offset, &mut bases);
                                seq = Some(bases);
                                break;
                            }
                        }
                    }
                    if seq.is_none() {
                        // If the local records are hard clipped, the primary
                        // alignment can be outside the segment or on another contig.
                        for &(ref chr, pos) in &l.other_mappings {
                            let Some(tid) = input.header().tid(chr) else {
                                continue;
                            };
                            input.fetch((tid, pos, pos + 1))?;
                            let mut rec = bam::Record::new();
                            while let Some(next) = input.read(&mut rec) {
                                next?;
                                if rec.qname() != name
                                    || rec.is_secondary()
                                    || rec.is_supplementary()
                                    || rec.seq_len() < end
                                {
                                    continue;
                                }
                                // The primary scaffold may be millions of bases long. Decode only the requested interval.
                                let bases = rec.seq();
                                seq = Some(if rec.is_reverse() == l.reverse {
                                    (start..end).map(|i| bases[i]).collect()
                                } else {
                                    (start..end)
                                        .map(|i| complement(bases[bases.len() - 1 - i]))
                                        .collect()
                                });
                                break;
                            }
                            if seq.is_some() {
                                break;
                            }
                        }
                    }
                    if let Some(seq) = seq {
                        best_span = r.end - l.start;
                        best = Some(Fragment {
                            mapq: 60,
                            seq,
                            full_left: true,
                            full_right: true,
                            clip_left: 0,
                            clip_right: 0,
                        });
                    }
                }
            }
        }
        Ok(best.into_iter().collect())
    }
}
