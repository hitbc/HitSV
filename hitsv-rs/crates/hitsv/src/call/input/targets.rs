//! BAM target IDs are local to one header. A Hybrid chromosome is fetched
//! by the same numeric ID from both inputs. Its remote mate can refer to
//! an alternate scaffold found only in the short-read file.
use super::{Chromosome, Readers, Reference, dictionary};
use anyhow::{Result, ensure};
use std::{collections::HashMap, ops::Range};

pub(crate) struct Targets {
    reference: Reference,
    /// Primary alignment order, followed by any short-only contigs. This
    /// order belongs to the VCF and never changes which jobs are scheduled.
    pub dictionary: Vec<(String, usize)>,
    short_ids: Option<Vec<usize>>,
}

/// Reconcile SRS IDs for donor assembly and breakends. Identical headers
/// need no translation. No genomic sequence is copied.
fn short_map(
    primary: &mut Vec<(String, usize)>,
    short: &[(String, usize)],
    jobs: &[Chromosome],
) -> Result<Option<Vec<usize>>> {
    if primary == short {
        return Ok(None);
    }
    for job in jobs {
        let i = job.tid as usize;
        ensure!(
            short.get(i) == primary.get(i),
            "SRS and LRS alignment dictionaries disagree at ID {i} ({})",
            job.name
        );
    }
    let original = primary.len();
    let mut names: HashMap<_, _> = primary
        .iter()
        .enumerate()
        .map(|(i, (name, _))| (name.clone(), i))
        .collect();
    let mut ids = Vec::with_capacity(short.len());
    for (name, len) in short {
        let id = *names.entry(name.clone()).or_insert_with(|| {
            primary.push((name.clone(), *len));
            primary.len() - 1
        });
        ensure!(
            primary[id].1 == *len,
            "SRS and LRS lengths disagree for {name} ({} vs {})",
            len,
            primary[id].1
        );
        ids.push(id);
    }
    tracing::debug!(
        appended = primary.len() - original,
        "mapped short-read target IDs by name"
    );
    Ok(Some(ids))
}

impl Targets {
    pub(super) fn new(
        reference: Reference,
        mut dictionary_main: Vec<(String, usize)>,
        readers: &Readers,
        jobs: &[Chromosome],
    ) -> Result<Self> {
        let short = match (&readers.long, &readers.short) {
            (Some(_), Some(bam)) => Some(dictionary(bam)?),
            _ => None,
        };
        // TL coordinates are swapped but still refer to the original SRS
        // numeric IDs on both ends. Check even when no anchor is discovered.
        if let Some(tl) = &readers.trans {
            let expected = short.as_ref().unwrap_or(&dictionary_main);
            let actual = dictionary(tl)?;
            ensure!(
                actual.len() == expected.len(),
                "-L (--distant-pairs, --TL_BAM) target count differs from -n ({} vs {})",
                actual.len(),
                expected.len()
            );
            for (id, (a, b)) in actual.iter().zip(expected).enumerate() {
                ensure!(
                    a == b,
                    "-L (--distant-pairs, --TL_BAM) and -n dictionaries disagree at ID {id} ({a:?} vs {b:?})"
                );
            }
        }
        let short_ids = match short {
            Some(entries) => short_map(&mut dictionary_main, &entries, jobs)?,
            None => None,
        };
        Ok(Self {
            reference,
            dictionary: dictionary_main,
            short_ids,
        })
    }

    pub fn short_target(&self, tid: u32) -> Option<(&str, usize)> {
        let i = tid as usize;
        let index = match &self.short_ids {
            Some(ids) => *ids.get(i)?,
            None => i,
        };
        self.dictionary
            .get(index)
            .map(|(name, n)| (name.as_str(), *n))
    }

    pub fn len_of(&self, name: &str) -> Result<usize> {
        self.reference.len_of(name)
    }

    /// Return upper-case sequence in 0-based, half-open reference coordinates.
    pub fn fetch(&self, name: &str, range: Range<usize>) -> Result<Vec<u8>> {
        let mut seq = self.reference.fetch(name, range)?;
        seq.make_ascii_uppercase();
        Ok(seq)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn entries(names: &[&str]) -> Vec<(String, usize)> {
        names.iter().map(|s| (s.to_string(), 1000)).collect()
    }
    fn job(tid: u32) -> Chromosome {
        Chromosome {
            tid,
            reference_id: tid as usize,
            name: "a".into(),
            range: 0..100,
        }
    }

    #[test]
    fn hybrid_maps_remote_mates_beyond_the_shared_prefix() -> Result<()> {
        let mut primary = entries(&["a", "b", "EBV"]);
        let short = entries(&["a", "b", "alt1", "EBV", "alt2"]);
        let ids = short_map(&mut primary, &short, &[job(0), job(1)])?.unwrap();
        assert_eq!(ids, [0, 1, 3, 2, 4]);
        assert_eq!(primary, entries(&["a", "b", "EBV", "alt1", "alt2"]));
        assert_eq!(
            short_map(&mut primary, &short[..2], &[job(0)])?.unwrap(),
            [0, 1]
        );
        let same = primary.clone();
        assert!(short_map(&mut primary, &same, &[job(0)])?.is_none());
        Ok(())
    }

    #[test]
    fn reject_disagreement_on_selected_ids_or_remote_sequence_lengths() {
        let mut primary = entries(&["a", "b", "c"]);
        let mut short = entries(&["a", "c", "b"]);
        assert!(short_map(&mut primary, &short, &[job(1)]).is_err());
        assert!(short_map(&mut primary, &short[..1], &[job(1)]).is_err());
        short[1].1 += 1;
        assert!(short_map(&mut primary, &short, &[job(0)]).is_err());
    }
}
