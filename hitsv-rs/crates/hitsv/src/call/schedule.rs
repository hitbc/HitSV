//! Whole chromosomes run on Rayon. Commit results in dictionary order so
//! thread counts never change record IDs or phasing. The coordinator runs
//! outside the pool and is the only thread allowed to write output.
use super::SEGMENT;
use anyhow::{Context, Result};
use rayon::ThreadPool;
use std::{
    cmp::Reverse,
    collections::BTreeMap,
    sync::{
        atomic::{AtomicBool, Ordering},
        mpsc,
    },
};

/// Bound pending output by two full-sized chromosome jobs per worker.
/// On fragmented references, short scaffolds share that allowance. Charge
/// each at least 1/128 of a segment to bound the channel count as well.
fn charge(bp: usize) -> usize {
    bp.clamp(SEGMENT.div_ceil(128), SEGMENT)
}

fn budget(workers: usize) -> usize {
    workers.saturating_mul(2 * SEGMENT)
}

/// Very short references can collect millions of split hits. Start the
/// busiest ones early if they would otherwise miss the initial queue.
/// No intervals are split and no read is selected by these statistics.
pub(super) fn ahead(
    jobs: &[super::Chromosome],
    workers: usize,
    workload: impl FnOnce() -> Option<Vec<(u64, u64)>>,
) -> Vec<usize> {
    if workers < 2 {
        return vec![];
    }
    let mut room = budget(workers);
    let Some(start) = jobs.iter().position(|job| {
        let cost = charge(job.range.len());
        if cost > room {
            return true;
        }
        room -= cost;
        false
    }) else {
        return vec![];
    };
    if jobs[start..].iter().all(|job| job.range.len() > SEGMENT) {
        return vec![];
    }
    let Some(counts) = workload() else {
        return vec![];
    };
    let mut total = 0u128;
    let mut ranked = Vec::new();
    for (index, job) in jobs.iter().enumerate() {
        let Some(&(length, mapped)) = counts.get(job.tid as usize) else {
            return vec![];
        };
        total += u128::from(mapped);
        if index >= start
            && mapped > 0
            && length <= SEGMENT as u64
            && job.range.start == 0
            && job.range.end as u64 == length
        {
            ranked.push((Reverse(mapped), index));
        }
    }
    // A job costing at least half an average worker's share can dominate
    // the tail. Leave at least half the pool available for normal work.
    ranked.retain(|&(Reverse(n), _)| u128::from(n) * 2 * workers as u128 >= total);
    ranked.sort_unstable();
    ranked
        .into_iter()
        .take(workers / 2)
        .map(|(_, i)| i)
        .collect()
}

pub(super) fn ordered<J: Sync, T: Send>(
    pool: &ThreadPool,
    jobs: &[J],
    first: &[usize],
    span: impl Fn(&J) -> usize,
    work: impl Fn(&J) -> Result<T> + Sync,
    mut output: impl FnMut(&J, T) -> Result<()>,
) -> Result<()> {
    let workers = pool.current_num_threads();
    let budget = budget(workers);
    let cancelled = AtomicBool::new(false);
    let cancelled = &cancelled;
    let work = &work;
    pool.in_place_scope_fifo(|scope| {
        // Only the launch order changes. Charge every pending task,
        // including early results, until the coordinator writes it.
        let first = &first[..first.len().min(workers / 2)];
        let mut next = first
            .iter()
            .copied()
            .chain((0..jobs.len()).filter(|i| !first.contains(i)))
            .map(|i| {
                let cost = if workers == 1 {
                    SEGMENT
                } else {
                    charge(span(&jobs[i]))
                };
                (i, cost)
            })
            .peekable();
        let mut pending = BTreeMap::new();
        let mut remaining = budget;
        for (index, job) in jobs.iter().enumerate() {
            while let Some((i, cost)) = next.next_if(|(_, cost)| *cost <= remaining) {
                let current = &jobs[i];
                let (send, recv) = mpsc::sync_channel(1);
                scope.spawn_fifo(move |_| {
                    // Dropping a receiver on error never strands a worker.
                    if !cancelled.load(Ordering::Relaxed) {
                        let _ = send.send(work(current));
                    }
                });
                pending.insert(i, (cost, recv));
                remaining -= cost;
            }
            let (cost, recv) = pending
                .remove(&index)
                .context("missing ordered chromosome")?;
            let done = recv
                .recv()
                .context("chromosome worker stopped without a result")
                .and_then(|result| output(job, result?));
            if let Err(error) = done {
                cancelled.store(true, Ordering::Relaxed);
                return Err(error);
            }
            remaining += cost;
        }
        Ok(())
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use rayon::ThreadPoolBuilder;
    use std::sync::Barrier;
    use std::sync::atomic::{AtomicUsize, Ordering};

    #[test]
    fn early_work_requires_a_whole_heavy_reference_outside_the_queue() {
        use super::super::Chromosome;
        let mut jobs: Vec<_> = (0..12)
            .map(|i| Chromosome {
                tid: i + 1,
                reference_id: i as usize,
                name: i.to_string(),
                range: 0..SEGMENT,
            })
            .collect();
        let mut counts = vec![(SEGMENT as u64, 10); 13];
        counts[1].1 = 500; // already at the front
        counts[10].1 = 500;
        counts[11].1 = 600;
        counts[12].1 = 600;
        assert_eq!(ahead(&jobs, 4, || Some(counts.clone())), [10, 11]);
        jobs[10].range.start = 1;
        assert_eq!(ahead(&jobs, 4, || Some(counts.clone())), [11, 9]);
        counts.fill((SEGMENT as u64, 10));
        assert!(ahead(&jobs, 4, || Some(counts.clone())).is_empty());
        assert!(ahead(&jobs, 4, || None).is_empty());
        assert!(ahead(&jobs, 1, || unreachable!()).is_empty());
        assert!(ahead(&jobs[..8], 4, || unreachable!()).is_empty());
    }

    #[test]
    fn early_job_can_finish_first_but_is_emitted_once_in_dictionary_order() -> Result<()> {
        let pool = ThreadPoolBuilder::new().num_threads(2).build()?;
        let jobs: Vec<_> = (0..30).collect();
        let (send, recv) = mpsc::channel();
        let recv = std::sync::Mutex::new(recv);
        let mut out = Vec::new();
        let done = AtomicUsize::new(0);
        ordered(
            &pool,
            &jobs,
            &[29],
            |_| SEGMENT,
            |&i| {
                done.fetch_add(1, Ordering::Relaxed);
                if i == 0 {
                    recv.lock()
                        .unwrap()
                        .recv_timeout(std::time::Duration::from_secs(5))?;
                } else if i == 29 {
                    let _ = send.send(());
                }
                Ok(i)
            },
            |_, i| {
                out.push(i);
                Ok(())
            },
        )?;
        assert_eq!(out, jobs);
        assert_eq!(done.load(Ordering::Relaxed), jobs.len());
        Ok(())
    }

    #[test]
    fn output_is_ordered_with_overlapping_tasks() -> Result<()> {
        let pool = ThreadPoolBuilder::new().num_threads(2).build()?;
        let jobs: Vec<_> = (0..13).collect();
        let count = AtomicUsize::new(0);
        let start = Barrier::new(2);
        let mut seen = vec![];
        ordered(
            &pool,
            &jobs,
            &[],
            |_| SEGMENT,
            |&i| {
                if count.fetch_add(1, Ordering::SeqCst) < 2 {
                    start.wait();
                }
                Ok(i * i)
            },
            |&i, n| {
                seen.push((i, n));
                Ok(())
            },
        )?;
        assert_eq!(seen, jobs.iter().map(|i| (*i, i * i)).collect::<Vec<_>>());
        Ok(())
    }

    #[test]
    fn small_scaffolds_allow_lookahead_to_the_next_chromosome() -> Result<()> {
        let pool = ThreadPoolBuilder::new().num_threads(2).build()?;
        let mut jobs = vec![SEGMENT];
        jobs.extend(1..=64);
        jobs.push(SEGMENT + 1);
        let (send, recv) = mpsc::channel();
        let recv = std::sync::Mutex::new(recv);
        let mut out = vec![];
        ordered(
            &pool,
            &jobs,
            &[],
            |&n| n,
            |&n| {
                // A fixed four-entry queue would stall forever at the first
                // chromosome. Use a timeout so this test fails without hanging.
                if n == SEGMENT {
                    recv.lock()
                        .unwrap()
                        .recv_timeout(std::time::Duration::from_secs(5))?;
                } else if n == SEGMENT + 1 {
                    let _ = send.send(());
                }
                Ok(n)
            },
            |_, n| {
                out.push(n);
                Ok(())
            },
        )?;
        assert_eq!(jobs, out);
        assert_eq!(charge(0), SEGMENT.div_ceil(128));
        assert_eq!(charge(usize::MAX), SEGMENT);
        Ok(())
    }

    #[test]
    fn single_worker_and_error_do_not_deadlock() -> Result<()> {
        let pool = ThreadPoolBuilder::new().num_threads(1).build()?;
        let mut output = vec![];
        let result = ordered(
            &pool,
            &[1, 2, 3, 4, 5],
            &[],
            |_| SEGMENT,
            |&i| {
                anyhow::ensure!(i != 3, "bad chromosome");
                Ok(i)
            },
            |_, n| {
                output.push(n);
                Ok(())
            },
        );
        assert_eq!(result.unwrap_err().to_string(), "bad chromosome");
        assert_eq!(output, [1, 2]);
        let result = ordered(
            &pool,
            &[1, 2, 3],
            &[],
            |_| SEGMENT,
            |&i| Ok(i),
            |_, _| anyhow::bail!("write error"),
        );
        assert_eq!(result.unwrap_err().to_string(), "write error");
        Ok(())
    }
}
