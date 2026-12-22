//! Keep the historical window lattice even when the contig list skips rows.
//! Counters and annotations are only allocated for touched pages.
use crate::reference::Reference;
use anyhow::{Context, Result, ensure};
use std::{ops::Range, path::Path};

#[derive(Clone, Copy)]
pub(super) struct Layout {
    pub width: usize,
    pub step: usize,
}
impl Layout {
    pub fn blocks(self, pos: usize, n: usize) -> Range<usize> {
        let start = pos.saturating_sub(self.width - 1).div_ceil(self.step);
        start.min(n)..(pos / self.step).saturating_add(1).min(n)
    }

    /// Keep one slot per FASTA ID. Even an excluded contig contributes to the
    /// serial number of later windows, so filtering never renumbers a row.
    pub fn allocate<T>(
        self,
        genome: &Reference,
        list: Option<&Path>,
    ) -> Result<Vec<Option<Rows<T>>>> {
        let mask = genome.selection(list)?;
        let mut tables = Vec::with_capacity(genome.sequences().len());
        let mut first_id = 0usize;
        let mut selected = 0;
        let mut windows = 0usize;
        for (tid, (_, length)) in genome.sequences().enumerate() {
            // Include a window starting exactly at the end, as in HitSV.
            let len = (length / self.step)
                .checked_add(1)
                .context("too many windows")?;
            let table = if mask.as_ref().is_none_or(|m| m[tid]) {
                length
                    .checked_add(self.width)
                    .context("window end overflow")?;
                selected += 1;
                windows = windows
                    .checked_add(len)
                    .context("too many selected windows")?;
                Some(Rows {
                    first_id,
                    len,
                    pages: Vec::new(),
                })
            } else {
                None
            };
            tables.push(table);
            first_id = first_id.checked_add(len).context("window ID overflow")?;
        }
        tracing::info!(
            selected,
            total = tables.len(),
            windows,
            "planned FASTA windows"
        );
        Ok(tables)
    }
}

// One page of four u32 signal counters occupies 16 KiB. The last page
// is sized to the remaining rows, including on very short scaffolds.
const PAGE: usize = 1024;

pub(super) struct Rows<T> {
    pub first_id: usize,
    pub len: usize,
    pages: Vec<Option<Box<[T]>>>,
}

impl<T: Copy + Default> Rows<T> {
    pub fn row_mut(&mut self, i: usize) -> Result<&mut T> {
        ensure!(i < self.len, "window index {i} out of bounds");
        let p = i / PAGE;
        if self.pages.is_empty() {
            let size = self.len.div_ceil(PAGE);
            self.pages.try_reserve_exact(size)?;
            self.pages.resize_with(size, || None);
        }
        let slot = &mut self.pages[p];
        let page = match slot {
            Some(page) => page,
            None => {
                let size = (self.len - p * PAGE).min(PAGE);
                let mut page = Vec::new();
                page.try_reserve_exact(size)?;
                page.resize(size, T::default());
                slot.insert(page.into_boxed_slice())
            }
        };
        Ok(&mut page[i % PAGE])
    }

    /// Missing pages still produce every zero/blank row in reference order.
    pub fn iter(&self) -> impl Iterator<Item = T> + '_ {
        (0..self.len).map(|i| {
            self.pages
                .get(i / PAGE)
                .and_then(Option::as_ref)
                .map_or_else(T::default, |page| page[i % PAGE])
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_pages_are_implicit_and_partial_pages_are_bounded() -> Result<()> {
        let mut rows = Rows::<u32> {
            first_id: 5,
            len: PAGE * 3 + 1,
            pages: Vec::new(),
        };
        assert_eq!(rows.iter().sum::<u32>(), 0);
        assert!(rows.pages.is_empty());
        *rows.row_mut(PAGE - 1)? = 7;
        *rows.row_mut(PAGE)? = 8;
        *rows.row_mut(PAGE * 3)? = 9;
        assert_eq!(rows.iter().sum::<u32>(), 24);
        assert!(rows.pages[2].is_none());
        assert_eq!(rows.pages[3].as_ref().unwrap().len(), 1);
        assert!(rows.row_mut(rows.len).is_err());
        Ok(())
    }
}
