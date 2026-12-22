//! Coordinate-sorted read metadata. Stable numeric IDs link signals to reads.
//! A page grows to a fixed size, so a depth spike never reallocates every
//! record in a segment. Only the small directory of pages can move.
use super::ReadInfo;
use std::ops::{Index, Range};

const PAGE_SIZE: usize = 4096;

#[derive(Default)]
struct Page {
    records: Vec<ReadInfo>,
    /// Largest exclusive alignment end up to and including this page.
    prefix_end: usize,
    /// Local bounds for queries crossing long deletions or skipped regions.
    max_end: usize,
    max_span: usize,
}

#[derive(Default)]
pub(super) struct ReadIndex {
    pages: Vec<Page>,
    len: usize,
}

impl Index<usize> for ReadIndex {
    type Output = ReadInfo;
    fn index(&self, id: usize) -> &Self::Output {
        assert!(id < self.len);
        &self.pages[id / PAGE_SIZE].records[id % PAGE_SIZE]
    }
}

impl ReadIndex {
    pub fn len(&self) -> usize {
        self.len
    }

    pub fn last(&self) -> Option<&ReadInfo> {
        self.len.checked_sub(1).map(|id| &self[id])
    }

    pub fn reset(&mut self, hint: usize) {
        self.len = 0;
        // Lazy reuse. Inactive pages are never visible to interval searches.
        self.pages.truncate(hint.div_ceil(PAGE_SIZE));
    }

    pub fn push(&mut self, read: ReadInfo) {
        let page_id = self.len / PAGE_SIZE;
        if self.len.is_multiple_of(PAGE_SIZE) {
            let prefix_end = page_id
                .checked_sub(1)
                .map_or(0, |i| self.pages[i].prefix_end);
            if page_id == self.pages.len() {
                self.pages.push(Page {
                    records: Vec::with_capacity(PAGE_SIZE),
                    ..Page::default()
                });
            }
            let page = &mut self.pages[page_id];
            page.records.clear();
            page.prefix_end = prefix_end;
            page.max_end = 0;
            page.max_span = 0;
        }
        let page = &mut self.pages[page_id];
        page.max_span = page.max_span.max(read.end - read.pos);
        page.max_end = page.max_end.max(read.end);
        page.prefix_end = page.prefix_end.max(read.end);
        page.records.push(read);
        self.len += 1;
    }

    /// Intersect the half-open query with mapped reads, preserving BAM order.
    /// A start-only search would miss reads spanning a deletion across pages.
    pub fn overlap(&self, range: Range<usize>) -> impl Iterator<Item = &ReadInfo> {
        let pages = &self.pages[..self.len.div_ceil(PAGE_SIZE)];
        let first = pages.partition_point(|p| p.prefix_end <= range.start);
        pages[first..]
            .iter()
            .take_while(move |p| p.records[0].pos < range.end)
            .filter(move |p| p.max_end > range.start)
            .flat_map(move |p| {
                let lo = range.start.saturating_sub(p.max_span);
                let start = p.records.partition_point(|r| r.pos < lo);
                p.records[start..]
                    .iter()
                    .take_while(move |r| r.pos < range.end)
                    .filter(move |r| r.end > range.start && !r.unmapped())
            })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crossing_spans_and_reused_pages_match_linear_scan() {
        let mut index = ReadIndex::default();
        for count in [PAGE_SIZE * 3 + 1, 0, 19, PAGE_SIZE, PAGE_SIZE + 13] {
            index.reset(PAGE_SIZE * 4);
            let mut records = Vec::new();
            for id in 0..count {
                let pos = id / 3;
                let span = if id == 19 { 3800 } else { id % 17 + 1 };
                let r = ReadInfo {
                    pos,
                    end: pos + span,
                    flags: if id % 11 == 0 { 4 } else { 0 },
                    offset: id,
                    ..ReadInfo::default()
                };
                records.push(r.clone());
                index.push(r);
                assert_eq!(index[id].offset, id);
            }
            assert_eq!(index.len(), count);
            assert_eq!(index.last().map(|r| r.offset), count.checked_sub(1));
            for start in (0..5000).step_by(37) {
                for width in [0, 1, 57, 4500] {
                    let end = start + width;
                    let want = records
                        .iter()
                        .filter(|r| !r.unmapped() && r.pos < end && r.end > start);
                    assert!(
                        index
                            .overlap(start..end)
                            .map(|r| r.offset)
                            .eq(want.map(|r| r.offset)),
                        "count={count} interval={start}..{end}"
                    );
                }
            }
        }
        index.reset(0);
        assert!(index.pages.is_empty());
    }
}
