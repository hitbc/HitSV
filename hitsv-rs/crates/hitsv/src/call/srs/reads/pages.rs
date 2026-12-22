//! Append-only byte storage for one segment. Keep each record contiguous
//! without copying hundreds of MiB when a high-depth region exceeds a hint.
const PAGE: usize = 256 << 10;

#[derive(Default)]
pub(super) struct Pages {
    pages: Vec<Vec<u8>>,
    active: usize,
}

impl Pages {
    pub fn reset(&mut self, hint: usize) {
        self.active = 0;
        self.pages.truncate(hint.div_ceil(PAGE));
        self.pages.retain(|page| page.capacity() <= PAGE);
    }

    /// The returned handle encodes a page and the record's starting offset.
    /// Large records occupy a private page. Only the record start must fit
    /// in the page offset; read both arrays from the same returned slice.
    pub fn reserve(&mut self, bytes: usize) -> (usize, &mut Vec<u8>) {
        debug_assert_ne!(bytes, 0);
        if self.active == 0 || self.pages[self.active - 1].len() + bytes > PAGE {
            if self.active == self.pages.len() {
                self.pages.push(Vec::with_capacity(PAGE.max(bytes)));
            } else {
                let page = &mut self.pages[self.active];
                page.clear();
                page.reserve(bytes);
            }
            self.active += 1;
        }
        let page = &mut self.pages[self.active - 1];
        let offset = (self.active - 1) * PAGE + page.len();
        (offset, page)
    }

    #[inline]
    pub fn get(&self, offset: usize) -> &[u8] {
        &self.pages[offset / PAGE][offset % PAGE..]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn records_never_split_or_alias_even_if_larger_than_a_page() {
        let mut pages = Pages::default();
        for _ in 0..3 {
            let mut stored = Vec::new();
            for (i, len) in [PAGE - 2, 2, 1, PAGE + 3, 1, PAGE].into_iter().enumerate() {
                let (off, dst) = pages.reserve(len);
                dst.resize(dst.len() + len, i as u8);
                stored.push((off, len, i as u8));
            }
            assert_eq!(pages.active, 5);
            for (off, len, b) in stored {
                assert!(pages.get(off)[..len].iter().all(|&x| x == b));
            }
            pages.reset(3 * PAGE);
            assert!(pages.pages.len() <= 3);
            assert!(pages.pages.iter().all(|p| p.capacity() <= PAGE));
        }
        pages.reset(0);
        assert!(pages.pages.is_empty());
    }
}
