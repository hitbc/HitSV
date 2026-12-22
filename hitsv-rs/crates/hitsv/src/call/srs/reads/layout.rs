//! Store the usual short-read geometry inline. Coordinates used by interval
//! searches stay in ReadInfo. Unusual template lengths, mate coordinates,
//! reference IDs or clips take the full-width path without clamping.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct Geometry {
    pub mate_tid: i32,
    pub mate_pos: usize,
    pub insert: i64,
    pub len: u32,
    pub left: u32,
    pub right: u32,
}

#[derive(Debug, Clone)]
pub(super) enum Layout {
    Inline {
        mate_tid: i16,
        mate_pos: u32,
        insert: i32,
        len: u16,
        left: u8,
        right: u8,
    },
    Wide(Box<Geometry>),
}

impl Default for Layout {
    fn default() -> Self {
        Geometry::default().into()
    }
}

impl From<Geometry> for Layout {
    fn from(g: Geometry) -> Self {
        match (
            i16::try_from(g.mate_tid),
            u32::try_from(g.mate_pos),
            i32::try_from(g.insert),
            u16::try_from(g.len),
            u8::try_from(g.left),
            u8::try_from(g.right),
        ) {
            (Ok(mate_tid), Ok(mate_pos), Ok(insert), Ok(len), Ok(left), Ok(right)) => {
                Self::Inline {
                    mate_tid,
                    mate_pos,
                    insert,
                    len,
                    left,
                    right,
                }
            }
            _ => Self::Wide(Box::new(g)),
        }
    }
}

impl Layout {
    /// Keep decoding inline so callers that only need one field can
    /// omit the other conversions. The absent mate sentinel is signed.
    #[inline]
    pub(super) fn get(&self) -> Geometry {
        match *self {
            Self::Inline {
                mate_tid,
                mate_pos,
                insert,
                len,
                left,
                right,
            } => Geometry {
                mate_tid: mate_tid.into(),
                mate_pos: mate_pos as usize,
                insert: insert.into(),
                len: len.into(),
                left: left.into(),
                right: right.into(),
            },
            Self::Wide(ref g) => **g,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn both_layouts_preserve_all_fields_and_boundary_values() {
        let upper = Geometry {
            mate_tid: i16::MAX.into(),
            mate_pos: u32::MAX as usize,
            insert: i32::MAX.into(),
            len: u16::MAX.into(),
            left: u8::MAX.into(),
            right: u8::MAX.into(),
        };
        let lower = Geometry {
            mate_tid: -1,
            insert: i32::MIN.into(),
            ..Geometry::default()
        };
        for g in [upper, lower] {
            let stored = Layout::from(g);
            assert!(matches!(stored, Layout::Inline { .. }));
            assert_eq!(stored.get(), g);
        }
        for g in [
            Geometry {
                mate_tid: upper.mate_tid + 1,
                ..upper
            },
            Geometry {
                insert: upper.insert + 1,
                ..upper
            },
            Geometry {
                insert: lower.insert - 1,
                ..upper
            },
            Geometry {
                len: upper.len + 1,
                ..upper
            },
            Geometry {
                left: upper.left + 1,
                ..upper
            },
            Geometry {
                right: upper.right + 1,
                ..upper
            },
            #[cfg(target_pointer_width = "64")]
            Geometry {
                mate_pos: upper.mate_pos + 1,
                ..upper
            },
        ] {
            let stored = Layout::from(g);
            assert!(matches!(stored, Layout::Wide(_)));
            assert_eq!(stored.get(), g);
        }
    }
}
