// Written for solidcorex. Apache-2.0.
//! [`FaceIndex`] and [`EdgeIndex`]: a face or edge of the body a plan or mesh was made from, by
//! its number in that body.
//!
//! scx-tess fills them from a body's ids (`FaceId::raw`, `EdgeId::raw`: the id's slot, below
//! `Brep::face_slots` / `Brep::edge_slots`, a slot that may hold a deleted id) and turns them
//! back with `from_raw`, so the round trip is exact. A kernel other than scx fills them with
//! its own face and edge numbering. Nothing here reads a body: an index is only a number.

/// A face, by its number in the body the plan or mesh was made from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct FaceIndex(u32);

/// An edge, by its number in the body the plan or mesh was made from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct EdgeIndex(u32);

macro_rules! index {
    ($name:ident) => {
        impl $name {
            /// The index numbered `raw`. Any number is an index.
            #[must_use]
            pub const fn new(raw: u32) -> Self {
                Self(raw)
            }

            /// Its number.
            #[must_use]
            pub const fn raw(self) -> u32 {
                self.0
            }

            /// Its number as a slot, for dense side tables.
            #[must_use]
            pub const fn index(self) -> usize {
                self.0 as usize
            }
        }
    };
}

index!(FaceIndex);
index!(EdgeIndex);

#[cfg(test)]
mod tests {
    use super::{EdgeIndex, FaceIndex};

    #[test]
    fn an_index_round_trips_its_number() {
        for raw in [0, 1, 17, u32::MAX] {
            assert_eq!(FaceIndex::new(raw).raw(), raw);
            assert_eq!(EdgeIndex::new(raw).index(), raw as usize);
        }
        assert!(FaceIndex::new(2) < FaceIndex::new(3));
    }
}
