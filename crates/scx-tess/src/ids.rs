// Written for solidcorex. Apache-2.0.
//! A body's face and edge ids as the plan and mesh types' indices, and back: an index is the
//! id's number (`FaceId::raw`, its slot below `Brep::face_slots`, which may hold a deleted
//! id), so the round trip is exact.

use scx_brep::{EdgeId, FaceId};
use scx_tess_model::{EdgeIndex, FaceIndex};

/// `id` as a plan's or mesh's face index.
#[must_use]
pub const fn face_index(id: FaceId) -> FaceIndex {
    FaceIndex::new(id.raw())
}

/// `id` as a plan's or mesh's edge index.
#[must_use]
pub const fn edge_index(id: EdgeId) -> EdgeIndex {
    EdgeIndex::new(id.raw())
}

/// The body's face id at `index` (the body may have no live face there).
#[must_use]
pub const fn face_id(index: FaceIndex) -> FaceId {
    FaceId::from_raw(index.raw())
}

/// The body's edge id at `index` (the body may have no live edge there).
#[must_use]
pub const fn edge_id(index: EdgeIndex) -> EdgeId {
    EdgeId::from_raw(index.raw())
}

#[cfg(test)]
mod tests {
    use scx_brep::{EdgeId, FaceId};

    use super::{edge_id, edge_index, face_id, face_index};

    #[test]
    fn ids_round_trip_through_indices() {
        for raw in [0, 5, u32::MAX] {
            let f = FaceId::from_raw(raw);
            let e = EdgeId::from_raw(raw);
            assert_eq!(face_id(face_index(f)), f);
            assert_eq!(edge_id(edge_index(e)), e);
            assert_eq!(face_index(f).index(), f.index());
        }
    }
}
