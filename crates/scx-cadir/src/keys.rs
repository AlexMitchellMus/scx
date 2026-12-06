// Written for solidcorex. Apache-2.0.
//! Each body entity and the model key it is written as or read from, both ways (PF1646).
//!
//! A key names one model entity ([`crate::key::key`]); a body entity is a [`FaceId`],
//! [`EdgeId`] or [`VertexId`]. Either direction may hold several: the reader's lists give each
//! key the edges and vertices standing for it, several where a region is sewn
//! ([`crate::Gaps::Closing`]) or a collapsed edge joins vertices, and the map assumes neither
//! side is one (today's writer gives each body entity one model entity). [`KeyMap`] holds every pair sorted both ways, so each
//! lookup is a binary search; it is built only when asked for ([`crate::Written::key_map`],
//! [`crate::Loaded::key_map`]), so a write or read that never asks pays nothing.

use scx_brep::{EdgeId, Entity, FaceId, VertexId};

use crate::key::{Kind, key};

/// Each body entity and its model keys, and each key and its body entities.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct KeyMap {
    /// The body entities, sorted, one per pair.
    entities: Vec<Entity>,
    /// The key of each pair in `entities`.
    keys_by_entity: Vec<u64>,
    /// The keys, sorted, one per pair.
    keys: Vec<u64>,
    /// The body entity of each pair in `keys`.
    entities_by_key: Vec<Entity>,
}

impl KeyMap {
    /// The map of `pairs`; a pair given twice is held once.
    pub(crate) fn new(pairs: impl IntoIterator<Item = (Entity, u64)>) -> Self {
        let mut by_entity: Vec<(Entity, u64)> = pairs.into_iter().collect();
        by_entity.sort_unstable();
        by_entity.dedup();
        let mut by_key: Vec<(u64, Entity)> = by_entity.iter().map(|&(e, k)| (k, e)).collect();
        by_key.sort_unstable();
        let (entities, keys_by_entity) = by_entity.into_iter().unzip();
        let (keys, entities_by_key) = by_key.into_iter().unzip();
        Self {
            entities,
            keys_by_entity,
            keys,
            entities_by_key,
        }
    }

    /// The map of a writer's lists, where the `i`th entry of each is the model's `i`th entity
    /// of that kind.
    pub(crate) fn written<S>(
        faces: &[(FaceId, S)],
        edges: &[(EdgeId, S)],
        vertices: &[(VertexId, S)],
    ) -> Self {
        Self::new(
            (faces.iter().enumerate())
                .map(|(i, (f, _))| (Entity::Face(*f), key(Kind::Face, i)))
                .chain(
                    (edges.iter().enumerate())
                        .map(|(i, (e, _))| (Entity::Edge(*e), key(Kind::Edge, i))),
                )
                .chain(
                    (vertices.iter().enumerate())
                        .map(|(i, (v, _))| (Entity::Vertex(*v), key(Kind::Vertex, i))),
                ),
        )
    }

    /// The map of a reader's lists of keys and the entities standing for them.
    pub(crate) fn read(
        faces: &[(u64, FaceId)],
        edges: &[(u64, EdgeId)],
        vertices: &[(u64, VertexId)],
    ) -> Self {
        Self::new(
            (faces.iter().map(|&(k, f)| (Entity::Face(f), k)))
                .chain(edges.iter().map(|&(k, e)| (Entity::Edge(e), k)))
                .chain(vertices.iter().map(|&(k, v)| (Entity::Vertex(v), k))),
        )
    }

    /// The keys of the model entities `at` stands for, in key order; empty where it stands for
    /// none.
    #[must_use]
    pub fn key_of(&self, at: impl Into<Entity>) -> &[u64] {
        let at = at.into();
        let lo = self.entities.partition_point(|&e| e < at);
        let hi = self.entities.partition_point(|&e| e <= at);
        self.keys_by_entity.get(lo..hi).unwrap_or_default()
    }

    /// The body entities standing for the model entity `key` names, in entity order; empty
    /// where none does.
    #[must_use]
    pub fn id_of(&self, key: u64) -> &[Entity] {
        let lo = self.keys.partition_point(|&k| k < key);
        let hi = self.keys.partition_point(|&k| k <= key);
        self.entities_by_key.get(lo..hi).unwrap_or_default()
    }

    /// Every pair, by body entity.
    pub fn pairs(&self) -> impl Iterator<Item = (Entity, u64)> + '_ {
        self.entities
            .iter()
            .copied()
            .zip(self.keys_by_entity.iter().copied())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn f(i: u32) -> FaceId {
        FaceId::from_raw(i)
    }

    fn e(i: u32) -> EdgeId {
        EdgeId::from_raw(i)
    }

    #[test]
    fn both_directions_are_many_valued() {
        let ka = key(Kind::Edge, 0);
        let kb = key(Kind::Face, 3);
        let kc = key(Kind::Face, 4);
        // One key read as two edges (a sewn region); one face written as two model faces.
        let m = KeyMap::new([
            (Entity::Edge(e(7)), ka),
            (Entity::Edge(e(2)), ka),
            (Entity::Face(f(1)), kc),
            (Entity::Face(f(1)), kb),
            (Entity::Face(f(1)), kb),
        ]);
        assert_eq!(m.id_of(ka), [Entity::Edge(e(2)), Entity::Edge(e(7))]);
        assert_eq!(m.key_of(e(7)), [ka]);
        assert_eq!(m.key_of(f(1)), [kb, kc]);
        assert_eq!(m.id_of(kb), [Entity::Face(f(1))]);
        assert!(m.key_of(f(2)).is_empty());
        assert!(m.id_of(key(Kind::Vertex, 0)).is_empty());
        assert_eq!(m.pairs().count(), 4);
    }
}
