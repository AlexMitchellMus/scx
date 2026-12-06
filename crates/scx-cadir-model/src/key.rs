// Written for solidcorex. Apache-2.0.
//! The keys the reader names a model's entities by in the finishing step's records: an entity's
//! kind and its index in the model's list of that kind, packed in a `u64` (the finishing step
//! names every entity by the caller's `u64`, 86 CD1). [`Model::id_of`] turns one back into
//! the source's id.

use crate::Model;

/// The kind of a model entity: which of the model's lists it is in.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Kind {
    /// [`Model::bodies`].
    Body,
    /// [`Model::regions`].
    Region,
    /// [`Model::shells`].
    Shell,
    /// [`Model::faces`].
    Face,
    /// [`Model::loops`].
    Loop,
    /// [`Model::coedges`].
    Coedge,
    /// [`Model::edges`].
    Edge,
    /// [`Model::vertices`].
    Vertex,
    /// [`Model::curves`].
    Curve,
    /// [`Model::surfaces`].
    Surface,
}

const KINDS: [Kind; 10] = [
    Kind::Body,
    Kind::Region,
    Kind::Shell,
    Kind::Face,
    Kind::Loop,
    Kind::Coedge,
    Kind::Edge,
    Kind::Vertex,
    Kind::Curve,
    Kind::Surface,
];

/// Bits of a key below the kind.
const SHIFT: u32 = 56;

impl Kind {
    /// The name of the kind, lower case (`"face"`).
    pub fn name(self) -> &'static str {
        match self {
            Self::Body => "body",
            Self::Region => "region",
            Self::Shell => "shell",
            Self::Face => "face",
            Self::Loop => "loop",
            Self::Coedge => "coedge",
            Self::Edge => "edge",
            Self::Vertex => "vertex",
            Self::Curve => "curve",
            Self::Surface => "surface",
        }
    }
}

impl core::fmt::Display for Kind {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(self.name())
    }
}

/// The key of the `index`th entity of `kind`. Indexes past 2^56 do not occur: a model that
/// large does not fit in memory.
pub fn key(kind: Kind, index: usize) -> u64 {
    let tag = KINDS.iter().position(|&k| k == kind).unwrap_or(0) as u64 + 1;
    (tag << SHIFT) | (index as u64 & ((1 << SHIFT) - 1))
}

/// The kind and index a key names; `None` for a `u64` no [`key`] gives.
pub fn entity(key: u64) -> Option<(Kind, usize)> {
    let tag = usize::try_from(key >> SHIFT).ok()?;
    let kind = *KINDS.get(tag.checked_sub(1)?)?;
    Some((kind, usize::try_from(key & ((1 << SHIFT) - 1)).ok()?))
}

impl Model {
    /// The source's id of the entity `key` names; `None` where it names none of this model's.
    pub fn id_of(&self, key: u64) -> Option<&str> {
        let (kind, i) = entity(key)?;
        Some(match kind {
            Kind::Body => &self.bodies.get(i)?.id,
            Kind::Region => &self.regions.get(i)?.id,
            Kind::Shell => &self.shells.get(i)?.id,
            Kind::Face => &self.faces.get(i)?.id,
            Kind::Loop => &self.loops.get(i)?.id,
            Kind::Coedge => &self.coedges.get(i)?.id,
            Kind::Edge => &self.edges.get(i)?.id,
            Kind::Vertex => &self.vertices.get(i)?.id,
            Kind::Curve => &self.curves.get(i)?.id,
            Kind::Surface => &self.surfaces.get(i)?.id,
        })
    }
}
