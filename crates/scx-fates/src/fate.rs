// Written for solidcorex. Apache-2.0.
//! [`Fate`], what one edit did to one entity, and [`Source`], where an entity came from
//! across several.

use scx_brep::{EdgeId, Entity, FaceId, Operand, Origin, Touch, VertexId};

/// What one edit did to an entity it started with. Derived from the edit's
/// [`Changes`](scx_brep::Changes) when asked, never stored beside them (86 §2.3: the pin's
/// `Change` class was a second source of truth).
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub enum Fate<I> {
    /// The same id, its record as it was.
    Kept,
    /// The same id, its record rewritten.
    Modified(Touch),
    /// Cut into two or more pieces, the entity itself among them if it kept its id, in the
    /// order of 01 §2.6 where the edit lists the split (by the entities bounding each
    /// piece, then where it lies), else ascending. A kept piece's own touch is in the
    /// `Changes`.
    Split(Vec<I>),
    /// Gone, and living on as part of one other entity: a kept entity that absorbed it, or a
    /// new one made from it (with others or alone).
    Merged {
        /// The entity it lives on in.
        into: I,
    },
    /// Gone, with no entity of its kind made from it.
    Deleted,
}

/// Where an entity came from, in the terms of an earlier body of a
/// [`History`](crate::History).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Source {
    /// This face of the earlier body, or a part of it.
    Face(FaceId),
    /// This edge of the earlier body, a part of it, or made along it.
    Edge(EdgeId),
    /// This vertex of the earlier body, a part of it, or made at it.
    Vertex(VertexId),
    /// An offset of this entity of the earlier body: a copy beside it, not a part of it.
    Offset(Entity),
    /// An entity of an operand of step `step` (its own body, not the history's).
    Operand {
        /// The step that took the operand.
        step: usize,
        /// The operand, numbered as that step's operation numbers them.
        operand: Operand,
        /// Its entity, in the operand's ids.
        entity: Entity,
    },
    /// Made from nothing at step `step`. Listed only when nothing else is: as in
    /// [`Origins`](scx_brep::Origins), a made part never stands beside another source.
    Made {
        /// The step that made it.
        step: usize,
    },
}

impl Source {
    /// The source naming `e` itself, a face, edge or vertex of the earlier body; `None`
    /// for a region or shell, which a history does not track.
    #[must_use]
    pub const fn of(e: Entity) -> Option<Self> {
        match e {
            Entity::Face(f) => Some(Self::Face(f)),
            Entity::Edge(x) => Some(Self::Edge(x)),
            Entity::Vertex(v) => Some(Self::Vertex(v)),
            Entity::Region(_) | Entity::Shell(_) => None,
        }
    }

    /// The entity of the earlier body a `Face`, `Edge` or `Vertex` source names.
    #[must_use]
    pub const fn entity(self) -> Option<Entity> {
        match self {
            Self::Face(f) => Some(Entity::Face(f)),
            Self::Edge(e) => Some(Entity::Edge(e)),
            Self::Vertex(v) => Some(Entity::Vertex(v)),
            Self::Offset(_) | Self::Operand { .. } | Self::Made { .. } => None,
        }
    }

    /// `origin`, as step `step` declared it, as a source.
    pub(crate) const fn at(origin: Origin, step: usize) -> Self {
        match origin {
            Origin::Face(f) => Self::Face(f),
            Origin::Edge(e) => Self::Edge(e),
            Origin::Vertex(v) => Self::Vertex(v),
            Origin::Offset(e) => Self::Offset(e),
            Origin::Operand(operand, entity) => Self::Operand {
                step,
                operand,
                entity,
            },
            Origin::Free => Self::Made { step },
        }
    }

    /// `origin`, declared by step `step` for an entity that is itself an offset, as a
    /// source: an offset of a part is an offset of what it is a part of.
    pub(crate) const fn offset_at(origin: Origin, step: usize) -> Self {
        match origin {
            Origin::Face(f) => Self::Offset(Entity::Face(f)),
            Origin::Edge(e) => Self::Offset(Entity::Edge(e)),
            Origin::Vertex(v) => Self::Offset(Entity::Vertex(v)),
            other => Self::at(other, step),
        }
    }
}
