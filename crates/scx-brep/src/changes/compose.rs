// Written for solidcorex. Apache-2.0.
//! [`Changes::then`]: what two edits in a row changed, as one edit's [`Changes`] (research
//! 75 §13.59, RP8). The second edit starts from the first's result, so its ids are the
//! first's: ids are dense and never reused, so a kept entity has one id throughout and an
//! entity the first edit made has none before it.
//!
//! The result names the first edit's input and the second edit's result:
//!
//! - **created**: what the first made and the second kept, with its origins; what the second
//!   made, its origins lifted to the first's input (a part of an entity the first made is a
//!   part of what that came from). What the first made and the second removed or absorbed is
//!   in neither: it has no id before or after.
//! - **removed**: both edits', less what the first made. A survivor the second removed takes
//!   what the first merged into it along.
//! - **merged**: the two edits' chained: what the second merged into an entity the first
//!   merged into is one merge, and `taken` is the union.
//! - **replaced**: both, the stronger [`Touch`] where both touched one entity; nothing for
//!   an entity the second removed or absorbed. An entity the second put back as it was is
//!   still reported, which is a superset of what a single edit would say.
//! - **split**: the first's, less the pieces the second removed.
//! - **coincident**: the first's with `onto` followed through the second's merges (dropped
//!   when the second removed it), and the second's as they are.
//!
//! What cannot be said as one edit is refused ([`ComposeError`]): `carry` applies splits
//! before merges, and a piece list is in the order of 01 §2.6, which only an edit knows. The
//! refusals are the second edit splitting something the first made, merged into or split,
//! both edits naming operands (their numbers would clash), and the second edit's coincidence
//! on something the first made. `carry` across the composed changes equals `carry` across
//! the first then the second wherever the rule's merge is associative (a union, a sum).

use std::collections::{BTreeMap, BTreeSet};

use super::{Changes, Coincidence, EntityChanges, Merge, Origin, Origins, Split, Touch, Tracked};
use crate::id::{EdgeId, Entity, FaceId, VertexId};

/// Why two edits' changes are not one edit's.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ComposeError {
    /// Both edits name operands; their numbers would clash.
    Operands,
    /// The second edit split `entity`, which the first made, merged into or split: the
    /// pieces' order is an edit's, not a composition's.
    Split {
        /// The entity split.
        entity: Entity,
    },
    /// The second edit found an operand entity lying on, or an operand's `entity` that is,
    /// something the first made: no id of the first's input names it.
    Coincident {
        /// The entity the first made.
        entity: Entity,
    },
}

impl ComposeError {
    /// [`ErrorKind::Unsupported`](scx_num::error::ErrorKind::Unsupported): the edits are
    /// valid and cannot be said as one yet; carry across them in turn.
    #[must_use]
    pub const fn kind(&self) -> scx_num::error::ErrorKind {
        scx_num::error::ErrorKind::Unsupported
    }

    /// The stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Operands => "operands",
            Self::Split { .. } => "split",
            Self::Coincident { .. } => "coincident",
        }
    }
}

impl core::fmt::Display for ComposeError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Operands => write!(f, "both edits name operands"),
            Self::Split { entity } => write!(
                f,
                "{entity} was split after an edit made, merged into or split it"
            ),
            Self::Coincident { entity } => {
                write!(f, "an operand lies on {entity}, which an earlier edit made")
            }
        }
    }
}

impl core::error::Error for ComposeError {}

/// An id kind and where [`Changes`] keeps its changes.
trait Kind: Tracked {
    fn pick(c: &Changes) -> &EntityChanges<Self>;
}

macro_rules! kind {
    ($id:ident, $field:ident) => {
        impl Kind for $id {
            fn pick(c: &Changes) -> &EntityChanges<Self> {
                &c.$field
            }
        }
    };
}

kind!(FaceId, faces);
kind!(EdgeId, edges);
kind!(VertexId, vertices);

impl Changes {
    /// These changes followed by `next`'s, as one edit's: see the [module](self).
    ///
    /// # Errors
    ///
    /// [`ComposeError`] for what one edit cannot say.
    pub fn then(&self, next: &Self) -> Result<Self, ComposeError> {
        if self.has_operands() && next.has_operands() {
            return Err(ComposeError::Operands);
        }
        let mut out = Self {
            faces: kind_then::<FaceId>(self, next)?,
            edges: kind_then::<EdgeId>(self, next)?,
            vertices: kind_then::<VertexId>(self, next)?,
        };
        // The second edit's coincidences name entities of the first's result: kept ones are
        // the same ids before it.
        let check = |entity: Entity, made: bool| {
            if made {
                Err(ComposeError::Coincident { entity })
            } else {
                Ok(())
            }
        };
        for c in &next.faces.coincident {
            check(c.entity.into(), self.faces.origins(c.entity).is_some())?;
            check(c.onto.into(), self.faces.origins(c.onto).is_some())?;
        }
        for c in &next.edges.coincident {
            check(c.entity.into(), self.edges.origins(c.entity).is_some())?;
            check(c.onto.into(), self.edges.origins(c.onto).is_some())?;
        }
        for c in &next.vertices.coincident {
            check(c.entity.into(), self.vertices.origins(c.entity).is_some())?;
            check(c.onto.into(), self.vertices.origins(c.onto).is_some())?;
        }
        out.faces.coincident = coincident_then(&self.faces, &next.faces);
        out.edges.coincident = coincident_then(&self.edges, &next.edges);
        out.vertices.coincident = coincident_then(&self.vertices, &next.vertices);
        Ok(out)
    }

    fn has_operands(&self) -> bool {
        fn of<I: Kind>(e: &EntityChanges<I>) -> bool {
            let operand = |o: &Origin| matches!(o, Origin::Operand(..));
            !e.coincident.is_empty()
                || e.created.iter().any(|(_, os)| os.iter().any(operand))
                || e.merged.iter().any(|m| m.taken.iter().any(operand))
        }
        of(&self.faces) || of(&self.edges) || of(&self.vertices)
    }
}

/// `id`'s origins in `a`'s result, lifted to `a`'s input: what `a` made says where it came
/// from, what it kept is itself.
fn lift_part<I: Kind>(a: &Changes, id: I, out: &mut Vec<Origin>) {
    match I::pick(a).origins(id) {
        Some(os) => out.extend(os.iter().copied()),
        None => out.push(id.origin()),
    }
}

/// `o`, an origin in `a`'s result, as one of `a`'s input; `gone` is what the second edit
/// removed or absorbed, whose merged-in entities are also its lineage.
fn lift(a: &Changes, b: &Changes, o: Origin, out: &mut Vec<Origin>) {
    match o {
        Origin::Face(f) => {
            lift_part(a, f, out);
            extras(a, b, f, out);
        }
        Origin::Edge(e) => {
            lift_part(a, e, out);
            extras(a, b, e, out);
        }
        Origin::Vertex(v) => {
            lift_part(a, v, out);
            extras(a, b, v, out);
        }
        Origin::Offset(e) => {
            let mut parts = Vec::new();
            match e {
                Entity::Face(f) => lift_part(a, f, &mut parts),
                Entity::Edge(e) => lift_part(a, e, &mut parts),
                Entity::Vertex(v) => lift_part(a, v, &mut parts),
                Entity::Region(_) | Entity::Shell(_) => {
                    out.push(o);
                    return;
                }
            }
            // An offset of what the first made is an offset of what that came from.
            out.extend(
                parts
                    .into_iter()
                    .filter_map(Origin::part_of)
                    .map(Origin::Offset),
            );
        }
        Origin::Operand(..) | Origin::Free => out.push(o),
    }
}

/// What `a` merged into `id`, when `b` removed it: its lineage goes with it.
fn extras<I: Kind>(a: &Changes, b: &Changes, id: I, out: &mut Vec<Origin>) {
    if !I::pick(b).removed.contains(&id) {
        return;
    }
    if let Some(m) = merge_of(I::pick(a), id) {
        out.extend(m.absorbed.iter().map(|x| x.origin()));
        out.extend(m.taken.iter().copied());
    }
}

fn merge_of<I: Kind>(e: &EntityChanges<I>, survivor: I) -> Option<&Merge<I>> {
    let at = e
        .merged
        .binary_search_by(|m| m.survivor.cmp(&survivor))
        .ok()?;
    e.merged.get(at)
}

fn made<I: Kind>(e: &EntityChanges<I>, id: I) -> bool {
    e.origins(id).is_some()
}

/// What an absorbed entity of `a`'s result hands the entity that takes it, in `a`'s input.
fn handed<I: Kind>(a: &EntityChanges<I>, id: I, out: &mut Vec<Origin>) {
    if let Some(os) = a.origins(id) {
        out.extend(os.iter().copied());
    } else {
        out.push(id.origin());
        if let Some(m) = merge_of(a, id) {
            out.extend(m.absorbed.iter().map(|x| x.origin()));
            out.extend(m.taken.iter().copied());
        }
    }
}

fn kind_then<I: Kind>(a: &Changes, b: &Changes) -> Result<EntityChanges<I>, ComposeError> {
    let (ea, eb) = (I::pick(a), I::pick(b));
    // What the second edit took out of the result.
    let mut gone: BTreeSet<I> = eb.removed.iter().copied().collect();
    gone.extend(eb.merged.iter().flat_map(|m| m.absorbed.iter().copied()));

    // Replaced.
    let mut replaced: BTreeMap<I, Touch> = ea.replaced.iter().copied().collect();
    for &(id, t) in &eb.replaced {
        if !made(ea, id) {
            let e = replaced.entry(id).or_insert(t);
            *e = (*e).max(t);
        }
    }
    replaced.retain(|id, _| !gone.contains(id));

    // Removed.
    let mut removed: BTreeSet<I> = ea.removed.iter().copied().collect();
    for &r in &eb.removed {
        if !made(ea, r) {
            removed.insert(r);
            if let Some(m) = merge_of(ea, r) {
                removed.extend(m.absorbed.iter().copied());
            }
        }
    }
    for m in &eb.merged {
        if made(ea, m.survivor) {
            for &x in &m.absorbed {
                if !made(ea, x) {
                    removed.insert(x);
                    if let Some(k) = merge_of(ea, x) {
                        removed.extend(k.absorbed.iter().copied());
                    }
                }
            }
        }
    }

    // Created.
    let mut created: Vec<(I, Origins)> = Vec::new();
    for (x, os) in &ea.created {
        if gone.contains(x) {
            continue;
        }
        let mut list: Vec<Origin> = os.iter().copied().collect();
        if let Some(m) = merge_of(eb, *x) {
            for &y in &m.absorbed {
                handed(ea, y, &mut list);
            }
            for &o in &m.taken {
                lift(a, b, o, &mut list);
            }
        }
        created.push((*x, Origins::normal(list)));
    }
    for (y, os) in &eb.created {
        let mut list = Vec::new();
        for &o in os {
            lift(a, b, o, &mut list);
        }
        created.push((*y, Origins::normal(list)));
    }
    created.sort_by_key(|&(id, _)| id);

    // Merged.
    let mut merged: BTreeMap<I, (BTreeSet<I>, Vec<Origin>)> = ea
        .merged
        .iter()
        .map(|m| {
            (
                m.survivor,
                (m.absorbed.iter().copied().collect(), m.taken.clone()),
            )
        })
        .collect();
    for m in &eb.merged {
        if made(ea, m.survivor) {
            continue;
        }
        let mut absorbed = BTreeSet::new();
        let mut taken = Vec::new();
        for &x in &m.absorbed {
            if made(ea, x) {
                handed(ea, x, &mut taken);
            } else {
                absorbed.insert(x);
                if let Some((more, t)) = merged.remove(&x) {
                    absorbed.extend(more);
                    taken.extend(t);
                }
            }
        }
        for &o in &m.taken {
            lift(a, b, o, &mut taken);
        }
        let entry = merged.entry(m.survivor).or_default();
        entry.0.extend(absorbed);
        entry.1.extend(taken);
    }
    merged.retain(|s, _| !gone.contains(s) && !eb.removed.contains(s));
    let merged: Vec<Merge<I>> = merged
        .into_iter()
        .filter_map(|(survivor, (absorbed, taken))| {
            let taken: Vec<Origin> = {
                let mut t = taken;
                t.sort_unstable();
                t.dedup();
                t.retain(|o| *o != Origin::Free);
                t
            };
            (!absorbed.is_empty() || !taken.is_empty()).then(|| Merge {
                survivor,
                absorbed: absorbed.into_iter().collect(),
                taken,
            })
        })
        .collect();

    // Split.
    for s in &eb.split {
        let in_pieces = ea.split.iter().any(|p| p.pieces.contains(&s.from));
        if made(ea, s.from) || in_pieces || merge_of(ea, s.from).is_some() {
            return Err(ComposeError::Split {
                entity: s.from.into(),
            });
        }
    }
    let mut split: Vec<Split<I>> = ea
        .split
        .iter()
        .map(|s| Split {
            from: s.from,
            pieces: s
                .pieces
                .iter()
                .copied()
                .filter(|p| !gone.contains(p))
                .collect(),
        })
        .chain(eb.split.iter().cloned())
        .filter(|s| s.pieces.len() >= 2)
        .collect();
    split.sort_by_key(|s| s.from);

    Ok(EntityChanges {
        replaced: replaced.into_iter().collect(),
        created,
        merged,
        coincident: Vec::new(),
        removed: removed.into_iter().collect(),
        split,
    })
}

fn coincident_then<I: Kind>(a: &EntityChanges<I>, b: &EntityChanges<I>) -> Vec<Coincidence<I>> {
    let mut out: Vec<Coincidence<I>> = Vec::new();
    for c in &a.coincident {
        if b.removed.contains(&c.onto) {
            continue;
        }
        let onto = b
            .merged
            .iter()
            .find(|m| m.absorbed.contains(&c.onto))
            .map_or(c.onto, |m| m.survivor);
        out.push(Coincidence { onto, ..*c });
    }
    out.extend(b.coincident.iter().copied());
    out.sort_unstable();
    out.dedup();
    out
}
