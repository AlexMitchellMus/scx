// Written for solidcorex. Apache-2.0.
//! What differs between a finished body and a body it was edited from, record by record
//! ([`Brep::changed_since`], research 74 CF7).
//!
//! A scoped check (scx-check's `contract_since`) proves only what an edit could have broken,
//! so it needs every record whose content differs, whatever op wrote it. The draft's own
//! marks (`touched`) are gone after `finish`, cover one draft rather than a feature's
//! several, and a [`Draft::new`](crate::Draft::new) op has none; [`Changes`](crate::Changes)
//! is lineage for callers and leaves shells and regions out. So the records are compared
//! directly, as [`Brep::same_content`] compares them, id by id:
//!
//! - a face differs when it is new, or its surface, uses' geometry, sides or uses' edge ids
//!   differ; a face shared with the base (the same `Arc`) is the same at once;
//! - an edge differs when it is new, or its shape, accuracy, ends or fins differ;
//! - a vertex differs when it is new, or its point or accuracy differ;
//! - the shells and regions tables are compared whole, live record by live record (a slot
//!   an edit filled and freed again is not a difference).
//!
//! The cost is one pass over the records with a pointer test per shared face, and a word
//! compare per edge and vertex (their tables are copied whole on a write).

use core::convert::Infallible;
use std::collections::BTreeMap;

use crate::brep::Brep;
use crate::content::{
    Pay, same_edge_by, same_face_by, same_ids_by, same_run_by, same_surface, same_use,
    same_vertex_by,
};
use crate::id::{EdgeId, FaceId, VertexId};
use crate::record::{EdgeUse, FaceRecord};
use crate::table::{Id, Table};

/// The records of a body that are new or differ from a base's ([`Brep::changed_since`]),
/// each list in id order.
#[derive(Debug, Clone, PartialEq, Eq)]
#[non_exhaustive]
pub struct Since {
    /// The faces new or differing: surface, uses' geometry, sides or uses' edge ids.
    pub faces: Vec<FaceId>,
    /// The edges new or differing: shape, accuracy, ends or fins.
    pub edges: Vec<EdgeId>,
    /// The vertices new or differing: point or accuracy.
    pub vertices: Vec<VertexId>,
    /// Whether the shells' table is the same (the same ids, regions, wires and lone
    /// vertices).
    pub shells_same: bool,
    /// Whether the regions' table is the same (the same ids and solidity).
    pub regions_same: bool,
}

impl Since {
    /// Whether nothing differs.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.faces.is_empty()
            && self.edges.is_empty()
            && self.vertices.is_empty()
            && self.shells_same
            && self.regions_same
    }
}

/// The live ids of `now` that `base` lacks or holds a different record for: a unit for each slot, a freed
/// one too, and what `same` pays for each two records.
fn differ<I: Id, T, E>(
    now: &Table<I, T>,
    base: &Table<I, T>,
    pay: &mut Pay<'_, E>,
    same: impl Fn(&T, &T, &mut Pay<'_, E>) -> Result<bool, E>,
) -> Result<Vec<I>, E> {
    let mut out = Vec::new();
    if now.ptr_eq(base) {
        return Ok(out);
    }
    for slot in 0..now.slots() {
        pay(1)?;
        let Some((id, r)) = now.at(slot) else {
            continue;
        };
        let alike = match base.get(id) {
            Some(b) => same(r, b, pay)?,
            None => false,
        };
        if !alike {
            out.push(id);
        }
    }
    Ok(out)
}

/// Whether two tables hold the same live ids with records `same` calls equal, paid for as [`differ`]'s. Freed slots
/// are not compared: an edit that adds a record and removes it again (the Boolean adds a
/// shell and a region for each of its second operand's, then drops those the result does
/// not use) leaves a freed slot that no reader sees.
fn same_whole<I: Id, T, E>(
    a: &Table<I, T>,
    b: &Table<I, T>,
    pay: &mut Pay<'_, E>,
    same: impl Fn(&T, &T, &mut Pay<'_, E>) -> Result<bool, E>,
) -> Result<bool, E> {
    if a.ptr_eq(b) {
        return Ok(true);
    }
    if a.live() != b.live() {
        return Ok(false);
    }
    for slot in 0..a.slots().max(b.slots()) {
        pay(1)?;
        let alike = match (a.at(slot), b.at(slot)) {
            (Some((_, x)), Some((_, y))) => same(x, y, pay)?,
            (None, None) => true,
            _ => false,
        };
        if !alike {
            return Ok(false);
        }
    }
    Ok(true)
}

impl Brep {
    /// The records of this body that are new or differ from `base`'s (module doc), or `None`
    /// when the two bodies have different resolutions (every box and allowance differs).
    /// Records `base` has and this body lacks are not listed: nothing checks a record that
    /// is gone.
    #[must_use]
    pub fn changed_since(&self, base: &Self) -> Option<Since> {
        let Ok(since) = self.changed_since_by(base, |_| Ok::<_, Infallible>(()));
        since
    }

    /// [`changed_since`](Self::changed_since) for a caller that pays and may stop. `pay` is told how many
    /// units are read next, before they are: one for each slot of a table the two bodies do not share, a
    /// freed one too, one for each id of a list, and one for each 8 numbers of a record that is compared
    /// (knots, points, weights, trims), once for each body. No more than 1024 ids or numbers are read on
    /// one payment. What is paid does not hang on what earlier reads have filled.
    ///
    /// # Errors
    ///
    /// The one `pay` gives, which ends the compare.
    pub fn changed_since_by<E>(
        &self,
        base: &Self,
        mut pay: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<Option<Since>, E> {
        if self.resolution().zone().mm().to_bits() != base.resolution().zone().mm().to_bits() {
            return Ok(None);
        }
        let pay: &mut Pay<'_, E> = &mut pay;
        let (s, t) = (self.tables(), base.tables());
        let faces = differ(&s.faces, &t.faces, pay, |x, y, pay| {
            Ok(std::sync::Arc::ptr_eq(x, y)
                || (same_face_by(x, y, pay)? && same_ids_by(x, y, pay)?))
        })?;
        let mut edges = differ(&s.edges, &t.edges, pay, |x, y, pay| {
            Ok(x.ends == y.ends && same_edge_by(x, y, pay)?)
        })?;
        edges.extend(differ(&s.adjacency, &t.adjacency, pay, |x, y, pay| {
            same_run_by(&x.fins, &y.fins, |x, y| x == y, pay)
        })?);
        edges.sort_unstable();
        edges.dedup();
        let vertices = differ(&s.vertices, &t.vertices, pay, |x, y, pay| {
            same_vertex_by(x, y, pay)
        })?;
        let shells_same = same_whole(&s.shells, &t.shells, pay, |x, y, pay| {
            Ok(x.region == y.region
                && same_run_by(&x.wires, &y.wires, |x, y| x == y, pay)?
                && same_run_by(&x.lone_vertices, &y.lone_vertices, |x, y| x == y, pay)?)
        })?;
        let regions_same =
            same_whole(
                &s.regions,
                &t.regions,
                pay,
                |x, y, _| Ok(x.solid == y.solid),
            )?;
        Ok(Some(Since {
            faces,
            edges,
            vertices,
            shells_same,
            regions_same,
        }))
    }
}

impl Brep {
    /// The edges of this body whose own geometry, read from the edge, differs from `base`'s,
    /// given `since` (this body's [`Brep::changed_since`] of `base`), in id order: an edge
    /// that differs ([`Since::edges`]: its shape, accuracy, ends or fins), an edge at a vertex
    /// that differs (its point or accuracy), and an edge with a use in a face that differs
    /// where the face's surface differs from `base`'s face of the same id, or the edge's uses
    /// in it (sense, pcurve or point, interval, recorded bound, in loop order) do. Every
    /// other edge has, bit for bit, the curve, accuracy, end points and accuracies, faces'
    /// surfaces and uses it had in `base`: a question asked of the edge alone (an edge
    /// against its ends and its faces) has `base`'s answer. A face that gained or lost a
    /// loop or another edge's use leaves its other edges out.
    #[must_use]
    pub fn edges_since(&self, base: &Self, since: &Since) -> Vec<EdgeId> {
        let mut edges = since.edges.clone();
        for &v in &since.vertices {
            if let Some(v) = self.vertex(v) {
                edges.extend(v.edges().map(crate::view::Edge::id));
            }
        }
        let (s, t) = (self.tables(), base.tables());
        for &f in &since.faces {
            let Some(now) = s.faces.get(f) else {
                continue;
            };
            match t.faces.get(f) {
                Some(was) if same_surface(&now.surface, &was.surface) => {
                    edges.extend(uses_differ(now, was));
                }
                _ => edges.extend(now.loops.iter().flat_map(|l| l.uses.iter().map(|u| u.edge))),
            }
        }
        edges.sort_unstable();
        edges.dedup();
        edges
    }
}

/// The edges whose uses in `now`, in loop order, differ from their uses in `was`, a face on
/// the same surface.
fn uses_differ(now: &FaceRecord, was: &FaceRecord) -> Vec<EdgeId> {
    fn by_edge(r: &FaceRecord) -> BTreeMap<EdgeId, Vec<&EdgeUse>> {
        let mut m: BTreeMap<EdgeId, Vec<&EdgeUse>> = BTreeMap::new();
        for u in r.loops.iter().flat_map(|l| &l.uses) {
            m.entry(u.edge).or_default().push(u);
        }
        m
    }
    let (n, w) = (by_edge(now), by_edge(was));
    n.into_iter()
        .filter(|(e, us)| {
            w.get(e).is_none_or(|vs| {
                vs.len() != us.len() || us.iter().zip(vs).any(|(a, b)| !same_use(a, b))
            })
        })
        .map(|(e, _)| e)
        .collect()
}
