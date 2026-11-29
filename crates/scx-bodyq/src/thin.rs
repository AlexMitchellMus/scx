// Written for solidcorex. Apache-2.0. New: the pin has no thin-place query.
//! Where a body is thin: pairs of its own faces that come closer than a given length
//! (research 74 §2.3 and Q4, as built in §56).
//!
//! **The definition** (74 Q4). A thin place is a pair of faces of one body that share no
//! boundary point (no edge and no vertex) and whose least distance is below `below`. Faces
//! that share an edge or a vertex meet there, so their gap is zero by their topology, not by
//! a thin wall; they are left out whole. A wedge thin near the edge its faces share is
//! therefore not found (74 asked for the pair to be left out near the edge only; see §56).
//!
//! **The method.** Every other pair of faces whose certified boxes come within `below` is
//! bracketed by [`faces_contact`], the contact search over the two faces, their edges and
//! their vertices, with the aim [`Aim::Decide`]: until the bracket is above `below`, at or
//! under it, or within the body's coincidence of it. A pair whose boxes are farther apart
//! than `below` cannot be thin and costs nothing. Pairs are visited in face id order under
//! one budget, so the same body gives the same places and the same work.
//!
//! **Which side.** The witness joins a point of each face. The region its midpoint lies in
//! ([`classify_point`]) says whether the place is across material (a thin wall) or across
//! air (a narrow slot or gap). A midpoint on the boundary (a witness along a third face's
//! rim, as on a slot's end cap) is tried again with the witness moved its own length square
//! to itself, four ways, kept only where both moved ends still lie on their faces; a
//! midpoint still on the boundary, or no witness, leaves it [`Across::Undecided`].

use std::collections::BTreeSet;

use scx_brep::{Brep, Face, FaceId, VertexId};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::units::Length;
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_surface::{Aim, Short};

use crate::classify::{PointClass, classify_point};
use crate::contact::{BoundaryGap, ContactError, faces_contact};
use crate::error::{BodyqError, BodyqRefusal};
use crate::geom::coincidence;
use crate::reads::face_contains;

/// The relative rounding allowed on a box distance before a pair is passed over.
const ROUND: f64 = 8.0 * f64::EPSILON;

/// How a thin place's gap stands against `below`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Under {
    /// The gap is proved at most `below`.
    Proved,
    /// The gap is `below` to within the body's coincidence: the bracket straddles it and
    /// is no wider than the coincidence.
    Level,
}

/// What lies between a thin place's two faces, read at the witness's midpoint.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Across {
    /// The midpoint is in a solid region: a thin wall.
    Material,
    /// The midpoint is in a region with no material: a narrow gap.
    Air,
    /// The midpoint is on the boundary, or there is no witness.
    Undecided,
}

/// Two faces of a body closer than the length asked about.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThinPlace {
    /// The two faces, the lower id first.
    pub faces: [FaceId; 2],
    /// Their gap's bracket and witness: `witness.a` is on `faces[0]` or its boundary,
    /// `witness.b` on `faces[1]` or its boundary.
    pub closest: BoundaryGap,
    /// How the gap stands against `below`.
    pub under: Under,
    /// What lies between the faces.
    pub across: Across,
}

/// Where [`thin_places`] ended early: the pair it was on, what that pair's search reached,
/// and the places found among the pairs before it.
#[derive(Debug, Clone, PartialEq)]
pub struct Cut {
    /// The pair whose search ended.
    pub faces: [FaceId; 2],
    /// The bracket and witness that pair's search reached.
    pub reached: BoundaryGap,
    /// Why it ended.
    pub why: Short,
    /// The places found before it, in order.
    pub found: Vec<ThinPlace>,
}

/// Why [`thin_places`] gave no complete answer.
#[derive(Debug, Clone, PartialEq)]
pub enum ThinError {
    /// One pair's search, or the classification after it, ended before it decided (the
    /// budget ran out, the caller stopped it, or the bracket could not be cut finer).
    Short(Box<Cut>),
    /// The query itself failed: a refused request or a body it cannot read.
    Query(BodyqError),
}

impl From<BodyqError> for ThinError {
    fn from(e: BodyqError) -> Self {
        Self::Query(e)
    }
}

impl core::fmt::Display for ThinError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Short(c) => write!(
                f,
                "thin place search ended at faces {:?}, [{}, {}] mm: {:?}",
                c.faces,
                c.reached.gap.lower(),
                c.reached.gap.upper(),
                c.why
            ),
            Self::Query(e) => write!(f, "{e}"),
        }
    }
}

impl core::error::Error for ThinError {}

/// Every pair of `body`'s faces that share no edge or vertex and come within `below` of
/// each other, in face id order (see the module note).
///
/// # Errors
///
/// [`ThinError::Short`] when a pair's search ends before it decides, with the places found
/// before it; [`ThinError::Query`] with [`BodyqRefusal::Tolerance`] for a `below` that is
/// not finite and above zero, [`BodyqRefusal::EmptyBody`] for a body with no face, and the
/// searches' and the classification's own errors.
pub fn thin_places(
    body: &Brep,
    below: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<ThinPlace>, ThinError> {
    let below = below.mm();
    if !(below.is_finite() && below > 0.0) {
        return Err(BodyqError::Refused(BodyqRefusal::Tolerance).into());
    }
    let mut faces: Vec<Face<'_>> = body.faces().collect();
    if faces.is_empty() {
        return Err(BodyqError::Refused(BodyqRefusal::EmptyBody).into());
    }
    faces.sort_by_key(|f| f.id());
    let corners: Vec<BTreeSet<VertexId>> = faces.iter().map(|f| corners_of(*f)).collect();
    let aim = Aim::Decide {
        allowance: below,
        width: coincidence(body, None),
    };
    let mut found = Vec::new();
    for (i, (a, ca)) in faces.iter().zip(&corners).enumerate() {
        for (b, cb) in faces.iter().zip(&corners).skip(i + 1) {
            if !ca.is_disjoint(cb) || boxes_apart(*a, *b, below) {
                continue;
            }
            let pair = [a.id(), b.id()];
            let closest = match faces_contact(body, &[pair[0]], body, &[pair[1]], aim, budget, stop)
            {
                Ok(c) => c,
                Err(ContactError::Query(e)) => return Err(e.into()),
                Err(ContactError::Short { reached, why }) => {
                    return Err(ThinError::Short(Box::new(Cut {
                        faces: pair,
                        reached,
                        why,
                        found,
                    })));
                }
            };
            let under = match closest.gap.exceeds(below) {
                Some(true) => continue,
                Some(false) => Under::Proved,
                None => Under::Level,
            };
            let across = match across(body, pair, &closest, budget, stop) {
                Ok(a) => a,
                Err(e) => return Err(cut(e, pair, closest, found)),
            };
            found.push(ThinPlace {
                faces: pair,
                closest,
                under,
                across,
            });
        }
    }
    Ok(found)
}

/// An error of the classification after `pair`'s search: the budget's and the stop's as
/// [`ThinError::Short`] with the bracket the search met, the rest as they are.
fn cut(e: BodyqError, pair: [FaceId; 2], reached: BoundaryGap, found: Vec<ThinPlace>) -> ThinError {
    let why = match e {
        BodyqError::Exhausted { limit } => Short::Exhausted(Exhausted { limit }),
        BodyqError::Cancelled => Short::Stopped,
        e => return ThinError::Query(e),
    };
    ThinError::Short(Box::new(Cut {
        faces: pair,
        reached,
        why,
        found,
    }))
}

/// The vertices on `face`'s boundary.
fn corners_of(face: Face<'_>) -> BTreeSet<VertexId> {
    face.uses()
        .map(scx_brep::Use::edge)
        .flat_map(|e| [e.start().id(), e.end().id()])
        .collect()
}

/// Whether `a`'s and `b`'s certified boxes are farther apart than `below`, so that no
/// point of one comes within `below` of the other. A face with no box is never apart.
fn boxes_apart(a: Face<'_>, b: Face<'_>, below: f64) -> bool {
    match (a.bounding_box(), b.bounding_box()) {
        (Some(x), Some(y)) => x.min_distance(&y) * (1.0 - ROUND) > below,
        _ => false,
    }
}

/// What lies between the pair's faces at `closest`'s witness: the region of the witness's
/// midpoint or, when that is on the boundary, of the midpoint of the first of the witness
/// moved by its own length square to it, in the fixed order of [`moves`], whose ends both
/// lie on their faces (a segment as long, joining the same two faces).
fn across(
    body: &Brep,
    pair: [FaceId; 2],
    closest: &BoundaryGap,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Across, BodyqError> {
    let Some(w) = closest.witness else {
        return Ok(Across::Undecided);
    };
    let (a, b) = (w.a.point, w.b.point);
    let d = b - a;
    let mut tries = vec![Vec3::new(0.0, 0.0, 0.0)];
    tries.extend(moves(d));
    for (k, o) in tries.into_iter().enumerate() {
        if k > 0
            && !(face_contains(body, pair[0], a + o, budget, stop)?
                && face_contains(body, pair[1], b + o, budget, stop)?)
        {
            continue;
        }
        let mid = a + o + d * 0.5;
        if let PointClass::In(r) = classify_point(body, mid, budget, stop)? {
            return Ok(match body.region(r) {
                Some(region) if region.is_solid() => Across::Material,
                Some(_) => Across::Air,
                None => Across::Undecided,
            });
        }
    }
    Ok(Across::Undecided)
}

/// The four moves of length `|d|` square to `d`: `±e1`, `±e2` for `e1` square to `d` and
/// the world axis least along it, `e2 = d x e1`. None for a `d` with no direction.
fn moves(d: Vec3) -> Vec<Vec3> {
    let len = d.length();
    let Some(u) = d.normalized().map(UnitVec3::as_vec) else {
        return Vec::new();
    };
    let axis = if u.x.abs() <= u.y.abs() && u.x.abs() <= u.z.abs() {
        Vec3::new(1.0, 0.0, 0.0)
    } else if u.y.abs() <= u.z.abs() {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let Some(e1) = u.cross(axis).normalized().map(UnitVec3::as_vec) else {
        return Vec::new();
    };
    let Some(e2) = u.cross(e1).normalized().map(UnitVec3::as_vec) else {
        return Vec::new();
    };
    vec![e1 * len, e1 * -len, e2 * len, e2 * -len]
}
