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
//! than `below` cannot be thin and is passed over. The others are named before the first
//! search, on a body of many faces by a tree of the boxes, so that not every pair is looked at;
//! 16 tests of a pair or steps in the tree are a unit of work, and so is each box in it. Pairs are visited in face id order under one budget,
//! so the same body gives the same places and the same work.
//!
//! **Which side.** The witness joins a point of each face. The region its midpoint lies in
//! ([`classify_point`]) says whether the place is across material (a thin wall) or across
//! air (a narrow slot or gap). A midpoint on the boundary (a witness along a third face's
//! rim, as on a slot's end cap) is tried again with the witness moved its own length square
//! to itself, four ways, kept only where both moved ends still lie on their faces; a
//! midpoint still on the boundary, or no witness, leaves it [`Across::Undecided`].

use std::collections::BTreeSet;

use scx_algo::box_tree::BoxTree;
use scx_brep::{Brep, Face, FaceId, VertexId};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::extent3d::Extent3d;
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

/// Steps in the tree of the faces' boxes to a unit of work.
const STEPS_PER_UNIT: u32 = 16;

/// The most faces whose pairs are looked at one after the other, without a tree.
const SCANNED: usize = 20;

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
                "thin place search ended at [{}, {}] mm: {}",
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
/// before it; [`ThinError::Query`] with [`BodyqError::Exhausted`] or [`BodyqError::Cancelled`]
/// when it ends among the boxes, before the first pair, with [`BodyqRefusal::Tolerance`] for a
/// `below` that is not finite and above zero, [`BodyqRefusal::EmptyBody`] for a body with no
/// face, and the searches' and the classification's own errors.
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
    for (i, j) in near_pairs(&faces, &corners, below, budget, stop)? {
        let (Some(a), Some(b)) = (faces.get(i), faces.get(j)) else {
            continue;
        };
        let pair = [a.id(), b.id()];
        let closest = match faces_contact(body, &[pair[0]], body, &[pair[1]], aim, budget, stop) {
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

/// The charge of the box tests: a unit, and a look at the stop, every [`STEPS_PER_UNIT`].
fn charged<'a>(
    budget: &'a mut Budget,
    stop: &'a Stop,
) -> impl FnMut() -> Result<(), BodyqError> + 'a {
    let mut steps = 0_u32;
    move || {
        if steps.is_multiple_of(STEPS_PER_UNIT) {
            stop.check()?;
            budget.charge(1)?;
        }
        steps = steps.wrapping_add(1);
        Ok(())
    }
}

/// The pairs of `faces` (by their places in it, the lower first, ascending) that share no corner
/// and may come within `below` of each other by their boxes.
fn near_pairs(
    faces: &[Face<'_>],
    corners: &[BTreeSet<VertexId>],
    below: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(usize, usize)>, BodyqError> {
    // perf: a tree of a few boxes costs more than it spares, and most pairs of so few faces share a
    // corner, so their boxes are not asked for. Both ways name the same pairs.
    if faces.len() <= SCANNED {
        let mut step = charged(budget, stop);
        let mut pairs = Vec::new();
        for (i, (a, ca)) in faces.iter().zip(corners).enumerate() {
            for (j, (b, cb)) in faces.iter().zip(corners).enumerate().skip(i + 1) {
                step()?;
                if ca.is_disjoint(cb)
                    && a.bounding_box()
                        .zip(b.bounding_box())
                        .is_none_or(|(a, b)| !apart(&a, &b, below))
                {
                    pairs.push((i, j));
                }
            }
        }
        return Ok(pairs);
    }
    let mut boxes = Vec::with_capacity(faces.len());
    for f in faces {
        stop.check()?;
        budget.charge(1)?;
        boxes.push(f.bounding_box());
    }
    let mut pairs = pairs_within(&boxes, below, budget, stop)?;
    pairs.retain(|&(i, j)| {
        corners
            .get(i)
            .zip(corners.get(j))
            .is_some_and(|(a, b)| a.is_disjoint(b))
    });
    Ok(pairs)
}

/// The pairs of `boxes` that are not [`apart`] by `below`, ascending; one that is `None` is near
/// every other. Steps of the tree and pairs of a face with no box are [`charged`].
fn pairs_within(
    boxes: &[Option<Extent3d>],
    below: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(usize, usize)>, BodyqError> {
    let mut step = charged(budget, stop);
    let (at, boxed): (Vec<usize>, Vec<Extent3d>) = boxes
        .iter()
        .enumerate()
        .filter_map(|(i, b)| b.map(|b| (i, b)))
        .unzip();
    let tree = BoxTree::new(&boxed);
    // The tree adds the tolerance to a coordinate, which rounds by the coordinate's size, where
    // [`apart`] takes the difference of the two: wide enough that it keeps every pair that one
    // keeps.
    let size = tree.bounds().map_or(0.0, |b| {
        let (lo, hi) = (b.min(), b.max());
        [lo.x, lo.y, lo.z, hi.x, hi.y, hi.z]
            .into_iter()
            .fold(0.0, |m: f64, x| m.max(x.abs()))
    });
    let tolerance = below * (1.0 + 2.0 * ROUND) + size * ROUND;
    let mut pairs = Vec::new();
    for (p, q) in tree.self_pairs_until(tolerance, &mut step)? {
        if let (Some(&i), Some(&j), Some(a), Some(b)) =
            (at.get(p), at.get(q), boxed.get(p), boxed.get(q))
            && !apart(a, b, below)
        {
            pairs.push((i, j));
        }
    }
    if at.len() < boxes.len() {
        for (i, _) in boxes.iter().enumerate().filter(|(_, b)| b.is_none()) {
            for j in (0..boxes.len()).filter(|&j| j != i) {
                step()?;
                pairs.push((i.min(j), i.max(j)));
            }
        }
        pairs.sort_unstable();
        pairs.dedup();
    }
    Ok(pairs)
}

/// Whether two boxes are farther apart than `below`, so that no point of one comes within
/// `below` of the other.
fn apart(a: &Extent3d, b: &Extent3d, below: f64) -> bool {
    a.min_distance(b) * (1.0 - ROUND) > below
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

impl scx_brep::Located for Cut {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        [self.faces.loci(), self.reached.loci(), self.found.loci()].concat()
    }
}

impl scx_brep::Located for ThinError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Short(c0) => c0.loci(),
            Self::Query(c0) => c0.loci(),
        }
    }
}

impl scx_brep::Located for ThinPlace {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        [self.faces.loci(), self.closest.loci()].concat()
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use scx_brep::Document;
    use scx_num::frame::Frame;
    use scx_num::vector3d::Point3;
    use scx_testkit::bodies::made::{Hole, plate};

    /// A plate with `n` by `n` holes of radius 1, 4 apart, its corner at `at`.
    fn holed(n: u32, at: Point3) -> Brep {
        let holes: Vec<Hole> = (0..n * n)
            .map(|i| Hole {
                centre: [4.0 * f64::from(i % n) + 2.0, 4.0 * f64::from(i / n) + 2.0],
                radius: 1.0,
            })
            .collect();
        let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        let size = [4.0 * f64::from(n); 2];
        plate(
            &frame,
            size,
            Length::from_mm(2.0),
            &holes,
            &Document::default(),
        )
        .unwrap()
        .body
    }

    /// Every pair of `boxes` that is not apart, by the scan of them all.
    fn scan(boxes: &[Option<Extent3d>], below: f64) -> Vec<(usize, usize)> {
        let near = |a: &Option<Extent3d>, b: &Option<Extent3d>| {
            a.zip(*b).is_none_or(|(a, b)| !apart(&a, &b, below))
        };
        let mut out = Vec::new();
        for (i, a) in boxes.iter().enumerate() {
            for (j, b) in boxes.iter().enumerate().skip(i + 1) {
                if near(a, b) {
                    out.push((i, j));
                }
            }
        }
        out
    }

    /// The tree names the pairs of faces whose boxes are not apart, all of them in order, at
    /// lengths equal to a gap between boxes (1 to the plate's side, 2 between holes) and far
    /// from the origin too, where a coordinate rounds.
    #[test]
    fn the_tree_keeps_every_pair_whose_boxes_are_near() {
        for at in [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0e5 / 3.0, -7.0e4 / 3.0, 0.1),
        ] {
            let body = holed(5, at);
            let faces: Vec<Face<'_>> = body.faces().collect();
            let boxes: Vec<_> = faces.iter().map(|f| f.bounding_box()).collect();
            for below in [1e-3, 0.5, 1.0, 1.0 + 1e-12, 2.0, 2.5, 100.0] {
                let got = pairs_within(&boxes, below, &mut Budget::unlimited(), &Stop::new());
                assert_eq!(got.unwrap(), scan(&boxes, below), "{below}");
            }
        }
    }

    /// As much for boxes anywhere, some of them missing, at lengths equal to the distance of two
    /// of them and one step either side of it, out to where a coordinate rounds by more than a
    /// box is wide.
    #[test]
    fn a_length_equal_to_a_distance_keeps_the_pair_at_any_size() {
        let mut rng = scx_num::hash::Rng::new(822);
        for shift in [0.0, 1.0e3 / 3.0, 1.0e9 / 3.0, 1.0e17 / 3.0] {
            for missing in [0, 7] {
                let boxes: Vec<Option<Extent3d>> = (0..40)
                    .map(|i| {
                        let mut to = |s: f64| [0; 3].map(|_| s * rng.next_signed_unit());
                        let (c, d) = (to(10.0), to(1.0));
                        let p = Point3::new(shift + c[0], c[1] - shift, c[2]);
                        let q = p + Vec3::new(d[0], d[1], d[2]);
                        let [a, b] = [p, q].map(|p| Extent3d::from_point(p).unwrap());
                        let b = a.union(b);
                        (missing == 0 || i % missing != 3).then_some(b)
                    })
                    .collect();
                for k in 1..boxes.len() {
                    let Some((a, b)) = boxes[k - 1].zip(boxes[k]) else {
                        continue;
                    };
                    let gap = a.min_distance(&b);
                    for below in [gap.next_down(), gap, gap.next_up()] {
                        if below <= 0.0 {
                            continue;
                        }
                        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                        let got = pairs_within(&boxes, below, &mut budget, &stop).unwrap();
                        assert_eq!(got, scan(&boxes, below), "{shift} {missing} {below}");
                    }
                }
            }
        }
    }

    /// A few faces and many, each named the way its number asks for: the pairs of a scan that share
    /// no corner; and with a unit too few, or stopped, no answer.
    #[test]
    fn both_ways_name_the_pairs_of_a_scan() {
        for n in [1, 2, 3, 5] {
            let body = holed(n, Point3::new(0.0, 0.0, 0.0));
            let faces: Vec<Face<'_>> = body.faces().collect();
            let corners: Vec<_> = faces.iter().map(|f| corners_of(*f)).collect();
            let boxes: Vec<_> = faces.iter().map(|f| f.bounding_box()).collect();
            for below in [0.5, 1.0, 2.0, 100.0] {
                let ask = |budget: &mut Budget, stop: &Stop| {
                    near_pairs(&faces, &corners, below, budget, stop)
                };
                let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                let mut want = scan(&boxes, below);
                want.retain(|&(i, j)| corners[i].is_disjoint(&corners[j]));
                assert_eq!(ask(&mut budget, &stop).unwrap(), want, "{n} {below}");
                assert!(matches!(
                    ask(&mut Budget::new(budget.used() - 1), &stop),
                    Err(BodyqError::Exhausted { .. })
                ));
                stop.set();
                assert_eq!(ask(&mut budget, &stop), Err(BodyqError::Cancelled));
            }
        }
    }

    /// Four times the holes take about four times the work to name the pairs, not sixteen times.
    #[test]
    fn the_work_of_the_boxes_grows_with_the_faces() {
        let work = |n: u32| {
            let body = holed(n, Point3::new(0.0, 0.0, 0.0));
            let faces: Vec<Face<'_>> = body.faces().collect();
            let mut budget = Budget::unlimited();
            let corners: Vec<_> = faces.iter().map(|f| corners_of(*f)).collect();
            near_pairs(&faces, &corners, 0.5, &mut budget, &Stop::new()).unwrap();
            budget.used()
        };
        let (few, many) = (work(6), work(12));
        assert!(many <= 5 * few, "{few} {many}");
    }
}
