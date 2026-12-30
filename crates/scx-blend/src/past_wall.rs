// Written for solidcorex. Apache-2.0.
//! What stands on a wall that a cut leaves the part through (row `PF8065`).
//!
//! A chamfer or round wider than the face beside its edge comes out through the wall past that face.
//! Its cut is a prism that goes on beyond the wall, where the part has nothing, and took a peg standing
//! there with it, or a part of it. Where the prism meets something that rises from such a wall, the cut
//! is ended at the wall's plane.
//!
//! **What is a wall past the faces.** A flat face along the edge, reached from the edge's two faces over
//! sharp convex edges, with all of those two faces behind its plane, and all of the wall it was reached
//! over. So ending the cut at the plane takes nothing from it on the faces it is made on, nor on a wall
//! before this one. A pocket's side in any of them is none: the face goes on at both sides of its plane.
//!
//! Under [`crate::WallFoot::CutUnder`] an overflow's cut is not ended: the whole section is asked for.
//!
//! **What rises.** The face across a sharp concave edge of the wall, or of a face that carries it on in
//! its plane, over the edge and in the prism's box. The boxes only pick what is asked: the cut ends at
//! the wall where what it takes of the part has some of that face past the wall's plane ([`meets`]). A
//! boss beside the prism, in its box or not, changes nothing. A curved wall is not read: a peg there is
//! cut as before.
//!
//! An edge is read over the part of its curve it is ([`range`]), so where a closed foot has its seam, or
//! how it is divided, makes no difference.
//!
//! perf: PF8065: a blend by a run-out or an overflow reads the edges of its two faces, and those of the
//! walls whose edges are in its cut's box. An overflow with something on such a wall in that box is met
//! with the part once, and one that takes some of it makes a Boolean more, on the cut alone.

use std::collections::BTreeSet;

use scx_brep::{Brep, Changes, Edge, EdgeShape, FaceId, Origin};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::InsertError;
use crate::plan::{Bend, Character, character};

/// How far a wall may lean against the edge, as a sine.
const SQUARE: f64 = 1e-9;

/// The edge a cut runs along.
pub(crate) struct Run<'a> {
    /// The faces the cut is made on.
    pub(crate) sides: &'a BTreeSet<FaceId>,
    pub(crate) origin: Point3,
    /// The edge's unit direction.
    pub(crate) along: Vec3,
    /// Where the edge starts and ends along it from the origin.
    pub(crate) picks: [f64; 2],
    /// How far the cut reaches from the edge.
    pub(crate) size: f64,
}

/// A wall something rises from.
pub(crate) struct Wall {
    pub(crate) face: FaceId,
    /// A point of its plane.
    pub(crate) at: Point3,
    /// The plane's normal out of the part.
    pub(crate) out: Vec3,
    /// The faces that rise from it.
    pub(crate) risers: BTreeSet<FaceId>,
}

/// The least and the most of `e` along `n` from `o`: over its own part of a line, a circle or an
/// ellipse, by its box for another curve, and all where it has none.
pub(crate) fn range(e: Edge<'_>, o: Point3, n: Vec3) -> [f64; 2] {
    if let EdgeShape::Curve { curve, interval } = e.shape()
        && let Some((lo, hi)) = scx_curve::circle_gap::distance_range(curve, *interval, o, n)
    {
        return [lo, hi];
    }
    e.bounding_box()
        .map_or([f64::NEG_INFINITY, f64::INFINITY], |b| {
            b.corners()
                .map(|p| (p - o).dot(n))
                .into_iter()
                .fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], d| {
                    [lo.min(d), hi.max(d)]
                })
        })
}

/// The faces of the body given that the face `f` of a result is of: itself where it kept its id, else
/// its origins, and what a merge joined to it.
pub(crate) fn given(changes: &Changes, f: FaceId) -> Vec<FaceId> {
    let mut from: Vec<FaceId> = match changes.faces.origins(f) {
        None => vec![f],
        Some(from) => faces_in(from.as_slice()).collect(),
    };
    if let Ok(k) = changes
        .faces
        .merged
        .binary_search_by_key(&f, |m| m.survivor)
        && let Some(m) = changes.faces.merged.get(k)
    {
        from.extend(m.absorbed.iter().copied().chain(faces_in(&m.taken)));
    }
    from
}

fn faces_in(from: &[Origin]) -> impl Iterator<Item = FaceId> + '_ {
    from.iter().filter_map(|o| match *o {
        Origin::Face(f) => Some(f),
        _ => None,
    })
}

/// Whether `taken`, what a cut takes of the part, has some of one of `risers`: past the plane through a
/// point with a normal, where one is given. `steps` lead from it back to the body the risers are of, the
/// last first.
///
/// # Errors
///
/// A spent budget and a stop.
pub(crate) fn meets(
    taken: &Brep,
    steps: &[&Changes],
    risers: &BTreeSet<FaceId>,
    past: Option<(Point3, Vec3)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let zone = taken.resolution().zone().mm();
    for f in taken.faces() {
        stop.check()?;
        let mut from = vec![f.id()];
        for step in steps {
            from = from.into_iter().flat_map(|w| given(step, w)).collect();
            budget
                .charge(1 + from.len() as u64)
                .map_err(InsertError::Exhausted)?;
        }
        if !from.iter().any(|w| risers.contains(w)) {
            continue;
        }
        let Some((at, n)) = past else {
            return Ok(true);
        };
        for e in f.uses().map(scx_brep::Use::edge) {
            pay_edge(e, budget, stop)?;
            if range(e, at, n)[1] > zone {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// The price of reading `e` and its box: a unit, and one for each pole its curve has.
///
/// # Errors
///
/// A spent budget and a stop.
pub(crate) fn pay_edge(e: Edge<'_>, budget: &mut Budget, stop: &Stop) -> Result<(), InsertError> {
    let poles = match e.shape() {
        EdgeShape::Curve {
            curve: Curve::Nurbs(n),
            ..
        } => n.points().len(),
        _ => 0,
    };
    stop.check()?;
    budget
        .charge(1 + poles as u64)
        .map_err(InsertError::Exhausted)
}

/// The walls past the faces of `run` that something rises from inside `reach`, the box of what the cut
/// takes or of its prism (module docs), one for each plane. Whether the cut takes any of it is for
/// [`meets`].
///
/// # Errors
///
/// A spent budget and a stop.
pub(crate) fn walls(
    body: &Brep,
    run: &Run<'_>,
    reach: &Extent3d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Wall>, InsertError> {
    let zone = body.resolution().zone().mm();
    let over = |e: Edge<'_>| {
        let [lo, hi] = range(e, run.origin, run.along);
        hi > run.picks[0] + zone && lo < run.picks[1] - zone
    };
    let near = |e: Edge<'_>| {
        e.bounding_box()
            .is_none_or(|b| !b.are_disjoint(reach, zone))
    };
    let bend = |e: Edge<'_>, budget: &mut Budget| {
        character(body, e.id(), run.size, budget, stop).map_err(InsertError::Plan)
    };
    let mut found: Vec<Wall> = Vec::new();
    let mut seen: BTreeSet<FaceId> = run.sides.clone();
    let mut todo: Vec<FaceId> = run.sides.iter().copied().collect();
    while let Some(from) = todo.pop() {
        for e in edges(body, from) {
            pay_edge(e, budget, stop)?;
            if !over(e) || !near(e) {
                continue;
            }
            let next: Vec<FaceId> = e
                .fins()
                .map(|f| f.face)
                .filter(|f| !seen.contains(f))
                .collect();
            if next.is_empty() || bend(e, budget)? != Character::Sharp(Bend::Convex) {
                continue;
            }
            for wall in next {
                if !seen.insert(wall) {
                    continue;
                }
                let Some((at, n)) = plane(body, wall, budget, stop)? else {
                    continue;
                };
                if n.dot(run.along).abs() > SQUARE
                    || !behind(body, run.sides, (at, n), budget, stop)?
                    || !behind(body, &BTreeSet::from([from]), (at, n), budget, stop)?
                {
                    continue;
                }
                todo.push(wall);
                // the wall, and the faces that carry it on in its plane
                let mut flat = vec![wall];
                let mut risers: BTreeSet<FaceId> = BTreeSet::new();
                while let Some(f) = flat.pop() {
                    for e in edges(body, f) {
                        pay_edge(e, budget, stop)?;
                        if !over(e) || !near(e) {
                            continue;
                        }
                        match bend(e, budget)? {
                            Character::Sharp(Bend::Concave) => {
                                risers.extend(e.fins().map(|x| x.face).filter(|&g| g != f));
                            }
                            Character::Sharp(Bend::Convex) => {}
                            Character::Smooth => {
                                for g in e.fins().map(|x| x.face) {
                                    if seen.contains(&g) {
                                        continue;
                                    }
                                    if let Some((q, m)) = plane(body, g, budget, stop)?
                                        && (q - at).dot(n).abs() <= zone
                                        && (m - n).length() <= SQUARE
                                    {
                                        seen.insert(g);
                                        flat.push(g);
                                        todo.push(g);
                                    }
                                }
                            }
                        }
                    }
                }
                if !risers.is_empty() {
                    found.push(Wall {
                        face: wall,
                        at,
                        out: n,
                        risers,
                    });
                }
            }
        }
    }
    Ok(found)
}

fn edges(body: &Brep, f: FaceId) -> impl Iterator<Item = Edge<'_>> {
    body.face(f)
        .into_iter()
        .flat_map(scx_brep::Face::uses)
        .map(scx_brep::Use::edge)
}

/// A point of the plane `f` is, or is proved to be, and its normal out of the part.
fn plane(
    body: &Brep,
    f: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point3, Vec3)>, InsertError> {
    let near = 1e-3 * body.resolution().zone().mm();
    budget.charge(1).map_err(InsertError::Exhausted)?;
    let read = crate::flat::read_as(body, f, near, budget, stop)
        .map_err(|h| InsertError::Plan(h.into()))?;
    let (Some(Surface::Plane(p)), Some(face)) = (read, body.face(f)) else {
        return Ok(None);
    };
    Ok(crate::gap_under::out_of(&face, &p).map(|n| (p.frame().origin(), n)))
}

/// Whether every edge of `faces` lies behind the plane through `at` with the normal `n`. A curve that
/// is asked by its box ([`range`]) can be missed, never taken wrongly.
fn behind(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    (at, n): (Point3, Vec3),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let zone = body.resolution().zone().mm();
    for e in faces.iter().flat_map(|&f| edges(body, f)) {
        pay_edge(e, budget, stop)?;
        if range(e, at, n)[1] > zone {
            return Ok(false);
        }
    }
    Ok(true)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{Cx, PlainCx};
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    use super::*;

    fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        f(&mut PlainCx::new().cx(&doc))
    }

    /// A block 10 x 10 x 12 at the origin, with a pin of radius 0.8 on its side at x = 0, about z = 7.4
    /// and with its seam turned `seam` degrees from there; the foot's circle.
    fn pinned(seam: f64) -> (Brep, scx_brep::EdgeId) {
        let block = with(|cx| {
            let at = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, [10.0, 10.0, 12.0].map(Length::from_mm), cx)
        });
        let (sin, cos) = fmath::sin_cos(seam.to_radians());
        let pin = with(|cx| {
            let at = Point3::new(0.0, 5.0, 7.4);
            let at = Frame::new(at, -Vec3::X, Vec3::Z * cos + Vec3::Y * sin).unwrap();
            scx_make::cylinder(&at, Length::from_mm(0.8), Length::from_mm(2.0), cx)
        });
        let (block, pin) = (block.unwrap().body, pin.unwrap().body);
        let b = with(|cx| boolean(&block, &pin, BooleanOp::Union, cx))
            .unwrap()
            .body;
        let foot = b
            .edges()
            .find(|e| {
                matches!(e.shape(), EdgeShape::Curve { curve: Curve::Circle(c), .. }
                    if c.frame().origin().x.abs() < 1e-9)
            })
            .unwrap()
            .id();
        (b, foot)
    }

    /// How many walls something rises from past the block's side at y = 0, for a cut along its edge at
    /// the origin over `picks`.
    fn found(b: &Brep, picks: [f64; 2]) -> usize {
        let side =
            |f: &scx_brep::Face<'_>| f.uses().all(|u| u.edge().start().point().y.abs() < 1e-9);
        let sides: BTreeSet<FaceId> = b.faces().filter(side).map(scx_brep::Face::id).collect();
        assert_eq!(sides.len(), 1);
        let run = Run {
            sides: &sides,
            origin: Point3::ORIGIN,
            along: Vec3::Z,
            picks,
            size: 9.0,
        };
        let mut boxes = b.faces().filter_map(scx_brep::Face::bounding_box);
        let first = boxes.next().unwrap();
        let reach = boxes.fold(first, Extent3d::union);
        let mut budget = Budget::unlimited();
        walls(b, &run, &reach, &mut budget, &Stop::new())
            .unwrap()
            .len()
    }

    /// A round foot from 6.6 to 8.2 stands over the picks up to 7 wherever its seam is, also where both
    /// ends of its circle, or of each arc it is divided into, are past them; and over none that end at 6.
    #[test]
    fn a_round_foot_is_read_over_all_of_its_arc() {
        for seam in [0.0, 30.0, 90.0, 180.0, 217.0, 270.0] {
            let (b, foot) = pinned(seam);
            let EdgeShape::Curve { interval, .. } = b.edge(foot).unwrap().shape() else {
                panic!("a circle")
            };
            let mut divided = Vec::new();
            for part in [0.05, 0.5, 0.9] {
                let t = interval.min() + part * (interval.max() - interval.min());
                let cut = with(|cx| scx_local::split_edge(&b, foot, t, cx)).unwrap();
                divided.push(cut.done.body);
            }
            for b in divided.iter().chain([&b]) {
                assert_eq!(found(b, [0.0, 7.0]), 1, "{seam}");
                assert_eq!(found(b, [8.0, 12.0]), 1, "{seam}");
                assert_eq!(found(b, [0.0, 6.0]), 0, "{seam}");
                assert_eq!(found(b, [8.5, 12.0]), 0, "{seam}");
            }
        }
    }
}
