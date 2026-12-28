// Written for solidcorex. Apache-2.0.
//! The rims a concave line round reaches over past its ends' cuts (row PF10771).

use std::collections::BTreeSet;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::{Continued, Cut, FillWall, Round, at_ends};
use crate::{Bend, InsertError, Plan};

/// The walls past a rim of a flat face of the concave line round `r` that its region, up to the
/// ends `cuts`, reaches over and `held` does not name yet (row PF10771): where two rounds' mitre
/// runs out over the rim at a turn, or a rim that lies aslant the edge ends the band part of the
/// way along. The region is kept behind each, continued up, as behind a wall along the edge
/// ([`super::line_fill_walls`]).
///
/// The region lies in the hull of its section's three corners at both ends (a concave round bends
/// in towards the edge), so a wall none of the six is past is not reached. Only a plane that the
/// whole face lies behind is one of these: it takes off the region nothing that stands over the
/// face. The edge and its other foot lie behind it too. Any other rim leaves the region as it was,
/// and what then hangs over it is refused ([`super::sides::lips`]). A rim that ends where the round does
/// is that end's cut.
pub(super) fn past_rims(
    body: &Brep,
    r: &Round,
    cuts: &[Option<Cut>; 2],
    held: &[FillWall],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FillWall>, InsertError> {
    let mut walls: Vec<FillWall> = Vec::new();
    let [Some((a, m)), Some((b, n))] = cuts.map(|c| c.and_then(|c| c.plain())) else {
        return Ok(walls);
    };
    if r.turned.is_some() || r.taper.is_some() || r.walled() {
        return Ok(walls);
    }
    let along = |base: Point3, (at, normal): (Point3, Vec3)| {
        base + r.dir * ((at - base).dot(normal) / r.dir.dot(normal))
    };
    let [fa, fb] = r.feet;
    let hull = [Vec3::new(0.0, 0.0, 0.0), fa, fb]
        .map(|foot| [(a, m), (b, n)].map(|end| along(r.start + foot, end)));
    for (k, f) in r.faces.iter().enumerate() {
        let Some(face) = body.face(*f) else {
            continue;
        };
        if !matches!(face.surface(), Surface::Plane(_)) {
            continue;
        }
        for u in face.uses() {
            budget.charge(1)?;
            stop.check()?;
            let Some(rim) = body.edge(u.record().edge) else {
                continue;
            };
            if rim.id() == r.edge || at_ends(body, r, rim.id()) {
                continue;
            }
            for g in rim.fins().map(|x| x.face).filter(|g| g != f) {
                if held.iter().chain(&walls).any(|w| w.face == g) {
                    continue;
                }
                let Some(wall @ Continued::Plane { at, normal }) = Continued::of(body, g, r.dir)
                else {
                    continue;
                };
                let past = |q: &Point3| (*q - at).dot(normal);
                let [edge, feet @ ..] = &hull;
                let (Some(rail), Some(other)) = (feet.get(k), feet.get(1 - k)) else {
                    continue;
                };
                let reached = rail.iter().any(|q| past(q) > tol);
                let kept = edge.iter().chain(other).all(|q| past(q) <= -tol);
                if !(reached && kept) {
                    continue;
                }
                if face_behind(face, (at, normal), tol, budget, stop)? {
                    walls.push(FillWall {
                        wall,
                        face: g,
                        within: None,
                    });
                }
            }
        }
    }
    Ok(walls)
}

/// Whether the flat face `floor` is a plate the whole plan stands on: every edge blended runs along it,
/// each concave, and the whole of it lies behind the flat wall across every other edge of it. What
/// a blend has past such a rim is cut off by that wall, continued up ([`past_rims`]), however far
/// it runs.
pub(crate) fn plate(
    body: &Brep,
    plan: &Plan,
    floor: FaceId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let Some(face) = body.face(floor) else {
        return Ok(false);
    };
    if !matches!(face.surface(), Surface::Plane(_)) {
        return Ok(false);
    }
    let mut feet: BTreeSet<EdgeId> = BTreeSet::new();
    for c in plan.chains() {
        if c.bend() != Bend::Concave {
            return Ok(false);
        }
        for e in c.chain().links().iter().flat_map(|l| l.pieces().iter()) {
            budget.charge(1)?;
            stop.check()?;
            if !body.edge_faces(e).contains(&floor) {
                return Ok(false);
            }
            feet.insert(e);
        }
    }
    let mut read: BTreeSet<FaceId> = BTreeSet::new();
    for rim in face.uses().map(scx_brep::Use::edge) {
        budget.charge(1)?;
        stop.check()?;
        if feet.contains(&rim.id()) {
            continue;
        }
        for g in rim.fins().map(|x| x.face) {
            if !read.insert(g) {
                continue;
            }
            // (the floor on both sides, a line drawn on it, is no rim that ends it)
            let wall = body.face(g).filter(|_| g != floor);
            let (Some(Surface::Plane(p)), Some(normal)) = (
                wall.map(scx_brep::Face::surface),
                crate::runout::outward(body, g),
            ) else {
                if g == floor {
                    continue;
                }
                return Ok(false);
            };
            if !face_behind(face, (p.frame().origin(), normal), tol, budget, stop)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Whether the flat face `f` lies behind the plane through `at` whose normal is `normal`: its
/// straight edges by their ends, any other edge all along.
fn face_behind(
    f: scx_brep::Face<'_>,
    (at, normal): (Point3, Vec3),
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let Some(out) = normal.normalized() else {
        return Ok(false);
    };
    for e in f.uses().map(scx_brep::Use::edge) {
        budget.charge(1)?;
        stop.check()?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return Ok(false);
        };
        let most = if matches!(curve, Curve::Line(_)) {
            let height = |p: Point3| (p - at).dot(normal);
            height(e.start().point()).max(height(e.end().point()))
        } else {
            match curve.heights_over(*interval, at, out, tol, budget, stop) {
                Ok(Some(h)) => h.most.hi,
                Err(CurveError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(InsertError::Stopped),
                Ok(None) | Err(_) => return Ok(false),
            }
        };
        if most > tol {
            return Ok(false);
        }
    }
    Ok(true)
}
