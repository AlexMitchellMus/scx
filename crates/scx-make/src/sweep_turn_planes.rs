// Written for solidcorex. Apache-2.0.
//! The whole-body turn of a body bounded by planes at any angle to the axis: the body united
//! with the solid each front piece of its faces sweeps (the pin's `swept_volume`, its prism
//! route; `solidcore-ops` `swept_volume` and `solidcore::sweep::swept_volume`).
//!
//! Under a turn about the unit axis `k` through `o`, a point `x` moves with the velocity
//! `v(x) = k x (x - o)`. On a plane with outward unit normal `n`,
//! `n . v = (x - o) . (n x k)`: affine in `x`, zero on the plane through the axis square to
//! `m = n x k` (the pin's `plane_turned`, the face's characteristic). Each face is cut there:
//! the piece where `n . v > 0` is a **front** piece, leaving the body as it turns. A face
//! square to the axis (`m = 0`) moves along itself and has no front piece.
//!
//! A point of the swept solid outside the body was last in the body where its orbit left
//! it, across a front piece, so the swept solid is the body united with the solid each front
//! piece sweeps ([`turned_piece`]: the piece, its turned copy and its edges' surfaces of
//! revolution; one to one because the turn crosses the piece's plane one way over it and
//! stops short of a whole turn). The pin unites the same pieces (`union_all`); where it first
//! certifies an envelope shell (a convex body turned about a parallel axis, `turn_meets_once`)
//! scx takes the revolved route (`sweep_revolved`) before reaching here, so that branch is
//! not needed on this route.
//!
//! **Decided up front.** Every face must be a plane with straight edges (a face on another
//! surface goes to the other routes and is refused there), no vertex may lie on the axis
//! (the pin's `Refusal::OnAxis`), and the turn must fall short of a whole one by more than the
//! resolution at the body's reach (the pin's `Refusal::WholeTurn`). The sign of `n . v` over a
//! straight-edged face is read exactly at its corners, so a face is wholly front, wholly not,
//! or cut, with no sampling.
//!
//! The pieces' walls are exact: a plane where an edge meets or parallels the axis, a cone or
//! cylinder, and where it is skew to the axis the procedural revolution of the line, a
//! one-sheet hyperboloid, which the Boolean reads by its closed form
//! (`scx_surface::reads_exactly`). Where two pieces' walls meet in a contact the face-face
//! stage does not trace yet, the union refuses by its own name.

use core::f64::consts::TAU;

use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, Face, FaceId, FaceSide};
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, RegionOp, Segment};
use scx_surface::{Plane, Surface};

use crate::face::{Bound, face as face_on};
use crate::sweep_selected::turned_piece;
use crate::sweep_solid::{
    Route, SweepSolidError, SweepSolidRefusal, SweepSolidUnsupported, Swept, face_region,
};

/// Whether this route takes `body`: every face a plane bounded by straight edges.
pub(crate) fn takes(body: &Brep) -> bool {
    body.faces().all(|face| {
        matches!(face.surface(), Surface::Plane(_))
            && face.loops().all(|lp| {
                lp.uses().all(|u| {
                    matches!(
                        u.edge().shape(),
                        EdgeShape::Curve {
                            curve: Curve::Line(_),
                            ..
                        }
                    )
                })
            })
    })
}

/// The solid `body` (every face a plane with straight edges, [`takes`]) fills as it turns by
/// `angle` radians (positive) about the line through `origin` along the unit `k` (the module
/// docs). `misfit` is the face that sent the body here, named by the whole-turn refusal.
pub(crate) fn turn(
    body: &Brep,
    origin: Point3,
    k: Vec3,
    angle: f64,
    misfit: FaceId,
    cx: &mut Cx<'_>,
) -> Result<Swept, SweepSolidError> {
    let doc = *cx.doc;
    let res = doc.resolution();
    let zone = res.zone().mm();
    let off_axis = |p: Point3| (p - origin).cross(k).length();
    let mut reach: f64 = 0.0;
    for v in body.vertices() {
        let r = off_axis(v.point());
        if r <= zone {
            return Err(SweepSolidError::Refused(SweepSolidRefusal::OnAxis {
                vertex: v.id(),
            }));
        }
        reach = reach.max(r);
    }
    if angle * reach <= zone {
        return Err(SweepSolidError::Refused(SweepSolidRefusal::Turn {
            origin: [origin.x, origin.y, origin.z],
            axis: [k.x, k.y, k.z],
            angle,
        }));
    }
    // A whole turn (or one within the resolution of it) has no prism of a front piece that
    // stays one to one; the pin refuses it (`WholeTurn`).
    if (TAU - angle) * reach <= zone {
        return Err(SweepSolidError::Unsupported(
            SweepSolidUnsupported::Turned { face: misfit },
        ));
    }
    let mut pieces: Vec<Brep> = Vec::new();
    for face in body.faces() {
        let Surface::Plane(plane) = face.surface() else {
            return Err(SweepSolidError::Unsupported(
                SweepSolidUnsupported::Turned { face: face.id() },
            ));
        };
        let solid = |side| face.shell(side).region().is_solid();
        let ns = plane.frame().z().as_vec();
        let n = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
            (false, true) => ns,
            (true, false) => -ns,
            _ => {
                return Err(SweepSolidError::Refused(SweepSolidRefusal::NotSolid {
                    face: face.id(),
                }));
            }
        };
        let m = n.cross(k);
        if m.length() <= crate::sweep_solid::PARALLEL {
            // square to the axis: the turn moves it along itself
            continue;
        }
        // `n . v` at the face's corners: exact over straight edges, `f` being affine.
        let (lo, hi) = corners(face)
            .map(|p| (p - origin).dot(m))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), f| {
                (lo.min(f), hi.max(f))
            });
        // `f` scaled to millimetres of a point's travel per radian of the turn's lean
        let scale = m.length();
        if hi <= zone * scale {
            continue;
        }
        if lo >= -zone * scale {
            // wholly front: the face itself, moving to its outward side
            let s = if n.dot(ns) > 0.0 { 1.0 } else { -1.0 };
            pieces.push(turned_piece(face, origin, k, angle, s, cx)?);
            continue;
        }
        for region in front_pieces(face, n, origin, m, cx)? {
            let frame = face_frame(face, n)?;
            let sheet = face_on(
                &Surface::Plane(Plane::new(frame)),
                &Bound::Region(region),
                cx,
            )?;
            let piece = sheet.body.faces().next().ok_or(SweepSolidError::Defect {
                why: "a front piece's sheet has no face",
            })?;
            pieces.push(turned_piece(piece, origin, k, angle, 1.0, cx)?);
        }
    }
    let count = pieces.len();
    // perf: a body refused here was refused up front before (`Turned`, under a millisecond);
    // now the pieces are built and the union decides, so a pair of walls the face-face stage
    // does not trace yet (two turned walls meeting where their contact is singular) refuses
    // after the union's work: 6 to 9 s on brep-bench's creased bar and bar end. The geometry
    // that decides it (adjacent pieces' walls meeting along a vertex's orbit) is not read up
    // front yet.
    let refs: Vec<&Brep> = pieces.iter().collect();
    let body = if refs.is_empty() {
        body.clone()
    } else {
        boolean_all(body, &refs, BooleanOp::Union, cx)?.body
    };
    Ok(Swept {
        body,
        route: Route::TurnFaces,
        pieces: count,
    })
}

/// The face's corners, each vertex of its loops once per use.
fn corners(face: Face<'_>) -> impl Iterator<Item = Point3> + '_ {
    face.loops()
        .flat_map(|lp| lp.uses().map(|u| u.start().point()).collect::<Vec<_>>())
}

/// A frame in the face's plane whose `z` is the outward normal `n`.
fn face_frame(face: Face<'_>, n: Vec3) -> Result<Frame, SweepSolidError> {
    let Surface::Plane(plane) = face.surface() else {
        return Err(SweepSolidError::Defect {
            why: "a front piece's face is not planar",
        });
    };
    let f = plane.frame();
    Frame::new(f.origin(), n, f.x().as_vec()).ok_or(SweepSolidError::Defect {
        why: "a face's frame has parallel axes",
    })
}

/// The pieces of `face` where `(x - origin) . m > 0` (its front, `m = n x k`), as regions in
/// [`face_frame`]: the face's region intersected with that half-plane, closed by a rectangle
/// past the face's extent.
fn front_pieces(
    face: Face<'_>,
    n: Vec3,
    origin: Point3,
    m: Vec3,
    cx: &mut Cx<'_>,
) -> Result<Vec<Region>, SweepSolidError> {
    let res = cx.doc.resolution();
    let frame = face_frame(face, n)?;
    let region = face_region(face, &frame, res, cx.scratch)?;
    let o = frame.origin();
    let (ex, ey) = (frame.x().as_vec(), frame.y().as_vec());
    // `f(X, Y) = c0 + a X + b Y` in the frame
    let (c0, a, b) = ((o - origin).dot(m), ex.dot(m), ey.dot(m));
    let g2 = a * a + b * b;
    if g2 <= 0.0 {
        return Err(SweepSolidError::Defect {
            why: "a cut face's plane holds its characteristic's normal",
        });
    }
    let g = g2.sqrt();
    let (gx, gy) = (a / g, b / g);
    // the foot of the frame's origin on the line `f = 0`, and the line's direction
    let p0 = Point2::new(-c0 * a / g2, -c0 * b / g2);
    let (tx, ty) = (-gy, gx);
    // past every corner of the face and the foot
    let mut big: f64 = fmath::hypot(p0.x, p0.y);
    for p in corners(face) {
        let d = p - o;
        big = big.max(fmath::hypot(d.dot(ex), d.dot(ey)));
    }
    let l = 4.0 * big + 1.0;
    let at = |s: f64, h: f64| Point2::new(p0.x + s * tx + h * gx, p0.y + s * ty + h * gy);
    let quad = [at(-l, 0.0), at(-l, 2.0 * l), at(l, 2.0 * l), at(l, 0.0)];
    let segs = quad
        .iter()
        .zip(quad.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let half = Region::new(segs, Vec::new(), res).map_err(|e| SweepSolidError::Make(e.into()))?;
    let mut budget = cx.budget();
    let out = scx_planar::boolean(
        &[&region],
        &[&half],
        RegionOp::Intersect,
        res,
        &mut budget,
        cx.stop,
    )
    .map_err(SweepSolidError::Planar)?;
    Ok(out.into_iter().map(|p| p.region).collect())
}
