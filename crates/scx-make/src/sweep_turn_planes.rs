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
//! stops short of a whole turn). Wholly front faces joined along shared edges sweep as one
//! piece where every orbit meets their patch at most once ([`meets_once`]): its walls stand
//! only on the patch's rim, so no two pieces stand on one wall (beyond the pin, which sweeps
//! face by face; there the union met singular contacts between the twin walls, SD50). The pin
//! unites the same pieces (`union_all`); where it first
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
use crate::sweep_selected::{turned_patch, turned_piece};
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
    let mut whole: Vec<(Face<'_>, f64)> = Vec::new();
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
            // wholly front: the face itself, moving to its outward side, swept with the
            // wholly front faces it is joined to (below)
            let s = if n.dot(ns) > 0.0 { 1.0 } else { -1.0 };
            whole.push((face, s));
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
    // The wholly front faces, joined along their shared edges into patches: a patch every
    // orbit meets at most once sweeps one solid with walls only on its boundary, so no two
    // pieces stand on one wall; any other patch sweeps face by face.
    for patch in patches(&whole) {
        if patch.len() > 1 && meets_once(&patch, origin, k, zone) {
            pieces.push(turned_patch(&patch, origin, k, angle, cx)?);
        } else {
            for &(face, s) in &patch {
                pieces.push(turned_piece(face, origin, k, angle, s, cx)?);
            }
        }
    }
    let count = pieces.len();
    // perf: a body refused here was refused up front before (`Turned`, under a millisecond);
    // now the pieces are built and the union decides, so a pair of walls the face-face stage
    // does not trace yet (two turned walls meeting where their contact is singular) refuses
    // after the union's work (SD50): brep-bench's creased bar (13.2G instructions:u for the
    // whole case) and bar end (63.6G) still do, their twin walls standing on cut faces'
    // pieces, which are not joined into patches yet. The geometry that decides it (adjacent
    // pieces' walls meeting along a vertex's orbit) is not read up front yet.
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

/// The faces of `whole` joined into patches by the edges they share, each patch in the order
/// the faces came.
fn patches<'a>(whole: &[(Face<'a>, f64)]) -> Vec<Vec<(Face<'a>, f64)>> {
    let meet = |f: Face<'_>, g: Face<'_>| {
        f.uses().any(|u| {
            let e = u.edge().id();
            g.uses().any(|w| w.edge().id() == e)
        })
    };
    let mut out = Vec::new();
    let mut left = whole.to_vec();
    while let Some((&seed, tail)) = left.split_first() {
        let mut group = vec![seed];
        let mut rest = tail.to_vec();
        loop {
            let (join, keep): (Vec<_>, Vec<_>) = rest
                .into_iter()
                .partition(|&(f, _)| group.iter().any(|&(g, _)| meet(f, g)));
            rest = keep;
            if join.is_empty() {
                break;
            }
            group.extend(join);
        }
        out.push(group);
        left = rest;
    }
    out
}

/// Whether every orbit of the turn about the line through `origin` along the unit `k` meets
/// the patch at most once, the patch being wholly front planar faces with straight edges:
/// then the patch's prism `R(t) p` (`p` in the patch, `t` short of a whole turn) is one to one.
///
/// An orbit is a circle about the axis, named by its height `z` and its radius squared `w`,
/// so it meets the patch twice exactly where the map `p -> (w, z)` (the orbit space) takes
/// two points of the patch to one. On each wholly front face that map is one to one and
/// regular (the turn crosses the face's plane one way, as for a single piece), and across an
/// edge or a vertex the faces share it stays so (the patch is crossed outward at every
/// point, so near any point of it the patch is a graph over the orbits). A regular map of a
/// closed disc into the plane that is one to one on the disc's boundary is one to one on the
/// disc. So the certificate is: the patch is a disc (its faces single loops, its boundary
/// one cycle through each of its vertices once, and Euler's `V - E + F = 1`), and the images
/// of its boundary edges meet only where adjacent edges share their vertex.
///
/// The image of a segment `p + s d` is exact: `z = z0 + s dz`, `w = |r|^2 - z^2` with `r`
/// the segment's offset from `origin`, a quadratic in `s`. Two segments' images meet where
/// the heights agree (one parameter linear in the other) and the radii squared agree (a
/// quadratic). The test keeps a margin of the resolution's zone in space on every side, so
/// a near meeting is not certified and the patch sweeps face by face. The pin certifies its
/// envelope shell by a sufficient test of the same kind (`turn_meets_once`: each orbit meets
/// a convex solid of revolution in one arc); this one is for plane patches, which the pin
/// sweeps face by face.
fn meets_once(patch: &[(Face<'_>, f64)], origin: Point3, k: Vec3, zone: f64) -> bool {
    if patch.iter().any(|(f, _)| f.loops().count() != 1) {
        return false;
    }
    // every use of the patch, and how many uses each edge has in it
    let uses: Vec<_> = patch.iter().flat_map(|(f, _)| f.uses()).collect();
    let count = |e| uses.iter().filter(|u| u.edge().id() == e).count();
    if uses.iter().any(|u| count(u.edge().id()) > 2) {
        return false;
    }
    let rim: Vec<_> = uses
        .iter()
        .filter(|u| count(u.edge().id()) == 1)
        .copied()
        .collect();
    // the rim as one cycle through each of its vertices once: one rim use leaves each
    let Some(&first) = rim.first() else {
        return false;
    };
    let mut cycle = vec![first];
    while let Some(last) = cycle.last() {
        let at = last.end().id();
        if at == first.start().id() {
            break;
        }
        let mut next = rim.iter().filter(|u| u.start().id() == at);
        let (Some(&u), None) = (next.next(), next.next()) else {
            return false;
        };
        if cycle.len() >= rim.len() {
            return false;
        }
        cycle.push(u);
    }
    if cycle.len() != rim.len() {
        return false;
    }
    let mut vertices: Vec<_> = uses.iter().map(|u| u.start().id()).collect();
    vertices.sort_unstable();
    vertices.dedup();
    let mut edges: Vec<_> = uses.iter().map(|u| u.edge().id()).collect();
    edges.sort_unstable();
    edges.dedup();
    let euler = vertices.len() as i64 - edges.len() as i64 + patch.len() as i64;
    if euler != 1 {
        return false;
    }
    let n = cycle.len();
    for (i, ui) in cycle.iter().enumerate() {
        for (j, uj) in cycle.iter().enumerate().skip(i + 1) {
            let (p, q) = (ui.start().point(), ui.end().point());
            let (a, b) = (uj.start().point(), uj.end().point());
            let clear = if j == i + 1 {
                // `q` is `a`: the edges meet there
                adjacent_clear(q, p, b, origin, k, zone)
            } else if i == 0 && j == n - 1 {
                adjacent_clear(p, q, a, origin, k, zone)
            } else {
                apart(&Seg::new(p, q, origin, k), &Seg::new(a, b, origin, k), zone)
            };
            if !clear {
                return false;
            }
        }
    }
    true
}

/// A segment's image in the orbit space: `z(s) = z0 + dz s` and `w(s) = c + b s + a s^2`
/// for `s` in `[0, 1]`, and its length.
struct Seg {
    z0: f64,
    dz: f64,
    w: [f64; 3],
    len: f64,
}

impl Seg {
    fn new(p: Point3, q: Point3, origin: Point3, k: Vec3) -> Self {
        let r = p - origin;
        let d = q - p;
        let (z0, dz) = (r.dot(k), d.dot(k));
        // |r + s d|^2 - (z0 + s dz)^2
        let c = r.dot(r) - z0 * z0;
        let b = 2.0 * (r.dot(d) - z0 * dz);
        let a = d.dot(d) - dz * dz;
        Self {
            z0,
            dz,
            w: [c, b, a],
            len: d.length(),
        }
    }

    fn z(&self, s: f64) -> f64 {
        self.z0 + self.dz * s
    }

    fn w(&self, s: f64) -> f64 {
        let [c, b, a] = self.w;
        c + s * (b + s * a)
    }

    /// Its parameter widened by the zone at each end.
    fn widened(&self, zone: f64) -> (f64, f64) {
        let e = zone / self.len.max(zone);
        (-e, 1.0 + e)
    }

    /// The least and most of `w` over `[a, b]` (an end, or the quadratic's vertex).
    fn w_range(&self, a: f64, b: f64) -> (f64, f64) {
        let [_, bb, aa] = self.w;
        let (wa, wb) = (self.w(a), self.w(b));
        let (mut lo, mut hi) = (wa.min(wb), wa.max(wb));
        if aa != 0.0 {
            let x = -bb / (2.0 * aa);
            if x > a && x < b {
                lo = lo.min(self.w(x));
                hi = hi.max(self.w(x));
            }
        }
        (lo, hi)
    }
}

/// The margin on `w` (a radius squared) for a margin of `zone` on the radius, at radii up to
/// that of the segments' farthest end plus their lengths.
fn w_margin(e: &Seg, f: &Seg, zone: f64) -> f64 {
    let far = [e.w(0.0), e.w(1.0), f.w(0.0), f.w(1.0)]
        .into_iter()
        .fold(0.0_f64, f64::max)
        .sqrt()
        + e.len
        + f.len;
    2.0 * far * zone + zone * zone
}

/// The quadratic `q(t) = g.w(alpha + beta t) - h.w(t)` whose zeros are the points of `h` on
/// an orbit through `g`, where `g.z(alpha + beta t) = h.z(t)` (`g` the steeper, `g.dz` not
/// zero): `(alpha, beta, [q0, q1, q2])`.
fn on_orbits(g: &Seg, h: &Seg) -> (f64, f64, [f64; 3]) {
    let alpha = (h.z0 - g.z0) / g.dz;
    let beta = h.dz / g.dz;
    let [gc, gb, ga] = g.w;
    let [hc, hb, ha] = h.w;
    let q2 = ga * beta * beta - ha;
    let q1 = gb * beta + 2.0 * ga * alpha * beta - hb;
    let q0 = gc + gb * alpha + ga * alpha * alpha - hc;
    (alpha, beta, [q0, q1, q2])
}

/// The window of `h`'s parameter, within `(lo, hi)`, where `g`'s parameter `alpha + beta t`
/// stays in `(glo, ghi)`; `None` where it is empty.
fn window(
    alpha: f64,
    beta: f64,
    (glo, ghi): (f64, f64),
    (lo, hi): (f64, f64),
) -> Option<(f64, f64)> {
    let (mut a, mut b) = (lo, hi);
    if beta == 0.0 {
        if alpha < glo || alpha > ghi {
            return None;
        }
    } else {
        let (t1, t2) = ((glo - alpha) / beta, (ghi - alpha) / beta);
        a = a.max(t1.min(t2));
        b = b.min(t1.max(t2));
    }
    (a <= b).then_some((a, b))
}

/// Whether the images of `e` and `f` stay apart by the margin: no points of the two
/// segments (each widened by the zone) on orbits within the zone in height and radius. The
/// heights are matched exactly along the steeper segment (its window widened by the zone in
/// height), and the radii squared compared by the quadratic's least magnitude over the
/// window: its ends, its vertex and its roots, no sampling.
fn apart(e: &Seg, f: &Seg, zone: f64) -> bool {
    let tol = w_margin(e, f, zone);
    let (we, wf) = (e.widened(zone), f.widened(zone));
    if e.dz.abs() <= zone && f.dz.abs() <= zone {
        // both square to the axis within the zone: their height bands and ranges of `w`
        let band = |g: &Seg, (a, b): (f64, f64)| {
            let (z1, z2) = (g.z(a), g.z(b));
            (z1.min(z2) - zone, z1.max(z2) + zone)
        };
        let (ze, zf) = (band(e, we), band(f, wf));
        let (re, rf) = (e.w_range(we.0, we.1), f.w_range(wf.0, wf.1));
        let overlap = ze.0 <= zf.1 && zf.0 <= ze.1 && re.0 - tol <= rf.1 && rf.0 - tol <= re.1;
        return !overlap;
    }
    let (g, h, wg, wh) = if f.dz.abs() > e.dz.abs() {
        (f, e, wf, we)
    } else {
        (e, f, we, wf)
    };
    let (alpha, beta, q) = on_orbits(g, h);
    let slack = zone / g.dz.abs();
    let Some((a, b)) = window(alpha, beta, (wg.0 - slack, wg.1 + slack), wh) else {
        return true;
    };
    let qt = |t: f64| q[0] + t * (q[1] + t * q[2]);
    let mut at = vec![a, b];
    if q[2] != 0.0 {
        at.push(-q[1] / (2.0 * q[2]));
        let disc = q[1] * q[1] - 4.0 * q[2] * q[0];
        if disc >= 0.0 {
            let m = -0.5 * (q[1] + q[1].signum() * disc.sqrt());
            at.push(m / q[2]);
            if m != 0.0 {
                at.push(q[0] / m);
            }
        }
    } else if q[1] != 0.0 {
        at.push(-q[0] / q[1]);
    }
    let at: Vec<f64> = at.into_iter().filter(|&t| t >= a && t <= b).collect();
    let pos = at.iter().any(|&t| qt(t) > tol);
    let neg = at.iter().any(|&t| qt(t) < -tol);
    let near = at.iter().any(|&t| qt(t).abs() <= tol);
    !(near || (pos && neg))
}

/// Whether two rim edges `v -> p` and `v -> q` that share the vertex `v` have images that
/// meet only at `v`'s and leave it apart. Read from `v`, both images start at one point, so
/// the quadratic of [`on_orbits`] has the root `t = 0` exactly; its other root must fall
/// outside the window, the window's far end must stay apart by the margin, and the images
/// must leave `v`'s apart (the linear term past the margin over the edge).
fn adjacent_clear(v: Point3, p: Point3, q: Point3, origin: Point3, k: Vec3, zone: f64) -> bool {
    let (e, f) = (Seg::new(v, p, origin, k), Seg::new(v, q, origin, k));
    let tol = w_margin(&e, &f, zone);
    if e.dz.abs() <= zone && f.dz.abs() <= zone {
        // both square to the axis within the zone, at one height: `w` runs one way along
        // each from `v` (a wholly front face's edge does not pass the axis's foot), and the
        // two must run opposite ways, each past the margin
        let (de, df) = (e.w(1.0) - e.w(0.0), f.w(1.0) - f.w(0.0));
        return de.abs() > tol && df.abs() > tol && de.signum() != df.signum();
    }
    let (g, h) = if f.dz.abs() > e.dz.abs() {
        (&f, &e)
    } else {
        (&e, &f)
    };
    let (alpha, beta, q) = on_orbits(g, h);
    let slack = zone / g.dz.abs();
    let wg = g.widened(zone);
    let Some((_, b)) = window(
        alpha,
        beta,
        (wg.0 - slack, wg.1 + slack),
        (0.0, h.widened(zone).1),
    ) else {
        return true;
    };
    // `q(t) = t (q1 + q2 t)`, `q0` being zero from the shared start
    if q[1].abs() <= tol {
        return false;
    }
    if q[2] != 0.0 {
        let other = -q[1] / q[2];
        if other > 0.0 && other <= b {
            return false;
        }
    }
    let end = b * (q[1] + b * q[2]);
    b <= 0.0 || end.abs() > tol
}
