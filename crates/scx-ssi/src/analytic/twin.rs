// Written for solidcorex. Apache-2.0.
//! Two procedural patches on one surface with one `u` (row PF1560): twin walls.
//!
//! A turned body's swept pieces stand walls on the edges they share. Two sub-patches that
//! meet along an edge each stand a wall on it from that edge's one record, so the two walls'
//! records are equal; an edge split where two sub-patches meet stands two walls on collinear
//! pieces of one line, the revolutions of one line about one axis. Either way the walls are
//! one surface, and the general method, asked where two copies of one surface meet, finds a
//! singular or unresolved valley everywhere. The pin's walls are nets, and its coincidence
//! check (`base_coincidence_check`, whose first test is one surface) takes twin walls as one
//! surface; here the records say so exactly:
//!
//! - **equal records** ([`equal`]): one surface with one uv, the overlap the rectangles both
//!   extents share, as two patches of one net ([`super::overlap::one_net`]);
//! - **revolutions of one line** ([`one_line`]): two revolutions about the same axis (origin
//!   and direction equal to the bit, as one motion records them) whose generators are lines
//!   on one carrier. A revolution's `u` turns from its generator's own half-plane, so `u` is
//!   the same on both, and `v`, a line's own parameter, maps affinely
//!   (`v_a = shift + s v_b`). The second's generator, over its extent's `v`, lies within
//!   `off` of the first's carrier (its ends' distances bound it, a segment's distance from a
//!   line being convex), and a turn about the shared axis keeps every distance, so the
//!   surfaces over the extents are within `off` of each other; the pair is taken only where
//!   `off` is within the tolerance, else it is left to the general method.
//!
//! - **screws of one line** ([`one_screwed_line`], PF1577): two sweeps by one screw (the
//!   motions' records equal) whose generators are lines on one carrier, as the walls two
//!   neighbouring screw prisms stand on the edge their pieces share, each from its own
//!   piece's edge (the generators may run opposite ways). At one net `u` both rows are the
//!   same rigid map of the generators (a turn, a lift and the law's offset along one
//!   direction, the net's arcs the same for both), so `u` is the same on both and `v` maps
//!   affinely as for revolutions; the bound `off` holds as there. A screw is not periodic in
//!   `u` (a turn later is a pitch along), so only the rectangle at the same `u` is read.
//!
//! The overlap is a rectangle per turn of `u` that meets: where both directions overlap with
//! width, a piece with width; where one has width and the other only touches (its gap,
//! carried into distance along the ruling and with `off` added, within the tolerance), a
//! piece of no width at the gap, as touching patches give elsewhere. Patches farther apart in
//! `uv` are left to the general method: apart in `uv` does not bound apart in space here.

use std::sync::Arc;

use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Definition, Generator, Motion, Procedural, Revolution};

use super::overlap::one_net;
use super::{Intersection, Overlap};

/// Two patches of one procedural record over `ae` and `be`: the rectangles both extents
/// share with width (module docs). `None` where the records differ or the patches share no
/// rectangle with width (a touch is left to [`one_line`], then the general method).
pub(super) fn equal(
    x: &Arc<Procedural>,
    ae: &Extent2d,
    y: &Arc<Procedural>,
    be: &Extent2d,
) -> Option<Intersection> {
    if !(Arc::ptr_eq(x, y) || x == y) {
        return None;
    }
    let domain = x.domain();
    let pieces = one_net(ae, be, [domain.u.period(), domain.v.period()])?;
    Some(Intersection::Coincident(pieces))
}

/// A revolution of a line: its axis, its generator's carrier `o + t d`.
struct LineRevolution {
    origin: Point3,
    axis: Vec3,
    o: Point3,
    d: Vec3,
}

fn line_revolution(p: &Procedural) -> Option<LineRevolution> {
    let Definition::Revolution(r) = p.definition() else {
        return None;
    };
    of_revolution(r)
}

fn of_revolution(r: &Revolution) -> Option<LineRevolution> {
    let Generator::Line { origin, direction } = r.generator() else {
        return None;
    };
    Some(LineRevolution {
        origin: r.origin(),
        axis: r.axis().as_vec(),
        o: origin,
        d: direction,
    })
}

/// The distance of `p` from the line `o + t d`.
fn off_line(p: Point3, o: Point3, d: Vec3) -> f64 {
    (p - o).cross(d).length() / d.length()
}

/// Two revolutions of one line about one axis over `ae` and `be`, within `tol` of each
/// other (module docs). `None` where they are not that pair, the second's generator is off
/// the first's carrier by more than `tol`, or the patches neither overlap nor touch nor stand
/// a turn apart (the other closed forms, then the general method, answer those).
pub(super) fn one_line(
    x: &Procedural,
    ae: &Extent2d,
    y: &Procedural,
    be: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let (a, b) = (line_revolution(x)?, line_revolution(y)?);
    if a.origin != b.origin || a.axis != b.axis {
        return None;
    }
    let dd = a.d.dot(a.d);
    if dd.is_nan() || dd <= 0.0 {
        return None;
    }
    let [v0, v1] = [be.min().y, be.max().y];
    let off = off_line(b.o + b.d * v0, a.o, a.d).max(off_line(b.o + b.d * v1, a.o, a.d));
    if off.is_nan() || off > tol {
        return None;
    }
    // v_a = shift + s v_b along the shared carrier
    let (shift, s) = ((b.o - a.o).dot(a.d) / dd, b.d.dot(a.d) / dd);
    if s == 0.0 || !s.is_finite() || !shift.is_finite() {
        return None;
    }
    let (m0, m1) = (shift + s * v0, shift + s * v1);
    let (c0, c1) = (m0.min(m1), m0.max(m1));
    let len = a.d.length();
    // a gap of `g` in the first's `v` is `g len` along the ruling
    let touch_v = (tol - off) / len;
    // a gap in `u` (whole turns `1`) is `TAU rho` at distance `rho` from the axis; the
    // nearest the carrier comes to the axis bounds `rho` from below
    let rho = {
        let w = a.d.cross(a.axis);
        let ww = w.dot(w);
        if ww > 0.0 {
            ((a.o - a.origin).dot(w)).abs() / ww.sqrt()
        } else {
            off_line(a.o, a.origin, a.axis)
        }
    };
    let touch_u = if rho > 0.0 {
        (tol - off) / (core::f64::consts::TAU * rho)
    } else {
        0.0
    };
    let back = |va: f64| (va - shift) / s;
    let mut out = Vec::new();
    for du in [-1.0, 0.0, 1.0] {
        let (u0, u1) = (
            ae.min().x.max(be.min().x + du),
            ae.max().x.min(be.max().x + du),
        );
        let (w0, w1) = (ae.min().y.max(c0), ae.max().y.min(c1));
        let (gu, gv) = (u0 - u1, w0 - w1);
        let piece = if gu < 0.0 && gv < 0.0 {
            ([u0, u1], [w0, w1])
        } else if gu < 0.0 && gv <= touch_v {
            let w = (0.5 * (w0 + w1)).clamp(ae.min().y, ae.max().y);
            ([u0, u1], [w, w])
        } else if gv < 0.0 && gu <= touch_u {
            let u = (0.5 * (u0 + u1)).clamp(ae.min().x, ae.max().x);
            ([u, u], [w0, w1])
        } else if apart_around(gu, rho, tol) {
            // every point of this turn's copy is more than `tol` from the first patch
            continue;
        } else {
            // near in `u` but apart in `v`, or touching at a corner: not read here
            return None;
        };
        let ([u0, u1], [w0, w1]) = piece;
        let corners = [(u0, w0), (u1, w0), (u1, w1), (u0, w1)];
        let on_a = corners.map(|(u, v)| Point2::new(u, v)).to_vec();
        let on_b = corners
            .map(|(u, v)| {
                Point2::new(
                    (u - du).clamp(be.min().x, be.max().x),
                    back(v).clamp(be.min().y, be.max().y),
                )
            })
            .to_vec();
        out.push(Overlap { on_a, on_b });
    }
    if out.is_empty() {
        return None;
    }
    Some(Intersection::Coincident(out))
}

/// A sweep of a line by a screw: the screw, the generator's carrier `o + t d`.
fn screwed_line(p: &Procedural) -> Option<(&scx_surface::Screw, Point3, Vec3)> {
    let Definition::Sweep(w) = p.definition() else {
        return None;
    };
    let Motion::Screw(m) = w.motion() else {
        return None;
    };
    let Generator::Line { origin, direction } = w.generator() else {
        return None;
    };
    Some((m, origin, direction))
}

/// Two sweeps of one line by one screw over `ae` and `be`, within `tol` of each other
/// (module docs): their common rectangle of `u` and of `v` mapped onto the first's, a piece of
/// no width where one direction only touches. `None` where they are not that pair, the
/// second's generator is off the first's carrier by more than `tol`, or the patches neither
/// overlap nor touch (the general method answers those).
pub(super) fn one_screwed_line(
    x: &Procedural,
    ae: &Extent2d,
    y: &Procedural,
    be: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let ((ma, ao, ad), (mb, bo, bd)) = (screwed_line(x)?, screwed_line(y)?);
    if ma != mb {
        return None;
    }
    let dd = ad.dot(ad);
    if dd.is_nan() || dd <= 0.0 {
        return None;
    }
    let [v0, v1] = [be.min().y, be.max().y];
    let off = off_line(bo + bd * v0, ao, ad).max(off_line(bo + bd * v1, ao, ad));
    if off.is_nan() || off > tol {
        return None;
    }
    // v_a = shift + s v_b along the shared carrier
    let (shift, s) = ((bo - ao).dot(ad) / dd, bd.dot(ad) / dd);
    if s == 0.0 || !s.is_finite() || !shift.is_finite() {
        return None;
    }
    let (m0, m1) = (shift + s * v0, shift + s * v1);
    let (c0, c1) = (m0.min(m1), m0.max(m1));
    // a gap of `g` in the first's `v` is `g len` along the ruling
    let touch_v = (tol - off) / ad.length();
    let (u0, u1) = (ae.min().x.max(be.min().x), ae.max().x.min(be.max().x));
    let (w0, w1) = (ae.min().y.max(c0), ae.max().y.min(c1));
    let ([u0, u1], [w0, w1]) = if u0 < u1 && w0 < w1 {
        ([u0, u1], [w0, w1])
    } else if u0 < u1 && w0 - w1 <= touch_v {
        let w = (0.5 * (w0 + w1)).clamp(ae.min().y, ae.max().y);
        ([u0, u1], [w, w])
    } else {
        // apart along the ruling, or meeting only across `u` (a side of no width whose
        // distance the screw's turn does not bound simply): not read here
        return None;
    };
    let back = |va: f64| (va - shift) / s;
    let corners = [(u0, w0), (u1, w0), (u1, w1), (u0, w1)];
    let on_a = corners.map(|(u, v)| Point2::new(u, v)).to_vec();
    let on_b = corners
        .map(|(u, v)| {
            Point2::new(
                u.clamp(be.min().x, be.max().x),
                back(v).clamp(be.min().y, be.max().y),
            )
        })
        .to_vec();
    Some(Intersection::Coincident(vec![Overlap { on_a, on_b }]))
}

/// Whether two patches of one revolution `gap` turns apart in `u` (any `v`) are more than
/// `tol` apart: square to the axis, points at distances `r1 <= r2` from it and an angle
/// `t` apart are at least `r1` times the chord `2 sin(t / 2)` apart, and `rho` bounds every
/// `r` from below.
fn apart_around(gap: f64, rho: f64, tol: f64) -> bool {
    gap > 0.0 && gap < 1.0 && {
        let t = core::f64::consts::TAU * gap.min(1.0 - gap);
        2.0 * rho * scx_num::fmath::sin(0.5 * t) > tol
    }
}
