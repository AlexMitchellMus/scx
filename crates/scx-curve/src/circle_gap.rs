// Written for solidcorex. Apache-2.0.
//! Closed-form distances of circles and conics: the range of a conic's signed distance from
//! a plane, and a bound on how far a circle's piece strays from another circle, with its
//! rounding bounded as it is made. Shared by the boolean (a curve along a circular edge) and
//! the checker (a coplanar circle scored against a face bounded by a circle, PF1179), so a tie
//! at the coincidence reach is decided once, kernel-wide.

use core::f64::consts::{PI, TAU};

use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};

use crate::{Circle, Curve};

/// The signed distance of a circle or an ellipse from the plane through `o` with unit
/// normal `n`, as `d(s) = c + p cos s + q sin s`: `(c, p, q)`; `None` for other kinds.
#[must_use]
pub fn conic_terms(curve: &Curve, o: Point3, n: Vec3) -> Option<(f64, f64, f64)> {
    let (frame, rx, ry): (&Frame, f64, f64) = match curve {
        Curve::Circle(c) => (
            c.frame(),
            c.radius().mm(),
            c.radius().mm() * c.sense().sign(),
        ),
        Curve::Ellipse(e) => (
            e.frame(),
            e.semi_x().mm(),
            e.semi_y().mm() * e.sense().sign(),
        ),
        _ => return None,
    };
    Some((
        (frame.origin() - o).dot(n),
        rx * frame.x().as_vec().dot(n),
        ry * frame.y().as_vec().dot(n),
    ))
}

/// The range of the signed distance of `curve` over `t` from the plane through `o` with
/// normal `n` (times `n`'s length, where that is not 1): exact for a line, a circle and an
/// ellipse, `None` for other kinds.
#[must_use]
pub fn distance_range(curve: &Curve, t: Extent1d, o: Point3, n: Vec3) -> Option<(f64, f64)> {
    let lin = |p: Point3| (p - o).dot(n);
    if let Curve::Line(_) = curve {
        let (a, b) = (lin(curve.point(t.min())), lin(curve.point(t.max())));
        return Some((a.min(b), a.max(b)));
    }
    // Extremes at s = atan2(q, p) + k pi.
    let (c, p, q) = conic_terms(curve, o, n)?;
    let d = |s: f64| c + p * fmath::cos(s) + q * fmath::sin(s);
    let mut lo = d(t.min()).min(d(t.max()));
    let mut hi = d(t.min()).max(d(t.max()));
    let s0 = fmath::atan2(q, p);
    let pi = PI;
    let mut k = ((t.min() - s0) / pi).ceil();
    while s0 + k * pi <= t.max() {
        let v = d(s0 + k * pi);
        lo = lo.min(v);
        hi = hi.max(v);
        k += 1.0;
    }
    Some((lo, hi))
}

/// A bound on how far any point of `a` over `t` is from the circle `b`: exact but for rounding
/// where the planes agree. With `D` the centres' vector, a point of `a` stands `h` off `b`'s
/// plane and, in it, `rho` from `b`'s centre: `h` and `h^2 + rho^2 - |D|^2 - ra^2 = 2 D . (a - ca)`
/// are sinusoids of `a`'s angle, whose ranges over `t` are closed forms ([`distance_range`]).
/// Infinite where the bound lets the piece reach `b`'s axis.
///
/// Rounding is bounded as it is made, from the magnitudes each step reads (a running error
/// bound, `u` the unit roundoff): the centres' vector is one rounded difference, so nothing
/// is read at the centres' own coordinates, only at `|D|` and the radii. `h`'s range is off
/// by at most `12u |D| + 24u ra`; `rho^2 - rb^2` by the rounding of its three terms; `rho - rb`
/// is read at both ends of `rho^2 - rb^2`'s widened range (it is least at 0 and grows either
/// way, so its largest is at an end), and the sum's two parts in quadrature. Where the planes
/// agree and the centres coincide (a bore one tolerance inside a rim, `PF1179`) the bound is
/// the radii's difference within a few units in its own last place, well under the rounding
/// of copies the coincidence reach allows (`scx_num::tol::coincidence_reach_3d`), so a tie is decided as
/// every other site decides it.
#[must_use]
pub fn arc_gap(a: &Circle, t: Extent1d, b: &Circle) -> f64 {
    const U: f64 = f64::EPSILON / 2.0;
    let (ca, cb) = (a.frame().origin(), b.frame().origin());
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    let d = ca - cb;
    let piece = Curve::Circle(*a);
    let (Some((h0, h1)), Some((w0, w1))) = (
        distance_range(&piece, t, cb, b.frame().z().as_vec()),
        distance_range(&piece, t, ca, d),
    ) else {
        return f64::INFINITY;
    };
    let n = d.length();
    // `h`'s range: its constant `D . zb` (the difference and the dot), its amplitudes
    // `ra (xa . zb)` and `ra (ya . zb)`, and the sum at the angle.
    let far = h0.abs().max(h1.abs()) + 12.0 * U * n + 24.0 * U * ra;
    // `rho^2 - rb^2 = |D|^2 + (ra - rb)(ra + rb) + 2 D . (a - ca) - h^2`.
    let base = d.dot(d) + (ra - rb) * (ra + rb);
    let w = w0.abs().max(w1.abs());
    let err = 6.0 * U * n * n
        + 3.0 * U * ((ra - rb) * (ra + rb)).abs()
        + 40.0 * U * ra * n
        + 4.0 * U * (base.abs() + 2.0 * w + far * far);
    let off = |e: f64| {
        let rho2 = rb * rb + e;
        if rho2 > 0.0 {
            e.abs() / (rho2.sqrt() + rb)
        } else {
            f64::INFINITY
        }
    };
    let off = off(base + 2.0 * w0 - far * far - err).max(off(base + 2.0 * w1 + err));
    fmath::hypot(far, off * (1.0 + 8.0 * U)) * (1.0 + 4.0 * U)
}

/// Whether every point of `a` over `t` is within `reach` of `b` over `interval`: the piece
/// within `reach` of the circle `b` by [`arc_gap`], and its angles on `b` inside `interval`,
/// widened by what is left of `reach` at that gap. Only the piece counts: the two circles may
/// part beyond it (two pins overlapping by the resolution, `PF740`).
#[must_use]
pub fn circle_on_arc(a: &Circle, t: Extent1d, b: &Circle, interval: Extent1d, reach: f64) -> bool {
    let (ra, rb) = (a.radius().mm(), b.radius().mm());
    if rb <= reach {
        return false;
    }
    let gap = arc_gap(a, t, b);
    if gap > reach {
        return false;
    }
    if interval.max() - interval.min() >= TAU {
        return true;
    }
    let fb = b.frame();
    let angle = |s: f64| {
        let d = a.point(s) - fb.origin();
        fmath::atan2(
            d.dot(fb.y().as_vec()) * b.sense().sign(),
            d.dot(fb.x().as_vec()),
        )
    };
    // The angle turns one way, so the piece's angles are those between its ends', and at most
    // `ra / (rb - reach)` times as fast as `a`'s own: over steps of less than a quarter turn
    // each turn is the short way between the step's ends.
    let len = t.max() - t.min();
    let most = len * ra / (rb - reach);
    if most > 2.0 * TAU || !turns_one_way(a, t, b) {
        return false;
    }
    let steps = (most / 1.5).ceil().max(1.0);
    let start = angle(t.min());
    let (mut at, mut turned) = (start, 0.0);
    let mut k = 1.0;
    while k <= steps {
        let next = angle(if k < steps {
            t.min() + len * (k / steps)
        } else {
            t.max()
        });
        turned += (next - at + PI).rem_euclid(TAU) - PI;
        at = next;
        k += 1.0;
    }
    let slack = (reach * reach - gap * gap).max(0.0).sqrt() / rb;
    let lo = interval.min() - slack;
    let first = start + turned.min(0.0);
    lo + (first - lo).rem_euclid(TAU) + turned.abs() <= interval.max() + slack
}

/// Whether the angle of `a`'s point about `b`'s axis never turns back over `t`: its rate's
/// sign is that of `((a - cb) x a') . zb = ra^2 (za . zb) + (a - ca) . ((zb x D) x za)`, a
/// sinusoid of `a`'s angle.
fn turns_one_way(a: &Circle, t: Extent1d, b: &Circle) -> bool {
    let (za, zb) = (a.frame().z().as_vec(), b.frame().z().as_vec());
    let (ca, ra) = (a.frame().origin(), a.radius().mm());
    let m = zb.cross(ca - b.frame().origin()).cross(za);
    let rate = ra * ra * za.dot(zb);
    distance_range(&Curve::Circle(*a), t, ca, m)
        .is_some_and(|(lo, hi)| rate + lo > 0.0 || rate + hi < 0.0)
}
