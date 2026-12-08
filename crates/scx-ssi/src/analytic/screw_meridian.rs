// Written for solidcorex. Apache-2.0.
//! Two walls of one screw (no law) whose profiles are lines in planes through the axis, in
//! closed form (row PF1572, the sweep/sweep part: coils whose turns meet). Beyond the pin,
//! whose SMLib general intersector traces these pairs on its nets.
//!
//! The screw moves every point rigidly: a point at signed radius `s` along a meridian
//! direction `e` at the height `z` goes, turned by `theta`, to the signed radius `s` along
//! `e` turned by `theta`, at `z + lambda theta` (`lambda` the pitch over `tau`). A line in the
//! plane through the axis and `e` is `s(v) = s0 + s1 v`, `z(v) = z0 + z1 v`, both affine.
//!
//! The first wall at the angle `theta` and the second at `theta + delta` meet where the
//! profiles' points are at one radius on one side of the axis (`s_a = s_b`, their meridians
//! at one angle) or on opposite sides (`s_a = -s_b`, their meridians half a turn apart), at
//! one height. With `alpha` the second meridian's angle from the first's, the angles agree
//! only for `delta = -alpha + pi [opposite] + tau j` (`j` whole), and then the heights agree
//! where `z_a(v) - z_b(w) = lambda delta`: a 2 x 2 linear system in `(v, w)` for each side and
//! each `j`, with no `theta` in it. A solution inside both generators is a point whose whole
//! path lies on both walls over the turns both windows share (`theta` in the first's window
//! and `theta + delta` in the second's): the path [`scx_surface::Screw::path`] of that
//! profile point, on the first's net `u`, exactly as [`super::screw_corner`]'s square pair
//! gives the crossing of two lines square to the axis (which is this with `z1 = 0`).
//!
//! Every `j` whose `delta` falls between the windows' differences is read. A system with no
//! solution inside both generators is apart, proved on the profiles' images in `(s, h)`
//! (`h = z - lambda angle`): two points within `eps` in space have radii within `eps` and,
//! at radii of at least `r`, angles within `pi eps / (2 r)` of a whole turn apart, so their
//! images lie within `eps (2 + |lambda| pi / (2 r))` of each other for one side and one `j`;
//! segments farther apart than that (`r` the least radius both generators can share) are
//! apart in space. `None` (the general way) where the profiles are not lines in planes
//! through the axis within a thousandth of `tol`, a profile reaches the axis within that
//! bound (the axis segment and the near-ruling sliver, PF1572 left), two images are near
//! parallel and not proved apart, a crossing lies within the tolerance of a generator's
//! end or a window's end without being clear of it, or more than [`MAX_TURNS`] turns are
//! read.

// `!(x <= bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::f64::consts::{PI, TAU};

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Definition, Procedural};

use super::screw::{MAX_TURNS, MIN_SINE};
use super::screw_corner::{OnWall, given, screwed_line, side};
use super::{Contact, Intersection, IntersectionCurve};

/// One wall's profile in its meridian plane over its generator's window: `s(v) = s[0] + s[1]
/// v`, `z(v) = z[0] + z[1] v`, `v` in `[v0, v1]`, the meridian `e`, the window's angles.
struct Image {
    s: [f64; 2],
    z: [f64; 2],
    v: [f64; 2],
    e: Vec3,
    speed: f64,
    u: [f64; 2],
    theta: [f64; 2],
}

impl Image {
    /// The image point `(s, z)` at `v`.
    fn at(&self, v: f64) -> [f64; 2] {
        [self.s[0] + self.s[1] * v, self.z[0] + self.z[1] * v]
    }

    /// The least `|s|` over the window.
    fn least_radius(&self) -> f64 {
        let [a, b] = [self.at(self.v[0])[0], self.at(self.v[1])[0]];
        if (a > 0.0) == (b > 0.0) {
            a.abs().min(b.abs())
        } else {
            0.0
        }
    }
}

/// The distance between the plane segments `[p0, p1]` and `[q0, q1]`: zero where they cross,
/// else the least of the ends' distances to the other.
fn segments_apart(p: [[f64; 2]; 2], q: [[f64; 2]; 2]) -> f64 {
    let sub = |a: [f64; 2], b: [f64; 2]| [a[0] - b[0], a[1] - b[1]];
    let dot = |a: [f64; 2], b: [f64; 2]| a[0] * b[0] + a[1] * b[1];
    let cross = |a: [f64; 2], b: [f64; 2]| a[0] * b[1] - a[1] * b[0];
    let to_segment = |x: [f64; 2], a: [f64; 2], b: [f64; 2]| {
        let d = sub(b, a);
        let dd = dot(d, d);
        let t = if dd > 0.0 {
            (dot(sub(x, a), d) / dd).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let f = sub(x, [a[0] + d[0] * t, a[1] + d[1] * t]);
        dot(f, f).sqrt()
    };
    let (dp, dq) = (sub(p[1], p[0]), sub(q[1], q[0]));
    let den = cross(dp, dq);
    if den != 0.0 {
        let w = sub(q[0], p[0]);
        let s = cross(w, dq) / den;
        let t = cross(w, dp) / den;
        if (0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t) {
            return 0.0;
        }
    }
    to_segment(p[0], q[0], q[1])
        .min(to_segment(p[1], q[0], q[1]))
        .min(to_segment(q[0], p[0], p[1]))
        .min(to_segment(q[1], p[0], p[1]))
}

/// Two walls of one screw of lines in meridian planes, `x` over `ae` and `y` over `be`
/// (module docs): the paths of their profiles' meeting points, each over the turns both
/// windows share. [`Intersection::Empty`] where no meeting lies inside both and every image
/// pair is proved apart. `None` where the module's cases do not hold (the general method
/// answers those).
pub(super) fn meridian_pair(
    x: &Procedural,
    ae: &Extent2d,
    y: &Procedural,
    be: &Extent2d,
    tol: f64,
) -> Option<Intersection> {
    let ((m, ao, ad), (mb, bo, bd)) = (screwed_line(x)?, screwed_line(y)?);
    if m != mb || !(tol > 0.0) {
        return None;
    }
    let (Definition::Sweep(sa), Definition::Sweep(sb)) = (x.definition(), y.definition()) else {
        return None;
    };
    let (o, k) = (m.origin(), m.axis().as_vec());
    let lambda = m.pitch() / TAU;
    if !(lambda.abs() > 0.0) {
        return None;
    }
    let flat = |v: Vec3| v - k * v.dot(k);
    let turn = m.turn();
    // A profile in its meridian plane, within `lean` of it over its window.
    let image = |e: &Extent2d, r: Extent1d, po: Point3, d: Vec3| -> Option<(Image, f64)> {
        let (v0, v1) = (e.min().y.max(r.min()), e.max().y.min(r.max()));
        let (u0, u1) = (e.min().x.max(turn.min()), e.max().x.min(turn.max()));
        if !(v0 < v1 && u0 < u1) {
            return None;
        }
        let (fo, fd) = (flat(po - o), flat(d));
        let lead = if fd.length() * (v1 - v0) > fo.length() {
            fd
        } else {
            fo
        };
        let len = lead.length();
        if !(len > 0.0) {
            return None;
        }
        let e = lead / len;
        let across = k.cross(e);
        let lean = (fo + fd * v0)
            .dot(across)
            .abs()
            .max((fo + fd * v1).dot(across).abs());
        let im = Image {
            s: [fo.dot(e), fd.dot(e)],
            z: [(po - o).dot(k), d.dot(k)],
            v: [v0, v1],
            e,
            speed: d.length(),
            u: [u0, u1],
            theta: [m.turn_at(u0), m.turn_at(u1)],
        };
        Some((im, lean))
    };
    let (a, lean_a) = image(ae, sa.range(), ao, ad)?;
    let (b, lean_b) = image(be, sb.range(), bo, bd)?;
    if !(lean_a <= 1e-3 * tol && lean_b <= 1e-3 * tol) {
        return None;
    }
    let reach = |i: &Image| {
        let [p, q] = [i.at(i.v[0]), i.at(i.v[1])];
        p[0].abs().max(q[0].abs()) + p[1].abs().max(q[1].abs())
    };
    let rounding = 64.0 * f64::EPSILON * (reach(&a) + reach(&b));
    let base = lean_a + lean_b + rounding + x.bound().max(y.bound());
    if !(base <= tol) {
        return None;
    }
    let eps = tol + base;
    // The least radius two points within `eps` can share; a profile that reaches the axis
    // within it goes the general way (the axis segment, the near-ruling sliver).
    let r = a.least_radius().max(b.least_radius()) - eps;
    if !(a.least_radius() > eps && b.least_radius() > eps && r > 0.0) {
        return None;
    }
    let apart = eps * (2.0 + lambda.abs() * PI / (2.0 * r));
    // The second's meridian at `alpha` from the first's.
    let alpha = scx_num::fmath::atan2(b.e.dot(k.cross(a.e)), b.e.dot(a.e));
    // `delta = theta_b - theta_a` over the windows, widened by what `eps` turns.
    let slack = PI * eps / (2.0 * r) + eps / lambda.abs();
    let (dlo, dhi) = (
        b.theta[0] - a.theta[1] - slack,
        b.theta[1] - a.theta[0] + slack,
    );
    let pa = [a.at(a.v[0]), a.at(a.v[1])];
    let mut curves = Vec::new();
    for opposite in [false, true] {
        let sigma = if opposite { -1.0 } else { 1.0 };
        let phase = -alpha + if opposite { PI } else { 0.0 };
        let first = ((dlo - phase) / TAU).ceil();
        let last = ((dhi - phase) / TAU).floor();
        if !(first.is_finite() && last.is_finite() && last - first <= MAX_TURNS) {
            return None;
        }
        let mut j = first;
        while j <= last {
            let delta = phase + TAU * j;
            j += 1.0;
            // The second's image on the first's: `(sigma s_b, z_b - lambda delta)`.
            let pb = [b.v[0], b.v[1]].map(|w| {
                let [s, z] = b.at(w);
                [sigma * s, z - lambda * delta]
            });
            // `s_a(v) = sigma s_b(w)`, `z_a(v) = z_b(w) - lambda delta`.
            let (m11, m12, m21, m22) = (a.s[1], -sigma * b.s[1], a.z[1], -b.z[1]);
            let (r1, r2) = (sigma * b.s[0] - a.s[0], b.z[0] - lambda * delta - a.z[0]);
            let det = m11 * m22 - m12 * m21;
            let la = scx_num::fmath::hypot(a.s[1], a.z[1]);
            let lb = scx_num::fmath::hypot(b.s[1], b.z[1]);
            let sine = det.abs() / (la * lb);
            if !(sine > MIN_SINE) {
                if segments_apart(pa, pb) > apart {
                    continue;
                }
                return None;
            }
            let v = (r1 * m22 - m12 * r2) / det;
            let w = (m11 * r2 - r1 * m21) / det;
            // A crossing within `apart` (in the image) of a generator's end is not decided.
            let (ta, tb) = (apart / la, apart / lb);
            let inside_a = v >= a.v[0] + ta && v <= a.v[1] - ta;
            let inside_b = w >= b.v[0] + tb && w <= b.v[1] - tb;
            let out_a = v < a.v[0] - ta || v > a.v[1] + ta;
            let out_b = w < b.v[0] - tb || w > b.v[1] + tb;
            if !(inside_a && inside_b) {
                // The lines cross outside a generator: apart where the segments are; else
                // the crossing is near an end (a corner the walls share), the general way.
                if (out_a || out_b) && segments_apart(pa, pb) > apart {
                    continue;
                }
                return None;
            }
            // The turns both windows share: the first at `theta`, the second at
            // `theta + delta`; a window shared by less than the slack is not decided.
            let (th0, th1) = (
                a.theta[0].max(b.theta[0] - delta),
                a.theta[1].min(b.theta[1] - delta),
            );
            if th1 - th0 < -slack {
                continue;
            }
            if !(th1 - th0 > slack) {
                return None;
            }
            let u0 = if th0 == a.theta[0] {
                a.u[0]
            } else {
                m.param_at(th0)
            };
            let u1 = if th1 == a.theta[1] {
                a.u[1]
            } else {
                m.param_at(th1)
            };
            if !(u0 < u1) {
                return None;
            }
            let at_a = ao + ad * v;
            let path = m.path(at_a).ok()?;
            let mid = 0.5 * (u0 + u1);
            let at = Point3::from_array(path.point(mid, Approach::Above).ok()?);
            let tangent = k.cross(flat(at - o)) + k * lambda;
            let na = x
                .normal(
                    Point2::new(mid, v),
                    [Approach::Above, side(v, a.v[0], a.v[1])],
                )?
                .as_vec();
            let mid_b = m.param_at(m.turn_at(mid) + delta);
            let nb = y
                .normal(
                    Point2::new(mid_b, w),
                    [Approach::Above, side(w, b.v[0], b.v[1])],
                )?
                .as_vec();
            let forward = tangent.dot(na.cross(nb));
            if !(forward.abs() > 0.0) {
                return None;
            }
            let (curve, span) = if forward > 0.0 {
                (path, Extent1d::new(u0, u1)?)
            } else {
                (path.reversed(), Extent1d::new(-u1, -u0)?)
            };
            let [on_x, on_y] = given(
                m,
                &OnWall {
                    wall: x,
                    at: at_a,
                    v,
                    speed: a.speed,
                },
                &OnWall {
                    wall: y,
                    at: bo + bd * w,
                    v: w,
                    speed: b.speed,
                },
                forward > 0.0,
                span,
                tol,
                rounding,
            )?;
            curves.push(IntersectionCurve {
                pcurves: [Some(on_x), Some(on_y)],
                ..IntersectionCurve::new(Curve::Nurbs(curve.into()), span, Contact::Transversal)
            });
        }
    }
    if curves.is_empty() {
        return Some(Intersection::Empty);
    }
    Some(Intersection::Pieces {
        curves,
        points: Vec::new(),
    })
}
