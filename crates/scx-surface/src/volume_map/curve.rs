// Written for solidcorex. Apache-2.0.
//! The images of lines and circles under a volume map (research 77 §5.2: "curve images:
//! exact by rule"), and the most a map stretches a distance over a box.
//!
//! [`VolumeMap::curve_image`] names the image of a curve over an interval when a rule on its
//! kind and placing in the map's frame gives one, never by sampling, and otherwise
//! [`CurveImage::NotExact`]. Each rule also checks the interval against the map's domain:
//! the bend's `u > 0`, `|v| <= pi d`, and the unbend's axis and cut. Every map keeps a
//! curve's direction, so a new parameter is `scale t + shift` with `scale > 0`
//! ([`Reparam`]).
//!
//! | map | curve (in the map's frame) | image | parameter |
//! |---|---|---|---|
//! | bend | line in a plane `v = v0` | the line turned by `v0 / d` | same |
//! | bend | line along `y` at `u0 > 0` | circle of radius `u0` about the axis | `(\|t_v\| t +- v_o) / d` |
//! | bend | circle in a plane `v = v0` | the circle turned by `v0 / d` | same |
//! | unbend | circle about the axis, square to it | line along `y` at `u = r` | same |
//! | unbend | line or circle in a plane holding the axis | the half-plane laid flat at `v = d theta0` | same |
//! | twist | line on the axis | itself | same |
//! | twist | line or circle in a plane square to the axis | turned by the plane's angle | same |
//!
//! Anything else, among them a line along the twist's axis off it (a helix) and a line the
//! bend takes to a spiral, is [`NotExact::NoRule`]: VM2's certified fit or the in-volume
//! kind.

use std::f64::consts::{PI, TAU};

use scx_curve::{Circle, Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::trig::Ranged;

use super::{
    ALIGNED, Bend, CUT_MARGIN, NotExact, Twist, VolumeMap, dir_local, dir_world, norm, sign, small,
    to_local, to_world, turned,
};
use super::{bend_local, twist_local, unbend_local};

/// A curve's new parameter: `t' = scale t + shift`, `scale > 0`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Reparam {
    scale: f64,
    shift: f64,
}

impl Reparam {
    /// The parameter kept.
    pub const SAME: Self = Self {
        scale: 1.0,
        shift: 0.0,
    };

    /// The factor, positive.
    #[must_use]
    pub const fn scale(&self) -> f64 {
        self.scale
    }

    /// The offset.
    #[must_use]
    pub const fn shift(&self) -> f64 {
        self.shift
    }

    /// Whether the parameter is kept exactly.
    #[must_use]
    pub fn is_same(&self) -> bool {
        *self == Self::SAME
    }

    /// The new parameter of `t`.
    #[must_use]
    pub fn apply(&self, t: f64) -> f64 {
        self.scale * t + self.shift
    }

    /// The new interval of `e`; `None` when it is not finite.
    #[must_use]
    pub fn extent(&self, e: Extent1d) -> Option<Extent1d> {
        if self.is_same() {
            return Some(e);
        }
        Extent1d::new(self.apply(e.min()), self.apply(e.max()))
    }

    /// This one, then `next`.
    fn then(self, next: Self) -> Self {
        if self.is_same() {
            return next;
        }
        if next.is_same() {
            return self;
        }
        Self {
            scale: next.scale * self.scale,
            shift: next.scale * self.shift + next.shift,
        }
    }
}

/// The image of a curve over an interval under a volume map.
#[derive(Clone, Debug, PartialEq)]
pub enum CurveImage {
    /// The image is this curve over this interval.
    Exact {
        /// The curve.
        curve: Curve,
        /// The image of the interval: `param` of it.
        interval: Extent1d,
        /// `curve.point(param.apply(t))` is the map of the source's `point(t)`, to rounding.
        param: Reparam,
    },
    /// No exact image by rule, or the interval leaves the map's domain.
    NotExact(NotExact),
}

const fn refused(why: NotExact) -> CurveImage {
    CurveImage::NotExact(why)
}

/// The image built of `curve` (`None` where rounding left no curve: no rule).
fn exact(curve: Option<Curve>, over: Extent1d, param: Reparam) -> CurveImage {
    let Some(curve) = curve else {
        return refused(NotExact::NoRule);
    };
    match param.extent(over) {
        Some(interval) => CurveImage::Exact {
            curve,
            interval,
            param,
        },
        None => refused(NotExact::NoRule),
    }
}

/// A line placed in the map's frame: its local origin and velocity, the scale its positions
/// are judged at and its interval's ends and middle.
struct LocalLine {
    o: [f64; 3],
    t: [f64; 3],
    speed: f64,
    scale: f64,
    ends: [f64; 2],
    mid: f64,
}

impl LocalLine {
    fn new(m: &Frame, l: &Line, over: Extent1d) -> Self {
        let o = to_local(m, l.origin());
        let t = dir_local(m, l.direction());
        let ends = [over.min(), over.max()];
        let at = |s: f64| norm(add(o, t, s));
        Self {
            o,
            t,
            speed: norm(t),
            scale: 1.0 + at(ends[0]).max(at(ends[1])),
            ends,
            mid: over.mid(),
        }
    }

    fn at(&self, s: f64) -> [f64; 3] {
        add(self.o, self.t, s)
    }

    /// The velocity's component `k` is rounding beside its length.
    fn flat(&self, k: usize) -> bool {
        self.t.get(k).is_some_and(|&c| small(c, self.speed))
    }
}

/// `o + s t`.
fn add(o: [f64; 3], t: [f64; 3], s: f64) -> [f64; 3] {
    let [a, b, c] = o;
    let [x, y, z] = t;
    [s * x + a, s * y + b, s * z + c]
}

/// A circle placed in the map's frame: its local centre and axes, radius and sense sign.
struct LocalCircle {
    c: [f64; 3],
    x: [f64; 3],
    y: [f64; 3],
    z: [f64; 3],
    r: f64,
    s: f64,
    scale: f64,
}

impl LocalCircle {
    fn new(m: &Frame, c: &Circle) -> Self {
        let f = c.frame();
        let centre = to_local(m, f.origin());
        let r = c.radius().mm();
        Self {
            c: centre,
            x: dir_local(m, *f.x()),
            y: dir_local(m, *f.y()),
            z: dir_local(m, *f.z()),
            r,
            s: c.sense().sign(),
            scale: 1.0 + norm(centre) + r,
        }
    }

    /// The point at `t`.
    fn at(&self, t: f64) -> [f64; 3] {
        let (sin, cos) = fmath::sin_cos(t);
        let (a, b) = (self.r * cos, self.r * self.s * sin);
        let [cx, cy, cz] = self.c;
        let [xx, xy, xz] = self.x;
        let [yx, yy, yz] = self.y;
        [
            a * xx + b * yx + cx,
            a * xy + b * yy + cy,
            a * xz + b * yz + cz,
        ]
    }

    /// The least over `over` of the point's component along the unit `e`:
    /// `c.e + r (cos t x.e + s sin t y.e)`, in closed form.
    fn least_along(&self, e: [f64; 3], over: Extent1d) -> f64 {
        let dot = |a: [f64; 3]| {
            let [p, q, w] = a;
            let [ep, eq, ew] = e;
            p * ep + q * eq + w * ew
        };
        let (c0, a, b) = (
            dot(self.c),
            self.r * dot(self.x),
            self.r * self.s * dot(self.y),
        );
        least_wave(c0, a, b, over)
    }

    /// The circle carried by a rotation about the local z axis by the angle of `(sin, cos)`
    /// then the shift `dv` along the local y: the same radius, sense and parameter.
    fn turned(&self, m: &Frame, sin: f64, cos: f64, dv: f64) -> Option<Curve> {
        let [a, b, w] = turned(self.c, sin, cos);
        let frame = Frame::new(
            to_world(m, [a, b + dv, w]),
            dir_world(m, turned(self.z, sin, cos)),
            dir_world(m, turned(self.x, sin, cos)),
        )?;
        Circle::new(
            frame,
            scx_num::units::Length::from_mm(self.r),
            sense(self.s),
        )
        .ok()
        .map(Curve::Circle)
    }
}

const fn sense(s: f64) -> scx_num::frame::Sense {
    if s > 0.0 {
        scx_num::frame::Sense::Forward
    } else {
        scx_num::frame::Sense::Reversed
    }
}

/// The least of `c0 + a cos t + b sin t` over `over`: `c0 - hypot(a, b)` where the trough
/// `t = atan2(b, a) + pi` (plus whole turns) is inside, else the lesser end.
fn least_wave(c0: f64, a: f64, b: f64, over: Extent1d) -> f64 {
    let f = |t: f64| {
        let (sin, cos) = fmath::sin_cos(t);
        a * cos + b * sin + c0
    };
    let ends = f(over.min()).min(f(over.max()));
    let trough = fmath::atan2(b, a) + PI;
    let first = trough + TAU * ((over.min() - trough) / TAU).ceil();
    if first <= over.max() {
        ends.min(c0 - fmath::hypot(a, b))
    } else {
        ends
    }
}

/// `x` and `y` turned by the angle of `(sin, cos)` (a rigid motion of a line's points).
fn turned_line(m: &Frame, l: &LocalLine, sin: f64, cos: f64, dv: f64) -> Option<Curve> {
    let [a, b, w] = turned(l.o, sin, cos);
    Line::new(
        to_world(m, [a, b + dv, w]),
        dir_world(m, turned(l.t, sin, cos)),
    )
    .ok()
    .map(Curve::Line)
}

/// `|v|` within the bend's range `pi d`, to the cut's margin.
fn in_range(v: f64, d: f64) -> bool {
    let reach = PI * d;
    v.abs() <= CUT_MARGIN * reach + reach
}

fn bend_curve(b: &Bend, c: &Curve, over: Extent1d) -> CurveImage {
    let (m, d) = (&b.frame, b.neutral);
    match c {
        Curve::Line(line) => {
            let l = LocalLine::new(m, line, over);
            let ends = l.ends.map(|s| l.at(s));
            let [[u0, v0, _], [u1, v1, _]] = ends;
            if !(in_range(v0, d) && in_range(v1, d)) {
                return refused(NotExact::OutsideDomain);
            }
            let floor = ALIGNED * l.scale;
            if l.flat(1) {
                // In the plane v = vm: (u, vm, w) bends to (u, 0, w) turned by vm / d.
                if u0 <= floor || u1 <= floor {
                    return refused(NotExact::MeetsAxis);
                }
                let [_, vm, _] = l.at(l.mid);
                let (sin, cos) = fmath::sin_cos(vm / d);
                let [a, bb, w] = l.o;
                let shifted = LocalLine {
                    o: [a, bb - vm, w],
                    ..l
                };
                return exact(turned_line(m, &shifted, sin, cos, 0.0), over, Reparam::SAME);
            }
            if l.flat(0) && l.flat(2) {
                // Along y at (um, wm): the circle of radius um about the axis in w = wm,
                // at the angle v / d.
                let [um, _, wm] = l.at(l.mid);
                if um <= floor {
                    return refused(NotExact::MeetsAxis);
                }
                let [_, tv, _] = l.t;
                let [_, ov, _] = l.o;
                let s = sign(tv);
                let frame = Frame::new(
                    to_world(m, [0.0, 0.0, wm]),
                    dir_world(m, [0.0, 0.0, 1.0]),
                    dir_world(m, [1.0, 0.0, 0.0]),
                );
                let circle = frame.and_then(|f| {
                    Circle::new(f, scx_num::units::Length::from_mm(um), sense(s))
                        .ok()
                        .map(Curve::Circle)
                });
                let param = Reparam {
                    scale: tv.abs() / d,
                    shift: s * ov / d,
                };
                return exact(circle, over, param);
            }
            refused(NotExact::NoRule)
        }
        Curve::Circle(circle) => {
            let k = LocalCircle::new(m, circle);
            if !super::along_axis(k.z, 1) {
                return refused(NotExact::NoRule);
            }
            let [_, v0, _] = k.c;
            if !in_range(v0, d) {
                return refused(NotExact::OutsideDomain);
            }
            if k.least_along([1.0, 0.0, 0.0], over) <= ALIGNED * k.scale {
                return refused(NotExact::MeetsAxis);
            }
            let (sin, cos) = fmath::sin_cos(v0 / d);
            let shifted = LocalCircle {
                c: {
                    let [a, bb, w] = k.c;
                    [a, bb - v0, w]
                },
                ..k
            };
            exact(shifted.turned(m, sin, cos, 0.0), over, Reparam::SAME)
        }
        _ => refused(NotExact::NoRule),
    }
}

/// The angle `theta` of the half-plane at the horizontal unit `e`, refused on the cut.
fn half_plane(e: [f64; 2]) -> Result<f64, NotExact> {
    let [ex, ey] = e;
    let theta = fmath::atan2(ey, ex);
    if PI - theta.abs() <= ALIGNED * PI {
        return Err(NotExact::OnCut);
    }
    Ok(theta)
}

fn unbend_curve(b: &Bend, c: &Curve, over: Extent1d) -> CurveImage {
    let (m, d) = (&b.frame, b.neutral);
    match c {
        Curve::Line(line) => {
            let l = LocalLine::new(m, line, over);
            let [ox, oy, _] = l.o;
            let [tx, ty, tw] = l.t;
            // Coplanar with the axis: the horizontal origin and velocity are parallel.
            if !small(ox * ty - oy * tx, l.speed * l.scale) {
                return refused(NotExact::NoRule);
            }
            let [hx, hy, _] = l.at(l.mid);
            let h = fmath::hypot(hx, hy);
            if h <= ALIGNED * l.scale {
                return refused(NotExact::MeetsAxis);
            }
            let e = [hx / h, hy / h];
            let [ex, ey] = e;
            let radial = |p: [f64; 3]| {
                let [x, y, _] = p;
                x * ex + y * ey
            };
            let floor = ALIGNED * l.scale;
            if l.ends.iter().any(|&s| radial(l.at(s)) <= floor) {
                return refused(NotExact::MeetsAxis);
            }
            let theta = match half_plane(e) {
                Ok(t) => t,
                Err(why) => return refused(why),
            };
            // (a e + w z) unbends to (a, d theta, w): a rigid motion of the half-plane.
            let origin = [radial(l.o), d * theta, l.o[2]];
            let velocity = [tx * ex + ty * ey, 0.0, tw];
            exact(
                Line::new(to_world(m, origin), dir_world(m, velocity))
                    .ok()
                    .map(Curve::Line),
                over,
                Reparam::SAME,
            )
        }
        Curve::Circle(circle) => {
            let k = LocalCircle::new(m, circle);
            let [cx, cy, cw] = k.c;
            if super::along_axis(k.z, 2) && small(cx, k.scale) && small(cy, k.scale) {
                return unbend_coaxial(m, d, &k, cw, over);
            }
            let [zx, zy, zw] = k.z;
            if !(small(zw, 1.0) && small(zx * cx + zy * cy, k.scale)) {
                return refused(NotExact::NoRule);
            }
            // In a plane holding the axis, normal (zx, zy, 0): the face's half is the one the
            // arc's middle is on.
            let n = fmath::hypot(zx, zy);
            let e0 = [-zy / n, zx / n];
            let [px, py, _] = k.at(over.mid());
            let side = px * e0[0] + py * e0[1];
            if small(side, k.scale) {
                return refused(NotExact::MeetsAxis);
            }
            let e = e0.map(|c| sign(side) * c);
            if k.least_along([e[0], e[1], 0.0], over) <= ALIGNED * k.scale {
                return refused(NotExact::MeetsAxis);
            }
            let theta = match half_plane(e) {
                Ok(t) => t,
                Err(why) => return refused(why),
            };
            let (sin, cos) = fmath::sin_cos(-theta);
            exact(k.turned(m, sin, cos, d * theta), over, Reparam::SAME)
        }
        _ => refused(NotExact::NoRule),
    }
}

/// A circle about the unbend's axis, square to it, at height `w`: the line `u = r` along y.
fn unbend_coaxial(m: &Frame, d: f64, k: &LocalCircle, w: f64, over: Extent1d) -> CurveImage {
    if k.r <= ALIGNED * k.scale {
        return refused(NotExact::MeetsAxis);
    }
    let [xx, xy, _] = k.x;
    let [yx, yy, _] = k.y;
    // The angle about the axis is phi_x + sigma t.
    let sigma = k.s * sign(xx * yy - xy * yx);
    let phi_x = fmath::atan2(xy, xx);
    let mid = over.mid();
    let at_mid = sigma * mid + phi_x;
    let wrapped = at_mid - TAU * (at_mid / TAU).round();
    let phi0 = wrapped - sigma * mid;
    let edge = PI - ALIGNED * PI;
    let ends = [over.min(), over.max()].map(|t| sigma * t + phi0);
    if ends.iter().any(|a| a.abs() >= edge) {
        return refused(NotExact::OnCut);
    }
    exact(
        Line::new(
            to_world(m, [k.r, d * phi0, w]),
            dir_world(m, [0.0, d * sigma, 0.0]),
        )
        .ok()
        .map(Curve::Line),
        over,
        Reparam::SAME,
    )
}

fn twist_curve(t: &Twist, c: &Curve, over: Extent1d) -> CurveImage {
    let (m, rate) = (&t.frame, t.rate());
    match c {
        Curve::Line(line) => {
            let l = LocalLine::new(m, line, over);
            let [ox, oy, _] = l.o;
            if l.flat(0) && l.flat(1) && small(ox, l.scale) && small(oy, l.scale) {
                return exact(Some(c.clone()), over, Reparam::SAME);
            }
            if l.flat(2) {
                let [_, _, wm] = l.at(l.mid);
                let (sin, cos) = fmath::sin_cos(wm * rate);
                return exact(turned_line(m, &l, sin, cos, 0.0), over, Reparam::SAME);
            }
            refused(NotExact::NoRule)
        }
        Curve::Circle(circle) => {
            let k = LocalCircle::new(m, circle);
            if !super::along_axis(k.z, 2) {
                return refused(NotExact::NoRule);
            }
            let (sin, cos) = fmath::sin_cos(k.c[2] * rate);
            exact(k.turned(m, sin, cos, 0.0), over, Reparam::SAME)
        }
        _ => refused(NotExact::NoRule),
    }
}

/// `b` in `frame`'s coordinates, as intervals.
fn local_box(frame: &Frame, b: &Extent3d) -> [Ivl; 3] {
    let p = scx_num::vector3d::Point3::new(
        Ivl::new(b.x_min(), b.x_max()),
        Ivl::new(b.y_min(), b.y_max()),
        Ivl::new(b.z_min(), b.z_max()),
    );
    to_local(frame, p)
}

fn reach(i: Ivl) -> f64 {
    i.lo.abs().max(i.hi.abs())
}

impl VolumeMap {
    /// The image of `c` over `over` when a rule on its kind and placing names one (the
    /// module's table), with its interval and new parameter; [`CurveImage::NotExact`]
    /// otherwise, or where the interval leaves the map's domain ([`NotExact::MeetsAxis`],
    /// [`NotExact::OnCut`], [`NotExact::OutsideDomain`]). A chain composes its steps.
    #[must_use]
    pub fn curve_image(&self, c: &Curve, over: Extent1d) -> CurveImage {
        match self {
            Self::Bend(b) => bend_curve(b, c, over),
            Self::Unbend(b) => unbend_curve(b, c, over),
            Self::Twist(t) => twist_curve(t, c, over),
            Self::Chain(maps) => {
                let mut curve = c.clone();
                let mut interval = over;
                let mut param = Reparam::SAME;
                for m in maps.iter() {
                    match m.curve_image(&curve, interval) {
                        CurveImage::Exact {
                            curve: next,
                            interval: i,
                            param: p,
                        } => {
                            curve = next;
                            interval = i;
                            param = param.then(p);
                        }
                        not @ CurveImage::NotExact(_) => return not,
                    }
                }
                CurveImage::Exact {
                    curve,
                    interval,
                    param,
                }
            }
        }
    }

    /// A bound on how much the map stretches a distance inside `b`: at least the largest
    /// singular value of its Jacobian there. The bend's is `max(1, |u| / d)`, the unbend's
    /// `max(1, d / r)` (`None` when `b` reaches the axis), the twist's at most
    /// `1 + |2 pi / p| r` with `r` the distance to the axis, and a chain's the product over
    /// its steps, each on an enclosure of the image so far. A chain carries that enclosure in
    /// the steps' own coordinates while they share a frame, so a bend and its unbend in a
    /// frame off the world axes see the bent box, not its world box turned back (which can
    /// reach the axis). `None` when not finite.
    #[must_use]
    pub fn stretch(&self, b: &Extent3d) -> Option<f64> {
        let mut at = Carried::World(*b);
        let k = stretch_through(self, &mut at)?;
        k.is_finite().then_some(k)
    }
}

/// An enclosure of the image so far: a world box, or a box in a step's coordinates.
enum Carried {
    World(Extent3d),
    Local(Frame, [Ivl; 3]),
}

impl Carried {
    /// The enclosure in `frame`'s coordinates; `None` when it is not finite.
    fn local(&self, frame: &Frame) -> Option<[Ivl; 3]> {
        match self {
            Self::World(b) => Some(local_box(frame, b)),
            Self::Local(f, c) if f == frame => Some(*c),
            Self::Local(f, c) => {
                let q = to_world(f, *c);
                let b = Extent3d::from_bounds(q.x.lo, q.y.lo, q.z.lo, q.x.hi, q.y.hi, q.z.hi)?;
                Some(local_box(frame, &b))
            }
        }
    }
}

/// The stretch of `m` on `at`, moving `at` on to the image.
fn stretch_through(m: &VolumeMap, at: &mut Carried) -> Option<f64> {
    let (frame, c) = match m {
        VolumeMap::Chain(maps) => {
            let mut k = 1.0;
            for step in maps.iter() {
                k *= stretch_through(step, at)?;
            }
            return Some(k);
        }
        VolumeMap::Bend(b) | VolumeMap::Unbend(b) => (b.frame, at.local(&b.frame)?),
        VolumeMap::Twist(t) => (t.frame, at.local(&t.frame)?),
    };
    let [x, y, _] = c;
    let (k, next) = match m {
        VolumeMap::Bend(b) => (1.0_f64.max(reach(x) / b.neutral), bend_local(c, b.neutral)),
        VolumeMap::Unbend(b) => {
            let r = (x.sqr() + y.sqr()).sqrt().lo;
            if r.is_nan() || r <= 0.0 {
                return None;
            }
            (1.0_f64.max(b.neutral / r), unbend_local(c, b.neutral))
        }
        VolumeMap::Twist(t) => {
            let r = fmath::hypot(reach(x), reach(y));
            (t.rate().abs() * r + 1.0, twist_local(c, t.rate()))
        }
        VolumeMap::Chain(_) => return None,
    };
    if next.iter().any(|i| !(i.lo.is_finite() && i.hi.is_finite())) {
        return None;
    }
    *at = Carried::Local(frame, next);
    k.is_finite().then_some(k)
}

#[cfg(test)]
mod tests;
