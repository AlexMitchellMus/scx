// Written for solidcorex. Apache-2.0.
//! How much a [`VolumeMap`] stretches a distance over a box: the bound a deformed body's
//! tolerances grow by (DF1, 75 §5.5).

use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::ring::Ring;
use scx_num::trig::Ranged;
use scx_num::trig::Trig;

use super::{VolumeMap, bend_local, dir_local, to_local, to_world, twist_local, unbend_local};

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

impl VolumeMap {
    /// [`VolumeMap::stretch`] over a curve's span `over`, grown by `pad` each way, taken from
    /// the curve's own enclosure in the first step's coordinates, not from a world box. A
    /// world box of a thin or tilted edge, turned back into the map's frame, can reach the
    /// axis though the edge does not (a small sector in a skew frame); the enclosure of the
    /// edge itself, an interval evaluation of its points in the frame, does not. `None` when
    /// the enclosure is not finite or the bound is (the unbend's axis, truly).
    #[must_use]
    pub fn stretch_curve(&self, curve: &Curve, over: Extent1d, pad: f64) -> Option<f64> {
        let frame = first_frame(self)?;
        let span = Ivl::new(over.min(), over.max());
        let c = local_curve_box(&frame, curve, span)?;
        let grown = c.map(|i| Ivl::new((i.lo - pad).next_down(), (i.hi + pad).next_up()));
        if grown
            .iter()
            .any(|i| !(i.lo.is_finite() && i.hi.is_finite()))
        {
            return None;
        }
        let mut at = Carried::Local(frame, grown);
        let k = stretch_through(self, &mut at)?;
        k.is_finite().then_some(k)
    }
}

/// An enclosure of the curve's points over `span` in `frame`'s coordinates, from the curve's
/// own local form: a line `o + t d`, a circle `o + r cos t x + r s sin t y`, each with the
/// frame's rotation applied to the constants in `f64` (slack for its rounding added), so the
/// interval carries only the parameter and no dependency across the rotation. `None` for any
/// other kind, whose world box is used instead.
fn local_curve_box(frame: &Frame, curve: &Curve, span: Ivl) -> Option<[Ivl; 3]> {
    let lift = <Ivl as Ring>::lift;
    let slack =
        |a: [f64; 3]| 16.0 * f64::EPSILON * (1.0 + a.iter().fold(0.0_f64, |m, x| m.max(x.abs())));
    let widen = |i: Ivl, e: f64| Ivl::new(i.lo - e, i.hi + e);
    match curve {
        Curve::Line(l) => {
            let o = local_of(frame, l.origin());
            let d = dir_local(frame, l.direction());
            let e = slack(o) + slack(d) * span.lo.abs().max(span.hi.abs());
            let at = |o: f64, d: f64| widen(lift(o) + span * lift(d), e);
            let ([ox, oy, oz], [dx, dy, dz]) = (o, d);
            Some([at(ox, dx), at(oy, dy), at(oz, dz)])
        }
        Curve::Circle(c) => {
            let o = local_of(frame, c.frame().origin());
            let (x, y) = (
                dir_local(frame, *c.frame().x()),
                dir_local(frame, *c.frame().y()),
            );
            let r = c.radius().mm();
            let (sn, cs) = span.sin_cos();
            let e = slack(o) + 2.0 * r * slack(x).max(slack(y));
            let ry = r * c.sense().sign();
            let at =
                |o: f64, x: f64, y: f64| widen(lift(o) + lift(r * x) * cs + lift(ry * y) * sn, e);
            let ([ox, oy, oz], [xx, xy, xz], [yx, yy, yz]) = (o, x, y);
            Some([at(ox, xx, yx), at(oy, xy, yy), at(oz, xz, yz)])
        }
        _ => None,
    }
}

/// `p` in `frame`'s coordinates, in `f64`.
fn local_of(frame: &Frame, p: scx_num::vector3d::Point3) -> [f64; 3] {
    to_local(frame, p)
}

/// The frame of the first step.
fn first_frame(m: &VolumeMap) -> Option<Frame> {
    match m {
        VolumeMap::Bend(b) | VolumeMap::Unbend(b) => Some(b.frame),
        VolumeMap::Twist(t) => Some(t.frame),
        VolumeMap::Chain(maps) => maps.maps().first().and_then(first_frame),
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
            for step in maps.maps() {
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
