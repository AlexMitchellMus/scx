// Written for solidcorex. Apache-2.0.
//! The curves a face is cut along, as the file has them: the lines, circles and splines of the
//! surface at one value of a parameter, with a bound of how far each is from the surface over the
//! stretches written, and checked against every point that has to be on one or clear of it.
//!
//! A `LINE` holds a point and a direction and the reader goes on from there. So the direction is
//! the cylinder's own axis, or the cone's generator at that angle, and never the difference of
//! two points: far from the origin those are rounded, and a thousand times that error is at the
//! other end of the stretch. A spline has its poles from a knot inserted into the surface's net, which
//! rounds them: what that comes to is bounded from the poles ([`loss`]).

use scx_curve::{Circle, Curve, Line};
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_p21::part42::geom as g;
use scx_surface::Surface;

use super::super::geometry;
use super::{BLOCK, Look, UNDECIDED, Work, loss, other, pair, spans};

/// A line of a surface at one value of a parameter.
#[derive(Clone, Debug)]
pub(super) struct CutLine {
    /// The curve the writer gets, whose parameter is the surface's other one.
    pub curve: Curve,
    form: Form,
    axis: ParamAxis,
    at: f64,
}

/// The curve by the numbers in the file.
#[derive(Clone, Copy, Debug)]
enum Form {
    /// The point at 0 and the way for 1.
    Line { origin: Point3, way: Vec3 },
    Circle {
        centre: Point3,
        x: Vec3,
        y: Vec3,
        z: Vec3,
        r: f64,
        /// The surface's parameter a quarter turn before `x`, at `x` and a quarter after.
        quarters: [f64; 3],
    },
    Spline {
        /// A bound of how far it is from the surface's net at one parameter.
        off: f64,
    },
}

impl CutLine {
    /// The line of `surface` at `at` of `axis`, the way the other parameter grows. `on` gives the
    /// surface's points. A spline farther than `gap` from it is said to be, not how far.
    pub fn new(
        surface: &Surface,
        axis: ParamAxis,
        at: f64,
        on: impl Fn([f64; 2]) -> Point3,
        gap: f64,
        work: &mut Work<'_>,
    ) -> Look<Self> {
        work.step()?;
        let p = |b: f64| on(pair(axis, at, b));
        let circle = |quarters: [f64; 3], centre: Point3| {
            let [_, a, quarter] = quarters.map(p);
            let (x, y) = (a - centre, quarter - centre);
            let frame = Frame::new(centre, x.cross(y), x).ok_or(UNDECIDED)?;
            let r = Length::from_mm(x.length());
            let circle = Circle::new(frame, r, Sense::Forward).map_err(|_| UNDECIDED)?;
            Look::Ok((Curve::from(circle), quarters))
        };
        let mut off = 0.0;
        let (curve, quarters) = match surface {
            Surface::Cylinder(_) | Surface::Cone(_) => {
                let jet = surface.jet::<1>(Point2::new(at, 0.0), [Approach::Above; 2]);
                let way = jet.get(0, 1).ok_or(UNDECIDED)?;
                let line = Line::new(p(0.0), way).map_err(|_| UNDECIDED)?;
                (Curve::from(line), [0.0; 3])
            }
            Surface::Sphere(s) => {
                let [Some(low), Some(high)] = surface.pole_lines() else {
                    return Err(UNDECIDED);
                };
                let quarters = [low.v, 0.5 * (low.v + high.v), high.v];
                circle(quarters, s.frame().origin())?
            }
            Surface::Torus(_) => {
                let domain = surface.domain();
                let round = match other(axis) {
                    ParamAxis::U => domain.u.period(),
                    ParamAxis::V => domain.v.period(),
                };
                let round = round.ok_or(UNDECIDED)?;
                let (a, z) = (p(0.0), p(0.5 * round));
                circle([0.75 * round, 0.0, 0.25 * round], a + (z - a) * 0.5)?
            }
            _ => {
                let net = surface.net().ok_or(UNDECIDED)?;
                let points = net.points();
                work.pay(points.nrows().saturating_mul(points.ncols()) as u64)?;
                let kv = net.knot_vector(axis);
                let (lo, hi) = kv.ends();
                let at = lo + (at - lo).rem_euclid(hi - lo);
                let iso = net.iso(axis, at).map_err(|_| UNDECIDED)?;
                off = loss::of_line(net, axis, at, &iso, gap, work)?;
                (Curve::from(iso), [0.0; 3])
            }
        };
        let form = match geometry::curve(&curve).map_err(|_| UNDECIDED)? {
            g::Curve::Line { origin, vector } => Form::Line {
                origin: origin.into(),
                way: Vec3::from(vector.orientation) * vector.magnitude,
            },
            g::Curve::Circle { position, radius } => {
                let of = |a: Option<g::P3>| Vec3::from(a.unwrap_or([f64::NAN; 3]));
                let (x, z) = (of(position.ref_direction), of(position.axis));
                Form::Circle {
                    centre: position.origin.into(),
                    x,
                    y: z.cross(x),
                    z,
                    r: radius,
                    quarters,
                }
            }
            _ => Form::Spline { off },
        };
        Ok(Self {
            curve,
            form,
            axis,
            at,
        })
    }

    pub const fn axis(&self) -> ParamAxis {
        self.axis
    }

    pub const fn at(&self) -> f64 {
        self.at
    }

    /// A bound of how far a spline is from the surface's net, mm; nought for the other forms, whose
    /// stretches are measured ([`Self::strays`]).
    pub const fn loss(&self) -> f64 {
        match self.form {
            Form::Spline { off } => off,
            Form::Line { .. } | Form::Circle { .. } => 0.0,
        }
    }

    /// How far `p`, a point met at `b`, is from the written curve, mm. A spline's is that to its
    /// point at `b`, never less.
    pub fn off(&self, p: Point3, b: f64) -> f64 {
        match self.form {
            Form::Line { origin, way } => {
                let d = p - origin;
                (d - way * (d.dot(way) / way.dot(way))).length()
            }
            Form::Circle { centre, z, r, .. } => {
                let d = p - centre;
                let h = d.dot(z);
                scx_num::fmath::hypot(h, (d - z * h).length() - r)
            }
            Form::Spline { .. } => {
                let domain = self.curve.domain();
                let b = domain
                    .period()
                    .map_or(b, |p| b - domain.turns(b).unwrap_or(0.0) * p);
                p.distance(self.curve.point(b))
            }
        }
    }

    /// The most that the written curve is off the line of the surface between `b0` and `b1`, mm.
    /// `on` gives the surface's points.
    ///
    /// Two lines run apart in proportion, so the ends tell it. The difference of two circles over
    /// one angle is `a + b cos + c sin`, which three points give, and it is no longer than the
    /// three together. A spline's bound is of the whole of it, from its poles ([`loss::of_line`]).
    pub fn strays(
        &self,
        [b0, b1]: [f64; 2],
        on: impl Fn([f64; 2]) -> Point3,
        work: &mut Work<'_>,
    ) -> Look<f64> {
        work.step()?;
        let off = |p: Point3, b: f64| p - on(pair(self.axis, self.at, b));
        let most = match self.form {
            Form::Line { origin, way } => {
                let gap = |b: f64| off(origin + way * b, b).length();
                let (from, to) = (gap(b0), gap(b1));
                // `max` leaves out what is not a number
                if !(from.is_finite() && to.is_finite()) {
                    return Err(UNDECIDED);
                }
                from.max(to)
            }
            Form::Circle {
                centre,
                x,
                y,
                r,
                quarters: [before, at, after],
                ..
            } => {
                let low = off(centre - y * r, before);
                let mid = off(centre + x * r, at);
                let high = off(centre + y * r, after);
                let still = (low + high) * 0.5;
                still.length() + (mid - still).length() + ((high - low) * 0.5).length()
            }
            Form::Spline { off } => off,
        };
        if most.is_finite() {
            Ok(most)
        } else {
            Err(UNDECIDED)
        }
    }

    /// Whether every point of the curve is farther than `gap` from `p`. Not where that is not
    /// proved.
    pub fn clears(&self, p: Point3, gap: f64, work: &mut Work<'_>) -> Look<bool> {
        work.step()?;
        if !matches!(self.form, Form::Spline { .. }) {
            return Ok(self.off(p, 0.0) > gap);
        }
        let ends = match &self.curve {
            Curve::Nurbs(n) => n.knot_vector().ends(),
            _ => return Err(UNDECIDED),
        };
        let mut left = vec![[ends.0, ends.1]];
        while let Some([a, b]) = left.pop() {
            let mid = 0.5 * (a + b);
            let spans = spans(&self.curve, a, b);
            if spans > BLOCK && a < mid && mid < b {
                work.step()?;
                left.extend([[a, mid], [mid, b]]);
                continue;
            }
            work.pay(spans)?;
            let on = self.curve.enclose_over(a, b);
            if away(&on, p) > gap {
                continue;
            }
            let near = self.curve.point(mid).distance(p) <= gap;
            if near || reach(&on) <= 0.25 * gap || mid <= a || mid >= b {
                return Ok(false);
            }
            left.extend([[a, mid], [mid, b]]);
        }
        Ok(true)
    }
}

pub(super) fn sides(of: &Point3<Ivl>) -> [Ivl; 3] {
    [of.x, of.y, of.z]
}

/// How far `p` is from the box `of`, at least.
fn away(of: &Point3<Ivl>, p: Point3) -> f64 {
    let d = |i: Ivl, x: f64| (i.lo - x).max(x - i.hi).max(0.0);
    Vec3::new(d(of.x, p.x), d(of.y, p.y), d(of.z, p.z)).length()
}

/// Half the diagonal of the box `of`.
pub(super) fn reach(of: &Point3<Ivl>) -> f64 {
    let [x, y, z] = sides(of).map(|i| 0.5 * (i.hi - i.lo));
    Vec3::new(x, y, z).length()
}

/// The middle of the box `of`.
pub(super) fn middle(of: &Point3<Ivl>) -> Point3 {
    Point3::from(sides(of).map(|i| 0.5 * (i.lo + i.hi)))
}
