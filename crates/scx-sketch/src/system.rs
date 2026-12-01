// Written for solidcorex. Apache-2.0.
//! A 2-D constraint system: scalar variables (free or fixed), points as pairs of them, and
//! constraints over points whose residuals are SK1's ([`crate::residual`]), written once
//! over a [`Scalar`] and evaluated in `f64`, [`Grad`] (the exact Jacobian) and
//! [`Ivl`](scx_num::interval::Ivl) (the certificate).
//!
//! The system holds the structure only. The values are the solve's input
//! ([`solve`](crate::solve::solve)'s `start`), so one system serves many starts (a drag).
//! A fixed variable takes its value from the start and is never moved.
//!
//! Every residual is a length (mm), and every variable a coordinate or a radius (also mm):
//! the Jacobian is unitless, which the solve's damping relies on (research 79 §33).
//!
//! A circle ([`CircleVar`]) is a centre point and a radius variable; an arc is a circle and two
//! end points held on it ([`Constraint::OnCircle`] each), so the radius, tangency and
//! equal-radius rows read one variable for circles and arcs alike (research 79 §41).

use core::fmt;

use scx_num::vector3d::{Point3, Vec3};

use crate::Grad;
use crate::error::{Degenerate, ResidualError};
use crate::residual::{point_on_circle, point_on_line, unit};
use crate::scalar::Scalar;

/// A variable of a [`System`]: its index in the values.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Var(u32);

impl Var {
    pub(crate) const fn new(index: u32) -> Self {
        Self(index)
    }

    /// The variable's index in the values.
    #[must_use]
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// A point of a [`System`]: two variables.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct PointVar {
    /// The x coordinate.
    pub x: Var,
    /// The y coordinate.
    pub y: Var,
}

/// A circle of a [`System`]: a centre point and a radius variable (an arc is a circle and two
/// end points on it).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct CircleVar {
    /// The centre.
    pub centre: PointVar,
    /// The radius, a length (mm).
    pub radius: Var,
}

/// The side of the directed line from `a` to `b` a circle's centre keeps
/// ([`Constraint::TangentLine`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Side {
    /// To the left (counter-clockwise of the direction).
    Left,
    /// To the right.
    Right,
}

/// How two tangent circles touch ([`Constraint::TangentCircles`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Contact {
    /// Each outside the other: the centres are `r_a + r_b` apart.
    Outside,
    /// `b` inside `a`: the centres are `r_a - r_b` apart.
    BInsideA,
    /// `a` inside `b`: the centres are `r_b - r_a` apart.
    AInsideB,
}

/// A constraint of a [`System`]: its index in the order added.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct ConstraintId(u32);

impl ConstraintId {
    pub(crate) const fn new(index: u32) -> Self {
        Self(index)
    }

    /// The constraint's index in the order added.
    #[must_use]
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

/// A constraint on points. Each residual is a length.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Constraint {
    /// `a` and `b` are one point: two rows, `b - a`.
    Coincident {
        /// The first point.
        a: PointVar,
        /// The second point.
        b: PointVar,
    },
    /// `a` and `b` are `distance` apart: one row, `|b - a| - distance`. A distance of 0 is
    /// [`Constraint::Coincident`]'s two rows, since the length has no derivative where it
    /// is met.
    Distance {
        /// The first point.
        a: PointVar,
        /// The second point.
        b: PointVar,
        /// The distance, finite and not negative (mm).
        distance: f64,
    },
    /// `a` and `b` have one y: one row, `b.y - a.y`.
    Horizontal {
        /// The first point.
        a: PointVar,
        /// The second point.
        b: PointVar,
    },
    /// `a` and `b` have one x: one row, `b.x - a.x`.
    Vertical {
        /// The first point.
        a: PointVar,
        /// The second point.
        b: PointVar,
    },
    /// `p` lies on the line through `a` and `b`: one row, the signed distance (SK1's
    /// [`point_on_line`] in the plane `z = 0`, its one nonzero component).
    PointOnLine {
        /// The point held.
        p: PointVar,
        /// A point of the line.
        a: PointVar,
        /// Another point of the line.
        b: PointVar,
    },
    /// `p` lies on the circle through `a`, `b` and `c`: one row, the radial error (SK1's
    /// [`point_on_circle`] in the plane `z = 0`; its height is zero there).
    PointOnCircle {
        /// The point held.
        p: PointVar,
        /// A point of the circle.
        a: PointVar,
        /// A second point of the circle.
        b: PointVar,
        /// A third point of the circle.
        c: PointVar,
    },
    /// `b` lies `distance` to the right of `a` (signed): one row, `b.x - a.x - distance`.
    /// Linear, so the solve eliminates it exactly.
    HorizontalDistance {
        /// The first point.
        a: PointVar,
        /// The second point.
        b: PointVar,
        /// The signed offset along x, finite (mm).
        distance: f64,
    },
    /// `b` lies `distance` above `a` (signed): one row, `b.y - a.y - distance`. Linear, so
    /// the solve eliminates it exactly.
    VerticalDistance {
        /// The first point.
        a: PointVar,
        /// The second point.
        b: PointVar,
        /// The signed offset along y, finite (mm).
        distance: f64,
    },
    /// `m` is the midpoint of `a` and `b`: two rows, `m - (a + b) / 2`.
    Midpoint {
        /// The midpoint.
        m: PointVar,
        /// One end.
        a: PointVar,
        /// The other end.
        b: PointVar,
    },
    /// `q` is `p` mirrored across the line through `a` and `b`: two rows, the signed distance
    /// of `(p + q) / 2` from the line (SK1's [`point_on_line`]) and `(q - p) . (b - a) / |b - a|`.
    Symmetric {
        /// The point mirrored.
        p: PointVar,
        /// Its image.
        q: PointVar,
        /// A point of the axis.
        a: PointVar,
        /// Another point of the axis.
        b: PointVar,
    },
    /// `p` lies on `circle`: one row, `|p - centre| - radius`. A point at the centre is
    /// [`Degenerate::PointOnCircleAxis`] (the length has no derivative there).
    OnCircle {
        /// The point held.
        p: PointVar,
        /// The circle.
        circle: CircleVar,
    },
    /// `circle`'s radius is `radius`: one row, `r - radius`. Linear, so the solve eliminates
    /// it exactly.
    Radius {
        /// The circle.
        circle: CircleVar,
        /// The radius, finite and positive (mm).
        radius: f64,
    },
    /// `a` and `b` have one radius: one row, `r_b - r_a`. Linear, so the solve eliminates it
    /// exactly.
    EqualRadius {
        /// The first circle.
        a: CircleVar,
        /// The second circle.
        b: CircleVar,
    },
    /// The segments `a0 b0` and `a1 b1` have one length: one row, `|b1 - a1| - |b0 - a0|`.
    /// A segment of no length is [`Degenerate::CoincidentLinePoints`].
    EqualLength {
        /// The first segment's start.
        a0: PointVar,
        /// The first segment's end.
        b0: PointVar,
        /// The second segment's start.
        a1: PointVar,
        /// The second segment's end.
        b1: PointVar,
    },
    /// The line through `a` and `b` touches `circle`, whose centre keeps `side` of it: one
    /// row, the centre's distance on that side less the radius (SK1's [`point_on_line`],
    /// signed). Touch-free: no point of contact is named. With the radius known and the
    /// line known, the centre's locus is the parallel at the radius.
    TangentLine {
        /// The circle.
        circle: CircleVar,
        /// A point of the line.
        a: PointVar,
        /// Another point of the line.
        b: PointVar,
        /// The side of `a -> b` the centre keeps.
        side: Side,
    },
    /// Tangency of `circle` and the line through `a` and `b` at the touch point `p` (a point
    /// the caller's other constraints hold on both, such as a shared end): one row, the
    /// radius to `p` along the line's direction, `(p - centre) . (b - a) / |b - a|`. Unlike
    /// [`Constraint::TangentLine`] it fixes where along the line `p` lies to first order, so
    /// a joint is counted rigid where the touch-free form leaves a double root.
    TangentLineAt {
        /// The circle.
        circle: CircleVar,
        /// A point of the line.
        a: PointVar,
        /// Another point of the line.
        b: PointVar,
        /// The touch point.
        p: PointVar,
    },
    /// The circles `a` and `b` touch as `contact` says: one row, the centres' distance less
    /// the sum (outside) or difference (one inside the other) of the radii. Touch-free.
    /// Concentric centres are [`Degenerate::ZeroVector`].
    TangentCircles {
        /// The first circle.
        a: CircleVar,
        /// The second circle.
        b: CircleVar,
        /// How they touch.
        contact: Contact,
    },
    /// Tangency of the circles `a` and `b` at the touch point `p` (a point the caller's other
    /// constraints hold on both): one row, the two centres and `p` collinear,
    /// `(p - c_a) x (p - c_b) / (|p - c_a| + |p - c_b|)`.
    TangentCirclesAt {
        /// The first circle.
        a: CircleVar,
        /// The second circle.
        b: CircleVar,
        /// The touch point.
        p: PointVar,
    },
}

/// The most variables one constraint reads (four points: [`Constraint::PointOnCircle`],
/// [`Constraint::Symmetric`], [`Constraint::EqualLength`], [`Constraint::TangentLineAt`]).
pub(crate) const MAX_LOCAL: usize = 8;
/// The most rows one constraint gives.
pub(crate) const MAX_ROWS: usize = 2;

/// A constraint's rows in a ring: `len` of the `MAX_ROWS` are used.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Rows<T> {
    pub(crate) r: [T; MAX_ROWS],
    pub(crate) len: usize,
}

/// One constraint's rows in `f64` and their exact gradients in its local variables.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Linearized {
    pub(crate) r: [f64; MAX_ROWS],
    pub(crate) d: [[f64; MAX_LOCAL]; MAX_ROWS],
    pub(crate) len: usize,
}

impl Constraint {
    /// The variables the constraint reads, in the order its residual takes them, and how
    /// many of the `MAX_LOCAL` are used.
    #[inline]
    pub(crate) fn vars(&self) -> ([Var; MAX_LOCAL], usize) {
        // One match straight to literal arrays (no iterator, no point list in between): this
        // runs per constraint per iteration and must inline.
        let z = Var(0);
        match *self {
            Self::Coincident { a, b }
            | Self::Distance { a, b, .. }
            | Self::Horizontal { a, b }
            | Self::Vertical { a, b }
            | Self::HorizontalDistance { a, b, .. }
            | Self::VerticalDistance { a, b, .. } => ([a.x, a.y, b.x, b.y, z, z, z, z], 4),
            Self::PointOnLine { p, a, b } | Self::Midpoint { m: p, a, b } => {
                ([p.x, p.y, a.x, a.y, b.x, b.y, z, z], 6)
            }
            Self::PointOnCircle { p, a, b, c }
            | Self::Symmetric {
                p,
                q: a,
                a: b,
                b: c,
            }
            | Self::EqualLength {
                a0: p,
                b0: a,
                a1: b,
                b1: c,
            }
            | Self::TangentLineAt {
                circle: CircleVar { centre: p, .. },
                a,
                b,
                p: c,
            } => ([p.x, p.y, a.x, a.y, b.x, b.y, c.x, c.y], 8),
            Self::OnCircle { p, circle } => {
                let c = circle.centre;
                ([p.x, p.y, c.x, c.y, circle.radius, z, z, z], 5)
            }
            Self::Radius { circle, .. } => ([circle.radius, z, z, z, z, z, z, z], 1),
            Self::EqualRadius { a, b } => ([a.radius, b.radius, z, z, z, z, z, z], 2),
            Self::TangentLine { circle, a, b, .. } => {
                let c = circle.centre;
                ([c.x, c.y, a.x, a.y, b.x, b.y, circle.radius, z], 7)
            }
            Self::TangentCircles { a, b, .. } => {
                let (c, d) = (a.centre, b.centre);
                ([c.x, c.y, d.x, d.y, a.radius, b.radius, z, z], 6)
            }
            Self::TangentCirclesAt { a, b, p } => {
                let (c, d) = (a.centre, b.centre);
                ([p.x, p.y, c.x, c.y, d.x, d.y, z, z], 6)
            }
        }
    }

    /// The number of rows.
    pub(crate) fn rows(&self) -> usize {
        match *self {
            Self::Coincident { .. }
            | Self::Distance { distance: 0.0, .. }
            | Self::Midpoint { .. }
            | Self::Symmetric { .. } => 2,
            Self::Distance { .. }
            | Self::Horizontal { .. }
            | Self::Vertical { .. }
            | Self::PointOnLine { .. }
            | Self::PointOnCircle { .. }
            | Self::HorizontalDistance { .. }
            | Self::VerticalDistance { .. }
            | Self::OnCircle { .. }
            | Self::Radius { .. }
            | Self::EqualRadius { .. }
            | Self::EqualLength { .. }
            | Self::TangentLine { .. }
            | Self::TangentLineAt { .. }
            | Self::TangentCircles { .. }
            | Self::TangentCirclesAt { .. } => 1,
        }
    }

    /// The target length the constraint carries (a distance), for the solve's scale.
    pub(crate) fn target(&self) -> f64 {
        match *self {
            Self::Distance { distance, .. }
            | Self::Radius {
                radius: distance, ..
            } => distance,
            Self::HorizontalDistance { distance, .. } | Self::VerticalDistance { distance, .. } => {
                distance.abs()
            }
            _ => 0.0,
        }
    }

    /// The rows over local values `x` (in [`Constraint::vars`]' order; the unused tail
    /// ignored), one body for every ring.
    pub(crate) fn residual<T: Scalar>(&self, x: [T; MAX_LOCAL]) -> Result<Rows<T>, ResidualError> {
        let zero = T::lift(0.0);
        let [x0, y0, x1, y1, x2, y2, x3, y3] = x;
        let p3 = |x: T, y: T| Point3::new(x, y, zero);
        let one = |r: T| Rows {
            r: [r, zero],
            len: 1,
        };
        let rows = match *self {
            Self::Coincident { .. } => Rows {
                r: [x1 - x0, y1 - y0],
                len: 2,
            },
            Self::Distance { distance, .. } => {
                if distance == 0.0 {
                    Rows {
                        r: [x1 - x0, y1 - y0],
                        len: 2,
                    }
                } else {
                    one(T::hypot3(x1 - x0, y1 - y0, zero) - T::lift(distance))
                }
            }
            Self::Horizontal { .. } => one(y1 - y0),
            Self::Vertical { .. } => one(x1 - x0),
            Self::PointOnLine { .. } => {
                let [_, _, z] = point_on_line(p3(x0, y0), p3(x1, y1), p3(x2, y2))?;
                one(z)
            }
            Self::PointOnCircle { .. } => {
                let [_, radial] = point_on_circle(p3(x0, y0), p3(x1, y1), p3(x2, y2), p3(x3, y3))?;
                one(radial)
            }
            Self::HorizontalDistance { distance, .. } => one(x1 - x0 - T::lift(distance)),
            Self::VerticalDistance { distance, .. } => one(y1 - y0 - T::lift(distance)),
            Self::Midpoint { .. } => {
                let half = T::lift(0.5);
                Rows {
                    r: [x0 - (x1 + x2) * half, y0 - (y1 + y2) * half],
                    len: 2,
                }
            }
            Self::Symmetric { .. } => {
                let half = T::lift(0.5);
                let mid = p3((x0 + x1) * half, (y0 + y1) * half);
                let [_, _, off] = point_on_line(mid, p3(x2, y2), p3(x3, y3))?;
                let u = unit(Vec3::new(x3 - x2, y3 - y2, zero))?;
                Rows {
                    r: [off, (x1 - x0) * u.x + (y1 - y0) * u.y],
                    len: 2,
                }
            }
            // [p, centre, r]
            Self::OnCircle { .. } => {
                let (dx, dy) = (x0 - x1, y0 - y1);
                if T::DERIVATIVES && is_zero(dx) && is_zero(dy) {
                    return Err(Degenerate::PointOnCircleAxis.into());
                }
                one(T::hypot3(dx, dy, zero) - x2)
            }
            // [r]
            Self::Radius { radius, .. } => one(x0 - T::lift(radius)),
            // [r_a, r_b]
            Self::EqualRadius { .. } => one(y0 - x0),
            // [a0, b0, a1, b1]
            Self::EqualLength { .. } => {
                let seg = |ax: T, ay: T, bx: T, by: T| {
                    let (dx, dy) = (bx - ax, by - ay);
                    if is_zero(dx) && is_zero(dy) {
                        Err(ResidualError::from(Degenerate::CoincidentLinePoints))
                    } else {
                        Ok(T::hypot3(dx, dy, zero))
                    }
                };
                one(seg(x2, y2, x3, y3)? - seg(x0, y0, x1, y1)?)
            }
            // [centre, a, b, r]; `point_on_line`'s height is negative on the left.
            Self::TangentLine { side, .. } => {
                let [_, _, z] = point_on_line(p3(x0, y0), p3(x1, y1), p3(x2, y2))?;
                let d = match side {
                    Side::Left => -z,
                    Side::Right => z,
                };
                one(d - x3)
            }
            // [centre, a, b, p]
            Self::TangentLineAt { .. } => {
                let u = unit(Vec3::new(x2 - x1, y2 - y1, zero))?;
                one((x3 - x0) * u.x + (y3 - y0) * u.y)
            }
            // [c_a, c_b, r_a, r_b]
            Self::TangentCircles { contact, .. } => {
                let (dx, dy) = (x1 - x0, y1 - y0);
                if is_zero(dx) && is_zero(dy) {
                    return Err(Degenerate::ZeroVector.into());
                }
                let gap = match contact {
                    Contact::Outside => x2 + y2,
                    Contact::BInsideA => x2 - y2,
                    Contact::AInsideB => y2 - x2,
                };
                one(T::hypot3(dx, dy, zero) - gap)
            }
            // [p, c_a, c_b]
            Self::TangentCirclesAt { .. } => {
                let (ux, uy, vx, vy) = (x0 - x1, y0 - y1, x0 - x2, y0 - y2);
                let (lu, lv) = (T::hypot3(ux, uy, zero), T::hypot3(vx, vy, zero));
                if is_zero(lu) || is_zero(lv) {
                    return Err(Degenerate::ZeroVector.into());
                }
                one((ux * vy - uy * vx) / (lu + lv))
            }
        };
        if rows.r.iter().take(rows.len).all(|t| t.representable()) {
            Ok(rows)
        } else {
            Err(ResidualError::Unrepresentable)
        }
    }

    /// The rows in `f64` at local values `x`.
    pub(crate) fn value(&self, x: [f64; MAX_LOCAL]) -> Result<Rows<f64>, ResidualError> {
        self.residual(x)
    }

    /// The rows and their exact gradients at local values `x`, through [`Grad`] of the
    /// constraint's own width rounded up to even (2, 4, 6 or 8 variables).
    pub(crate) fn linearize(&self, x: [f64; MAX_LOCAL]) -> Result<Linearized, ResidualError> {
        match self.vars().1 {
            0..=2 => self.linearize_n::<2>(x),
            3 | 4 => self.linearize_n::<4>(x),
            5 | 6 => self.linearize_n::<6>(x),
            _ => self.linearize_n::<8>(x),
        }
    }

    fn linearize_n<const K: usize>(
        &self,
        x: [f64; MAX_LOCAL],
    ) -> Result<Linearized, ResidualError> {
        let mut i = 0;
        let seeded = x.map(|v| {
            let mut d = [0.0; K];
            if let Some(e) = d.get_mut(i) {
                *e = 1.0;
            }
            i += 1;
            Grad::<K> { v, d }
        });
        let rows = self.residual(seeded)?;
        let mut out = Linearized {
            r: [0.0; MAX_ROWS],
            d: [[0.0; MAX_LOCAL]; MAX_ROWS],
            len: rows.len,
        };
        for ((r, d), g) in out.r.iter_mut().zip(&mut out.d).zip(rows.r) {
            *r = g.v;
            for (e, f) in d.iter_mut().zip(g.d) {
                *e = f;
            }
        }
        Ok(out)
    }

    /// The local values of the constraint's variables, read from `values`.
    pub(crate) fn gather<T: Copy>(&self, mut x: impl FnMut(Var) -> T, pad: T) -> [T; MAX_LOCAL] {
        let (vars, k) = self.vars();
        let mut out = [pad; MAX_LOCAL];
        for (o, &v) in out.iter_mut().zip(vars.iter().take(k)) {
            *o = x(v);
        }
        out
    }

    /// The radius variables of the circles the constraint reads (at most two).
    pub(crate) fn radii(&self) -> [Option<Var>; 2] {
        match *self {
            Self::OnCircle { circle, .. }
            | Self::Radius { circle, .. }
            | Self::TangentLine { circle, .. }
            | Self::TangentLineAt { circle, .. } => [Some(circle.radius), None],
            Self::EqualRadius { a, b }
            | Self::TangentCircles { a, b, .. }
            | Self::TangentCirclesAt { a, b, .. } => [Some(a.radius), Some(b.radius)],
            _ => [None, None],
        }
    }

    /// The points the constraint reads, in its residual's order (its radii follow them in
    /// [`Constraint::vars`]).
    pub(crate) fn point_list(&self) -> ([Option<PointVar>; 4], usize) {
        let n = None;
        let out = match *self {
            Self::Coincident { a, b }
            | Self::Distance { a, b, .. }
            | Self::Horizontal { a, b }
            | Self::Vertical { a, b }
            | Self::HorizontalDistance { a, b, .. }
            | Self::VerticalDistance { a, b, .. }
            | Self::OnCircle {
                p: a,
                circle: CircleVar { centre: b, .. },
            } => [Some(a), Some(b), n, n],
            Self::TangentCircles { a, b, .. } => [Some(a.centre), Some(b.centre), n, n],
            Self::PointOnLine { p, a, b } | Self::Midpoint { m: p, a, b } => {
                [Some(p), Some(a), Some(b), n]
            }
            Self::TangentLine { circle, a, b, .. } => [Some(circle.centre), Some(a), Some(b), n],
            Self::TangentCirclesAt { a, b, p } => [Some(p), Some(a.centre), Some(b.centre), n],
            Self::PointOnCircle { p, a, b, c }
            | Self::Symmetric {
                p,
                q: a,
                a: b,
                b: c,
            }
            | Self::EqualLength {
                a0: p,
                b0: a,
                a1: b,
                b1: c,
            } => [Some(p), Some(a), Some(b), Some(c)],
            Self::TangentLineAt { circle, a, b, p } => {
                [Some(circle.centre), Some(a), Some(b), Some(p)]
            }
            Self::Radius { .. } | Self::EqualRadius { .. } => [n; 4],
        };
        let k = out.iter().take_while(|p| p.is_some()).count();
        (out, k)
    }
}

/// Whether a scalar is exactly the point zero.
fn is_zero<T: Scalar>(t: T) -> bool {
    t.bounds() == (0.0, 0.0)
}

/// Why a constraint was not added.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SystemError {
    /// The constraint names a variable the system does not have.
    UnknownVar {
        /// The variable's index.
        index: usize,
    },
    /// A distance that is negative or not finite (a signed offset that is not finite).
    BadDistance {
        /// The distance given.
        distance: f64,
    },
    /// A radius that is not positive or not finite.
    BadRadius {
        /// The radius given.
        radius: f64,
    },
}

impl fmt::Display for SystemError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownVar { index } => write!(f, "variable {index} is not in the system"),
            Self::BadDistance { distance } => {
                write!(f, "the distance {distance} is negative or not finite")
            }
            Self::BadRadius { radius } => {
                write!(f, "the radius {radius} is not positive or not finite")
            }
        }
    }
}

impl core::error::Error for SystemError {}

/// A constraint system: its variables (free or fixed) and its constraints, in the order
/// added. The order is the solve's: columns, rows and components follow it.
#[derive(Debug, Clone, Default)]
pub struct System {
    fixed: Vec<bool>,
    constraints: Vec<Constraint>,
}

impl System {
    /// An empty system.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            fixed: Vec::new(),
            constraints: Vec::new(),
        }
    }

    fn push(&mut self, fixed: bool) -> Var {
        let v = Var(u32::try_from(self.fixed.len()).unwrap_or(u32::MAX));
        self.fixed.push(fixed);
        v
    }

    /// A free variable: the solve may move it.
    pub fn var(&mut self) -> Var {
        self.push(false)
    }

    /// A fixed variable: it keeps its start value.
    pub fn fixed_var(&mut self) -> Var {
        self.push(true)
    }

    /// A point of two free variables.
    pub fn point(&mut self) -> PointVar {
        PointVar {
            x: self.var(),
            y: self.var(),
        }
    }

    /// A point of two fixed variables.
    pub fn fixed_point(&mut self) -> PointVar {
        PointVar {
            x: self.fixed_var(),
            y: self.fixed_var(),
        }
    }

    /// A circle of a free centre and a free radius.
    pub fn circle(&mut self) -> CircleVar {
        CircleVar {
            centre: self.point(),
            radius: self.var(),
        }
    }

    /// Adds a constraint.
    ///
    /// # Errors
    /// [`SystemError::UnknownVar`] when it names a variable not in the system;
    /// [`SystemError::BadDistance`] for a negative or non-finite distance, or a non-finite
    /// signed offset; [`SystemError::BadRadius`] for a radius not positive and finite.
    pub fn add(&mut self, c: Constraint) -> Result<ConstraintId, SystemError> {
        let (vars, k) = c.vars();
        for v in vars.iter().take(k) {
            if v.index() >= self.fixed.len() {
                return Err(SystemError::UnknownVar { index: v.index() });
            }
        }
        match c {
            Constraint::Distance { distance, .. } if !(distance.is_finite() && distance >= 0.0) => {
                return Err(SystemError::BadDistance { distance });
            }
            Constraint::HorizontalDistance { distance, .. }
            | Constraint::VerticalDistance { distance, .. }
                if !distance.is_finite() =>
            {
                return Err(SystemError::BadDistance { distance });
            }
            Constraint::Radius { radius, .. } if !(radius.is_finite() && radius > 0.0) => {
                return Err(SystemError::BadRadius { radius });
            }
            _ => {}
        }
        let id = ConstraintId(u32::try_from(self.constraints.len()).unwrap_or(u32::MAX));
        self.constraints.push(c);
        Ok(id)
    }

    /// The number of variables.
    #[must_use]
    pub fn len_vars(&self) -> usize {
        self.fixed.len()
    }

    /// Whether `v` is fixed.
    #[must_use]
    pub fn is_fixed(&self, v: Var) -> bool {
        self.fixed.get(v.index()).copied().unwrap_or(true)
    }

    /// The system with every [`Constraint::Distance`] of `0 < d <= zone` made the zero
    /// distance (coincidence), or `None` when it has none (research 79 SK9): a distance the
    /// resolution cannot tell from zero is coincidence, with coincidence's two linear rows,
    /// in the solve and in the rank analysis alike. The constraints keep their ids.
    pub(crate) fn snapped(&self, zone: f64) -> Option<Self> {
        let near = |c: &Constraint| matches!(*c, Constraint::Distance { distance, .. } if distance > 0.0 && distance <= zone);
        if !self.constraints.iter().any(near) {
            return None;
        }
        let mut out = self.clone();
        for c in &mut out.constraints {
            if near(c)
                && let Constraint::Distance { distance, .. } = c
            {
                *distance = 0.0;
            }
        }
        Some(out)
    }

    /// The constraints, in the order added.
    #[must_use]
    pub fn constraints(&self) -> &[Constraint] {
        &self.constraints
    }

    /// The independent parts: union-find joins the free variables each constraint reads
    /// (the lower root wins). Each part holds its constraints and free variables, both
    /// ascending; parts are ordered by first constraint. A constraint on fixed variables
    /// only is in none. Ids are indices and never renumbered (a system only grows), so an
    /// edit that adds to one part leaves the others' ids and contents as they were.
    ///
    /// Each part solves alone ([`solve_part`](crate::solve_part)); a whole solve equals its
    /// parts solved in any order and merged, to the bit (04, SK-arch).
    #[must_use]
    pub fn parts(&self) -> Vec<Part> {
        let n = self.len_vars();
        let mut parent: Vec<usize> = (0..n).collect();
        let find = |parent: &mut Vec<usize>, mut i: usize| {
            while let Some(&p) = parent.get(i) {
                if p == i {
                    break;
                }
                let gp = parent.get(p).copied().unwrap_or(p);
                if let Some(e) = parent.get_mut(i) {
                    *e = gp;
                }
                i = gp;
            }
            i
        };
        for c in &self.constraints {
            let (vars, k) = c.vars();
            let mut first: Option<usize> = None;
            for v in vars.iter().take(k).filter(|v| !self.is_fixed(**v)) {
                let rv = find(&mut parent, v.index());
                match first {
                    None => first = Some(rv),
                    Some(r0) if r0 != rv => {
                        if let Some(e) = parent.get_mut(r0.max(rv)) {
                            *e = r0.min(rv);
                        }
                        first = Some(r0.min(rv));
                    }
                    Some(_) => {}
                }
            }
        }
        let mut index_of_root: Vec<Option<usize>> = vec![None; n];
        let mut out: Vec<Part> = Vec::new();
        for (ci, c) in self.constraints.iter().enumerate() {
            let (vars, k) = c.vars();
            let Some(v) = vars.iter().take(k).find(|v| !self.is_fixed(**v)) else {
                continue;
            };
            let root = find(&mut parent, v.index());
            let at = match index_of_root.get_mut(root) {
                Some(Some(at)) => *at,
                Some(slot) => {
                    *slot = Some(out.len());
                    out.push(Part::default());
                    out.len() - 1
                }
                None => continue,
            };
            if let Some(part) = out.get_mut(at) {
                part.constraints
                    .push(ConstraintId(u32::try_from(ci).unwrap_or(u32::MAX)));
            }
        }
        for v in 0..n {
            let var = Var(u32::try_from(v).unwrap_or(u32::MAX));
            if self.is_fixed(var) {
                continue;
            }
            let root = find(&mut parent, v);
            if let Some(Some(at)) = index_of_root.get(root)
                && let Some(part) = out.get_mut(*at)
            {
                part.vars.push(var);
            }
        }
        out
    }
}

/// An independent part of a [`System`] ([`System::parts`]): constraints that share free
/// variables, directly or through each other, and those variables.
#[derive(Debug, Clone, Default, PartialEq, Eq, Hash)]
pub struct Part {
    constraints: Vec<ConstraintId>,
    vars: Vec<Var>,
}

impl Part {
    /// Its constraints, ascending.
    #[must_use]
    pub fn constraints(&self) -> &[ConstraintId] {
        &self.constraints
    }

    /// Its free variables, ascending.
    #[must_use]
    pub fn vars(&self) -> &[Var] {
        &self.vars
    }
}

#[cfg(test)]
#[allow(clippy::indexing_slicing, clippy::unwrap_used)]
mod tests {
    use super::*;

    /// The circle-kind constraints over one system: points 0-3, circles 0-1.
    fn kinds() -> Vec<Constraint> {
        let mut s = System::new();
        let p: Vec<PointVar> = (0..4).map(|_| s.point()).collect();
        let c = [s.circle(), s.circle()];
        vec![
            Constraint::OnCircle {
                p: p[0],
                circle: c[0],
            },
            Constraint::Radius {
                circle: c[0],
                radius: 2.5,
            },
            Constraint::EqualRadius { a: c[0], b: c[1] },
            Constraint::EqualLength {
                a0: p[0],
                b0: p[1],
                a1: p[2],
                b1: p[3],
            },
            Constraint::TangentLine {
                circle: c[0],
                a: p[1],
                b: p[2],
                side: Side::Left,
            },
            Constraint::TangentLine {
                circle: c[1],
                a: p[1],
                b: p[2],
                side: Side::Right,
            },
            Constraint::TangentLineAt {
                circle: c[0],
                a: p[1],
                b: p[2],
                p: p[3],
            },
            Constraint::TangentCircles {
                a: c[0],
                b: c[1],
                contact: Contact::Outside,
            },
            Constraint::TangentCircles {
                a: c[0],
                b: c[1],
                contact: Contact::BInsideA,
            },
            Constraint::TangentCircles {
                a: c[0],
                b: c[1],
                contact: Contact::AInsideB,
            },
            Constraint::TangentCirclesAt {
                a: c[0],
                b: c[1],
                p: p[3],
            },
        ]
    }

    /// The exact gradient agrees with a central difference at random general points, and the
    /// value with the `f64` residual bit for bit.
    #[test]
    fn gradients_match_central_differences() {
        let mut seed = 11u64;
        let mut rnd = || {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (seed >> 11) as f64 / (1u64 << 53) as f64 * 10.0 - 5.0
        };
        for c in kinds() {
            let k = c.vars().1;
            for _ in 0..50 {
                let x: [f64; MAX_LOCAL] = core::array::from_fn(|_| rnd());
                let lin = c.linearize(x).unwrap();
                let val = c.value(x).unwrap();
                assert_eq!(lin.len, c.rows());
                for row in 0..lin.len {
                    assert_eq!(lin.r[row].to_bits(), val.r[row].to_bits(), "{c:?}");
                    for j in 0..k {
                        let h = 1e-6;
                        let (mut up, mut dn) = (x, x);
                        up[j] += h;
                        dn[j] -= h;
                        let fd =
                            (c.value(up).unwrap().r[row] - c.value(dn).unwrap().r[row]) / (2.0 * h);
                        assert!(
                            (fd - lin.d[row][j]).abs() <= 1e-6 * (1.0 + fd.abs()),
                            "{c:?} d{j}: {} vs {fd}",
                            lin.d[row][j]
                        );
                    }
                    assert!(lin.d[row][k..].iter().all(|&d| d == 0.0));
                }
            }
        }
    }

    /// Where a length or direction has no derivative the residual says why, typed.
    #[test]
    fn degenerate_operands_are_typed() {
        let ks = kinds();
        let z = [0.0; MAX_LOCAL];
        let cause = |c: &Constraint| c.linearize(z).err();
        // A point at the centre; a segment of no length; a line of no length; concentric.
        let deg = |d: Degenerate| Some(ResidualError::Degenerate(d));
        assert_eq!(cause(&ks[0]), deg(Degenerate::PointOnCircleAxis));
        assert_eq!(cause(&ks[3]), deg(Degenerate::CoincidentLinePoints));
        assert_eq!(cause(&ks[4]), deg(Degenerate::CoincidentLinePoints));
        assert_eq!(cause(&ks[6]), deg(Degenerate::ZeroVector));
        assert_eq!(cause(&ks[7]), deg(Degenerate::ZeroVector));
        assert_eq!(cause(&ks[10]), deg(Degenerate::ZeroVector));
    }
}
