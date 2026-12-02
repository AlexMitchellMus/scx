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

use core::f64::consts::TAU;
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
    /// `p` lies `distance` from the line through `a` and `b`, on `side` of it: one row, its
    /// signed distance on that side less `distance` (SK1's [`point_on_line`]). At 0 it is
    /// [`Constraint::PointOnLine`]'s row up to sign.
    PointLineDistance {
        /// The point held.
        p: PointVar,
        /// A point of the line.
        a: PointVar,
        /// Another point of the line.
        b: PointVar,
        /// The side of `a -> b` the point keeps.
        side: Side,
        /// The distance, finite and not negative (mm).
        distance: f64,
    },
    /// `p` lies `gap` outside the edge of `circle` along its radius (a negative `gap` is
    /// within the edge): one row, `|p - centre| - radius - gap`. A gap of 0 is
    /// [`Constraint::OnCircle`]'s row; a point at the centre is
    /// [`Degenerate::PointOnCircleAxis`].
    PointCircleDistance {
        /// The point held.
        p: PointVar,
        /// The circle (an arc's whole circle).
        circle: CircleVar,
        /// The signed gap from the edge, outward positive, finite (mm).
        gap: f64,
    },
    /// The edge of `circle`, whose centre keeps `side` of the line through `a` and `b`, lies
    /// `gap` from the line (a negative `gap` is how far the edge reaches past it): one row,
    /// the centre's distance on that side less the radius less `gap`. A gap of 0 is
    /// [`Constraint::TangentLine`]'s row.
    LineCircleDistance {
        /// The circle (an arc's whole circle).
        circle: CircleVar,
        /// A point of the line.
        a: PointVar,
        /// Another point of the line.
        b: PointVar,
        /// The side of `a -> b` the centre keeps.
        side: Side,
        /// The signed gap, positive while the line misses the circle, finite (mm).
        gap: f64,
    },
    /// The edges of the circles `a` and `b`, lying as `contact` says, are `gap` apart along
    /// the line through their centres: one row, the centres' distance less what `contact`
    /// and `gap` make it (`r_a + r_b + gap` outside, a negative gap being an overlap;
    /// `r_a - r_b - gap` with `b` inside `a`; `r_b - r_a - gap` with `a` inside `b`). A gap
    /// of 0 is [`Constraint::TangentCircles`]'s row. Concentric centres are
    /// [`Degenerate::ZeroVector`].
    CircleCircleDistance {
        /// The first circle.
        a: CircleVar,
        /// The second circle.
        b: CircleVar,
        /// How they lie.
        contact: Contact,
        /// The signed gap between the edges, finite (mm).
        gap: f64,
    },
    /// The lines `a0 b0` and `a1 b1` are parallel: one row, the sine of the angle between
    /// them times their mean length, `cross(d0, d1) (|d0| + |d1|) / (2 |d0| |d1|)`, a length
    /// that shrinking one line cannot meet. Either direction holds it. A line of no length
    /// is [`Degenerate::CoincidentLinePoints`].
    Parallel {
        /// The first line's start.
        a0: PointVar,
        /// The first line's end.
        b0: PointVar,
        /// The second line's start.
        a1: PointVar,
        /// The second line's end.
        b1: PointVar,
    },
    /// The lines `a0 b0` and `a1 b1` are perpendicular: one row, the cosine of the angle
    /// between them times their mean length (as [`Constraint::Parallel`] with the dot
    /// product).
    Perpendicular {
        /// The first line's start.
        a0: PointVar,
        /// The first line's end.
        b0: PointVar,
        /// The second line's start.
        a1: PointVar,
        /// The second line's end.
        b1: PointVar,
    },
    /// The direction `a1 -> b1` is turned `angle` (radians, counter-clockwise) from
    /// `a0 -> b0`: one row, `(|d0| + |d1|) tan((theta - angle) / 2)`, which is
    /// `(|d0| + |d1|) / 2 (theta - angle)` to first order and has the one root `theta =
    /// angle` (the opposite direction is a pole, [`Degenerate::OppositeAngle`]). A line of no
    /// length is [`Degenerate::CoincidentLinePoints`].
    Angle {
        /// The first line's start.
        a0: PointVar,
        /// The first line's end.
        b0: PointVar,
        /// The second line's start.
        a1: PointVar,
        /// The second line's end.
        b1: PointVar,
        /// The turn from the first line to the second, finite (radians).
        angle: f64,
    },
    /// The direction `a -> b` is turned `angle` (radians, counter-clockwise) from the x
    /// axis: one row, `2 |d| tan((theta - angle) / 2)`, which is `|d| (theta - angle)` to
    /// first order (the pin's `LineAngle`, its wrapped angle error times the line's length)
    /// and has the one root `theta = angle` (the opposite direction is a pole,
    /// [`Degenerate::OppositeAngle`]). A line of no length is
    /// [`Degenerate::CoincidentLinePoints`].
    LineAngle {
        /// The line's start.
        a: PointVar,
        /// The line's end.
        b: PointVar,
        /// The turn from the x axis, finite (radians).
        angle: f64,
    },
    /// The arc about `centre` turns `sweep` (radians, counter-clockwise; a negative sweep is
    /// clockwise) from `start` to `end`: one row, [`Constraint::Angle`]'s from
    /// `centre -> start` to `centre -> end`, `(|s - c| + |e - c|) tan((theta - sweep) / 2)`,
    /// the radius times the sweep error to first order (the pin's `ArcSweep`). An end at the
    /// centre is [`Degenerate::CoincidentLinePoints`].
    ArcSweep {
        /// The arc's centre.
        centre: PointVar,
        /// The arc's start.
        start: PointVar,
        /// The arc's end.
        end: PointVar,
        /// The turn from start to end, more than none and less than a full turn either way
        /// (radians).
        sweep: f64,
    },
    /// The slot whose end rounds are `a` and `b` is `length` long overall: one row,
    /// `|c_b - c_a| + r_a + r_b - length` (the pin's `SlotOverallLength`). One centre for
    /// both is the radii's row alone; centres that meet otherwise are
    /// [`Degenerate::ZeroVector`].
    SlotLength {
        /// The first end round.
        a: CircleVar,
        /// The second end round.
        b: CircleVar,
        /// The overall length, finite and not negative (mm).
        length: f64,
    },
    /// `q` is `p` turned `angle` about `centre` (the origin when `None`) and moved by
    /// `offset`: two rows, `q - c - R(angle) (p - c) - offset` (the pin's `PatternPoint`
    /// without pattern directions). Linear in the points.
    PatternPoint {
        /// The pattern's source point.
        p: PointVar,
        /// Its copy.
        q: PointVar,
        /// The centre of the turn, or the origin.
        centre: Option<PointVar>,
        /// The turn, finite (radians).
        angle: f64,
        /// The move after the turn, finite (mm).
        offset: [f64; 2],
    },
    /// `p` lies the fraction `t` of the way from `a` to `b`: two rows, `p - a - t (b - a)`
    /// (the pin's `PointAlong` on a line). Linear in the points.
    PointAlong {
        /// The point held.
        p: PointVar,
        /// The line's start.
        a: PointVar,
        /// The line's end.
        b: PointVar,
        /// The fraction along the line, from 0 (at `a`) to 1 (at `b`).
        t: f64,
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
            | Self::VerticalDistance { a, b, .. }
            | Self::LineAngle { a, b, .. }
            | Self::PatternPoint {
                p: a,
                q: b,
                centre: None,
                ..
            } => ([a.x, a.y, b.x, b.y, z, z, z, z], 4),
            Self::PointOnLine { p, a, b }
            | Self::Midpoint { m: p, a, b }
            | Self::PointLineDistance { p, a, b, .. }
            | Self::PointAlong { p, a, b, .. }
            | Self::ArcSweep {
                centre: p,
                start: a,
                end: b,
                ..
            }
            | Self::PatternPoint {
                p,
                q: a,
                centre: Some(b),
                ..
            } => ([p.x, p.y, a.x, a.y, b.x, b.y, z, z], 6),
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
            | Self::Parallel {
                a0: p,
                b0: a,
                a1: b,
                b1: c,
            }
            | Self::Perpendicular {
                a0: p,
                b0: a,
                a1: b,
                b1: c,
            }
            | Self::Angle {
                a0: p,
                b0: a,
                a1: b,
                b1: c,
                ..
            }
            | Self::TangentLineAt {
                circle: CircleVar { centre: p, .. },
                a,
                b,
                p: c,
            } => ([p.x, p.y, a.x, a.y, b.x, b.y, c.x, c.y], 8),
            Self::OnCircle { p, circle } | Self::PointCircleDistance { p, circle, .. } => {
                let c = circle.centre;
                ([p.x, p.y, c.x, c.y, circle.radius, z, z, z], 5)
            }
            Self::Radius { circle, .. } => ([circle.radius, z, z, z, z, z, z, z], 1),
            Self::EqualRadius { a, b } => ([a.radius, b.radius, z, z, z, z, z, z], 2),
            Self::TangentLine { circle, a, b, .. }
            | Self::LineCircleDistance { circle, a, b, .. } => {
                let c = circle.centre;
                ([c.x, c.y, a.x, a.y, b.x, b.y, circle.radius, z], 7)
            }
            Self::TangentCircles { a, b, .. }
            | Self::CircleCircleDistance { a, b, .. }
            | Self::SlotLength { a, b, .. } => {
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
            | Self::Symmetric { .. }
            | Self::PatternPoint { .. }
            | Self::PointAlong { .. } => 2,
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
            | Self::TangentCirclesAt { .. }
            | Self::PointLineDistance { .. }
            | Self::PointCircleDistance { .. }
            | Self::LineCircleDistance { .. }
            | Self::CircleCircleDistance { .. }
            | Self::Parallel { .. }
            | Self::Perpendicular { .. }
            | Self::Angle { .. }
            | Self::LineAngle { .. }
            | Self::ArcSweep { .. }
            | Self::SlotLength { .. } => 1,
        }
    }

    /// The target length the constraint carries (a distance), for the solve's scale.
    pub(crate) fn target(&self) -> f64 {
        match *self {
            Self::Distance { distance, .. }
            | Self::PointLineDistance { distance, .. }
            | Self::Radius {
                radius: distance, ..
            }
            | Self::SlotLength {
                length: distance, ..
            } => distance,
            Self::HorizontalDistance { distance, .. }
            | Self::VerticalDistance { distance, .. }
            | Self::PointCircleDistance { gap: distance, .. }
            | Self::LineCircleDistance { gap: distance, .. }
            | Self::CircleCircleDistance { gap: distance, .. } => distance.abs(),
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
            Self::OnCircle { .. } | Self::PointCircleDistance { .. } => {
                let (dx, dy) = (x0 - x1, y0 - y1);
                if T::DERIVATIVES && is_zero(dx) && is_zero(dy) {
                    return Err(Degenerate::PointOnCircleAxis.into());
                }
                one(T::hypot3(dx, dy, zero) - x2 - T::lift(self.gap()))
            }
            // [p, a, b]
            Self::PointLineDistance { side, distance, .. } => {
                let [_, _, z] = point_on_line(p3(x0, y0), p3(x1, y1), p3(x2, y2))?;
                one(on_side(z, side) - T::lift(distance))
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
            Self::TangentLine { side, .. } | Self::LineCircleDistance { side, .. } => {
                let [_, _, z] = point_on_line(p3(x0, y0), p3(x1, y1), p3(x2, y2))?;
                one(on_side(z, side) - x3 - T::lift(self.gap()))
            }
            // [centre, a, b, p]
            Self::TangentLineAt { .. } => {
                let u = unit(Vec3::new(x2 - x1, y2 - y1, zero))?;
                one((x3 - x0) * u.x + (y3 - y0) * u.y)
            }
            // [c_a, c_b, r_a, r_b]
            Self::TangentCircles { a, b, contact }
            | Self::CircleCircleDistance { a, b, contact, .. } => {
                let g = T::lift(self.gap());
                let apart = match contact {
                    Contact::Outside => x2 + y2 + g,
                    Contact::BInsideA => x2 - y2 - g,
                    Contact::AInsideB => y2 - x2 - g,
                };
                // Circles about one centre point: the centres' distance is 0 by construction,
                // not by value, so the row is the radii's alone (a tube's wall).
                if a.centre == b.centre {
                    return Ok(one(zero - apart));
                }
                let (dx, dy) = (x1 - x0, y1 - y0);
                if is_zero(dx) && is_zero(dy) {
                    return Err(Degenerate::ZeroVector.into());
                }
                one(T::hypot3(dx, dy, zero) - apart)
            }
            // [a0, b0, a1, b1]
            Self::Parallel { .. } | Self::Perpendicular { .. } | Self::Angle { .. } => {
                let (ux, uy, vx, vy) = (x1 - x0, y1 - y0, x3 - x2, y3 - y2);
                if (is_zero(ux) && is_zero(uy)) || (is_zero(vx) && is_zero(vy)) {
                    return Err(Degenerate::CoincidentLinePoints.into());
                }
                let (lu, lv) = (T::hypot3(ux, uy, zero), T::hypot3(vx, vy, zero));
                let (cross, dot) = (ux * vy - uy * vx, ux * vx + uy * vy);
                let mean = (lu + lv) * T::lift(0.5);
                let norm = lu * lv;
                match *self {
                    Self::Parallel { .. } => one(cross * mean / norm),
                    Self::Perpendicular { .. } => one(dot * mean / norm),
                    _ => one(turn_row(cross, dot, norm, lu + lv, self.target_turn())?),
                }
            }
            // [a, b]: the turn from the x axis, whose unit is (1, 0).
            Self::LineAngle { angle, .. } => {
                let (dx, dy) = (x1 - x0, y1 - y0);
                if is_zero(dx) && is_zero(dy) {
                    return Err(Degenerate::CoincidentLinePoints.into());
                }
                let l = T::hypot3(dx, dy, zero);
                one(turn_row(dy, dx, l, l + l, angle)?)
            }
            // [c, s, e]: Angle's row from c -> s to c -> e.
            Self::ArcSweep { sweep, .. } => {
                let (ux, uy, vx, vy) = (x1 - x0, y1 - y0, x2 - x0, y2 - y0);
                if (is_zero(ux) && is_zero(uy)) || (is_zero(vx) && is_zero(vy)) {
                    return Err(Degenerate::CoincidentLinePoints.into());
                }
                let (lu, lv) = (T::hypot3(ux, uy, zero), T::hypot3(vx, vy, zero));
                let (cross, dot) = (ux * vy - uy * vx, ux * vx + uy * vy);
                one(turn_row(cross, dot, lu * lv, lu + lv, sweep)?)
            }
            // [c_a, c_b, r_a, r_b]
            Self::SlotLength { a, b, length } => {
                let ends = x2 + y2 - T::lift(length);
                if a.centre == b.centre {
                    return Ok(one(ends));
                }
                let (dx, dy) = (x1 - x0, y1 - y0);
                if is_zero(dx) && is_zero(dy) {
                    return Err(Degenerate::ZeroVector.into());
                }
                one(T::hypot3(dx, dy, zero) + ends)
            }
            // [p, q, c] (c the origin when the centre is None)
            Self::PatternPoint {
                centre,
                angle,
                offset,
                ..
            } => {
                let (cx, cy) = if centre.is_some() {
                    (x2, y2)
                } else {
                    (zero, zero)
                };
                let (st, ct) = scx_num::fmath::sin_cos(angle);
                let (st, ct) = (T::lift(st), T::lift(ct));
                let (dx, dy) = (x0 - cx, y0 - cy);
                Rows {
                    r: [
                        x1 - cx - (dx * ct - dy * st) - T::lift(offset[0]),
                        y1 - cy - (dx * st + dy * ct) - T::lift(offset[1]),
                    ],
                    len: 2,
                }
            }
            // [p, a, b]
            Self::PointAlong { t, .. } => {
                let t = T::lift(t);
                Rows {
                    r: [x0 - x1 - t * (x2 - x1), y0 - y1 - t * (y2 - y1)],
                    len: 2,
                }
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

    /// The constant gap of the edge distances (0 for the kinds they extend).
    pub(crate) fn gap(&self) -> f64 {
        match *self {
            Self::PointCircleDistance { gap, .. }
            | Self::LineCircleDistance { gap, .. }
            | Self::CircleCircleDistance { gap, .. } => gap,
            _ => 0.0,
        }
    }

    /// Whether a line of a [`Constraint::Parallel`], [`Constraint::Perpendicular`],
    /// [`Constraint::Angle`], [`Constraint::LineAngle`] or [`Constraint::ArcSweep`] is shorter than `zone` at the local values `l`: its direction
    /// is not resolved there, so a row that turns it cannot be met by moving its ends.
    pub(crate) fn short_line(&self, l: [f64; MAX_LOCAL], zone: f64) -> bool {
        match self {
            Self::Parallel { .. } | Self::Perpendicular { .. } | Self::Angle { .. } => {
                let [x0, y0, x1, y1, x2, y2, x3, y3] = l;
                let hypot = scx_num::fmath::hypot;
                hypot(x1 - x0, y1 - y0) < zone || hypot(x3 - x2, y3 - y2) < zone
            }
            Self::LineAngle { .. } => {
                let [x0, y0, x1, y1, ..] = l;
                scx_num::fmath::hypot(x1 - x0, y1 - y0) < zone
            }
            Self::ArcSweep { .. } => {
                let [x0, y0, x1, y1, x2, y2, ..] = l;
                let hypot = scx_num::fmath::hypot;
                hypot(x1 - x0, y1 - y0) < zone || hypot(x2 - x0, y2 - y0) < zone
            }
            _ => false,
        }
    }

    /// The turn an [`Constraint::Angle`] asks for (0 for the others).
    fn target_turn(&self) -> f64 {
        match *self {
            Self::Angle { angle, .. } => angle,
            _ => 0.0,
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
            | Self::TangentLineAt { circle, .. }
            | Self::PointCircleDistance { circle, .. }
            | Self::LineCircleDistance { circle, .. } => [Some(circle.radius), None],
            Self::EqualRadius { a, b }
            | Self::TangentCircles { a, b, .. }
            | Self::CircleCircleDistance { a, b, .. }
            | Self::SlotLength { a, b, .. }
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
            }
            | Self::PointCircleDistance {
                p: a,
                circle: CircleVar { centre: b, .. },
                ..
            }
            | Self::LineAngle { a, b, .. }
            | Self::PatternPoint {
                p: a,
                q: b,
                centre: None,
                ..
            } => [Some(a), Some(b), n, n],
            Self::TangentCircles { a, b, .. } | Self::CircleCircleDistance { a, b, .. } => {
                [Some(a.centre), Some(b.centre), n, n]
            }
            Self::PointOnLine { p, a, b }
            | Self::Midpoint { m: p, a, b }
            | Self::PointLineDistance { p, a, b, .. }
            | Self::PointAlong { p, a, b, .. }
            | Self::ArcSweep {
                centre: p,
                start: a,
                end: b,
                ..
            }
            | Self::PatternPoint {
                p,
                q: a,
                centre: Some(b),
                ..
            } => [Some(p), Some(a), Some(b), n],
            Self::SlotLength { a, b, .. } => [Some(a.centre), Some(b.centre), n, n],
            Self::TangentLine { circle, a, b, .. }
            | Self::LineCircleDistance { circle, a, b, .. } => {
                [Some(circle.centre), Some(a), Some(b), n]
            }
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
            }
            | Self::Parallel {
                a0: p,
                b0: a,
                a1: b,
                b1: c,
            }
            | Self::Perpendicular {
                a0: p,
                b0: a,
                a1: b,
                b1: c,
            }
            | Self::Angle {
                a0: p,
                b0: a,
                a1: b,
                b1: c,
                ..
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

/// A signed distance from SK1's [`point_on_line`] height (negative on the left), positive on
/// `side`.
fn on_side<T: Scalar>(z: T, side: Side) -> T {
    match side {
        Side::Left => -z,
        Side::Right => z,
    }
}

/// The row of a turn `theta` asked to be `angle`, `scale tan((theta - angle) / 2)`, from
/// `cross = |u| |v| sin theta`, `dot = |u| |v| cos theta` and `norm = |u| |v|` (one body
/// for [`Constraint::Angle`], [`Constraint::LineAngle`] and [`Constraint::ArcSweep`]).
fn turn_row<T: Scalar>(
    cross: T,
    dot: T,
    norm: T,
    scale: T,
    angle: f64,
) -> Result<T, ResidualError> {
    // sin and cos of (theta - angle), over |u| |v|.
    let (st, ct) = scx_num::fmath::sin_cos(angle);
    let (st, ct) = (T::lift(st), T::lift(ct));
    let sin = cross * ct - dot * st;
    let cos = dot * ct + cross * st;
    // tan(x / 2) = sin x / (1 + cos x); 1 + cos x is 0 only opposite.
    let den = norm + cos;
    if den.bounds().1 <= 0.0 {
        return Err(Degenerate::OppositeAngle.into());
    }
    Ok(scale * sin / den)
}

/// The pin's least and most sweep margin (radians): an arc sweep must be more than this and
/// less than a full turn by more than this (sketch model.rs `ArcSweep`).
const SWEEP_ZONE: f64 = 1e-9;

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
    /// An angle that is not finite.
    BadAngle {
        /// The angle given (radians).
        angle: f64,
    },
    /// An arc sweep that is not finite, is no turn or is a full turn (or more).
    BadSweep {
        /// The sweep given (radians).
        sweep: f64,
    },
    /// A point held along a line that is one of the line's own ends.
    OwnPoint,
    /// A fraction along a line outside 0 to 1, or not finite.
    BadFraction {
        /// The fraction given.
        t: f64,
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
            Self::BadAngle { angle } => write!(f, "the angle {angle} is not finite"),
            Self::BadSweep { sweep } => {
                write!(
                    f,
                    "the sweep {sweep} is no turn, a full turn or more, or not finite"
                )
            }
            Self::OwnPoint => write!(f, "a line's own end cannot be held along it"),
            Self::BadFraction { t } => write!(f, "the fraction {t} is not from 0 to 1"),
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
            Constraint::Distance { distance, .. }
            | Constraint::PointLineDistance { distance, .. }
                if !(distance.is_finite() && distance >= 0.0) =>
            {
                return Err(SystemError::BadDistance { distance });
            }
            Constraint::HorizontalDistance { distance, .. }
            | Constraint::VerticalDistance { distance, .. }
            | Constraint::PointCircleDistance { gap: distance, .. }
            | Constraint::LineCircleDistance { gap: distance, .. }
            | Constraint::CircleCircleDistance { gap: distance, .. }
                if !distance.is_finite() =>
            {
                return Err(SystemError::BadDistance { distance });
            }
            Constraint::Radius { radius, .. } if !(radius.is_finite() && radius > 0.0) => {
                return Err(SystemError::BadRadius { radius });
            }
            Constraint::Angle { angle, .. }
            | Constraint::LineAngle { angle, .. }
            | Constraint::PatternPoint { angle, .. }
                if !angle.is_finite() =>
            {
                return Err(SystemError::BadAngle { angle });
            }
            Constraint::SlotLength { length, .. } if !(length.is_finite() && length >= 0.0) => {
                return Err(SystemError::BadDistance { distance: length });
            }
            Constraint::PatternPoint { offset, .. } if !offset.iter().all(|o| o.is_finite()) => {
                let distance = if offset[0].is_finite() {
                    offset[1]
                } else {
                    offset[0]
                };
                return Err(SystemError::BadDistance { distance });
            }
            // The pin's bounds (sketch model.rs `ArcSweep`): no turn and a full turn are not
            // arcs.
            Constraint::ArcSweep { sweep, .. }
                if !(sweep.is_finite()
                    && sweep.abs() > SWEEP_ZONE
                    && sweep.abs() < TAU - SWEEP_ZONE) =>
            {
                return Err(SystemError::BadSweep { sweep });
            }
            // The pin's (sketch model.rs `PointAlong`): a share of the line from 0 to 1, of a
            // point that is not one of the line's own.
            Constraint::PointAlong { t, .. } if !(t.is_finite() && (0.0..=1.0).contains(&t)) => {
                return Err(SystemError::BadFraction { t });
            }
            Constraint::PointAlong { p, a, b, .. } if p == a || p == b => {
                return Err(SystemError::OwnPoint);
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
            // 11: the slice 2 kinds.
            Constraint::PointLineDistance {
                p: p[0],
                a: p[1],
                b: p[2],
                side: Side::Right,
                distance: 1.5,
            },
            Constraint::PointCircleDistance {
                p: p[0],
                circle: c[0],
                gap: -0.5,
            },
            Constraint::LineCircleDistance {
                circle: c[0],
                a: p[1],
                b: p[2],
                side: Side::Left,
                gap: 2.0,
            },
            Constraint::CircleCircleDistance {
                a: c[0],
                b: c[1],
                contact: Contact::BInsideA,
                gap: 1.0,
            },
            Constraint::Parallel {
                a0: p[0],
                b0: p[1],
                a1: p[2],
                b1: p[3],
            },
            Constraint::Perpendicular {
                a0: p[0],
                b0: p[1],
                a1: p[2],
                b1: p[3],
            },
            Constraint::Angle {
                a0: p[0],
                b0: p[1],
                a1: p[2],
                b1: p[3],
                angle: 0.7,
            },
            // PT26c: the pin's LineAngle, ArcSweep, SlotOverallLength, PatternPoint and
            // PointAlong.
            Constraint::LineAngle {
                a: p[0],
                b: p[1],
                angle: -2.1,
            },
            Constraint::ArcSweep {
                centre: p[0],
                start: p[1],
                end: p[2],
                sweep: 2.2,
            },
            Constraint::SlotLength {
                a: c[0],
                b: c[1],
                length: 6.0,
            },
            Constraint::PatternPoint {
                p: p[0],
                q: p[1],
                centre: Some(p[2]),
                angle: 1.1,
                offset: [0.5, -2.0],
            },
            Constraint::PatternPoint {
                p: p[0],
                q: p[1],
                centre: None,
                angle: -0.4,
                offset: [0.0, 0.0],
            },
            Constraint::PointAlong {
                p: p[0],
                a: p[1],
                b: p[2],
                t: 0.3,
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
        assert_eq!(cause(&ks[11]), deg(Degenerate::CoincidentLinePoints));
        assert_eq!(cause(&ks[12]), deg(Degenerate::PointOnCircleAxis));
        assert_eq!(cause(&ks[13]), deg(Degenerate::CoincidentLinePoints));
        assert_eq!(cause(&ks[14]), deg(Degenerate::ZeroVector));
        for k in &ks[15..18] {
            assert_eq!(cause(k), deg(Degenerate::CoincidentLinePoints));
        }
        // The angle's one pole: the second line opposite the turn asked (0.7 + pi).
        let (s, c) = scx_num::fmath::sin_cos(0.7 + core::f64::consts::PI);
        let x = [0.0, 0.0, 1.0, 0.0, 0.0, 0.0, c, s];
        assert_eq!(cause_at(&ks[17], x), deg(Degenerate::OppositeAngle));
    }

    fn cause_at(c: &Constraint, x: [f64; MAX_LOCAL]) -> Option<ResidualError> {
        c.value(x).err()
    }

    /// The direction rows against closed forms: parallel either way, perpendicular, and the
    /// angle zero at its turn, `(|d0| + |d1|) tan(e / 2)` off it.
    #[test]
    fn direction_rows_meet_their_closed_forms() {
        let ks = kinds();
        let row = |c: &Constraint, x: [f64; MAX_LOCAL]| c.value(x).unwrap().r[0];
        let at = |l0: f64, t: f64, l1: f64| {
            let (s, c) = scx_num::fmath::sin_cos(t);
            [
                1.0,
                2.0,
                1.0 + l0,
                2.0,
                -3.0,
                4.0,
                -3.0 + l1 * c,
                4.0 + l1 * s,
            ]
        };
        let (par, perp, ang) = (&ks[15], &ks[16], &ks[17]);
        for t in [0.0, core::f64::consts::PI] {
            assert!(row(par, at(2.0, t, 5.0)).abs() < 1e-15);
        }
        assert!(row(perp, at(2.0, core::f64::consts::FRAC_PI_2, 5.0)).abs() < 1e-15);
        // Parallel off by e: sin e times the mean length.
        assert!((row(par, at(2.0, 0.1, 5.0)) - scx_num::fmath::sin(0.1) * 3.5).abs() < 1e-14);
        assert!(row(ang, at(2.0, 0.7, 5.0)).abs() < 1e-14);
        let e = -0.3_f64;
        assert!(
            (row(ang, at(2.0, 0.7 + e, 5.0)) - 7.0 * scx_num::fmath::tan(e / 2.0)).abs() < 1e-14
        );
    }

    /// Circles about one centre point measure their wall from the radii alone, with exact
    /// derivatives there (the centres' distance is 0 by construction).
    #[test]
    fn circles_about_one_centre_point_measure_the_radii() {
        let mut s = System::new();
        let o = s.point();
        let (a, b) = (
            CircleVar {
                centre: o,
                radius: s.var(),
            },
            CircleVar {
                centre: o,
                radius: s.var(),
            },
        );
        let wall = Constraint::CircleCircleDistance {
            a,
            b,
            contact: Contact::BInsideA,
            gap: 10.0,
        };
        // Radii 20 and 7 about the one centre: the wall is 13, 3 more than asked.
        let x = [0.0, 0.0, 0.0, 0.0, 20.0, 7.0, 0.0, 0.0];
        let lin = wall.linearize(x).unwrap();
        assert!((lin.r[0] + 3.0).abs() < 1e-15);
        assert_eq!(&lin.d[0][..6], &[0.0, 0.0, 0.0, 0.0, -1.0, 1.0]);
    }

    /// The edge distances against closed forms, and as their zero-gap kinds at a gap of 0.
    #[test]
    fn edge_distances_meet_their_closed_forms() {
        let ks = kinds();
        let row = |c: &Constraint, x: [f64; MAX_LOCAL]| c.value(x).unwrap().r[0];
        // A point 4 from a centre of radius 5: 1 within the edge, so a gap of -0.5 is 0.5 off.
        let x = [4.0, 0.0, 0.0, 0.0, 5.0, 0.0, 0.0, 0.0];
        assert!((row(&ks[12], x) + 0.5).abs() < 1e-15);
        // A centre 9 left of the line y = 0 run along +x, radius 3: the edge 6 from it.
        let x = [0.0, 9.0, -1.0, 0.0, 1.0, 0.0, 3.0, 0.0];
        assert!((row(&ks[13], x) - 4.0).abs() < 1e-15);
        // The point 1.5 right of that line.
        let x = [7.0, -1.5, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0];
        assert!(row(&ks[11], x).abs() < 1e-15);
        // A radius 2 circle 3 off a radius 6 one's centre: the wall's narrowest is 1.
        let x = [0.0, 0.0, 3.0, 0.0, 6.0, 2.0, 0.0, 0.0];
        assert!(row(&ks[14], x).abs() < 1e-15);
    }
}
