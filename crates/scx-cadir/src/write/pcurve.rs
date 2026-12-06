// Written for solidcorex. Apache-2.0.
//! A use's exact pcurve as the model's [`Pcurve`], in the written carrier's own chart (PF1649).
//!
//! The kernel's uv is the pin's NURBS-compatible one (research 63 D13): an angle direction is
//! the parameter of quarter arcs, not the angle. The model's chart is STEP's (radians), which
//! is what an exact export downstream needs. The two agree on a plane and a NURBS surface, so
//! any pcurve the model has a kind for is written as it is. On a cylinder, a cone, a sphere and
//! a torus the chart is the surface's `to_step`, which is affine in each coordinate only where
//! the coordinate is a length (a cylinder's or a cone's height); an angle coordinate is
//! affine only along an [`AngleLine2`], whose angle is `start + s t` exactly. So a pcurve is
//! written there when each angle coordinate is either an [`AngleLine2`]'s angle or constant,
//! and every other coordinate is affine. Anything else (a pcurve that is not exact, a kind the
//! model has none for, a procedural surface) is left out: nothing is fitted, and a reader
//! makes its own from the edge and the surface as it does today.

use scx_curve::{AngleAxis, AngleLine2, Curve2};
use scx_num::frame::Sense as Way;
use scx_num::vector2d::Point2;
use scx_surface::Surface;

use crate::geometry::{NurbsPcurve, Pcurve, SurfaceCarrier};
use crate::model::Sense;

/// How one coordinate of the kernel's uv is the written chart's.
#[derive(Clone, Copy)]
enum Axis {
    /// The same, times the sign (a length, or a NURBS surface's knot parameter).
    Same(f64),
    /// An angle: the chart's coordinate is the sign times the surface's `to_step` angle.
    Angle(f64),
}

/// The written chart of a face's surface: how each coordinate maps, and the surface's own
/// `to_step` for an angle coordinate held constant.
pub(super) struct Chart<'a> {
    surface: &'a Surface,
    axes: [Axis; 2],
}

impl<'a> Chart<'a> {
    /// The chart of `surface` written as `written`; `None` where the model's chart is not an
    /// axis-wise map of the kernel's uv this writer states (a procedural surface).
    pub(super) fn of(surface: &'a Surface, written: &SurfaceCarrier) -> Option<Self> {
        use Axis::{Angle, Same};
        // A quadric's kernel uv is about its axes `x`, `y` and `Z = s z` (`s` its sense,
        // `y` the frame's whatever the sense); STEP's chart is about the written axis `w`, with
        // `y_w = w x x`. So the angle round the axis is the kernel's where `w` is the frame's
        // `z` and its negative where it is `-z` (a narrowing cone, turned by the STEP writer);
        // the height, or the angle towards the axis, is the kernel's where `w` is `Z`.
        let quadric = |frame: &scx_num::frame::Frame, sense: Way, w: [f64; 3]| {
            let z = frame.z().as_vec();
            let sign = |b: bool| if b { 1.0 } else { -1.0 };
            (
                sign(w == z.to_array()),
                sign(w == (z * sense.sign()).to_array()),
            )
        };
        let axes = match (surface, written) {
            (Surface::Plane(_), SurfaceCarrier::Plane { .. })
            | (Surface::Nurbs(_), SurfaceCarrier::Nurbs(_)) => [Same(1.0), Same(1.0)],
            (Surface::Cylinder(c), SurfaceCarrier::Cylinder { frame, .. }) => {
                let (a, b) = quadric(c.frame(), c.sense(), frame.axis);
                [Angle(a), Same(b)]
            }
            (Surface::Cone(c), SurfaceCarrier::Cone { frame, .. }) => {
                let (a, b) = quadric(c.frame(), c.sense(), frame.axis);
                [Angle(a), Same(b)]
            }
            (Surface::Sphere(c), SurfaceCarrier::Sphere { frame, .. }) => {
                let (a, b) = quadric(c.frame(), c.sense(), frame.axis);
                [Angle(a), Angle(b)]
            }
            (Surface::Torus(c), SurfaceCarrier::Torus { frame, .. }) => {
                let (a, b) = quadric(c.frame(), c.sense(), frame.axis);
                [Angle(a), Angle(b)]
            }
            _ => return None,
        };
        Some(Self { surface, axes })
    }

    /// The chart's point at the kernel's `uv`.
    fn at(&self, uv: Point2) -> Option<[f64; 2]> {
        let step = match self.surface {
            Surface::Cylinder(c) => c.to_step(uv),
            Surface::Cone(c) => c.to_step(uv),
            Surface::Sphere(s) => s.to_step(uv),
            Surface::Torus(t) => t.to_step(uv),
            Surface::Plane(_) | Surface::Nurbs(_) => uv,
            _ => return None,
        };
        let one = |ax: Axis, v: f64, a: f64| match ax {
            Axis::Same(s) => s * v,
            Axis::Angle(s) => s * a,
        };
        let [au, av] = self.axes;
        Some([one(au, uv.x, step.x), one(av, uv.y, step.y)])
    }

    /// Whether the chart is the kernel's uv itself.
    fn same(&self) -> bool {
        matches!(self.axes, [Axis::Same(a), Axis::Same(b)] if a == 1.0 && b == 1.0)
    }

    /// `c` in the chart, where the model states it exactly.
    pub(super) fn pcurve(&self, c: &Curve2) -> Option<Pcurve> {
        match c {
            Curve2::Line(l) => {
                let (o, d) = (l.origin(), l.direction());
                let along = |ax: Axis, d: f64| match ax {
                    Axis::Same(s) => Some(s * d),
                    // An angle coordinate is affine only where it does not change.
                    Axis::Angle(_) if d == 0.0 => Some(0.0),
                    Axis::Angle(_) => None,
                };
                let [au, av] = self.axes;
                Some(Pcurve::Line {
                    origin: self.at(o)?,
                    direction: [along(au, d.x)?, along(av, d.y)?],
                })
            }
            Curve2::AngleLine(a) => self.angle_line(a),
            Curve2::Circle(ci) if self.same() => {
                let f = ci.frame();
                Some(Pcurve::Circle {
                    centre: [f.origin().x, f.origin().y],
                    x: [f.x().as_vec().x, f.x().as_vec().y],
                    radius: ci.radius().mm(),
                    sense: sense(ci.sense()),
                })
            }
            Curve2::Ellipse(e) if self.same() => {
                let f = e.frame();
                Some(Pcurve::Ellipse {
                    centre: [f.origin().x, f.origin().y],
                    x: [f.x().as_vec().x, f.x().as_vec().y],
                    major: e.semi_x().mm(),
                    minor: e.semi_y().mm(),
                    sense: sense(e.sense()),
                })
            }
            Curve2::Nurbs(n) if self.same() => Some(Pcurve::Nurbs(NurbsPcurve {
                degree: u32::try_from(n.degree()).ok()?,
                knots: n.knots().to_vec(),
                points: n.points().to_vec(),
                weights: n.weights().map(<[f64]>::to_vec),
            })),
            _ => None,
        }
    }

    /// An [`AngleLine2`] on an angle coordinate of the chart: that coordinate is
    /// `sign (start + s t)`; the other is affine where it is a length and constant where it
    /// is an angle. A line on a single arc (its map offset) is left out.
    fn angle_line(&self, a: &AngleLine2) -> Option<Pcurve> {
        if a.arcs().is_mobius() || a.offset() != 0.0 {
            return None;
        }
        let [au, av] = self.axes;
        let (angle, other) = match a.axis() {
            AngleAxis::U => (au, av),
            AngleAxis::V => (av, au),
        };
        let Axis::Angle(sign) = angle else {
            return None;
        };
        let s = match a.sense() {
            Way::Forward => 1.0,
            Way::Reversed => -1.0,
        };
        // (origin, direction) of the angle coordinate, then of the other.
        let turn = (sign * a.start(), sign * s);
        let rest = match other {
            Axis::Same(t) => (t * a.other(), t * a.rate()),
            Axis::Angle(_) if a.rate() == 0.0 => {
                // The constant coordinate through the chart, at any point of the line.
                let [cu, cv] = self.at(a.point(0.0))?;
                let c = match a.axis() {
                    AngleAxis::U => cv,
                    AngleAxis::V => cu,
                };
                (c, 0.0)
            }
            Axis::Angle(_) => return None,
        };
        let ((ou, du), (ov, dv)) = match a.axis() {
            AngleAxis::U => (turn, rest),
            AngleAxis::V => (rest, turn),
        };
        let (origin, direction) = ([ou, ov], [du, dv]);
        Some(Pcurve::Line { origin, direction })
    }
}

fn sense(w: Way) -> Sense {
    match w {
        Way::Forward => Sense::Forward,
        Way::Reversed => Sense::Reversed,
    }
}
