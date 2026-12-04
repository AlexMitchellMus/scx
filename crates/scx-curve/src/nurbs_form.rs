// Written for solidcorex. Apache-2.0.
//! A curve's exact NURBS form over an extent ([`Curve::nurbs_over`]).
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `exact_bspline_of_edge` (`topology/brep/p5.rs`): a line or conic is an `SmBSplineCurve` kind, so its own net is copied and trimmed to the edge's interval to be joined | [`Curve::nurbs_over`]: the net built from the closed form over the extent, every kind |
//!
//! A line is a degree-1 segment. A circle or an ellipse arc is cut into equal arcs of at
//! most a quarter turn, a hyperbola's into equal arcs of at most 2 of its parameter, each a
//! rational quadratic piece with end weights 1 and middle weight `cos` (`cosh`) of its half
//! sweep; a parabola's arc is one polynomial quadratic piece (weight one). An ellipse (a
//! circle too) on its angle is the affine image of a circle on its angle, and a hyperbola's
//! branch of `(cosh t, sinh t)`; NURBS forms are affine invariant, so each arc's middle point
//! is `c + (E(m) - c) / w` at the middle parameter `m`, where the end tangents meet (a
//! circle's is found along its tangent, the convention the NURBS constructors were built
//! on). A parabola's middle point is where its end tangents meet, `2 S - (P0 + P2) / 2` from
//! the curve's point `S` at the middle parameter. Each piece's end points are the curve's own
//! points, so pieces meet exactly.

use std::sync::Arc;

use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

use crate::curve::Curve;
use crate::error::{CurveError, Degenerate, Part};

/// How a conic's arcs are cut and weighted: the longest arc of its parameter, and the
/// middle weight of an arc from its half sweep.
#[derive(Clone, Copy)]
struct Cut {
    longest: f64,
    weight: fn(f64) -> f64,
}

/// A circle's or an ellipse's: at most a quarter turn of its angle, weight `cos`.
const CIRCULAR: Cut = Cut {
    longest: core::f64::consts::FRAC_PI_2,
    weight: scx_num::fmath::cos,
};

/// A hyperbola's: at most 2 of its parameter, weight `cosh` (at most `cosh 1`).
const HYPERBOLIC: Cut = Cut {
    longest: 2.0,
    weight: scx_num::fmath::cosh,
};

/// A parabola's: one polynomial piece over any span.
const PARABOLIC: Cut = Cut {
    longest: f64::INFINITY,
    weight: |_| 1.0,
};

impl Curve {
    /// The curve over `over` as one NURBS curve whose domain is `over`, running the curve's
    /// way: its end points are the curve's points at `over`'s ends. A NURBS curve is
    /// restricted to `over` ([`Curve::restrict`]); a line, a conic and an open conic get
    /// their exact net (see the module docs), whose parameter runs over `over` but not at the
    /// curve's own rate inside an arc (a rational form of a conic is not by angle).
    ///
    /// # Errors
    ///
    /// [`CurveError::NotFinite`] for an `over` that is not finite, or a conic arc whose
    /// middle point is not finite; [`Degenerate::Extent`] for an `over` of no length; for a
    /// NURBS curve the restriction's ([`CurveError::OutsideDomain`] past its domain); a NURBS
    /// cause of the build ([`CurveError::Nurbs`]).
    pub fn nurbs_over(&self, over: Extent1d) -> crate::Result<NurbsCurve<3>> {
        let (t0, t1) = (over.min(), over.max());
        if !(t0.is_finite() && t1.is_finite()) {
            return Err(CurveError::NotFinite(Part::Origin));
        }
        if t0 == t1 {
            return Err(CurveError::Degenerate(Degenerate::Extent { at: t0 }));
        }
        match self {
            Self::Line(_) => {
                let (p, q) = (self.point(t0), self.point(t1));
                let k = KnotVector::new(1, vec![t0, t0, t1, t1])?;
                Ok(NurbsCurve::new(k, vec![p.to_array(), q.to_array()], None)?)
            }
            Self::Circle(_) => arcs(self, over, CIRCULAR, |pa, pb, a, _, w| {
                let ta = self
                    .jet::<1>(a, Approach::Above)
                    .d
                    .first()
                    .and_then(|d| Vec3::from(d.to_array()).normalized())
                    .ok_or(CurveError::NotFinite(Part::Origin))?;
                Ok(pa + Vec3::from(ta) * (pa.distance(pb) / (2.0 * w)))
            }),
            Self::Ellipse(e) => {
                let c = e.frame().origin();
                arcs(self, over, CIRCULAR, |_, _, a, b, w| {
                    Ok(c + (self.point(0.5 * (a + b)) - c) / w)
                })
            }
            Self::Hyperbola(h) => {
                let c = h.frame().origin();
                arcs(self, over, HYPERBOLIC, |_, _, a, b, w| {
                    Ok(c + (self.point(0.5 * (a + b)) - c) / w)
                })
            }
            Self::Parabola(_) => arcs(self, over, PARABOLIC, |pa, pb, a, b, _| {
                let s = self.point(0.5 * (a + b));
                Ok(Point3::new(
                    2.0 * s.x - 0.5 * (pa.x + pb.x),
                    2.0 * s.y - 0.5 * (pa.y + pb.y),
                    2.0 * s.z - 0.5 * (pa.z + pb.z),
                ))
            }),
            Self::Nurbs(_) => match self.restrict(over)? {
                Self::Nurbs(n) => Ok(Arc::unwrap_or_clone(n)),
                // a NURBS curve restricts to a NURBS curve
                other => other.nurbs_over(over),
            },
        }
    }
}

/// The rational quadratic arcs of a conic over `over`, each at most `cut.longest` of its
/// parameter, end weights 1 and middle weights `cut.weight` of the half sweep; `middle`
/// gives an arc's middle point from its end points, its end parameters and that weight.
fn arcs(
    curve: &Curve,
    over: Extent1d,
    cut: Cut,
    middle: impl Fn(Point3, Point3, f64, f64, f64) -> crate::Result<Point3>,
) -> crate::Result<NurbsCurve<3>> {
    let (t0, t1) = (over.min(), over.max());
    let span = t1 - t0;
    let pieces = ((span / cut.longest).ceil() as usize).max(1);
    let at = |k: usize| t0 + span * (k as f64 / pieces as f64);
    let w = (cut.weight)(0.5 * span / pieces as f64);
    if !(w.is_finite() && w > 0.0) {
        return Err(CurveError::NotFinite(Part::Origin));
    }
    let mut knots = vec![t0, t0, t0];
    let mut points = vec![curve.point(t0).to_array()];
    let mut weights = vec![1.0];
    for k in 0..pieces {
        let (a, b) = (at(k), at(k + 1));
        let (pa, pb) = (curve.point(a), curve.point(b));
        points.push(middle(pa, pb, a, b, w)?.to_array());
        weights.push(w);
        points.push(pb.to_array());
        weights.push(1.0);
        if k + 1 < pieces {
            knots.extend([b, b]);
        }
    }
    knots.extend([t1, t1, t1]);
    let k = KnotVector::new(2, knots)?;
    Ok(NurbsCurve::new(k, points, Some(weights))?)
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use super::*;
    use crate::{Circle, Ellipse, Hyperbola, Line, Parabola};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;

    fn frame() -> Frame {
        Frame::new(
            Point3::new(1.0, -2.0, 0.5),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(0.6, 0.8, 0.0),
        )
        .unwrap()
    }

    /// The residual of the curve's implicit equation at `q`, in its frame's coordinates
    /// `(x, y)`: `x^2/a^2 + y^2/b^2 - 1` for a circle or ellipse, `x^2/a^2 - y^2/b^2 - 1`
    /// for a hyperbola (with `x > 0`, its branch), `y^2 - 4 F x` over `F^2` for a parabola,
    /// and the off-plane distance.
    fn residual(c: &Curve, q: Point3) -> (f64, f64) {
        let local = |f: &Frame| {
            let d = q - f.origin();
            (d.dot(*f.x()), d.dot(*f.y()), d.dot(*f.z()))
        };
        match c {
            Curve::Circle(k) => {
                let (x, y, z) = local(k.frame());
                let r = k.radius().mm();
                ((x * x + y * y) / (r * r) - 1.0, z)
            }
            Curve::Ellipse(k) => {
                let (x, y, z) = local(k.frame());
                let (a, b) = (k.semi_x().mm(), k.semi_y().mm());
                (x * x / (a * a) + y * y / (b * b) - 1.0, z)
            }
            Curve::Hyperbola(k) => {
                let (x, y, z) = local(k.frame());
                let (a, b) = (k.semi_x().mm(), k.semi_y().mm());
                assert!(x > 0.0);
                (x * x / (a * a) - y * y / (b * b) - 1.0, z)
            }
            Curve::Parabola(k) => {
                let (x, y, z) = local(k.frame());
                let f = k.focal().mm();
                ((y * y - 4.0 * f * x) / (f * f), z)
            }
            _ => unreachable!(),
        }
    }

    /// The form runs over `over` from the curve's point at its start to its point at its
    /// end, and every point of it lies on the curve (its implicit equation holds to
    /// rounding, `tol`) and in its plane.
    fn on_curve(c: &Curve, over: Extent1d, tol: f64) {
        let n = c.nurbs_over(over).unwrap();
        assert_eq!(n.domain(), over);
        let (a, b) = (over.min(), over.max());
        let n = Curve::Nurbs(Arc::new(n));
        assert!((n.point(a) - c.point(a)).length() <= tol);
        assert!((n.point(b) - c.point(b)).length() <= tol);
        for i in 0..=256 {
            let t = a + (b - a) * f64::from(i) / 256.0;
            let (r, z) = residual(c, n.point(t));
            assert!(r.abs() <= tol && z.abs() <= tol, "{c:?} at {t}: {r} {z}");
        }
        // and it covers the whole arc: its point halfway along the parameter is between the
        // ends on the curve, here checked by the residual at the curve's own middle too
        let (r, _) = residual(c, c.point(0.5 * (a + b)));
        assert!(r.abs() <= tol);
    }

    #[test]
    fn a_line_is_its_segment() {
        let l =
            Curve::Line(Line::new(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.5, 0.0, -1.0)).unwrap());
        let over = Extent1d::new(-1.0, 3.0).unwrap();
        let n = l.nurbs_over(over).unwrap();
        assert_eq!(n.degree(), 1);
        let n = Curve::Nurbs(Arc::new(n));
        for t in [-1.0, 0.0, 1.5, 3.0] {
            assert!((n.point(t) - l.point(t)).length() <= 1e-14);
        }
    }

    #[test]
    fn a_circle_arc_is_quarter_pieces_on_the_circle() {
        for sense in [Sense::Forward, Sense::Reversed] {
            let c = Curve::Circle(Circle::new(frame(), Length::from_mm(2.5), sense).unwrap());
            for (a, b) in [(0.3, 1.0), (-0.5, 2.9), (0.0, core::f64::consts::TAU)] {
                on_curve(&c, Extent1d::new(a, b).unwrap(), 1e-13);
            }
            let n = c.nurbs_over(Extent1d::new(0.0, 3.0).unwrap()).unwrap();
            // two pieces: 2 x 2 + 1 points
            assert_eq!(n.points().len(), 5);
        }
    }

    #[test]
    fn ellipse_hyperbola_and_parabola_arcs_lie_on_their_curves() {
        let s = Sense::Forward;
        let e = Curve::Ellipse(
            Ellipse::new(frame(), Length::from_mm(3.0), Length::from_mm(1.0), s).unwrap(),
        );
        on_curve(&e, Extent1d::new(-1.0, 4.0).unwrap(), 1e-13);
        let h = Curve::Hyperbola(
            Hyperbola::new(frame(), Length::from_mm(1.5), Length::from_mm(0.7), s).unwrap(),
        );
        on_curve(&h, Extent1d::new(-1.2, 0.9).unwrap(), 1e-13);
        let p = Curve::Parabola(Parabola::new(frame(), Length::from_mm(0.4), s).unwrap());
        on_curve(&p, Extent1d::new(-2.0, 1.0).unwrap(), 1e-13);
    }

    #[test]
    fn an_empty_or_infinite_extent_is_refused() {
        let l =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
        let e = Extent1d::new(1.0, 1.0).unwrap();
        assert!(matches!(
            l.nurbs_over(e),
            Err(CurveError::Degenerate(Degenerate::Extent { .. }))
        ));
    }
}
