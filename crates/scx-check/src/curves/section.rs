// Written for solidcorex. Apache-2.0.
//! A sub-resolution turn that belongs to a section or a surviving rim
//! (#743). Read only the geometry in the body. In particular neither an
//! intersection record nor small distances to two faces identify a section.
//! The usual gap, extent and clearance checks still apply.

use std::collections::BTreeMap;

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, Use, UseGeom};
use scx_curve::{Circle, Curve, Ellipse};
use scx_num::budget::{Budget, Stop};
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQRT};
use scx_surface::{Aim, GapError, Short, Surface, pcurve_edge_gap};

use super::conic::Radius;
use crate::{CheckError, ShapeOpen};

/// Compare the ellipse with the closed form *before* clipping (as in
/// scx-ssi's analytic plane sections). For a wall of radius r + m h,
/// z its axis, n the plane normal, c = n.z, and d the plane offset,
/// the axis meets the plane at height d/c. Completing the square in
/// the plane along z - c n gives the centre below and the semi-axes
/// |r c + m d| / g and |r c + m d| / sqrt(g).
fn section(e: &Ellipse, plane: &Surface, wall: &Surface) -> bool {
    let Surface::Plane(p) = plane else {
        return false;
    };
    let (frame, r, m) = match wall {
        Surface::Cylinder(k) => (k.frame(), k.radius().mm(), 0.0),
        Surface::Cone(k) => (k.frame(), k.radius().mm(), k.slope_along_z()),
        _ => return false,
    };
    let (o, z) = (frame.origin(), *frame.z());
    let n = *p.frame().z();
    let c = n.dot(z);
    let d = n.dot(p.frame().origin() - o);
    let g = c * c - m * m * n.cross(z).length_squared();
    let q = r * c + m * d;
    if !(g > 0.0 && q * c > 0.0) {
        return false;
    }
    let f = e.frame();
    let (x, y) = (e.semi_x().mm(), e.semi_y().mm());
    let (a, b, minor) = if x >= y {
        (x, y, *f.y())
    } else {
        (y, x, *f.x())
    };
    let centre = o + z * (d / c) + (z - n * c) * (m * q / (c * g));
    // Compare the defining data at scaled zero, independently of the
    // body's zone. Cap the rounding allowed by the smaller semi-axis.
    let size = 1.0 + o.max_dimension() + centre.max_dimension() + a;
    let zero = (EFF_ZERO * size).min(EFF_ZERO_SQRT * b);
    let length = (EFF_ZERO * (q.abs() + (m * d).abs())).min(EFF_ZERO_SQRT * q.abs());
    centre.is_finite()
        && centre.distance(f.origin()) <= zero
        && n.cross(*f.z()).length() <= EFF_ZERO
        && minor.dot(z).abs() <= EFF_ZERO
        && (a * g - q.abs()).abs() <= length
        && (b * g.sqrt() - q.abs()).abs() <= length
}

/// A circular section of one layer, with the other, larger layer on
/// the same wall. A quarter round drawn in a profile can have the same
/// chord and radius. It supplies no such pair of concentric layers.
fn layers(arc: &Circle, inner: &Surface, outer: &Surface, zero: f64, zone: f64) -> bool {
    let (centre, axis, r) = (arc.frame().origin(), *arc.frame().z(), arc.radius().mm());
    match (inner, outer) {
        (Surface::Cylinder(k), Surface::Cylinder(other)) => {
            let z = *k.frame().z();
            let origin = k.frame().origin();
            other.radius().mm() - k.radius().mm() >= zone
                && (k.radius().mm() - r).abs() <= zero
                && (centre - origin).cross(z).length() <= zero
                && axis.cross(z).length() * r <= zero
                && other.frame().z().cross(z).length() <= EFF_ZERO
                && (other.frame().origin() - origin).cross(z).length() <= zero
        }
        (Surface::Sphere(s), Surface::Sphere(other)) => {
            let offset = centre - s.frame().origin();
            other.radius().mm() - s.radius().mm() >= zone
                && s.frame().origin().distance(other.frame().origin()) <= zero
                && offset.cross(axis).length() <= zero
                && (scx_num::fmath::hypot(r, offset.length()) - s.radius().mm()).abs() <= zero
        }
        _ => false,
    }
}

/// Shared by the edges and planar uses of one full check only. No
/// geometry-dependent answer survives an edit to a neighbouring face.
pub(crate) struct Sections<'a> {
    body: &'a Brep,
    proved: BTreeMap<EdgeId, Option<f64>>,
}

fn charge(budget: &mut Budget, stop: &Stop) -> Result<(), CheckError> {
    stop.check().map_err(|_| CheckError::Cancelled)?;
    budget
        .charge(1)
        .map_err(|e| CheckError::Exhausted { limit: e.limit })
}

impl<'a> Sections<'a> {
    pub(crate) fn new(body: &'a Brep) -> Self {
        Self {
            body,
            proved: BTreeMap::new(),
        }
    }

    /// The scaled zero at which a planar trim must also follow this edge.
    /// Read the face ids straight from the fins to avoid rescanning loops.
    fn recognize(
        &self,
        edge: Edge<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, CheckError> {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let faces = || edge.fins().filter_map(|fin| self.body.face(fin.face));
        if let Curve::Ellipse(e) = curve
            && e.semi_x() != e.semi_y()
        {
            for plane in faces() {
                charge(budget, stop)?;
                if !matches!(plane.surface(), Surface::Plane(_)) {
                    continue;
                }
                for wall in faces() {
                    charge(budget, stop)?;
                    if section(e, plane.surface(), wall.surface()) {
                        let (x, y) = (e.semi_x().mm(), e.semi_y().mm());
                        let size = 1.0 + e.frame().origin().max_dimension() + x.max(y);
                        return Ok(Some((EFF_ZERO * size).min(EFF_ZERO_SQRT * x.min(y))));
                    }
                }
            }
            return Ok(None);
        }
        let mut pair = faces();
        let (Some(a), Some(b), None) = (pair.next(), pair.next(), pair.next()) else {
            return Ok(None);
        };
        let round = |s: &Surface| matches!(s, Surface::Cylinder(_) | Surface::Sphere(_));
        if a.id() == b.id() || !(round(a.surface()) || round(b.surface())) {
            return Ok(None);
        }
        let zone = self.body.resolution().zone().mm();
        let zero =
            (EFF_ZERO * (1.0 + edge.start().point().max_dimension())).min(EFF_ZERO_SQRT * zone);
        let arc = match curve {
            Curve::Circle(c) => Some(*c),
            Curve::Ellipse(e) => Circle::new(*e.frame(), e.semi_x(), e.sense()).ok(),
            Curve::Nurbs(_) => super::conic::circular(curve, *interval, zero, budget, stop)?,
            _ => None,
        };
        let Some(arc) = arc else { return Ok(None) };
        for (inner, wall) in [(a, b), (b, a)] {
            if !round(inner.surface()) {
                continue;
            }
            for u in wall.uses() {
                for fin in u.edge().fins() {
                    charge(budget, stop)?;
                    if let Some(outer) = self.body.face(fin.face)
                        && layers(&arc, inner.surface(), outer.surface(), zero, zone)
                    {
                        return Ok(Some(zero));
                    }
                }
            }
        }
        Ok(None)
    }

    fn supported(
        &mut self,
        edge: Edge<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<f64>, CheckError> {
        if let Some(&answer) = self.proved.get(&edge.id()) {
            return Ok(answer);
        }
        let answer = self.recognize(edge, budget, stop)?;
        self.proved.insert(edge.id(), answer);
        Ok(answer)
    }

    pub(crate) fn edge_radius(
        &mut self,
        edge: Edge<'_>,
        answer: Radius,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Radius, CheckError> {
        if !matches!(answer, Radius::Below { .. }) {
            return Ok(answer);
        }
        match self.supported(edge, budget, stop) {
            Ok(Some(_)) => Ok(Radius::Clear),
            Ok(None) => Ok(answer),
            Err(CheckError::Exhausted { .. }) => Ok(Radius::Open(ShapeOpen::Exhausted)),
            Err(e) => Err(e),
        }
    }

    /// Only a whole-interval, same-parameter proof may remove an existing
    /// sharp reading or pass a tight section on to its planar trim.
    /// None means keep the previous sampled reading.
    pub(crate) fn trim_radius(
        &mut self,
        u: Use<'_>,
        answer: Radius,
        sharp: bool,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Radius>, CheckError> {
        let edge = u.edge();
        let zero = match answer {
            Radius::Below { .. } => match self.supported(edge, budget, stop) {
                Ok(Some(zero)) => zero,
                Ok(None) => return Ok(Some(answer)),
                Err(CheckError::Exhausted { .. }) => {
                    return Ok(Some(Radius::Open(ShapeOpen::Exhausted)));
                }
                Err(e) => return Err(e),
            },
            Radius::Clear if sharp => {
                EFF_ZERO
                    * (1.
                        + edge
                            .start()
                            .point()
                            .max_dimension()
                            .max(edge.end().point().max_dimension()))
            }
            _ => return Ok(Some(answer)),
        };
        let fallback = matches!(answer, Radius::Below { .. }).then_some(answer);
        let (
            EdgeShape::Curve { curve, interval },
            UseGeom::Pcurve {
                curve: pc,
                interval: over,
            },
        ) = (edge.shape(), u.geom())
        else {
            return Ok(fallback);
        };
        if interval != over {
            return Ok(fallback);
        }
        let aim = Aim::Decide {
            allowance: zero,
            width: zero,
        };
        match pcurve_edge_gap(u.face().surface(), pc, curve, interval, aim, budget, stop) {
            Ok(b) if b.upper() <= zero => Ok(Some(Radius::Clear)),
            Ok(b) if b.lower() > zero => Ok(fallback),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => Err(CheckError::Cancelled),
            Err(GapError::Undecided {
                why: Short::Exhausted(_),
                ..
            }) => Ok(Some(Radius::Open(ShapeOpen::Exhausted))),
            _ => Ok(Some(super::conic::open())),
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Cylinder, Plane, Sphere};

    fn cylinder(frame: Frame, r: f64) -> Surface {
        Surface::Cylinder(Cylinder::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
    }

    #[test]
    fn the_closed_form_distinguishes_a_section_from_a_nearby_profile() {
        let ellipse = |frame, a, b| {
            Ellipse::new(
                frame,
                Length::from_mm(a),
                Length::from_mm(b),
                Sense::Forward,
            )
            .unwrap()
        };
        let e = ellipse(Frame::WORLD, 100., 0.02);
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        // z = 0 and z = 1e-6 y both hold the ellipse within 2e-8 mm,
        // but the section is a line.
        let tilted = Frame::new(Point3::ORIGIN, Vec3::new(0., -1e-6, 1.), Vec3::X).unwrap();
        assert!(!section(&e, &plane, &Surface::Plane(Plane::new(tilted))));

        // This cylinder cuts exactly the same ellipse from the plane.
        let c = 0.02_f64 / 100.;
        let z = Vec3::new((1. - c * c).sqrt(), 0., c);
        let wall = cylinder(Frame::new(Point3::ORIGIN, z, Vec3::Y).unwrap(), 0.02);
        assert!(section(&e, &plane, &wall));
        let other = Frame::new(Point3::ORIGIN, -Vec3::Z, Vec3::Y).unwrap();
        assert!(section(&ellipse(other, 0.02, 100.), &plane, &wall));
        assert!(!section(&ellipse(other, 100., 0.02), &plane, &wall));
        // A major axis off by 1e-4 changes the radial distance on
        // the cylinder by only 2e-8. It still is a different section.
        assert!(!section(
            &ellipse(Frame::WORLD, 100.000_1, 0.02),
            &plane,
            &wall
        ));
        let shifted = Frame::new(Point3::new(0., 1e-8, 0.), Vec3::Z, Vec3::X).unwrap();
        assert!(!section(&ellipse(shifted, 100., 0.02), &plane, &wall));
    }

    #[test]
    fn a_resolved_chord_alone_does_not_make_a_surviving_rim() {
        let r = 9e-6;
        let round = Circle::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap();
        let inner = cylinder(Frame::WORLD, r);
        let on = |a: &Surface, b: &Surface| layers(&round, a, b, EFF_ZERO, 1e-5);
        assert!(
            round
                .point(0.)
                .distance(round.point(core::f64::consts::FRAC_PI_2))
                > 1e-5
        );
        assert!(!on(&inner, &Surface::Plane(Plane::new(Frame::WORLD))));
        assert!(!on(&inner, &inner));
        let shifted = Frame::new(Point3::new(1e-7, 0., 0.), Vec3::Z, Vec3::X).unwrap();
        assert!(!on(&inner, &cylinder(shifted, 2.)));
        assert!(on(&inner, &cylinder(Frame::WORLD, 2.)));
        let sphere = |radius| {
            let frame = Frame::new(Point3::new(0., 0., r), Vec3::Z, Vec3::X).unwrap();
            Surface::Sphere(Sphere::new(frame, Length::from_mm(radius), Sense::Forward).unwrap())
        };
        assert!(!on(&sphere(r), &sphere(2.)));
        assert!(on(&sphere(r * core::f64::consts::SQRT_2), &sphere(2.)));
    }
}
