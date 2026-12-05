// Written for solidcorex. Apache-2.0.
//! A face's chart, read for an application (the pin's ops `face_surface` forwarders over the
//! kernel's `eval::planar_tensor` and `eval::plan::uv`): whether two coplanar supports'
//! natural orientations oppose, a point's parameters on a face's surface near a hint, and
//! whether a face's one trim runs along all four sides of a parameter rectangle.
//!
//! | pin (ops `face_surface`) | here |
//! |---|---|
//! | `opposed(face, support)`, `Argument` without a normal | [`supports_opposed`], `None` without one |
//! | `chart_parameters(surface, point, near, tol)` (`qualified_parameters`) | [`chart_parameters`] |
//! | `rectangular_trim(face, span)` | [`rectangular_trim`] ([`scx_nurbs_surface::planar_chart::rectangular_trim`]) |

use scx_brep::{Brep, FaceId, UseGeom};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};

use crate::{BodyqError, face_surface};

/// How far across a face's uv box its orientation is read: the pin's `0.37`, off the middle so
/// a symmetric seam or pole is not hit.
const PROBE: f64 = 0.37;

/// Whether the natural orientations of the surfaces of `face` and `support` (coplanar
/// supports) oppose: their normals, each at [`PROBE`] across its face's uv box, point apart.
/// `None` where either has no normal there (parallel partials). The pin's
/// `eval::SurfaceEval::opposed_to`.
///
/// # Errors
///
/// Refused for a face the body does not have.
pub fn supports_opposed(
    body: &Brep,
    face: FaceId,
    support: FaceId,
) -> Result<Option<bool>, BodyqError> {
    let normal = |id: FaceId| {
        let s = face_surface(body, id)?;
        let (lo, hi) = (s.domain().min(), s.domain().max());
        s.normal(lo + (hi - lo) * PROBE)
    };
    Ok(match (normal(face)?, normal(support)?) {
        (Some(a), Some(b)) => Some(a.dot(b) < 0.0),
        _ => None,
    })
}

/// The parameters of `p` on the surface of `face`: its foot over the whole surface (from
/// `near` when given), each periodic direction turned by whole periods to lie nearest `near`,
/// when the foot is within `tol` of `p`; `None` farther. The pin's
/// `eval::plan::uv::qualified_parameters` (with its `unwrap`).
///
/// # Errors
///
/// Refused for a face the body does not have or a point not finite; as
/// [`scx_surface::Surface::invert`] for a NURBS surface.
pub fn chart_parameters(
    body: &Brep,
    face: FaceId,
    p: Point3,
    near: Option<Point2>,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point2>, BodyqError> {
    crate::reach::finite_point(p)?;
    let s = face_surface(body, face)?;
    let foot = s
        .surface()
        .invert(p, near, None, budget, stop)
        .map_err(|e| BodyqError::of_surface(e, face))?
        .into_foot();
    if foot.distance > tol {
        return Ok(None);
    }
    let mut at = foot.at;
    if let Some(near) = near {
        let d = s.surface().domain();
        let unwrap = |x: f64, near: f64, period: Option<f64>| match period {
            Some(q) if q > 0.0 => x - ((x - near) / q).round() * q,
            _ => x,
        };
        at = Point2::new(
            unwrap(at.x, near.x, d.u.period()),
            unwrap(at.y, near.y, d.v.period()),
        );
    }
    Ok(Some(at))
}

/// Whether `face` has one loop whose every pcurve runs along one side of the rectangle
/// `span` (every control on it) and all four sides are run along
/// ([`scx_nurbs_surface::planar_chart::rectangular_trim`]). A line pcurve's controls are its ends, a
/// collapsed use's its point; a conic runs along no side. `false` for a face the body does
/// not have.
#[must_use]
pub fn rectangular_trim(body: &Brep, face: FaceId, span: Extent2d) -> bool {
    let Some(f) = body.face(face) else {
        return false;
    };
    let mut loops = f.loops();
    let (Some(l), None) = (loops.next(), loops.next()) else {
        return false;
    };
    let segment = |a: Point2, b: Point2| {
        NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).ok()?,
            vec![[a.x, a.y], [b.x, b.y]],
            None,
        )
        .ok()
    };
    let curves: Option<Vec<NurbsCurve<2>>> = l
        .uses()
        .map(|u| match u.geom() {
            UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval,
            } => segment(line.point(interval.min()), line.point(interval.max())),
            UseGeom::Pcurve {
                curve: Curve2::Nurbs(n),
                ..
            } => Some((**n).clone()),
            UseGeom::Point(q) => segment(*q, *q),
            UseGeom::Pcurve { .. } => None,
        })
        .collect();
    let (lo, hi) = (span.min(), span.max());
    curves.is_some_and(|c| {
        scx_nurbs_surface::planar_chart::rectangular_trim(&c, [[lo.x, hi.x], [lo.y, hi.y]])
    })
}
