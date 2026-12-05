// Written for solidcorex. Apache-2.0.
//! The analytic surfaces a plan's faces stand for (the pin's `BlendQuadric::from_surface`,
//! `fillet_exact/class.rs`, which `blend_corner/setback.rs` `quadric_face` reads too): a face
//! beside an asked edge whose surface is NURBS, or an offset, is read once as the plane,
//! cylinder, cone, sphere or torus it is, so that the exact round's class ([`Blend::exact`])
//! and the corner's quadrics (`corner::quadric_ball::Quadric::of`) read the same answer.
//!
//! - **NURBS.** The surface over the face's uv box (clipped to its own domain) is recognised
//!   ([`scx_surface::recognize`]) within the body's approximation tolerance, the pin's
//!   recognisers' `1.0` times the tolerance. Only a certified recognition counts: none is
//!   taken from samples.
//! - **Offset** (the pin's `from_surface_at_depth`). An offset of a quadric by `d` is exactly
//!   a quadric, so the offset of the base, analytic or recognised over the same box (the
//!   offset keeps its base's uv), is taken in closed form ([`Surface::offset`]'s analytic
//!   arms). An offset whose base is no quadric is none; one placed by a map or with a
//!   direction flipped is not read (its uv is no longer the base's).
//!
//! A NURBS face proved a plane has no entry either: the flat pass puts it on its plane
//! (`crate::flat`, rows BL60 and PF835).
//!
//! Every other face (an analytic one, which is its own quadric, a procedural one other than
//! an offset) has no entry.
//!
//! [`Blend::exact`]: scx_surface::blend::Blend::exact

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::math::Affine;
use scx_num::units::Accuracy;
use scx_surface::Definition;
use scx_surface::{Recognized, Surface, SurfaceError, recognize};

use crate::PlanError;

/// Each face beside an asked edge of `edges` with the analytic surface it stands for (module
/// docs). Each face is read once.
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn of_edges(
    body: &Brep,
    edges: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<FaceId, Arc<Surface>>, PlanError> {
    let mut found = BTreeMap::new();
    let Some(acc) = Accuracy::new(body.resolution().approx()) else {
        return Ok(found);
    };
    let mut read: Vec<FaceId> = Vec::new();
    for &e in edges {
        let Some(edge) = body.edge(e) else {
            continue;
        };
        for fin in edge.fins() {
            if read.contains(&fin.face) {
                continue;
            }
            read.push(fin.face);
            let Some(face) = body.face(fin.face) else {
                continue;
            };
            match stands_for(&face, acc, budget, stop)? {
                // a NURBS plane is the flat pass's (`crate::flat`, rows BL60 and PF835),
                // which puts it on its plane; standing in for it here would take the corner
                // past that pass with the face left a net
                Some(Surface::Plane(_)) if matches!(face.surface(), Surface::Nurbs(_)) => {}
                Some(s) => {
                    found.insert(fin.face, Arc::new(s));
                }
                None => {}
            }
        }
    }
    Ok(found)
}

/// The analytic surface `face` stands for, where its surface is NURBS or an offset (module
/// docs): read over the face's uv box, clipped to the surface's own domain.
fn stands_for(
    face: &Face<'_>,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Surface>, PlanError> {
    let s = face.surface();
    if !matches!(s, Surface::Nurbs(_) | Surface::Procedural(_)) {
        return Ok(None);
    }
    let dom = s.domain();
    let clip = |lo: f64, hi: f64, d: ParamDomain| match d {
        ParamDomain::Bounded(e) => (lo.max(e.min()), hi.min(e.max())),
        _ => (lo, hi),
    };
    let over = face.uv_box().and_then(|b| {
        let (u0, u1) = clip(b.x_min(), b.x_max(), dom.u);
        let (v0, v1) = clip(b.y_min(), b.y_max(), dom.v);
        Extent2d::from_bounds(u0, v0, u1, v1)
    });
    match over {
        Some(over) => surface_stands_for(s, &over, acc, budget, stop),
        None => Ok(None),
    }
}

/// The analytic surface `s` stands for over `over` (module docs): a NURBS surface's
/// certified recognition, an offset's closed-form offset of its analytic or recognised base
/// (in the same uv); `None` for any other surface or where none is proved.
pub(crate) fn surface_stands_for(
    s: &Surface,
    over: &Extent2d,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Surface>, PlanError> {
    match s {
        Surface::Nurbs(_) => recognised(s, over, acc, budget, stop),
        Surface::Procedural(p) => {
            let Definition::Offset(o) = p.definition() else {
                return Ok(None);
            };
            if *o.place() != Affine::IDENTITY || o.flip() != [false, false] {
                return Ok(None);
            }
            let base = match o.base() {
                b @ Surface::Nurbs(_) => recognised(b, over, acc, budget, stop)?,
                Surface::Procedural(_) => None,
                analytic => Some(analytic.clone()),
            };
            Ok(base.and_then(|b| offset(&b, o.distance())))
        }
        _ => Ok(None),
    }
}

/// The analytic offset of the analytic `s` by `d`, in closed form; `None` where it is no
/// surface of the kind (collapsed, past its apex, a spindle torus).
fn offset(s: &Surface, d: scx_num::units::Length) -> Option<Surface> {
    Some(match s {
        Surface::Plane(k) => Surface::Plane(k.offset(d).ok()?.0),
        Surface::Cylinder(k) => Surface::Cylinder(k.offset(d).ok()?.0),
        Surface::Cone(k) => Surface::Cone(k.offset(d).ok()?.0),
        Surface::Sphere(k) => Surface::Sphere(k.offset(d).ok()?.0),
        Surface::Torus(k) => Surface::Torus(k.offset(d).ok()?.0),
        _ => return None,
    })
}

/// The analytic surface the NURBS `s` is proved within `acc` of over `over`.
fn recognised(
    s: &Surface,
    over: &Extent2d,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Surface>, PlanError> {
    match recognize(s, over, acc, budget, stop) {
        Ok(Some(Recognized {
            surface:
                surface @ (Surface::Plane(_)
                | Surface::Cylinder(_)
                | Surface::Cone(_)
                | Surface::Sphere(_)
                | Surface::Torus(_)),
            deviation,
            ..
        })) if deviation <= acc.length() => Ok(Some(surface)),
        Err(SurfaceError::Exhausted(e)) => Err(PlanError::Exhausted(e)),
        Err(SurfaceError::Stopped) => Err(PlanError::Stopped),
        Ok(_) | Err(_) => Ok(None),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_surface::Cylinder;

    fn acc() -> Accuracy {
        Accuracy::new(Length::from_mm(1e-6)).unwrap()
    }

    /// The NURBS image of the cylinder of radius `r` about the z axis over a quarter turn,
    /// 3 high, and that box.
    fn nurbs_cylinder(r: f64) -> (Surface, Extent2d) {
        let c = Surface::Cylinder(
            Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward).unwrap(),
        );
        let over = Extent2d::from_bounds(0.0, 0.0, r * core::f64::consts::FRAC_PI_2, 3.0).unwrap();
        (Surface::Nurbs(Arc::new(c.to_nurbs(&over).unwrap())), over)
    }

    /// The radius of `s` if it is a cylinder about the z axis.
    fn z_cylinder(s: &Surface) -> f64 {
        let Surface::Cylinder(c) = s else {
            panic!("not a cylinder: {s:?}")
        };
        let f = c.frame();
        assert!(
            f.z()
                .as_vec()
                .cross(scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0))
                .length()
                < 1e-9
        );
        let o = f.origin();
        assert!(scx_num::fmath::hypot(o.x, o.y) < 1e-9, "{o:?}");
        c.radius().mm()
    }

    /// A NURBS cylinder stands for its cylinder, proved over its box.
    #[test]
    fn a_nurbs_cylinder_stands_for_its_cylinder() {
        let (s, over) = nurbs_cylinder(4.0);
        let found = surface_stands_for(&s, &over, acc(), &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
        assert!((z_cylinder(&found) - 4.0).abs() < 1e-6);
    }

    /// An offset by 1 of a NURBS cylinder of radius 4 stands for the cylinder of radius 5:
    /// the base's recognised cylinder offset in closed form (the pin's
    /// `from_surface_at_depth`), every point of the offset on it.
    #[test]
    fn an_offset_nurbs_cylinder_stands_for_the_offset_cylinder() {
        let (base, over) = nurbs_cylinder(4.0);
        let (off, _) = base
            .offset(
                Length::from_mm(1.0),
                over,
                1e-8,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
        assert!(matches!(off, Surface::Procedural(_)));
        let found = surface_stands_for(&off, &over, acc(), &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
        let r = z_cylinder(&found);
        assert!((r - 5.0).abs() < 1e-6, "{r}");
        for (u, v) in [(0.0, 0.0), (3.0, 1.5), (6.0, 3.0)] {
            let p = off.point(Point2::new(u, v));
            assert!((scx_num::fmath::hypot(p.x, p.y) - r).abs() < 1e-6);
        }
    }

    /// An offset of an analytic cylinder stands for its closed-form offset; a plain NURBS
    /// surface that is no quadric (a twisted patch) stands for nothing.
    #[test]
    fn an_offset_of_an_analytic_base_is_its_closed_form() {
        let c = Surface::Cylinder(
            Cylinder::new(Frame::WORLD, Length::from_mm(4.0), Sense::Forward).unwrap(),
        );
        let over = Extent2d::from_bounds(0.0, 0.0, 6.0, 3.0).unwrap();
        // a procedural offset of it (as a record may write one), read in closed form
        let def = scx_surface::Offset::new(
            c,
            Length::from_mm(-1.0),
            over,
            1e-8,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let off = Surface::Procedural(Arc::new(scx_surface::Procedural::new(def).unwrap()));
        let found = surface_stands_for(&off, &over, acc(), &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .unwrap();
        assert!((z_cylinder(&found) - 3.0).abs() < 1e-12);
        let (base, over) = nurbs_cylinder(4.0);
        let Surface::Nurbs(n) = &base else {
            panic!("not NURBS")
        };
        let mut pts = n.points().points().to_vec();
        // a radial push: off the cylinder, not along it
        pts[0][0] += 0.5;
        let twisted = scx_nurbs_surface::NurbsSurface::new(
            n.knot_vector(scx_nurbs_surface::ParamAxis::U).clone(),
            n.knot_vector(scx_nurbs_surface::ParamAxis::V).clone(),
            scx_nurbs_surface::Net::new(n.points().nrows(), n.points().ncols(), pts).unwrap(),
            n.weights().cloned(),
        )
        .unwrap();
        let found = surface_stands_for(
            &Surface::Nurbs(Arc::new(twisted)),
            &over,
            acc(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        assert!(found.is_none(), "{found:?}");
    }
}
