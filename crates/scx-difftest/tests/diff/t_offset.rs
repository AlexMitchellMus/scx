// Written for solidcorex. Apache-2.0.
//! `Surface::offset` against its definition, point for point at the same uv (research 80
//! OF2a): the offset's point is the base's moved by the distance along its unit normal.
//!
//! scx's offset keeps the uv (as the pin's, which moves its NURB's control points, keeps
//! every parameter), so the point is compared at the uv the offset's map gives. The inputs
//! are `t_surface`'s (frames off every axis, both senses, a parameter on and off the
//! breaks) with a distance small enough that no kind collapses and the pin's cone is not
//! truncated.

use crate::harness::{Gen, Law, SplitMix64, Tol};
use crate::t_surface::Spec;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_surface::Surface;

const TOL: Tol = Tol {
    rel: 1e-12,
    abs: 1e-11,
};

/// A kind in a frame at a parameter, and the signed distance to offset by.
#[derive(Clone, Debug)]
pub struct Off {
    spec: Spec,
    d: f64,
}

impl Gen for Off {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        Spec::pool(rng)
            .into_iter()
            .map(|spec| {
                // Under every kind's room: radii and minor radii of at least 0.2 above zero,
                // a cone's top circle of at least 0.2.
                let d = rng.uniform(-0.15, 0.15);
                Off { spec, d }
            })
            .collect()
    }
}

fn scx_point(o: &Off) -> [f64; 3] {
    let s = scx_of(&o.spec);
    // An analytic kind: the box, aim and budget are not read.
    let over = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let (off, map) = s
        .offset(
            Length::from_mm(o.d),
            over,
            1e-3,
            &mut Budget::new(1),
            &Stop::new(),
        )
        .unwrap();
    let p = point(&off, map.apply(o.spec.uv()));
    [p.x, p.y, p.z]
}

fn scx_of(s: &Spec) -> Surface {
    use crate::t_surface::x::{S, build};
    match build(s) {
        S::Plane(k) => Surface::Plane(k),
        S::Cylinder(k) => Surface::Cylinder(k),
        S::Cone(k) => Surface::Cone(k),
        S::Sphere(k) => Surface::Sphere(k),
        S::Torus(k) => Surface::Torus(k),
    }
}

fn point(s: &Surface, uv: scx_num::vector2d::Point2) -> scx_num::vector3d::Point3 {
    match s {
        Surface::Plane(k) => k.point(uv),
        Surface::Cylinder(k) => k.point(uv),
        Surface::Cone(k) => k.point(uv),
        Surface::Sphere(k) => k.point(uv),
        Surface::Torus(k) => k.point(uv),
        _ => unreachable!("analytic kinds only"),
    }
}

/// The offset's point at the uv `map` sends the base's `uv` to is the base's point there
/// moved by `d` along its unit normal: the offset's definition (research 80 OF2a), to the
/// tolerance the comparison with the pin held. A cone's apex has no normal and no pool
/// input is on it.
fn offset_law() -> Law<(Off,), ([f64; 3], [f64; 3])> {
    Law::new(
        "the offset point is the base point moved by d along the unit normal",
        |(o,), (got, want)| {
            if got.iter().zip(want).all(|(&a, &b)| TOL.floats_agree(a, b)) {
                Ok(())
            } else {
                Err(format!(
                    "{got:?} at d = {:e}, the base moved: {want:?}",
                    o.d
                ))
            }
        },
    )
}

/// scx's offset point and the base's point moved along its normal.
fn scx_points(o: &Off) -> ([f64; 3], [f64; 3]) {
    let s = scx_of(&o.spec);
    let uv = o.spec.uv();
    let n = match &s {
        Surface::Plane(k) => Some(k.normal(uv)),
        Surface::Cylinder(k) => Some(k.normal(uv)),
        Surface::Cone(k) => k.normal(uv),
        Surface::Sphere(k) => Some(k.normal(uv)),
        Surface::Torus(k) => Some(k.normal(uv)),
        _ => unreachable!("analytic kinds only"),
    };
    let p = point(&s, uv);
    let want = n.map_or([f64::NAN; 3], |n| {
        [p.x + o.d * n.x, p.y + o.d * n.y, p.z + o.d * n.z]
    });
    (scx_point(o), want)
}

// The pin's offset (its NURB's control points moved) was compared point for point here
// until QK14; the definition is the truth it was checked against, so the pin's answers
// are not recorded.
crate::holds!(offset_point, offset_law, |o: Off| {
    scx_points(&o)
});
