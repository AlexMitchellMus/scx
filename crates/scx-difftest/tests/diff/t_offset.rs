// Written for solidcorex. Apache-2.0.
//! `Surface::offset` against the pin's `create_offset_surface`, point for point at the same
//! uv (research 80 OF2a).
//!
//! The pin offsets the canonical surface by moving its NURB's control points, keeping every
//! parameter; scx's offset keeps the uv too, so the two surfaces' points at one uv are the
//! same. The inputs are `t_surface`'s (frames off every axis, both senses, a parameter on
//! and off the breaks) with a distance small enough that no kind collapses and the pin's
//! cone is not truncated. A reversed kind is the mirror of the forward one, with its normal
//! reversed, so its offset by `d` is the mirror of the forward offset by `-d`
//! (`t_surface`'s D14).

use crate::harness::{Gen, SplitMix64, Tol, run_tol};
use crate::t_surface::{Spec, s as pin};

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

#[allow(clippy::expect_used)] // a pin refusal here is a broken case table
fn pin_point(o: &Off) -> [f64; 3] {
    use solidcore::Kernel;
    use solidcore::nurbs::b_spline_surface_n_lib::EvaluateFlags;
    let k = Kernel::default();
    let (surface, origin, z, at) = pin::build(&o.spec, &k);
    let d = if o.spec.reversed { -o.d } else { o.d };
    let off = surface
        .create_offset_surface(&k, d, 1e-6)
        .unwrap()
        .expect("the pin offsets this surface");
    let flags = EvaluateFlags {
        u_side: pin::side(o.spec.above.0),
        v_side: pin::side(o.spec.above.1),
        only_upper_half: false,
        non_zero_tangents: false,
    };
    let rows = off.evaluate(&k, at, 0, 0, flags).unwrap();
    let p = rows[0][0];
    let m = pin::mirror(
        &o.spec,
        z,
        solidcore::Vec3::new(p.x - origin.x, p.y - origin.y, p.z - origin.z),
    );
    [origin.x + m[0], origin.y + m[1], origin.z + m[2]]
}

#[test]
fn offset_point() {
    run_tol::<(Off,), _, _>(
        concat!(module_path!(), "::offset_point"),
        TOL,
        |(o,)| scx_point(&o),
        |(o,)| pin_point(&o),
    );
}
