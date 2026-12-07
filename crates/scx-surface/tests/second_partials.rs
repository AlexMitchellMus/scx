// Written for solidcorex. Apache-2.0.
//! The quadrics' own bounds of their second partials (PF1723): they hold at every uv, across
//! the arcs' breaks, and are reached, where their NURBS forms' hulls were thousands of times
//! looser (6412 for a whole-turn cylinder of radius 2, whose `|S_uu|` is about 0.556).

use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Cylinder, Torus};

/// The largest `|S_uu|`, `|S_uv|`, `|S_vv|` of `jet` at a grid over `[0, u] x [0, v]`.
fn most(u: f64, v: f64, jet: impl Fn(Point2) -> [Vec3; 3]) -> [f64; 3] {
    let mut m = [0.0_f64; 3];
    for i in 0..=64 {
        for k in 0..=64 {
            let uv = Point2::new(u * f64::from(i) / 64.0, v * f64::from(k) / 64.0);
            for (x, d) in m.iter_mut().zip(jet(uv)) {
                *x = x.max(d.length());
            }
        }
    }
    m
}

#[test]
fn a_cylinder_and_a_torus_bound_their_second_partials_everywhere() {
    let frame = Frame::new(Point3::new(1.0, 2.0, 3.0), Vec3::X, Vec3::Y).unwrap();
    let cyl = Cylinder::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap();
    let tor = Torus::new(
        frame,
        Length::from_mm(10.0),
        Length::from_mm(2.0),
        Sense::Reversed,
    )
    .unwrap();
    let second = |j: &scx_num::jet::SurfaceJet<Vec3, 2>| {
        [(2, 0), (1, 1), (0, 2)].map(|(a, b)| j.get(a, b).unwrap())
    };
    let cases = [
        (
            cyl.second_partials_most(),
            most(4.0 * core::f64::consts::PI, 5.0, |uv| {
                second(&cyl.jet::<2>(uv, [Approach::Above; 2]))
            }),
        ),
        (
            tor.second_partials_most(),
            most(1.0, 1.0, |uv| {
                second(&tor.jet::<2>(uv, [Approach::Above; 2]))
            }),
        ),
    ];
    for (bound, seen) in cases {
        for (b, s) in bound.iter().zip(seen) {
            assert!(s <= *b, "{seen:?} {bound:?}");
        }
        // `S_uu` and `S_vv` reached at the arcs' middles (`S_uv`'s two rates peak apart)
        for i in [0, 2] {
            assert!(seen[i] >= 0.999 * bound[i], "{seen:?} {bound:?}");
        }
    }
}
