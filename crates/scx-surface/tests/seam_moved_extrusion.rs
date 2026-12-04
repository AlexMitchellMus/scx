// Written for solidcorex. Apache-2.0.
//! Truth tests for [`Extrusion::seam_moved`] (the pin's `surface::spline_seam::spline_seam_at`,
//! its extrusion arm): a closed cubic outline's extrusion with its generator's seam moved is the
//! same point set, its `u` starting at the new seam; a creased outline and a circle's
//! extrusion are refused by name.

#![allow(
    missing_docs,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use std::sync::Arc;

use scx_curve::{Circle, Curve};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurfaceError;
use scx_surface::{Extrusion, Procedural, ProceduralError};

/// The pin's closed cubic outline of four Bezier spans, C1 at its seam, over `[0, 4]`; with
/// `crease`, the leg after the seam turned (closed, not G1).
fn outline(crease: bool) -> Curve {
    let mut pts = vec![
        [2.0, 0.0, 0.0],
        [2.0, 1.0, 0.0],
        [1.0, 2.0, 0.0],
        [0.0, 2.0, 0.0],
        [-1.0, 2.0, 0.0],
        [-2.0, 1.0, 0.0],
        [-2.0, 0.0, 0.0],
        [-2.0, -1.0, 0.0],
        [-1.0, -2.0, 0.0],
        [0.0, -2.0, 0.0],
        [1.0, -2.0, 0.0],
        [2.0, -1.0, 0.0],
        [2.0, 0.0, 0.0],
    ];
    if crease {
        pts[1] = [3.0, 1.0, 0.0];
    }
    let knots = KnotVector::new(
        3,
        vec![
            0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 3.0, 3.0, 3.0, 4.0, 4.0, 4.0, 4.0,
        ],
    )
    .unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(knots, pts, None).unwrap()))
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

#[test]
fn an_extruded_outlines_seam_moves_and_its_points_stay() {
    let along = Vec3::new(0.0, 0.5, 2.0);
    let e = Extrusion::new(&outline(false), ext(0.0, 4.0), along, ext(-1.0, 1.0)).unwrap();
    let moved = e.seam_moved(1.5).unwrap();
    assert_eq!(moved.range(), ext(1.5, 5.5));
    assert_eq!((moved.along(), moved.v_range()), (along, ext(-1.0, 1.0)));
    let (a, b) = (Procedural::new(e).unwrap(), Procedural::new(moved).unwrap());
    for i in 0..=40 {
        let u = 1.5 + 4.0 * f64::from(i) / 40.0;
        let back = if u > 4.0 { u - 4.0 } else { u };
        for v in [-1.0, 0.3, 1.0] {
            let (p, q) = (b.point(Point2::new(u, v)), a.point(Point2::new(back, v)));
            assert!((p - q).length() < 1e-12, "{u} {v}: {p:?} {q:?}");
        }
    }
    assert_eq!(
        b.point(Point2::new(1.5, 0.5)),
        b.point(Point2::new(5.5, 0.5))
    );
}

#[test]
fn a_creased_outline_and_a_circle_are_not_moved() {
    let e = Extrusion::new(&outline(true), ext(0.0, 4.0), Vec3::Z, ext(0.0, 1.0)).unwrap();
    assert!(matches!(
        e.seam_moved(1.5),
        Err(ProceduralError::Net(NurbsSurfaceError::SeamCrease { .. }))
    ));
    let e = Extrusion::new(&outline(false), ext(0.0, 4.0), Vec3::Z, ext(0.0, 1.0)).unwrap();
    assert!(matches!(
        e.seam_moved(4.0),
        Err(ProceduralError::Net(NurbsSurfaceError::Edit { .. }))
    ));
    let c = Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap());
    let e = Extrusion::new(&c, ext(0.0, core::f64::consts::TAU), Vec3::Z, ext(0.0, 1.0)).unwrap();
    assert!(matches!(
        e.seam_moved(0.5),
        Err(ProceduralError::Generator { .. })
    ));
}
