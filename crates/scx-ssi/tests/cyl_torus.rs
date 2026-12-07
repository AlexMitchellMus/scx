// Written for solidcorex. Apache-2.0.
//! A cylinder and a ring torus at a swept corner (row PF1723, SolidCraft's sweep of a circle
//! round a corner into an arc out of the corner's plane): the line run's wall, a cylinder of
//! radius 2 along `x`, against the arc run's tube, radius 2 about a centre circle of radius 10
//! whose axis is the `x` axis raised by 10. The axes are parallel and the tube's inner
//! equator touches the cylinder at the corner, so the curves cross themselves there: two
//! tangent nodes at `(20, 0, +-2)`. The surfaces and boxes are those the corner's union asks.
//! The closed form (`general::tube`) answers in either order of the operands.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::general::{CurveBound, End, Ends, NodeKind, OnSurface, Traced, intersect};
use scx_surface::{Cylinder, Surface, Torus};

fn ex(a: f64, b: f64, c: f64, d: f64) -> Extent2d {
    Extent2d::from_bounds(a, b, c, d).unwrap()
}

/// The line run's wall over the run and its lead.
fn wall() -> (Surface, Extent2d) {
    let c = Cylinder::new(
        Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap(),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    (Surface::Cylinder(c), ex(0.0, 0.0, 12.566370614359172, 22.0))
}

/// The arc run's tube over its quarter turn, a rounding past its start.
fn tube() -> (Surface, Extent2d) {
    let t = Torus::new(
        Frame::new(Point3::new(20.0, 0.0, 10.0), Vec3::X, -Vec3::Z).unwrap(),
        Length::from_mm(10.0),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    (
        Surface::Torus(t),
        ex(-0.0014793443188034776, 0.0, 0.25, 1.0),
    )
}

fn traced(torus_first: bool) -> Traced {
    let ((a, ae), (b, be)) = if torus_first {
        (tube(), wall())
    } else {
        (wall(), tube())
    };
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let acc = |mm: f64| Accuracy::new(Length::from_mm(mm)).unwrap();
    let accs = if torus_first {
        [acc(1.1066519668199048e-6), acc(0.0)]
    } else {
        [acc(0.0), acc(1.1066519668199048e-6)]
    };
    intersect(
        &a,
        &ae,
        &b,
        &be,
        accs,
        res,
        res.approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap_or_else(|e| panic!("torus first {torus_first}: {e:?}"))
}

/// The distances of `p` from the cylinder and from the torus.
fn off(p: [f64; 3]) -> [f64; 2] {
    let [x, y, z] = p;
    let cyl = (hypot(y, z) - 2.0).abs();
    let rho = hypot(y, z - 10.0);
    let tor = (hypot(rho - 10.0, x - 20.0) - 2.0).abs();
    [cyl, tor]
}

/// Before PF1723 the closed form bounded each surface over the other's box when the torus
/// came second, found no bound for the cylinder over the torus's turns, and left the pair to
/// the general method, which refused at the tangent nodes.
#[test]
fn a_cylinder_and_a_torus_on_parallel_axes_meet_in_closed_form_in_either_order() {
    let counts: Vec<(usize, usize)> = [true, false]
        .into_iter()
        .map(|first| {
            let t = traced(first);
            assert!(t.owed.is_none(), "{:?}", t.owed);
            assert!(t.coincident.is_empty() && t.touches.is_empty());
            // the two tangent nodes, exactly
            let crossing: Vec<Point3> = t
                .nodes
                .iter()
                .filter(|n| n.kind == NodeKind::Crossing)
                .map(|n| n.point)
                .collect();
            assert_eq!(crossing.len(), 2, "{:?}", t.nodes);
            for z in [2.0, -2.0] {
                assert!(
                    crossing
                        .iter()
                        .any(|p| (*p - Point3::new(20.0, 0.0, z)).length() <= 1e-12),
                    "{crossing:?}"
                );
            }
            for b in &t.branches {
                let CurveBound::ToIntersection(to) = b.certificate.curve else {
                    panic!("{:?}", b.certificate)
                };
                let on = b.certificate.on_surface.map(|o| match o {
                    OnSurface::Within(l) => l.mm(),
                    other @ OnSurface::Exact => panic!("{other:?}"),
                });
                assert!(
                    to.mm() <= 1e-5 && on.iter().all(|o| *o <= 1e-5),
                    "{:?}",
                    b.certificate
                );
                // every polyline vertex is a point of the closed form
                let c = &b.curve;
                let k = c.knots();
                for w in k.windows(2) {
                    let p = c.point(w[0], scx_nurbs::Approach::Above).unwrap();
                    let [dc, dt] = off(p);
                    assert!(dc <= 1e-12 && dt <= 1e-12, "{p:?} {dc} {dt}");
                }
                if let Ends::Open { start, end } = b.ends {
                    for e in [start, end] {
                        if let End::Node(i) = e {
                            assert!(i < t.nodes.len());
                        }
                    }
                }
            }
            (t.branches.len(), t.nodes.len())
        })
        .collect();
    assert_eq!(counts[0], counts[1], "{counts:?}");
}
