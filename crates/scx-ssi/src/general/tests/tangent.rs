// Written for solidcorex. Apache-2.0.
//! The pin's tangent curve pass (`tangent_curves::find_tangent_curves`) and its tracer
//! (`tangent_tracer`): a trough resting on a floor along a line inside both, which `intersect`
//! refuses at its valley and `intersect_sampled` traces, in place and turned and in both
//! orders; the tracer's contact, probe and tangents.

use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Plane, Sphere, Surface};

use super::super::tangent::tracer::{Contact, Tracer, near_poly, tangents};
use super::super::{Branch, End, Ends, OnSurface, Traced, intersect, intersect_sampled};
use super::rims::{Patch, TOL, floor, frames, line, near, patch, place, res};
use super::{frame, mm};
use crate::SsiError;

const ACC: [Accuracy; 2] = [Accuracy::ZERO; 2];

/// The trough `z = y^2` over `x, y` in `[-1, 1]`, which rests on the floor `z = 0` along
/// `y = 0` from `x = -1` to `x = 1`.
fn trough(f: &Frame) -> Patch {
    patch(f, [-1.0, 1.0], [-1.0, 1.0], |i, j| {
        [
            line([-1.0, 1.0], i),
            line([-1.0, 1.0], j),
            [1.0, -1.0, 1.0][j],
        ]
    })
}

type Sampled = (Traced, Option<Owed>);

fn both(
    a: &Patch,
    b: &Patch,
    budget: &mut Budget,
    stop: &Stop,
) -> (Result<Traced, SsiError>, Result<Sampled, SsiError>) {
    let within = res().approx();
    let mut p = Budget::unlimited();
    (
        intersect(&a.0, &a.1, &b.0, &b.1, ACC, res(), within, &mut p, stop),
        intersect_sampled(&a.0, &a.1, &b.0, &b.1, ACC, res(), within, budget, stop),
    )
}

fn at(b: &Branch, s: f64) -> Point3 {
    let (lo, hi) = b.curve.knot_vector().ends();
    let over = Extent1d::new(lo, hi).unwrap();
    let [x, y, z] = b.curve.point(over.evaluate(s), Approach::Above).unwrap();
    Point3::new(x, y, z)
}

/// `p` in `f`'s coordinates.
fn local(f: &Frame, p: Point3) -> [f64; 3] {
    let d = p - f.origin();
    [d.dot(*f.x()), d.dot(*f.y()), d.dot(*f.z())]
}

/// One curve from rim to rim along the line the trough rests on, owing `TangentTrace`: its
/// samples within its bound of both surfaces (the floor's distance is `|z|`, the trough's at
/// most `|z - y^2|`) and of their images on both pcurves, and within the square root of the
/// tolerance of the line (a contact of order 2 fixes the curve across it only to that).
#[test]
fn a_trough_on_a_floor_is_one_tangent_curve() {
    for f in frames() {
        let (t, fl) = (trough(&f), floor(&f, [-2.0, 2.0], [-2.0, 2.0], 0.0));
        for (pair, k) in [([&t, &fl], 0), ([&fl, &t], 1)] {
            let stop = Stop::new();
            let (proved, sampled) = both(pair[0], pair[1], &mut Budget::unlimited(), &stop);
            assert!(
                matches!(proved, Err(SsiError::Untraced { .. })),
                "{proved:?}"
            );
            let (traced, owed) = sampled.unwrap();
            assert_eq!(owed, Some(Owed::TangentTrace));
            assert!(traced.nodes.is_empty() && traced.touches.is_empty());
            assert!(traced.coincident.is_empty());
            let [b] = traced.branches.as_slice() else {
                panic!("{traced:?}");
            };
            let Ends::Open { start, end } = b.ends else {
                panic!("{:?}", b.ends);
            };
            assert!(
                matches!((start, end), (End::Rim(_), End::Rim(_))),
                "{:?}",
                b.ends
            );
            let [p, q] = [place(&f, [-1.0, 0.0, 0.0]), place(&f, [1.0, 0.0, 0.0])];
            let (s, e) = (at(b, 0.0), at(b, 1.0));
            assert!(
                near(s, p, TOL) && near(e, q, TOL) || near(s, q, TOL) && near(e, p, TOL),
                "{s:?} {e:?}"
            );
            let bound = b.certificate.curve.to_surfaces().mm();
            let (lo, hi) = b.curve.knot_vector().ends();
            let over = Extent1d::new(lo, hi).unwrap();
            for i in 0..=256 {
                let s = f64::from(i) / 256.0;
                let c = at(b, s);
                let [_, y, z] = local(&f, c);
                assert!(z.abs() <= bound + 1e-12, "{s} {z}");
                assert!((z - y * y).abs() <= bound + 1e-12, "{s} {y} {z}");
                assert!(y.abs() <= TOL.sqrt(), "{s} {y}");
                for (side, patch) in pair.iter().enumerate() {
                    let OnSurface::Within(reach) = b.certificate.on_surface[side] else {
                        panic!("{b:?}");
                    };
                    let img = patch.0.point(b.pcurves[side].point(over.evaluate(s)));
                    assert!((img - c).length() <= reach.mm() + 1e-12, "{k} {side} {s}");
                }
            }
        }
    }
}

/// The pin's `the_tangent_curve_pass_stops_when_cancelled`: the pass is charged to the call's
/// budget, one unit short ends it, and a set stop ends it.
#[test]
fn the_tangent_pass_stops_with_the_budget_and_the_stop() {
    let f = &frames()[1];
    let (t, fl) = (trough(f), floor(f, [-2.0, 2.0], [-2.0, 2.0], 0.0));
    let stop = Stop::new();
    let mut spent = Budget::unlimited();
    both(&t, &fl, &mut spent, &stop).1.unwrap();
    both(&t, &fl, &mut Budget::new(spent.used()), &stop)
        .1
        .unwrap();
    let out = both(&t, &fl, &mut Budget::new(spent.used() - 1), &stop).1;
    assert!(matches!(out, Err(SsiError::Budget(_))), "{out:?}");
    stop.set();
    let out = both(&t, &fl, &mut Budget::unlimited(), &stop).1;
    assert!(matches!(out, Err(SsiError::Stopped)), "{out:?}");
}

/// The pin's `sphere_on_plane_is_a_touching_point`: a sphere of radius 3 resting on the plane
/// `z = -3` touches it at its south pole only. The contact is found from near the pole, and no
/// direction goes on from it.
#[test]
fn a_sphere_on_a_plane_is_a_touching_point() {
    let s = Surface::Sphere(
        Sphere::new(
            frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(3.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let p = Surface::Plane(Plane::new(frame(
        [0.0, 0.0, -3.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let e = [
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
        Extent2d::from_bounds(-5.0, -5.0, 5.0, 5.0).unwrap(),
    ];
    let mut tr = Tracer::new([&s, &p], e, 1e-6, 6.0);
    tr.sign = -1.0;
    let c = tr.solve_free([0.1, 0.02, 0.3, 0.2]).unwrap();
    assert!(
        (c.p - Point3::new(0.0, 0.0, -3.0)).length() < 1e-6,
        "{:?}",
        c.p
    );
    assert_eq!(tr.probe(&c), Some(Vec::new()));
}

/// The pin's `tangent_tangents_of_three_points`: the parabola tangent at the middle of three
/// points, the parameter differences, and the near test.
#[test]
fn the_tangents_of_three_points() {
    let pt = |x: f64, y: f64| Contact {
        x: [x, y, x, y],
        p: Point3::new(x, y, 0.0),
        n: [Vec3::new(0.0, 0.0, 1.0); 2],
        gap: 0.0,
    };
    let c = [pt(0.0, 0.0), pt(1.0, 1.0), pt(2.0, 0.0)];
    let (tan, fd) = tangents(&c, false).unwrap();
    assert!((tan[1] - Vec3::new(1.0, 0.0, 0.0)).length() < 1e-12);
    assert_eq!(fd.len(), 3);
    assert!(near_poly(Point3::new(0.5, 0.5, 0.0), &c, 1e-9));
}
