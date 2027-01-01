// Written for solidcorex. Apache-2.0.
//! `loft_hull` (CO32): the convex hull of two convex sections on parallel planes. Its cross
//! section at height `t` is the Minkowski blend `(1 - t) A + t B`, so its area is quadratic in
//! `t` and the prismatoid rule `V = h (A + 4 M + B) / 6` is exact; the mid area `M` is
//! `(A + 2 W + B) / 4` with the mixed area `W` (for a polygon and a disk, half the polygon's
//! perimeter times the radius). Flat walls are triangles and trapezoids; a cone's area is the
//! integral of its fan of thin triangles, summed here by Simpson's rule on its own integrand.

#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI};
use scx_brep::op::PlainCx;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_make::loft::{
    ApexFaces, HullFaces, LoftError, LoftRefusal, Section, loft_hull, loft_hull_to_point,
};
use scx_make::{Made, MakeError};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    (0..p.len())
        .map(|i| {
            let (a, b) = (p[i], p[(i + 1) % p.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect()
}

fn square(h: f64) -> Vec<Segment> {
    polygon(&[[-h, -h], [h, -h], [h, h], [-h, h]])
}

fn disk(cx: f64, cy: f64, r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(cx, cy), r, Sense::Forward)]
}

fn hull(a: Vec<Segment>, za: f64, b: Vec<Segment>, zb: f64) -> Result<Made<HullFaces>, MakeError> {
    loft_hull(
        &[Section::new(level(za), a), Section::new(level(zb), b)],
        &mut PlainCx::new().cx(&Document::default()),
    )
}

fn to_point(a: Vec<Segment>, apex: Point3) -> Result<Made<ApexFaces>, MakeError> {
    loft_hull_to_point(
        &Section::new(level(0.0), a),
        apex,
        &mut PlainCx::new().cx(&Document::default()),
    )
}

fn assert_valid(b: &Brep) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn assert_near(got: f64, want: f64, tol: f64, what: &str) {
    assert!(
        (got - want).abs() <= tol * want.abs().max(1.0),
        "{what}: {got} vs {want} (relative {tol:e})"
    );
}

fn planes(b: &Brep, m: &Made<HullFaces>) -> usize {
    m.faces
        .walls
        .iter()
        .filter(|&&f| matches!(b.face(f).unwrap().surface(), Surface::Plane(_)))
        .count()
}

/// The area of the cone from `apex` over the circle about `c` of radius `r` from angle `t0`
/// to `t1`, at height `z`: the integral of `|(C(t) - apex) x C'(t)| / 2`.
fn cone_area(apex: [f64; 3], c: [f64; 3], r: f64, t0: f64, t1: f64) -> f64 {
    let f = |t: f64| {
        let (s, k) = t.sin_cos();
        let d = [
            c[0] + r * k - apex[0],
            c[1] + r * s - apex[1],
            c[2] - apex[2],
        ];
        let e = [-r * s, r * k, 0.0];
        let x = [
            d[1] * e[2] - d[2] * e[1],
            d[2] * e[0] - d[0] * e[2],
            d[0] * e[1] - d[1] * e[0],
        ];
        0.5 * (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt()
    };
    let n = 20_000;
    let h = (t1 - t0) / f64::from(n);
    let mut sum = f(t0) + f(t1);
    for i in 1..n {
        sum += f(t0 + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

#[test]
fn square_to_octagon_is_four_trapezoids_and_four_triangles() {
    let oct = [
        [6.0, -14.0],
        [14.0, -6.0],
        [14.0, 6.0],
        [6.0, 14.0],
        [-6.0, 14.0],
        [-14.0, 6.0],
        [-14.0, -6.0],
        [-6.0, -14.0],
    ];
    let m = hull(square(20.0), 0.0, polygon(&oct), 30.0).unwrap();
    assert_valid(&m.body);
    assert_eq!(m.faces.walls.len(), 8);
    assert_eq!(planes(&m.body, &m), 8);
    let got = measure(&m.body);
    // A = 1600, B = 28^2 - 4 * 32 = 656, the mid section the square of half 17 cut by the
    // octagon's blend: 34^2 - 4 * (4 * 4 / 2) = 1124. V = 30 (1600 + 4496 + 656) / 6.
    assert_near(got.volume, 33760.0, 1e-9, "volume");
    // Trapezoids: sides 40 and 12, apart sqrt(6^2 + 30^2) = 6 sqrt 26, so 4 * 26 * 6 sqrt 26.
    // Triangles: the cut side 8 sqrt 2 to the square's corner, which sits 20 sqrt 2 - 10 sqrt 2
    // out and 30 up: height sqrt(200 + 900) = 10 sqrt 11, so 4 * 40 sqrt 22.
    let area = 2256.0 + 624.0 * 26f64.sqrt() + 160.0 * 22f64.sqrt();
    assert_near(got.area, area, 1e-9, "area");
}

#[test]
fn square_to_round_is_four_triangles_and_four_oblique_cones() {
    for s in [1.0, 3.0] {
        let m = hull(square(20.0 * s), 0.0, disk(0.0, 0.0, 15.0 * s), 30.0 * s).unwrap();
        assert_valid(&m.body);
        assert_eq!(m.faces.walls.len(), 8);
        assert_eq!(planes(&m.body, &m), 4);
        let got = measure(&m.body);
        // A = 1600, B = 225 pi, W = 160 * 15 / 2; V = h (A + 4 M + B) / 6 with
        // M = (A + 2 W + B) / 4.
        let s3 = s * s * s;
        assert_near(got.volume, (28000.0 + 2250.0 * PI) * s3, 1e-9, "volume");
        let cone = cone_area([20.0, -20.0, 0.0], [0.0, 0.0, 30.0], 15.0, -FRAC_PI_2, 0.0);
        let flat = 1600.0 + 225.0 * PI + 400.0 * 37f64.sqrt();
        assert_near(got.area, (flat + 4.0 * cone) * s * s, 1e-9, "area");
    }
}

#[test]
fn circle_to_circle_is_one_cone_wall() {
    // Coaxial: a frustum, area pi (r1 + r2) slant.
    let m = hull(disk(0.0, 0.0, 10.0), 0.0, disk(0.0, 0.0, 4.0), 8.0).unwrap();
    assert_valid(&m.body);
    assert_eq!(m.faces.walls.len(), 1);
    let got = measure(&m.body);
    let v = PI * 8.0 * (100.0 + 40.0 + 16.0) / 3.0;
    let slant = (36.0f64 + 64.0).sqrt();
    let a = PI * (100.0 + 16.0) + PI * 14.0 * slant;
    assert_near(got.volume, v, 1e-9, "frustum volume");
    assert_near(got.area, a, 1e-9, "frustum area");
    // Sheared: an oblique cylinder, volume pi r^2 h.
    let m = hull(disk(0.0, 0.0, 5.0), 0.0, disk(7.0, 3.0, 5.0), 12.0).unwrap();
    assert_valid(&m.body);
    assert_near(
        measure(&m.body).volume,
        PI * 25.0 * 12.0,
        1e-9,
        "cylinder volume",
    );
}

#[test]
fn the_sections_may_run_either_way_and_the_planes_face_down() {
    // Clockwise sections and the second below the first: the same solid as the octagon's
    // mirror, so the same volume.
    let mut cw = square(20.0);
    cw.reverse();
    let cw: Vec<Segment> = cw.iter().map(Segment::reversed).collect();
    let m = hull(disk(0.0, 0.0, 15.0), 30.0, cw, 0.0).unwrap();
    assert_valid(&m.body);
    assert_near(
        measure(&m.body).volume,
        28000.0 + 2250.0 * PI,
        1e-9,
        "volume",
    );
}

#[test]
fn collinear_sides_are_one_wall() {
    // A square with each side cut in two is the same square.
    let p = [
        [-10.0, -10.0],
        [0.0, -10.0],
        [10.0, -10.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [-10.0, 10.0],
        [-10.0, 0.0],
    ];
    let m = hull(polygon(&p), 0.0, square(5.0), 10.0).unwrap();
    assert_valid(&m.body);
    assert_eq!(m.faces.walls.len(), 4);
    // A frustum of a square pyramid: h (A + sqrt(A B) + B) / 3.
    assert_near(
        measure(&m.body).volume,
        10.0 * (400.0 + 200.0 + 100.0) / 3.0,
        1e-9,
        "volume",
    );
}

#[test]
fn a_section_turning_right_is_refused_as_not_convex() {
    let l = polygon(&[
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 10.0],
        [10.0, 10.0],
        [10.0, 20.0],
        [0.0, 20.0],
    ]);
    let e = hull(square(5.0), 0.0, l, 10.0).unwrap_err();
    assert_eq!(
        e,
        MakeError::Loft(LoftError::Refused(LoftRefusal::NotConvex { section: 1 }))
    );
    assert_eq!(e.name(), "loft_hull_not_convex");
}

#[test]
fn tilted_sections_are_refused_as_not_parallel() {
    let tilted = Frame::new(
        Point3::new(0.0, 0.0, 10.0),
        Vec3::new(0.0, 0.1, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let e = loft_hull(
        &[
            Section::new(level(0.0), square(10.0)),
            Section::new(tilted, square(5.0)),
        ],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap_err();
    assert_eq!(
        e,
        MakeError::Loft(LoftError::Refused(LoftRefusal::NotParallel))
    );
}

#[test]
fn sections_in_one_plane_are_refused() {
    let e = hull(square(10.0), 0.0, square(5.0), 0.0).unwrap_err();
    assert_eq!(
        e,
        MakeError::Loft(LoftError::Refused(LoftRefusal::StepInPlane))
    );
}

/// A slot drawn from the middle of a side is the slot drawn from its end. It has no corner to start
/// at, and the walls left out the half the drawing starts with.
#[test]
fn a_slot_drawn_from_the_middle_of_a_side_is_whole() {
    let at = Point2::new;
    let slot = |cut: bool| {
        let end = |x: f64, from: f64| {
            let (a, b) = (at(x, from), at(x, -from));
            Segment::arc(at(x, 0.0), a, b, Sense::Forward)
        };
        let (right, left) = (end(8.0, -4.0), end(-8.0, 4.0));
        let top = Segment::line(at(8.0, 4.0), at(-8.0, 4.0));
        if cut {
            let first = Segment::line(at(0.0, -4.0), at(8.0, -4.0));
            let last = Segment::line(at(-8.0, -4.0), at(0.0, -4.0));
            vec![first, right, top, left, last]
        } else {
            vec![
                Segment::line(at(-8.0, -4.0), at(8.0, -4.0)),
                right,
                top,
                left,
            ]
        }
    };
    let area = 128.0 + 16.0 * PI;
    // With a circle of 3, the mixed area is half the slot's perimeter times 3.
    let to_round = 10.0 * (area + 9.0 * PI + 1.5 * (32.0 + 8.0 * PI)) / 3.0;
    let apex = Point3::new(1.0, 2.0, 10.0);
    let mut walls = Vec::new();
    for cut in [false, true] {
        let m = hull(slot(cut), 0.0, disk(0.0, 0.0, 3.0), 10.0).unwrap();
        assert_valid(&m.body);
        assert_near(measure(&m.body).volume, to_round, 1e-9, "to a round");
        assert_eq!(planes(&m.body, &m), 2, "{cut}");
        let p = to_point(slot(cut), apex).unwrap();
        assert_valid(&p.body);
        assert_near(measure(&p.body).volume, area * 10.0 / 3.0, 1e-9, "a point");
        walls.push(p.faces.walls.len());
    }
    assert_eq!(walls, [4, 4]);
}

/// The same with a half turn for one end, turned by a little: its two joints turn by that much, one
/// to the left and one to the right. They cancel where the walls start at the drawing's own start,
/// and the walls start after that end.
#[test]
fn a_slot_with_an_end_turned_a_little_is_whole_from_the_middle_of_a_side() {
    let at = Point2::new;
    for off in [1.2e-6f64, 1.5e-6, -1.5e-6] {
        let (s, c) = off.sin_cos();
        let right = at(3.0 - 2.0 * s, 2.0 * c - 2.0);
        let high = at(right.x - 2.0 * s, right.y + 2.0 * c);
        let left = at(-3.0, high.y / 2.0 - 1.0);
        let slot = vec![
            Segment::line(at(0.0, -2.0), at(3.0, -2.0)),
            Segment::arc(right, at(3.0, -2.0), high, Sense::Forward),
            Segment::line(high, at(-3.0, high.y)),
            Segment::arc(left, at(-3.0, high.y), at(-3.0, -2.0), Sense::Forward),
            Segment::line(at(-3.0, -2.0), at(0.0, -2.0)),
        ];
        let m = to_point(slot, Point3::new(0.0, 0.0, 6.0));
        let m = m.unwrap_or_else(|e| panic!("{off:e}: {e}"));
        assert_valid(&m.body);
        assert_eq!(m.faces.walls.len(), 4, "{off:e}");
        // The area is the plain slot's, but for less than 1e-6 of it.
        let want = (24.0 + 4.0 * PI) * 6.0 / 3.0;
        assert_near(measure(&m.body).volume, want, 1e-6, "volume");
    }
}

/// An arc that starts a little off the side before it, by less than the limit, is taken as smooth
/// at any joint. Drawn from some of its pieces, this slot was refused as not convex where the turn
/// is more than 1e-6, and drawn from another one it was built.
#[test]
fn a_slot_with_an_arc_a_little_off_its_side_is_convex() {
    let at = Point2::new;
    // The limit is 2e-6 here; at 2.5e-6 the joint is a corner.
    for off in [-1.5e-6f64, 5e-7, 1.1e-6, 1.5e-6, 1.9e-6, 2.5e-6] {
        let (s, c) = off.sin_cos();
        let right = at(3.0 - 2.0 * s, 2.0 * c - 2.0);
        let top = right.y + 2.0;
        let left = at(-3.0, top / 2.0 - 1.0);
        let slot = [
            Segment::line(at(-3.0, -2.0), at(3.0, -2.0)),
            Segment::arc(right, at(3.0, -2.0), at(right.x, top), Sense::Forward),
            Segment::line(at(right.x, top), at(-3.0, top)),
            Segment::arc(left, at(-3.0, top), at(-3.0, -2.0), Sense::Forward),
        ];
        for first in 0..slot.len() {
            let mut slot = slot.to_vec();
            slot.rotate_left(first);
            let m = to_point(slot, Point3::new(0.0, 0.0, 6.0));
            let m = m.unwrap_or_else(|e| panic!("{off:e} from {first}: {e}"));
            assert_valid(&m.body);
            assert_eq!(m.faces.walls.len(), 4, "{off:e} from {first}");
            // The area is the plain slot's, but for less than 1e-6 of it.
            let want = (24.0 + 4.0 * PI) * 6.0 / 3.0;
            assert_near(measure(&m.body).volume, want, 1e-6, "volume");
        }
    }
}
