// Written for solidcorex. Apache-2.0.
//! Where a point lies against a face's loops (TP-bodyq-a): ports of the pin's walk and hole
//! cases (`query/loop.rs`, `query/face/p3.rs`) judged by the closed form of the region: a
//! square with two round holes, a disc, and a square whose sides are lines of any scale.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_bodyq::{face_contains, face_uv};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, UvSide, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{Hole, cylinder, plate};

fn side(body: &Brep, f: FaceId, p: Point3) -> Option<UvSide> {
    face_uv(body, f, p, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .side
}

fn contains(body: &Brep, f: FaceId, p: Point3) -> bool {
    face_contains(body, f, p, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// What a grid of points makes of a region given by `inside` (a signed distance to its
/// boundary, positive inside): every point farther than `margin` from the boundary is
/// `Inside` or `Outside` as the form says, and one on it is `Near` or either.
fn grid(
    body: &Brep,
    f: FaceId,
    z: f64,
    (lo, hi): (f64, f64),
    steps: usize,
    margin: f64,
    inside: impl Fn(f64, f64) -> f64,
) -> (usize, usize) {
    let (mut held, mut left) = (0, 0);
    for i in 0..=steps {
        for j in 0..=steps {
            let x = lo + (hi - lo) * i as f64 / steps as f64 + 0.0137;
            let y = lo + (hi - lo) * j as f64 / steps as f64 - 0.0291;
            let d = inside(x, y);
            if d.abs() < margin {
                continue;
            }
            let p = Point3::new(x, y, z);
            let want = if d > 0.0 {
                UvSide::Inside
            } else {
                UvSide::Outside
            };
            assert_eq!(side(body, f, p), Some(want), "({x}, {y}), {d:e} inside");
            assert_eq!(contains(body, f, p), d > 0.0, "({x}, {y}), {d:e} inside");
            if d > 0.0 { held += 1 } else { left += 1 }
        }
    }
    (held, left)
}

#[test]
fn a_face_with_two_round_holes_holds_only_what_is_outside_both() {
    // A 10 x 10 plate with holes of radius 1 at (3, 5) and (5.2, 5), 0.2 apart; the top cap
    // is the face.
    let holes = [
        Hole {
            centre: [3.0, 5.0],
            radius: 1.0,
        },
        Hole {
            centre: [5.2, 5.0],
            radius: 1.0,
        },
    ];
    let m = plate(
        &Frame::WORLD,
        [10.0, 10.0],
        Length::from_mm(2.0),
        &holes,
        &Document::default(),
    )
    .unwrap();
    let top = m.faces.end;
    let inside = |x: f64, y: f64| {
        let square = (x.min(10.0 - x)).min(y.min(10.0 - y));
        holes.iter().fold(square, |d, h| {
            d.min(fmath::hypot(x - h.centre[0], y - h.centre[1]) - h.radius)
        })
    };
    let (held, left) = grid(&m.body, top, 2.0, (-1.0, 11.0), 120, 1e-6, inside);
    assert!(held > 5000 && left > 2000, "{held} held, {left} left out");
    // The lens of material between the holes is in the face; a hole's middle is not. Then the
    // points on the circles and the sides.
    let at = |x: f64, y: f64| Point3::new(x, y, 2.0);
    assert_eq!(side(&m.body, top, at(4.1, 5.0)), Some(UvSide::Inside));
    assert_eq!(side(&m.body, top, at(3.0, 5.0)), Some(UvSide::Outside));
    assert_eq!(side(&m.body, top, at(5.2, 5.0)), Some(UvSide::Outside));
    for p in [(4.0, 5.0), (3.0, 6.0), (0.0, 4.0), (10.0, 10.0), (6.2, 5.0)] {
        let p = Point3::new(p.0, p.1, 2.0);
        assert_eq!(side(&m.body, top, p), Some(UvSide::Near), "{p:?}");
        assert!(
            contains(&m.body, top, p),
            "{p:?} is on the face's own boundary"
        );
    }
    // The foot of a point above the face is its own (x, y) and the gap is the height.
    let f = face_uv(
        &m.body,
        top,
        Point3::new(8.0, 8.0, 5.0),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(f.side, Some(UvSide::Inside));
    assert!(
        (f.gap.mm() - 3.0).abs() < 1e-12 && (f.point - Point3::new(8.0, 8.0, 2.0)).length() < 1e-12
    );
}

#[test]
fn a_disc_holds_the_points_nearer_its_axis_than_its_radius() {
    let r = 2.5;
    for frame in [
        Frame::WORLD,
        Frame::new(
            Point3::new(-8.0, 0.5, 1.0),
            Vec3::new(0.3, -0.5, 0.81),
            Vec3::new(1.0, 0.2, 0.0),
        )
        .unwrap(),
    ] {
        let m = cylinder(
            &frame,
            Length::from_mm(r),
            Length::from_mm(3.0),
            &Document::default(),
        )
        .unwrap();
        let (x, z) = (*frame.x(), *frame.z());
        let y = z.cross(x);
        let at = |u: f64, v: f64| frame.origin() + x * u + y * v + z * 3.0;
        let mut held = 0;
        for i in 0..=100 {
            for j in 0..=100 {
                let (u, v) = (
                    -4.0 + 8.0 * f64::from(i) / 100.0 + 0.011,
                    -4.0 + 8.0 * f64::from(j) / 100.0 - 0.017,
                );
                let d = r - fmath::hypot(u, v);
                if d.abs() < 1e-6 {
                    continue;
                }
                let want = if d > 0.0 {
                    UvSide::Inside
                } else {
                    UvSide::Outside
                };
                assert_eq!(
                    side(&m.body, m.faces.top, at(u, v)),
                    Some(want),
                    "({u}, {v})"
                );
                held += usize::from(d > 0.0);
            }
        }
        assert!(held > 1500);
        // The circle's own points, round the seam and everywhere else, are on the face.
        for k in 0..72 {
            let a = f64::from(k) * 5.0_f64.to_radians();
            let p = at(r * fmath::cos(a), r * fmath::sin(a));
            assert_eq!(side(&m.body, m.faces.top, p), Some(UvSide::Near), "{k}");
            assert!(contains(&m.body, m.faces.top, p), "{k}");
        }
    }
}

/// A square `[-5, 5]^2` on `z = 0` whose four sides are the lines `t -> a + s t d`, `t` over
/// `0..10 / s`: the same segment whatever `s` is, from a rounding-sized step to a huge one.
fn scaled_square(s: f64) -> (Brep, FaceId) {
    let corners = [(-5.0, -5.0), (5.0, -5.0), (5.0, 5.0), (-5.0, 5.0)];
    let mut d = Draft::new();
    let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let vs: Vec<_> = corners
        .iter()
        .map(|c| {
            d.add_vertex(VertexRecord::new(Point3::new(c.0, c.1, 0.0)))
                .unwrap()
        })
        .collect();
    let mut uses = Vec::new();
    for i in 0..4 {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let dir = ((b.0 - a.0) / 10.0, (b.1 - a.1) / 10.0);
        let hi = 10.0 / s;
        let line = Line::new(
            Point3::new(a.0, a.1, 0.0),
            Vec3::new(dir.0 * s, dir.1 * s, 0.0),
        )
        .unwrap();
        let e = d
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: Curve::Line(line),
                    interval: Extent1d::new(0.0, hi).unwrap(),
                },
                [vs[i], vs[(i + 1) % 4]],
            ))
            .unwrap();
        let pc = Line2::new(Point2::new(a.0, a.1), Vec2::new(dir.0 * s, dir.1 * s)).unwrap();
        uses.push(EdgeUse::new(
            e,
            Sense::Forward,
            UseGeom::Pcurve {
                curve: Curve2::Line(pc),
                interval: Extent1d::new(0.0, hi).unwrap(),
            },
        ));
    }
    d.add_face(FaceRecord::new(
        Surface::Plane(Plane::new(Frame::WORLD)),
        [outside, outside],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    let body = d
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let f = body.faces().next().unwrap().id();
    (body, f)
}

#[test]
fn a_square_of_lines_of_any_scale_holds_its_inside() {
    for s in [1.0, 1e-9, 1e-6, 1e9, 1e100, 1e150] {
        let (body, f) = scaled_square(s);
        for (x, y, want) in [
            (0.0, 0.0, UvSide::Inside),
            (4.9, -4.9, UvSide::Inside),
            (8.0, -5.0, UvSide::Outside),
            (8.0, 1.0, UvSide::Outside),
            (0.0, 30.0, UvSide::Outside),
            (-12.0, -12.0, UvSide::Outside),
            (-5.0001, 0.0, UvSide::Outside),
            (5.0, 0.0, UvSide::Near),
            (0.0, -5.0, UvSide::Near),
        ] {
            let p = Point3::new(x, y, 0.0);
            assert_eq!(side(&body, f, p), Some(want), "scale {s:e}, ({x}, {y})");
        }
    }
}

#[test]
fn a_round_trim_holds_a_hair_inside_and_a_coincidence_beyond_it() {
    // The pin's `a_point_a_hair_inside_a_round_trim_is_on_its_face`: a disc of radius 100, every
    // degree. A point is on the face inside the circle, and within coincidence (1e-5) of its
    // edge; the pin's tolerance argument is the document's coincidence here.
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(100.0),
        Length::from_mm(5.0),
        &Document::default(),
    )
    .unwrap();
    let top = m.faces.top;
    assert!(
        contains(&m.body, top, Point3::new(0.0, 0.0, 5.0)),
        "the centre"
    );
    for k in 0..360 {
        let (s, c) = fmath::sin_cos(f64::from(k).to_radians());
        let at = |r: f64| Point3::new(r * c, r * s, 5.0);
        assert!(
            contains(&m.body, top, at(100.0 - 1e-6)),
            "{k}: a hair inside"
        );
        assert!(
            contains(&m.body, top, at(100.0 + 1e-6)),
            "{k}: within coincidence"
        );
        assert!(
            !contains(&m.body, top, at(100.0 + 1e-4)),
            "{k}: well outside"
        );
        assert!(
            !contains(&m.body, top, Point3::new(99.0 * c, 99.0 * s, 5.0 + 1e-4)),
            "{k}: off the plane by a hair"
        );
    }
}
