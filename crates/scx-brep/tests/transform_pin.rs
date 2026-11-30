// Written for solidcorex. Apache-2.0.
//! Truth ports of the pin's mirror and matrix tests (research 81 §30, TP-brep-b): what a
//! mirror does to circles, which maps are refused, and what a map that shrinks a body below
//! its resolution leaves. Each is checked against the closed form of the map.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::{Brep, Document, EdgeShape, FinishCause, GeometryCause, TransformError};
use scx_curve::Curve;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::{Kind, generate};

fn doc() -> Document {
    Document::default()
}

fn body(kind: Kind) -> Brep {
    generate(kind, 1, 1)
        .unwrap()
        .draft
        .finish(&doc())
        .unwrap()
        .0
}

fn points(b: &Brep) -> Vec<Point3> {
    b.vertices().map(scx_brep::Vertex::point).collect()
}

/// Every circle of the body: its radius in mm and nine points along the edge.
fn circles(b: &Brep) -> Vec<(f64, Vec<Point3>)> {
    b.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: curve @ Curve::Circle(c),
                interval,
            } => Some((
                c.radius().mm(),
                (0..=8)
                    .map(|i| {
                        let t =
                            interval.min() + (interval.max() - interval.min()) * f64::from(i) / 8.0;
                        curve.point(t)
                    })
                    .collect(),
            )),
            _ => None,
        })
        .collect()
}

/// The pin's `mirrors_a_cylinder_s_circles_as_circles`: a mirror takes a circle to a circle
/// of the same radius, each parameter to the image of the point it gave, so the intervals
/// stay valid. The closed form is the reflection of each sampled point; a second mirror
/// gives the points back.
#[test]
fn a_mirror_takes_circles_to_circles_of_the_same_radius() {
    for kind in [Kind::Cylinder, Kind::Cone, Kind::Torus] {
        let b = body(kind);
        let before = circles(&b);
        assert!(!before.is_empty(), "{}", kind.name());
        let a =
            Affine::reflection(Point3::new(-2.0, 0.5, 1.0), Vec3::new(1.0, 0.25, -0.5)).unwrap();
        let mut d = b.edit();
        d.transform(&a, &doc()).unwrap();
        let (m, _) = d.finish(&doc()).unwrap();
        let after = circles(&m);
        assert_eq!(
            before.len(),
            after.len(),
            "{}: every circle stays one",
            kind.name()
        );
        for ((r0, p0), (r1, p1)) in before.iter().zip(&after) {
            assert!((r0 - r1).abs() <= 1e-12 * r0, "{}", kind.name());
            for (p, q) in p0.iter().zip(p1) {
                assert!((a.apply(*p) - *q).length() <= 1e-9, "{}", kind.name());
            }
        }
        let mut d = m.edit();
        d.transform(&a, &doc()).unwrap();
        let (r, _) = d.finish(&doc()).unwrap();
        for (p, q) in circles(&b).iter().zip(&circles(&r)) {
            for (x, y) in p.1.iter().zip(&q.1) {
                assert!((*x - *y).length() <= 1e-9, "{}", kind.name());
            }
        }
    }
}

/// The pin's rank-two, zero-row, short-row and non-finite matrices (`mirror.rs` tests, from the
/// goldens' singular matrices): a map that is not regular, or not finite, is refused whole,
/// and the body is as it was. The truth is the determinant: each of these has zero, or
/// a non-finite entry.
#[test]
fn a_map_not_regular_or_not_finite_is_refused_and_leaves_the_body() {
    let o = Point3::new(0.0, 0.0, 0.0);
    let (a, c) = (0.3_f64, 0.8_f64);
    // rows 0 and 1 perpendicular unit vectors, row 2 zero (the pin's `rank_two`)
    let rank_two = Affine::from_axes(
        Vec3::new(fmath::cos(a), fmath::sin(a), 0.0),
        Vec3::new(
            -fmath::sin(a) * fmath::cos(c),
            fmath::cos(a) * fmath::cos(c),
            fmath::sin(c),
        ),
        Vec3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, -2.0, 0.5),
    );
    // a zero row 1
    let zero_row = Affine::from_axes(
        Vec3::new(fmath::cos(a), fmath::sin(a), 0.0),
        Vec3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        o,
    );
    // short rows 0 and 1 at 45 degrees: parallel, so no inverse, however small
    let s = 0.9e-6;
    let short_parallel = Affine::from_axes(
        Vec3::new(s, 0.0, 0.0),
        Vec3::new(s, s, 0.0),
        Vec3::new(s, s, 0.0),
        o,
    );
    // a unit map with a NaN and an infinite translation
    let nan = Affine::translation(Vec3::new(f64::NAN, 0.0, 0.0));
    let inf = Affine::translation(Vec3::new(0.0, f64::INFINITY, 0.0));
    for kind in [Kind::Block, Kind::Cylinder] {
        let b = body(kind);
        let before = points(&b);
        for (name, map, want) in [
            ("rank two", rank_two, TransformError::MapSingular),
            ("zero row", zero_row, TransformError::MapSingular),
            (
                "parallel short rows",
                short_parallel,
                TransformError::MapSingular,
            ),
            ("nan", nan, TransformError::MapNotFinite),
            ("inf", inf, TransformError::MapNotFinite),
        ] {
            let mut d = b.edit();
            assert_eq!(d.transform(&map, &doc()), Err(want.clone()), "{name}");
            assert_eq!(want.kind(), ErrorKind::Refused, "{name}");
            let (same, changes) = d.finish(&doc()).unwrap();
            assert!(changes.is_empty(), "{name}: nothing written");
            assert_eq!(points(&same), before, "{name}");
        }
    }
}

/// The pin's `a_tiny_uniform_scale_refuses_a_solid_it_would_shrink_below_its_tolerances`: a
/// block shrunk to a half-millionth is not accepted as a body. The map itself is regular and
/// is applied (the draft is the caller's to refuse); `finish` refuses it, naming an edge
/// shorter than the resolution allows. The truth is the size: a 2 x 3 x 4 block scaled by
/// 5e-7 has edges of 1e-6 to 2e-6 mm, and `allowed` is above the longest.
#[test]
fn a_map_that_shrinks_a_body_below_the_resolution_is_not_finished() {
    let b = body(Kind::Block);
    let a = Affine::uniform_scaling(Point3::new(0.0, 0.0, 0.0), 5e-7).unwrap();
    let mut d = b.edit();
    d.transform(&a, &doc()).unwrap();
    let Err(u) = d.finish(&doc()) else {
        panic!("a shrunk body finished valid");
    };
    let FinishCause::Geometry(GeometryCause::EdgeTooShort {
        length, allowed, ..
    }) = u.cause
    else {
        panic!("refused as {:?}", u.cause);
    };
    assert!(
        length.mm() < allowed.mm(),
        "{} {}",
        length.mm(),
        allowed.mm()
    );
    // the same body scaled by a half is fine
    let mut d = b.edit();
    d.transform(
        &Affine::uniform_scaling(Point3::new(0.0, 0.0, 0.0), 0.5).unwrap(),
        &doc(),
    )
    .unwrap();
    assert!(d.finish(&doc()).is_ok());
}
