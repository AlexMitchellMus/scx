// Written for solidcorex. Apache-2.0.
//! Truth tests for the plane-to-plane sketch projection core (research 86 IN3; the pin's
//! `curve::conic_projection` tests): a circle in a plane tilted by `a` projects to the
//! ellipse of semi-axes `r` and `r cos a`; parallel, edge-on and flipped planes are told
//! apart; points map through world space; linear images coalesce to their whole extent; a
//! circle's samples give its plane, and non-circles none.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods,
    clippy::assign_op_pattern
)]

use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{
    SketchImage, SketchProjectionError, circle_plane, coalesce_linear, line_or_point,
    plane_relation, project_ellipse, project_points,
};

fn xy(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The plane through `o` tilted by `a` about x.
fn tilted(o: Point3, a: f64) -> Frame {
    Frame::new(
        o,
        Vec3::new(0.0, -a.sin(), a.cos()),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

#[test]
fn a_tilted_circle_projects_to_the_cosine_ellipse() {
    let a = 50f64.to_radians();
    let src = tilted(Point3::new(3.0, 4.0, 5.0), a);
    let img = project_ellipse(&src, [2.0, 2.0], &xy(0.0), 1e6)
        .unwrap()
        .unwrap();
    let SketchImage::Ellipse {
        centre,
        major,
        minor,
    } = img
    else {
        panic!()
    };
    assert_eq!(centre, Point2::new(3.0, 4.0));
    // Major along x (length 2), minor 2 cos a.
    assert!(((major - centre).length() - 2.0).abs() <= 1e-14);
    assert!((major.y - centre.y).abs() <= 1e-14);
    assert!((minor - 2.0 * a.cos()).abs() <= 1e-14);
    // An ellipse of semi-axes 3 (x) and 1 (y) seen square keeps them; a narrow image is no
    // ellipse; too large is refused.
    let img = project_ellipse(&xy(1.0), [1.0, 3.0], &xy(0.0), 1e6)
        .unwrap()
        .unwrap();
    let SketchImage::Ellipse { major, minor, .. } = img else {
        panic!()
    };
    assert!(
        (major.y.abs() - 3.0).abs() <= 1e-14
            && major.x.abs() <= 1e-14
            && (minor - 1.0).abs() <= 1e-15
    );
    let edge = tilted(Point3::ORIGIN, std::f64::consts::FRAC_PI_2);
    assert_eq!(project_ellipse(&edge, [2.0, 2.0], &xy(0.0), 1e6), Ok(None));
    assert_eq!(project_ellipse(&src, [0.0, 2.0], &xy(0.0), 1e6), Ok(None));
    assert_eq!(
        project_ellipse(&src, [2.0, 2.0], &xy(0.0), 4.0),
        Err(SketchProjectionError::OutOfRange)
    );
    assert_eq!(
        project_ellipse(&src, [2.0, 2.0], &xy(0.0), f64::NAN),
        Err(SketchProjectionError::OutOfRange)
    );
}

#[test]
fn plane_relations_and_point_maps() {
    let r = plane_relation(&xy(0.0), &xy(9.0));
    assert!(r.parallel && !r.edge_on && !r.flip);
    let down = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let r = plane_relation(&xy(0.0), &down);
    assert!(r.parallel && r.flip);
    let r = plane_relation(
        &tilted(Point3::ORIGIN, std::f64::consts::FRAC_PI_2),
        &xy(0.0),
    );
    assert!(!r.parallel && r.edge_on);
    // (1, 2) on the plane tilted 60 degrees is (1, 2 cos 60, 2 sin 60) in the world.
    let a = 60f64.to_radians();
    let p = project_points(
        &tilted(Point3::new(0.0, 0.0, 7.0), a),
        &xy(0.0),
        &[Point2::new(1.0, 2.0)],
    );
    assert!((p[0] - Point2::new(1.0, 2.0 * a.cos())).length() <= 1e-15);
}

#[test]
fn linear_images_coalesce_to_their_extent() {
    let p = |x: f64, y: f64| Point2::new(x, y);
    assert_eq!(
        line_or_point(p(1.0, 1.0), p(1.0, 1.0 + 5e-8)),
        SketchImage::Point(p(1.0, 1.0))
    );
    assert_eq!(
        line_or_point(p(0.0, 0.0), p(2.0, 0.0)),
        SketchImage::Line(p(0.0, 0.0), p(2.0, 0.0))
    );
    // A retracing line and a point on it: the whole extent.
    let got = coalesce_linear(vec![
        SketchImage::Line(p(1.0, 1.0), p(3.0, 3.0)),
        SketchImage::Line(p(3.0, 3.0), p(0.0, 0.0)),
        SketchImage::Point(p(2.0, 2.0)),
    ]);
    assert_eq!(got.len(), 1);
    let SketchImage::Line(a, b) = got[0] else {
        panic!()
    };
    assert!((a - p(0.0, 0.0)).length() <= 1e-15 && (b - p(3.0, 3.0)).length() <= 1e-15);
    // Off one line: unchanged. All one point: the point.
    let off = vec![
        SketchImage::Line(p(0.0, 0.0), p(1.0, 0.0)),
        SketchImage::Point(p(0.5, 0.1)),
    ];
    assert_eq!(coalesce_linear(off.clone()), off);
    let same = vec![
        SketchImage::Point(p(4.0, 4.0)),
        SketchImage::Point(p(4.0, 4.0)),
    ];
    assert_eq!(coalesce_linear(same), vec![SketchImage::Point(p(4.0, 4.0))]);
}

#[test]
fn circle_samples_give_its_plane() {
    let a = 35f64.to_radians();
    let f = tilted(Point3::new(1.0, -2.0, 3.0), a);
    let on = |t: f64| {
        f.origin() + Vec3::from(f.x()) * (4.0 * t.cos()) + Vec3::from(f.y()) * (4.0 * t.sin())
    };
    // An open arc and a closed run.
    for (n, turn) in [(9usize, 2.0), (13, std::f64::consts::TAU)] {
        let s: Vec<Point3> = (0..n)
            .map(|k| on(turn * k as f64 / (n - 1) as f64))
            .collect();
        let g = circle_plane(&s).unwrap();
        assert!((g.origin() - f.origin()).length() <= 1e-13, "{n}");
        assert!(Vec3::from(g.z()).cross(f.z().into()).length() <= 1e-13);
        assert!((Vec3::from(g.x()) - Vec3::from(f.x())).length() <= 1e-13);
    }
    // Not a circle; too few; collinear.
    let mut s: Vec<Point3> = (0..9).map(|k| on(0.2 * k as f64)).collect();
    s[4] = s[4] + Vec3::new(0.0, 0.0, 1e-3);
    assert_eq!(circle_plane(&s), None);
    assert_eq!(circle_plane(&s[..3]), None);
    let line: Vec<Point3> = (0..5).map(|k| Point3::new(k as f64, 0.0, 0.0)).collect();
    assert_eq!(circle_plane(&line), None);
}
