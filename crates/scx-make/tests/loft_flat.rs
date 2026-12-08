// Written for solidcorex. Apache-2.0.
//! CO33: a loft of two sections of lines whose every wall is flat is the polyhedron it is,
//! with plane walls, and the Boolean of such lofts (the bbench `hollow-reducer`) builds,
//! judged against closed forms:
//!
//! - a frustum of a square pyramid, `V = h (A1 + A2 + sqrt(A1 A2)) / 3`;
//! - an oblique square prism (the top moved sideways), `V = A h`;
//! - the hollow reducer: the outer frustum (half widths 12 to 6 over 40) less the inner
//!   one (half width `10 - 0.15 y`, carried a unit past each end), the difference of the two
//!   frustums over `0 <= y <= 40`;
//! - a wall that is not flat (the top turned) or a square end keeps the skin's NURBS walls.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, LoftEnd, Section, loft};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

/// The plane `y = y` with its x axis along x.
fn level_y(y: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, y, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The square of half width `h` about `(cx, 0)`, turned `turn` radians.
fn square(h: f64, cx: f64, turn: f64) -> Vec<Segment> {
    let (s, c) = scx_num::fmath::sin_cos(turn);
    let p: Vec<Point2> = [[-h, -h], [h, -h], [h, h], [-h, h]]
        .iter()
        .map(|q| Point2::new(cx + c * q[0] - s * q[1], s * q[0] + c * q[1]))
        .collect();
    (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect()
}

fn lofted(a: Section, b: Section, how: &Loft) -> scx_make::Made<scx_make::loft::LoftFaces> {
    loft(&[a, b], how, &mut PlainCx::new().cx(&Document::default())).unwrap()
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn planes(body: &Brep) -> usize {
    body.faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .count()
}

fn valid(body: &Brep) {
    let zone = Tolerance {
        space: 1e-7,
        uv: 1e-9,
    };
    let bad = violations(&body.edit(), zone);
    assert!(bad.is_empty(), "{bad:?}");
}

/// `h (A1 + A2 + sqrt(A1 A2)) / 3` for squares of half widths `a` and `b`.
fn frustum(h: f64, a: f64, b: f64) -> f64 {
    h * 4.0 * (a * a + b * b + a * b) / 3.0
}

fn near(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} vs {want}");
}

#[test]
fn a_frustum_loft_has_plane_walls() {
    let m = lofted(
        Section::new(level_y(0.0), square(12.0, 0.0, 0.0)),
        Section::new(level_y(40.0), square(6.0, 0.0, 0.0)),
        &Loft::new(),
    );
    valid(&m.body);
    assert_eq!(m.body.faces().count(), 6);
    assert_eq!(planes(&m.body), 6);
    assert_eq!(m.faces.walls.len(), 4);
    assert!(m.faces.start.is_some() && m.faces.end.is_some());
    near(volume(&m.body), frustum(40.0, 12.0, 6.0), "frustum");
}

#[test]
fn an_oblique_prism_loft_has_plane_walls() {
    let m = lofted(
        Section::new(level_y(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level_y(8.0), square(5.0, 6.0, 0.0)),
        &Loft::new(),
    );
    valid(&m.body);
    assert_eq!(planes(&m.body), 6);
    near(volume(&m.body), 100.0 * 8.0, "oblique prism");
}

#[test]
fn a_turned_top_or_a_square_end_keeps_the_skin() {
    let turned = lofted(
        Section::new(level_y(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level_y(8.0), square(5.0, 0.0, 0.2)),
        &Loft::new(),
    );
    assert_eq!(planes(&turned.body), 2, "twisted walls are not flat");
    let square_end = lofted(
        Section::new(level_y(0.0), square(5.0, 0.0, 0.0)),
        Section::new(level_y(8.0), square(3.0, 0.0, 0.0)),
        &Loft::new().with_ends(
            LoftEnd::Square {
                weight: 1.0,
                order: 1,
            },
            LoftEnd::Free,
        ),
    );
    assert_eq!(planes(&square_end.body), 2, "a square end bends the walls");
}

/// The bbench case `hollow-reducer` (CO10d): refused `nurbs` before CO33.
#[test]
fn the_hollow_reducer_is_the_frustums_difference() {
    let outer = lofted(
        Section::new(level_y(0.0), square(12.0, 0.0, 0.0)),
        Section::new(level_y(40.0), square(6.0, 0.0, 0.0)),
        &Loft::new(),
    );
    let hole = lofted(
        Section::new(level_y(-1.0), square(10.15, 0.0, 0.0)),
        Section::new(level_y(41.0), square(3.85, 0.0, 0.0)),
        &Loft::new(),
    );
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let settings = Settings::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = boolean(&outer.body, &hole.body, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    valid(&got);
    assert_eq!(got.faces().count(), 10);
    assert_eq!(planes(&got), 10);
    near(
        volume(&got),
        frustum(40.0, 12.0, 6.0) - frustum(40.0, 10.0, 4.0),
        "hollow reducer",
    );
}
