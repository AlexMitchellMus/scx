// Written for solidcorex. Apache-2.0.
//! `sweep_point_path` along one cubic Bezier span, judged against brep-bench's closed forms
//! (row `BB3`: spline/pipe-on-planar-cubic, pipe-on-twisted-cubic, square-on-planar-cubic).
//! Each path is a Pythagorean-hodograph cubic, so its length is a polynomial integral and the
//! swept solid's volume and area follow from Pappus and Weyl: a section that stays square to
//! the path, below its least radius of curvature, holds its area per unit length, and a disk's
//! rim its perimeter. The skin is the pin's sampled curve sweep (`Owed::PathSkin`); these hold
//! it to the truths at 1e-7, well inside the bench's 1e-6 grade.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{PathFrame, Shape};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_paths::{PathPiece, PathSeg, PointPath, SpaceBezier, sweep_point_path};
use scx_planar::{Region, Segment};

/// The swept body's volume and area, measured on its exact geometry.
fn measures(b: &Brep) -> (f64, f64) {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (m.volume, m.area)
}

/// The body passes the full check as one solid, with no finding (PF1532: the walls' nets
/// turn back where their rational corner rows reach past the path's radius of curvature,
/// and the check proves the walls themselves do not).
fn clean(b: &Brep) {
    let d = Document::default();
    let mut plain = scx_brep::op::PlainCx::new();
    let report = scx_check::check(b, &mut plain.cx(&d), scx_check::Scope::Import).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-7 * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

fn p3(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

/// `region` drawn square to the span at its start (its x axis up, world z), swept plainly
/// along the cubic of `ctrl`.
fn along_cubic(region: &Region, ctrl: [[f64; 3]; 4]) -> Brep {
    let span = SpaceBezier::cubic(ctrl.map(p3)).unwrap();
    let t = p3(ctrl[1]) - p3(ctrl[0]);
    let plane = Frame::new(p3(ctrl[0]), t, Vec3::Z).unwrap();
    let path = PointPath {
        pieces: vec![PathPiece::Segs(vec![PathSeg::Bezier(span)])],
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = sweep_point_path(
        region,
        &plane,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut cx,
        &mut Budget::unlimited(),
    )
    .unwrap();
    assert_eq!(
        made.faces.basis,
        Some(Basis::Sampled {
            owed: Owed::PathSkin
        })
    );
    made.body
}

fn disk(r: f64) -> Region {
    Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)],
        Vec::new(),
        Document::default().resolution(),
    )
    .unwrap()
}

#[test]
fn a_fat_pipe_round_a_planar_cubic_holds_its_area_per_length() {
    // r = 20 against a least radius of curvature 24; |c'(t)| = 12 (4 + (2t - 1)^2), L = 52.
    let b = along_cubic(
        &disk(20.0),
        [
            [0.0, 0.0, 0.0],
            [12.0, -16.0, 0.0],
            [32.0, -16.0, 0.0],
            [44.0, 0.0, 0.0],
        ],
    );
    let (v, a) = measures(&b);
    near(v, PI * 400.0 * 52.0, "volume");
    near(a, 2880.0 * PI, "area");
    clean(&b);
}

#[test]
fn a_pipe_along_a_twisted_cubic_holds_its_area_per_length() {
    // r = 8 against a least radius of curvature 10.28; |c'(t)| = 6 (10 (1-t)^2 + 2t (1-t) +
    // 9t^2), L = 40; torsion only slides the disk round in its own plane.
    let b = along_cubic(
        &disk(8.0),
        [
            [0.0, 0.0, 0.0],
            [12.0, 16.0, 0.0],
            [26.0, 8.0, 0.0],
            [24.0, 0.0, 16.0],
        ],
    );
    let (v, a) = measures(&b);
    near(v, 2560.0 * PI, "volume");
    near(a, 768.0 * PI, "area");
    clean(&b);
}

#[test]
fn a_square_bar_along_a_planar_cubic_keeps_its_sides_upright() {
    // A 20 x 20 square, two sides horizontal; |c'(t)| = 6 ((3 - 2t)^2 + (1 + t)^2), L = 40.
    // The upright sides are the path's offsets at +-10, of lengths L -+ 10 pi / 2.
    let h = 10.0;
    let c = [(-h, -h), (h, -h), (h, h), (-h, h)];
    let square = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    let region = Region::new(square, Vec::new(), Document::default().resolution()).unwrap();
    let b = along_cubic(
        &region,
        [
            [0.0, 0.0, 0.0],
            [16.0, 12.0, 0.0],
            [18.0, 26.0, 0.0],
            [12.0, 34.0, 0.0],
        ],
    );
    let (v, a) = measures(&b);
    near(v, 400.0 * 40.0, "volume");
    near(a, 4000.0, "area");
    clean(&b);
}
