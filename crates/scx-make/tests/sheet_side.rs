// Written for solidcorex. Apache-2.0.
// After SolidCraft's kernel crate at the pin (303f928276): `surfaces.rs`
// `revolve_sheet_faces_follow_the_curves` and `loft_sheet_faces_follow_the_first_section`.
// Changes: ported to scx's makers; the samples are taken inside each wall, not on its edge.
//! The side of a sheet (KC-21): which way a sheet's faces face, which `scx_offset::thicken`
//! and the sheet blends read. SolidCraft faces an uncapped revolve and an uncapped loft along
//! the curve's direction crossed with the sketch plane's normal (out of a closed profile on
//! every wall). scx's makers give each wall the side its curve gives it as drawn (a clockwise
//! profile faces in) or as the loft runs (sections given last first, or clockwise, face in); these tests
//! hold [`face_by_profile`] to SolidCraft's side on both, and say where the makers differ.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_curve::{Circle, Curve, Line};
use scx_make::loft::loft_sheet;
use scx_make::{PatchSide, Turn, face_by_profile, revolve_open, turned_about_y};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Segment};

/// The unit normal of the one face of `body` through `p`.
fn normal(body: &Brep, p: Point3) -> Vec3 {
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    let at = scx_bodyq::faces_at(body, p, &mut budget, &stop).unwrap();
    assert_eq!(at.len(), 1, "one face through {p:?}: {at:?}");
    scx_bodyq::face_normal_at(body, at[0].1, p, &mut budget, &stop)
        .unwrap()
        .unwrap()
}

fn near(a: Vec3, b: Vec3, what: &str) {
    assert!((a - b).length() < 1e-6, "{what}: {a:?} vs {b:?}");
}

fn chain(points: &[(f64, f64)], closed: bool) -> Polycurve {
    let n = points.len();
    let ends = if closed { n } else { n - 1 };
    let segs = (0..ends)
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % n]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    Polycurve::new(segs, Document::default().resolution()).unwrap()
}

/// `p` turned by `a` about the y axis, right-handed.
fn about_y(p: Vec3, a: f64) -> Vec3 {
    let (s, c) = scx_num::fmath::sin_cos(a);
    Vec3::new(p.x * c + p.z * s, p.y, -p.x * s + p.z * c)
}

/// A square profile revolved uncapped faces out of the square on every wall, whichever way
/// round the square runs and whichever way the turn goes; a single line faces along its
/// direction crossed with the sketch normal.
#[test]
fn an_open_revolve_faces_the_side_its_curves_give() {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let doc = Document::default();
    let walls = [
        (Vec3::new(2.0, 0.5, 0.0), Vec3::new(-1.0, 0.0, 0.0)),
        (Vec3::new(3.0, 0.5, 0.0), Vec3::new(1.0, 0.0, 0.0)),
        (Vec3::new(2.5, 0.0, 0.0), Vec3::new(0.0, -1.0, 0.0)),
        (Vec3::new(2.5, 1.0, 0.0), Vec3::new(0.0, 1.0, 0.0)),
    ];
    let ccw = chain(&[(2.0, 0.0), (3.0, 0.0), (3.0, 1.0), (2.0, 1.0)], true);
    let cw = chain(&[(2.0, 0.0), (2.0, 1.0), (3.0, 1.0), (3.0, 0.0)], true);
    for (name, sq) in [("ccw", &ccw), ("cw", &cw)] {
        for (from, to) in [(0.0, FRAC_PI_2), (-FRAC_PI_4, FRAC_PI_4), (-FRAC_PI_2, 0.0)] {
            let mut plain = PlainCx::new();
            let cx = &mut plain.cx(&doc);
            let m = revolve_open(sq, &[], &frame, Turn::Partial { from, to }, cx).unwrap();
            let start = turned_about_y(&frame, from).unwrap();
            let faced = face_by_profile(&m.body, &start, sq, cx).unwrap();
            let mid = 0.5 * (from + to);
            let mut differ = 0;
            for (p, out) in walls {
                let at = Point3::ORIGIN + about_y(p, mid);
                let want = about_y(out, mid);
                near(
                    normal(&faced, at),
                    want,
                    &format!("{name} {from} {to} {p:?}"),
                );
                if normal(&m.body, at).dot(want) < 0.0 {
                    differ += 1;
                }
            }
            // the maker follows the profile as drawn: a clockwise one faces in on every wall
            assert_eq!(
                differ,
                if name == "cw" { 4 } else { 0 },
                "{name} {from} {to}"
            );
        }
    }
    // one line up at radius 2: d = +y, d x z = +x; run down, -x
    for (line, out) in [
        (
            chain(&[(2.0, 0.0), (2.0, 1.0)], false),
            Vec3::new(1.0, 0.0, 0.0),
        ),
        (
            chain(&[(2.0, 1.0), (2.0, 0.0)], false),
            Vec3::new(-1.0, 0.0, 0.0),
        ),
    ] {
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let m = revolve_open(
            &line,
            &[],
            &frame,
            Turn::Partial {
                from: 0.0,
                to: FRAC_PI_2,
            },
            cx,
        )
        .unwrap();
        let faced = face_by_profile(&m.body, &frame, &line, cx).unwrap();
        let at = Point3::ORIGIN + about_y(Vec3::new(2.0, 0.5, 0.0), FRAC_PI_4);
        near(normal(&faced, at), about_y(out, FRAC_PI_4), "line");
    }
}

fn circle(r: f64, z: f64, sense: Sense) -> Vec<PatchSide> {
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let c = Circle::new(frame, Length::from_mm(r), sense).unwrap();
    vec![PatchSide::new(
        Curve::Circle(c),
        Extent1d::new(0.0, TAU).unwrap(),
    )]
}

fn line(a: [f64; 3], b: [f64; 3]) -> Vec<PatchSide> {
    let (a, b) = (Point3::from_array(a), Point3::from_array(b));
    let c = Line::new(a, b - a).unwrap();
    vec![PatchSide::new(
        Curve::Line(c),
        Extent1d::new(0.0, 1.0).unwrap(),
    )]
}

/// A cone lofted between two circles faces out, in either order and either sense; a strip
/// between two lines faces along the first line's direction crossed with +z.
#[test]
fn an_open_loft_faces_the_side_its_first_section_gives() {
    let doc = Document::default();
    let free = [scx_make::loft::Leave::default(); 2];
    let p = Point3::new(0.0, 7.6923, 11.5385);
    let on_cone = Point3::new(0.0, 10.0 - 4.0 * p.z / 20.0, p.z);
    let out = Vec3::new(0.0, 5.0, 1.0) * (1.0 / 26f64.sqrt());
    let ring = |r: f64, sense: Sense| {
        Polycurve::new(
            vec![Segment::circle(Point2::new(0.0, 0.0), r, sense)],
            doc.resolution(),
        )
        .unwrap()
    };
    for (name, a, b, first, maker_out) in [
        (
            "up",
            circle(10.0, 0.0, Sense::Forward),
            circle(6.0, 20.0, Sense::Forward),
            (0.0, ring(10.0, Sense::Forward)),
            true,
        ),
        (
            "down",
            circle(6.0, 20.0, Sense::Forward),
            circle(10.0, 0.0, Sense::Forward),
            (20.0, ring(6.0, Sense::Forward)),
            false,
        ),
        (
            "back",
            circle(10.0, 0.0, Sense::Reversed),
            circle(6.0, 20.0, Sense::Reversed),
            (0.0, ring(10.0, Sense::Reversed)),
            false,
        ),
    ] {
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let m = loft_sheet(&[a, b], 1, free, cx).unwrap();
        let frame = Frame::new(Point3::new(0.0, 0.0, first.0), Vec3::Z, Vec3::X).unwrap();
        let faced = face_by_profile(&m.body, &frame, &first.1, cx).unwrap();
        let n = normal(&faced, on_cone);
        assert!(n.dot(out) > 0.999, "{name}: {n:?}");
        // the maker faces the way the sections run: given last first, or clockwise, they face in
        assert_eq!(normal(&m.body, on_cone).dot(out) > 0.0, maker_out, "{name}");
    }
    let xy = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    for (a, b, side) in [(0.0, 10.0, -1.0), (10.0, 0.0, 1.0)] {
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let first = line([a, 0.0, 0.0], [b, 0.0, 0.0]);
        let m = loft_sheet(&[first, line([a, 0.0, 5.0], [b, 0.0, 5.0])], 1, free, cx).unwrap();
        let drawn = chain(&[(a, 0.0), (b, 0.0)], false);
        let faced = face_by_profile(&m.body, &xy, &drawn, cx).unwrap();
        let n = normal(&faced, Point3::new(5.0, 0.0, 2.5));
        assert!((n.y - side).abs() < 1e-9, "{side}: {n:?}");
    }
}
