// Written for solidcorex. Apache-2.0.
//! The sweep regression scenarios of the pin move to solidcore 3f041184c1 (research 80
//! `PM1-2c as built`), against closed forms. Both paths are closed rounded squares of lines
//! and quarter arcs, so a closed sweep has no caps and Pappus gives its volume: a profile of
//! area `A` whose centroid sits `c` towards the arcs' axes sweeps `A (L + 2 pi (R - c))`,
//! `L` the lines' length and `R` the arcs' radius.
//!
//! - #22727 (T-2272): a pentagon profile drawn as five lines or as ten, a run of collinear
//!   lines in a row; the box cut by either sweep is the same solid.
//! - #23069: a profile with holes swept round a closed path keeps its holes.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, PI, SQRT_2};
use scx_brep::op::PlainCx;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, block, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

const PLAIN: PathFrame = PathFrame::Shaped(Shape::PLAIN);

fn doc() -> Document {
    Document::default()
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn close(what: &str, got: f64, want: f64) {
    assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} vs {want}");
}

fn p3(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

fn polygon(p: &[[f64; 2]]) -> Vec<Segment> {
    p.iter()
        .zip(p.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect()
}

/// The area of polygon `p` and its centroid's first coordinate.
fn area_and_centroid_x(p: &[[f64; 2]]) -> (f64, f64) {
    let (mut a, mut cx) = (0.0, 0.0);
    for (q, r) in p.iter().zip(p.iter().cycle().skip(1)) {
        let cross = q[0] * r[1] - r[0] * q[1];
        a += cross;
        cx += (q[0] + r[0]) * cross;
    }
    (0.5 * a, cx / (3.0 * a))
}

/// A quarter arc of radius `r` about `(cx, cy)` from `(sx, sy)`, turning about `+z`.
fn quarter(c: [f64; 2], s: [f64; 2]) -> Piece {
    Piece::Arc {
        centre: p3(c[0], c[1]),
        axis: Vec3::new(0.0, 0.0, 1.0).normalized().unwrap(),
        start: p3(s[0], s[1]),
        angle: FRAC_PI_2,
    }
}

fn line(a: [f64; 2], b: [f64; 2]) -> Piece {
    Piece::Line {
        from: p3(a[0], a[1]),
        to: p3(b[0], b[1]),
    }
}

// ------------------------------------------------------------------- #22727

/// The foot profile in the frame at the path's start: `x` across the path (towards the arcs'
/// centres), `y` up. A pentagon, as its five sides or, `split`, as ten lines with the bottom
/// split three times and the two 45 degree chamfers split once and twice.
fn foot(split: bool) -> Vec<[f64; 2]> {
    let s = 0.25 * core::f64::consts::FRAC_1_SQRT_2;
    let c = 0.7 + 0.25 * (SQRT_2 - 1.0);
    let pts: Vec<[f64; 2]> = if split {
        vec![
            [-1.25, 0.0],
            [-0.25, 0.0],
            [2.6, 0.0],
            [2.15 + c, 0.0],
            [2.15 + c - s, s],
            [2.15, c],
            [2.15, c + 1.8],
            [-0.25 + s, c + 4.2 - s],
            [-0.25, c + 4.2],
            [-1.25, c + 5.2],
        ]
    } else {
        vec![
            [-1.25, 0.0],
            [2.15 + c, 0.0],
            [2.15, c],
            [2.15, c + 1.8],
            [-1.25, c + 5.2],
        ]
    };
    // across the path from x = -0.25
    pts.iter().map(|p| [p[0] + 0.25, p[1]]).collect()
}

/// The 42 mm square with corners of radius 4 about (3.75, 3.75) and the other three corners
/// of a 34 mm square from it, starting half way along its side `x = -0.25` and running down
/// that side first.
fn rounded_square() -> Path {
    let pieces = [
        line([-0.25, 21.0], [-0.25, 3.75]),
        quarter([3.75, 3.75], [-0.25, 3.75]),
        line([3.75, -0.25], [37.75, -0.25]),
        quarter([37.75, 3.75], [37.75, -0.25]),
        line([41.75, 3.75], [41.75, 37.75]),
        quarter([37.75, 37.75], [41.75, 37.75]),
        line([37.75, 41.75], [3.75, 41.75]),
        quarter([3.75, 37.75], [3.75, 41.75]),
        line([-0.25, 37.75], [-0.25, 21.0]),
    ];
    Path::new(&pieces, doc().resolution()).unwrap()
}

/// The foot swept round the rounded square: its frame at `(-0.25, 21, 0)` along `-y`, `x`
/// towards `+x` (the arcs' centres) and `y` up.
fn foot_tool(split: bool) -> Brep {
    let frame = Frame::new(
        Point3::new(-0.25, 21.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let region = Region::new(polygon(&foot(split)), vec![], doc().resolution()).unwrap();
    sweep(
        &region,
        &frame,
        &rounded_square(),
        &PLAIN,
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// #22727: a profile with a run of collinear lines sweeps the same solid as the profile
/// drawn plainly; Pappus gives the tool, and the box cut by either is the same solid.
#[test]
fn a_run_of_collinear_profile_lines_sweeps_and_cuts_as_one_line() {
    let (a, c) = area_and_centroid_x(&foot(false));
    let want = a * (4.0 * 34.0 + 2.0 * PI * (4.0 - c));
    let bin = block(
        &Frame::WORLD,
        [
            Length::from_mm(41.5),
            Length::from_mm(41.5),
            Length::from_mm(35.0),
        ],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body;
    let mut cut = vec![];
    for split in [false, true] {
        let tool = foot_tool(split);
        assert_eq!(class(&tool), Class::Solid, "split {split}");
        close(&format!("tool, split {split}"), vol(&tool), want);
        let body = with_cx(|cx| boolean(&bin, &tool, BooleanOp::Subtract, cx))
            .unwrap_or_else(|e| panic!("split {split}: {e:?}"))
            .body;
        assert_eq!(class(&body), Class::Solid, "split {split}");
        cut.push(vol(&body));
    }
    close("the cut, split against whole", cut[1], cut[0]);
}

// ------------------------------------------------------------------- #23069

/// A `w x h` rectangle about `(x, y)`.
fn rect(x: f64, y: f64, w: f64, h: f64) -> Vec<Segment> {
    let (a, b) = (0.5 * w, 0.5 * h);
    polygon(&[
        [x - a, y - b],
        [x + a, y - b],
        [x + a, y + b],
        [x - a, y + b],
    ])
}

fn disc(r: f64) -> Vec<Segment> {
    vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)]
}

/// The 60 x 40 rectangle with corners of radius 8, from `(0, -20)` along `+x`.
fn rounded_rectangle() -> Path {
    let pieces = [
        line([0.0, -20.0], [22.0, -20.0]),
        quarter([22.0, -12.0], [22.0, -20.0]),
        line([30.0, -12.0], [30.0, 12.0]),
        quarter([22.0, 12.0], [30.0, 12.0]),
        line([22.0, 20.0], [-22.0, 20.0]),
        quarter([-22.0, 12.0], [-22.0, 20.0]),
        line([-30.0, 12.0], [-30.0, -12.0]),
        quarter([-22.0, -12.0], [-30.0, -12.0]),
        line([-22.0, -20.0], [0.0, -20.0]),
    ];
    Path::new(&pieces, doc().resolution()).unwrap()
}

/// #23069: profiles with holes swept round a closed path keep their holes: each profile's
/// centroid is on the path, so the volume is its area (outer less holes) times the path's
/// length, `136 + 16 pi`.
#[test]
fn a_profile_with_holes_swept_round_a_closed_path_keeps_its_holes() {
    let frame = Frame::new(
        Point3::new(0.0, -20.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    let length = 136.0 + 16.0 * PI;
    let profiles = [
        (rect(0.0, 0.0, 4.0, 3.0), vec![], 12.0),
        (
            rect(0.0, 0.0, 4.0, 3.0),
            vec![rect(0.0, 0.0, 2.0, 1.0)],
            10.0,
        ),
        (
            rect(0.0, 0.0, 6.0, 3.0),
            vec![rect(-1.5, 0.0, 1.0, 1.0), rect(1.5, 0.0, 1.0, 1.0)],
            16.0,
        ),
        (disc(2.0), vec![disc(1.0)], 3.0 * PI),
    ];
    for (i, (outer, holes, area)) in profiles.into_iter().enumerate() {
        let region = Region::new(outer, holes, doc().resolution()).unwrap();
        let body = sweep(
            &region,
            &frame,
            &rounded_rectangle(),
            &PLAIN,
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap_or_else(|e| panic!("profile {i}: {e:?}"))
        .body;
        assert_eq!(class(&body), Class::Solid, "profile {i}");
        close(&format!("profile {i}"), vol(&body), area * length);
    }
}
