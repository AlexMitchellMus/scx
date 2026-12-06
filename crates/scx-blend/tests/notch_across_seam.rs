// Written for solidcorex. Apache-2.0.
//! The pin's `a_notch_s_round_and_chamfer_end_across_the_cylinder_s_seam` (#21416, row
//! `PF1601`): a cylinder of radius 9.5 and height 30, its seam turned to a given angle, notched
//! at the top by a 20 x 8 x 6 box whose inside wall stands at `y = 5` (or its mirror at
//! `y = -5`). The notch's inside edge (`y = 5`, `z = 26`) rounded or chamfered 1 builds wherever
//! the seam lies: near `x > 0` the blend's end curve on the cylinder runs from the wall's rail,
//! at `atan(5 / 8.078) = 31.76` degrees, to the floor's, at `atan(6 / 7.365) = 39.17` degrees,
//! and a seam between them crosses it.
//!
//! The volume is the closed form: the cylinder, less the notch's circular segment
//! `R^2 acos(d / R) - d sqrt(R^2 - d^2)` (`d = 5`) over its 4 mm depth, plus the blend's section
//! at height and depth `(s, t)` from the edge times the cylinder's chord there,
//! `2 sqrt(R^2 - (d + s)^2)`; Simpson's rule on 2000 panels.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const BIG_R: f64 = 9.5;
const D: f64 = 5.0;
const R: f64 = 1.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

/// The pin's `seamed_notched_cylinder`: the cylinder's seam at `seam` radians about `z`, the
/// notch at `+y` (`sign > 0`) or `-y`.
fn seamed_notched_cylinder(seam: f64, sign: f64) -> Brep {
    let doc = Document::default();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(fmath::cos(seam), fmath::sin(seam), 0.0),
    )
    .unwrap();
    let cylinder = made::cylinder(&frame, mm(BIG_R), mm(30.0), &doc)
        .unwrap()
        .body;
    let y = if sign > 0.0 { 5.0 } else { -13.0 };
    let p = Point2::new;
    let corners = [p(-10.0, y), p(10.0, y), p(10.0, y + 8.0), p(-10.0, y + 8.0)];
    let segs = (0..4)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let notch = made::extrude(&region, &Frame::WORLD, Span::new(mm(26.0), mm(32.0)), &doc)
        .unwrap()
        .body;
    with_cx(|cx| boolean(&cylinder, &notch, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The edge through `at`.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - at).length() <= 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "one edge at {at:?}");
    found[0]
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

fn simpson(f: &dyn Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let n = 2000;
    let h = (b - a) / f64::from(n);
    let mut s = f(a) + f(b);
    for i in 1..n {
        s += f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    s * h / 3.0
}

/// The closed-form volumes `(round, chamfer)`.
fn wants() -> (f64, f64) {
    let chord = |y: f64| 2.0 * (BIG_R * BIG_R - y * y).sqrt();
    let notched = PI * BIG_R * BIG_R * 30.0
        - 4.0 * (BIG_R * BIG_R * fmath::acos(D / BIG_R) - D * (BIG_R * BIG_R - D * D).sqrt());
    let round = notched
        + simpson(
            &|a: f64| {
                chord(D + R - R * fmath::sin(a)) * (R - R * fmath::cos(a)) * R * fmath::cos(a)
            },
            0.0,
            PI / 2.0,
        );
    let chamfer = notched + simpson(&|y: f64| chord(y) * (D + R - y), D, D + R);
    (round, chamfer)
}

fn check(seam_degrees: f64, sign: f64, round: bool) -> Result<(), String> {
    let (want_round, want_chamfer) = wants();
    let case = format!("seam {seam_degrees} degrees, notch at {sign} y, round {round}");
    let at = if sign > 0.0 {
        seam_degrees
    } else {
        -seam_degrees
    };
    let b = seamed_notched_cylinder(at.to_radians(), sign);
    let edge = edge_at(&b, Point3::new(0.0, D * sign, 26.0));
    let (size, section, want) = if round {
        (Size::Radius(mm(R)), Section::Circle, want_round)
    } else {
        (
            Size::Chamfer(Chamfer::Equal(mm(R))),
            Section::Chord,
            want_chamfer,
        )
    };
    let asks = [BlendAsk {
        edges: vec![edge],
        size,
        section,
    }];
    let got = with_cx(|cx| blend(&b, &asks, cx))
        .map_err(|err| format!("{case}: {err:?}"))?
        .done
        .body;
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Import).unwrap().class);
    if class != Class::Solid {
        return Err(format!("{case}: {class:?}"));
    }
    with_cx(|cx| scx_check::contract(&got, cx, Contacts::Refused))
        .map_err(|e| format!("{case}: {e:?}"))?;
    let v = vol(&got);
    if (v - want).abs() > 1e-10 * want {
        return Err(format!("{case}: {v}, expected {want}"));
    }
    Ok(())
}

#[test]
fn the_closed_form_is_the_issue_s() {
    let (round, _) = wants();
    assert!(
        (round - 8_303.852_506_129).abs() <= 1e-12 * round,
        "{round}"
    );
}

/// The pin's seams, each at `+y` and `-y`, rounded and chamfered.
#[test]
fn a_notch_s_round_and_chamfer_end_across_the_cylinder_s_seam() {
    let mut failed = Vec::new();
    for seam in [35.13, 31.9, 32.5, 38.5, 39.0, 120.0, 200.0, 305.0] {
        for sign in [1.0, -1.0] {
            for round in [true, false] {
                if let Err(e) = check(seam, sign, round) {
                    failed.push(e);
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
