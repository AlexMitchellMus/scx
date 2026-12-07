// Written for solidcorex. Apache-2.0.
//! A boss standing on a shell's open face that crosses onto a round tangent to it (the pin's
//! #25732, `offset_executive/overhang.rs`; scx `crate::overhang`).
//!
//! A 40 diameter, 60 tall cylinder, its top edge rounded 4 (the round's tangent edge on the
//! top is the circle of radius 16), with a 4.8 diameter, 4.8 tall boss standing on the top at
//! x = `x`, shelled 2 inward open at the top. A boss whose side crosses the tangent circle
//! (x + 2.4 > 16) overhangs the round: the lump the cavity leaves above the opening would touch
//! the walls only along a curve, so the shell is refused by name, before anything is offset.
//! x = 17.5999 is stress corpus S9698's. A boss over the circle by 0.00001..0.01 is the same
//! shape with an underside of no width (the round falls away by at most 0.01^2 / 8, within the
//! resolution): its foot rests on the round along an edge on the top's plane, refused too. A
//! boss touching the circle at one point (x = 13.6) builds.
//!
//! **Truth** (the pin's test, hand-worked):
//! - the part: the cylinder, `pi 400 60`, less the round's corner swept about the axis,
//!   `2 pi (288 - 64 pi - 64/3)`, plus the boss, `pi 2.4^2 4.8`;
//! - less the main cavity, the cylinder of radius 18 from z = 2 to the open top, `pi 324 58`,
//!   less its inset round's corner, `2 pi (136 - 16 pi - 8/3)`;
//! - less the boss's cavity, the column of radius 0.4 from the open top to 2 under the boss's
//!   top, `pi 0.4^2 2.8`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size as AskSize, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, OffsetUnsupported, ShellWhy, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// Where the pin's `turned_cylinder` starts its circles, radians off +X.
const SEAM: f64 = 0.6131;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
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

fn rel(got: f64, want: f64) -> f64 {
    (got - want).abs() / want.abs()
}

fn turned(at: Point3, r: f64, h: f64) -> Brep {
    let x = Vec3::new(cos(SEAM), sin(SEAM), 0.0);
    let f = Frame::new(at, Vec3::Z, x).unwrap();
    with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx))
        .unwrap()
        .body
}

fn part(x: f64) -> Brep {
    let b = turned(Point3::new(0.0, 0.0, 0.0), 20.0, 60.0);
    let edges = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [interval.min(), interval.mid()]
                .iter()
                .all(|&t| (curve.point(t).z - 60.0).abs() < 1e-9),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges,
        size: AskSize::Radius(mm(4.0)),
        section: Section::Circle,
    };
    let b = with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body;
    let boss = turned(Point3::new(x, 0.0, 60.0), 2.4, 4.8);
    with_cx(|cx| boolean(&b, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body
}

fn top(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().z.abs() > 0.5 && (p.frame().origin().z - 60.0).abs() < 1e-9)
                && f.bounding_box().is_some_and(|b| b.min().x < -10.0)
        })
        .unwrap()
        .id()
}

/// The pin's `a_boss_standing_on_the_open_face_over_a_round_is_refused_by_name`.
#[test]
fn a_boss_standing_on_the_open_face_over_a_round_is_refused_by_name() {
    let whole =
        PI * 400.0 * 60.0 - 2.0 * PI * (288.0 - 64.0 * PI - 64.0 / 3.0) + PI * 2.4 * 2.4 * 4.8;
    let main = PI * 324.0 * 58.0 - 2.0 * PI * (136.0 - 16.0 * PI - 8.0 / 3.0);
    let column = PI * 0.4 * 0.4 * 2.8;
    let shelled = whole - main - column;
    let mut fails = Vec::new();
    for (x, builds) in [
        (13.0, true),
        (13.5999, true),
        (13.59999, true),
        (13.6, true),
        (13.60001, false),
        (13.6001, false),
        (13.61, false),
        (14.0, false),
        (15.0, false),
        (17.5999, false),
    ] {
        let b = part(x);
        let got = vol(&b);
        if rel(got, whole) >= 1e-9 {
            fails.push(format!("x {x}: part {got} vs {whole}"));
            continue;
        }
        let open = [top(&b)];
        let r = with_cx(|cx| shell(&b, &open, mm(-2.0), Join::Extend, cx));
        match (builds, r) {
            (true, Ok(done)) => {
                let got = vol(&done.body);
                if rel(got, shelled) >= 1e-9 {
                    fails.push(format!("x {x}: {got} vs {shelled}"));
                }
            }
            (
                false,
                Err(OffsetError::Unsupported(OffsetUnsupported::Shell(ShellWhy::OverhangsRound {
                    vertex,
                }))),
            ) => {
                // on the tangent circle, on the top's plane
                let p = b.vertex(vertex).unwrap().point();
                let radius = (p.x * p.x + p.y * p.y).sqrt();
                if (radius - 16.0).abs() >= 1e-6 || (p.z - 60.0).abs() >= 1e-6 {
                    fails.push(format!("x {x}: refused at {p:?}"));
                }
            }
            (_, r) => fails.push(format!("x {x}: {:?}", r.map(|d| vol(&d.body)))),
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}
