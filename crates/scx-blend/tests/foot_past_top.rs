// Written for solidcorex. Apache-2.0.
//! A concave round at the foot of a closed boss, larger than the boss is tall (the pin's
//! `fit_size::closed_wall_seam_fit`, #23758).
//!
//! A 40 x 40 x 5 plate with a cylinder boss of radius 5 and height 3 on its top; the boss's
//! foot rounded r. Up to r = 3 the round is the plain fillet: the ball's centre is
//! `(5 + r, r)` in the section (distance from the axis, height above the plate). Past it the
//! wall's rail at `5 + r` would lie above the boss's top: the pin refuses that
//! (`RailLeavesFace`), naming the boss's height as the fit. A ball of that size rests on the
//! plate and the boss's sharp top rim `Q = (5, 3)` instead (the edge roll, `on_edge`, row
//! PF1865): its centre is `(5 + sqrt(r^2 - (r - 3)^2), r)`, the round the torus its arc from
//! the foot on the plate to `Q` sweeps, the wall taken whole, 8 faces.
//!
//! **Departure from the pin (for review).** The pin's refusal past the height is its choice
//! not to roll a closed wall's foot round on the rim; the rolled round is one sound solid, at
//! the closed form below, so scx keeps it. (Before PF1865 scx cut the round continued past the
//! rim at the top's plane, leaving a ledge no ball touches: a wrong result, PF1884.)
//!
//! The volume is Pappus's: with `u` the depth below the ball's centre and `rc` its distance
//! from the axis, the round adds `pi \int ((rc - sqrt(r^2 - u^2))^2 - 5^2) du` over `u` from
//! `max(0, r - 3)` to `r`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const BOSS: f64 = 5.0;
const HEIGHT: f64 = 3.0;
const PLATE: f64 = 5.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn bossed_plate() -> (Brep, EdgeId) {
    let doc = Document::default();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let at = Frame::new(Point3::new(-20.0, -20.0, 0.0), up, x).unwrap();
    let plate = made::block(&at, [mm(40.0), mm(40.0), mm(PLATE)], &doc)
        .unwrap()
        .body;
    let axis = Frame::new(Point3::new(0.0, 0.0, PLATE), up, x).unwrap();
    let boss = made::cylinder(&axis, mm(BOSS), mm(HEIGHT), &doc)
        .unwrap()
        .body;
    let mut plain = PlainCx::new();
    let body = boolean(&plate, &boss, BooleanOp::Union, &mut plain.cx(&doc))
        .unwrap()
        .body;
    let foot: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            (p.z - PLATE).abs() < 1e-9 && ((p.x * p.x + p.y * p.y).sqrt() - BOSS).abs() < 1e-6
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(foot.len(), 1);
    (body, foot.into_iter().next().unwrap())
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The bossed plate with its foot rounded `r` (module docs).
fn closed_form(r: f64) -> f64 {
    // the plain fillet's centre, or past the height the ball on the plate and the rim
    let rc = if r > HEIGHT {
        BOSS + (r * r - (r - HEIGHT) * (r - HEIGHT)).sqrt()
    } else {
        BOSS + r
    };
    let (a, b) = ((r - HEIGHT).max(0.0), r);
    // the integral of sqrt(r^2 - u^2)
    let f = |u: f64| 0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * fmath::asin(u / r));
    let added = PI
        * ((rc * rc + r * r - BOSS * BOSS) * (b - a)
            - (b * b * b - a * a * a) / 3.0
            - 2.0 * rc * (f(b) - f(a)));
    40.0 * 40.0 * PLATE + PI * BOSS * BOSS * HEIGHT + added
}

fn rounded(r: f64) -> (f64, usize) {
    let (body, foot) = bossed_plate();
    let doc = Document::default();
    let ask = BlendAsk {
        edges: vec![foot],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let mut plain = PlainCx::new();
    let done = blend(&body, &[ask], &mut plain.cx(&doc)).unwrap().done.body;
    let report = scx_check::check(&done, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "r {r}: {report:?}");
    (vol(&done), done.faces().count())
}

#[test]
fn a_foot_round_up_to_the_boss_s_height_is_the_plain_fillet() {
    for (r, faces) in [(2.0, 9), (2.99, 9), (3.0, 8)] {
        let (v, n) = rounded(r);
        let want = closed_form(r);
        assert!((v - want).abs() <= 1e-9 * want, "r {r}: {v} vs {want}");
        assert_eq!(n, faces, "r {r}");
    }
}

/// PF1884: the closed forms are r 3.5: 8326.970455926832, r 4.0: 8346.90869079448 (the
/// old cut-at-the-top answers, 8330.933265102125 at r 3.5, were a ledge no ball touches).
#[test]
fn a_foot_round_past_the_boss_s_height_rolls_on_its_top_rim() {
    for r in [3.5, 4.0] {
        let (v, n) = rounded(r);
        let want = closed_form(r);
        assert!((v - want).abs() <= 1e-9 * want, "r {r}: {v} vs {want}");
        assert_eq!(n, 8, "r {r}");
    }
}
