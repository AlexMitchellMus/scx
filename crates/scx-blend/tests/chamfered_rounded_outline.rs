// Written for solidcorex. Apache-2.0.
//! A round along the foot of a chamfer that runs round a block with rounded upright corners
//! (the pin's `a_round_along_a_chamfered_rounded_outline_builds`, solidcore-ops tests/blend.rs).
//! Each rail end of the round sits on a seam between a flat wall and a corner's quarter-turn
//! cylinder (or between their chamfers' plane and cone). The pin solves those rail ends on an
//! offset continued as itself and narrows the solve to the offset's closed turn
//! (`fillet_standard_solver::p2::within_closed_turn`, not upstream, #13538 there) so the end
//! is not found by another turn's parameters. scx's station solves the rolling-ball system on
//! the faces' own surfaces, with no extension to leave, so this case needs no such narrowing:
//! the test is the proof.
//!
//! **Truth.** Every face is one profile in the (inset `d` from the wall, `z`) plane swept round
//! the outline, whose section at inset `d` is the 60 x 90 rectangle with corners R `7 - d`, of
//! area `A(d) = (60 - 2d)(90 - 2d) - (4 - pi)(7 - d)^2`. The profile is the wall `d = 0` up to
//! the round's centre height `zc = T - 5 sqrt 2`, the R 5 arc `d = 5 - 5 cos t`,
//! `z = zc + 5 sin t` for `t` in `[0, pi/4]`, and the chamfer `d = z - (T - 5)` from
//! `d = 5 - 5/sqrt 2` up to the top.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)] // test

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const W: f64 = 60.0;
const H: f64 = 90.0;
const R: f64 = 7.0;
const T: f64 = 15.8;
const S: f64 = 5.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The 60 x 90 rectangle with its corners rounded R 7, extruded `T` up.
fn block() -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let arc = |c: [f64; 2], a0: f64| {
        let at = |a: f64| p(c[0] + R * fmath::cos(a), c[1] + R * fmath::sin(a));
        Segment::arc(p(c[0], c[1]), at(a0), at(a0 + FRAC_PI_2), Sense::Forward)
    };
    let segs = vec![
        Segment::line(p(R, 0.0), p(W - R, 0.0)),
        arc([W - R, R], -FRAC_PI_2),
        Segment::line(p(W, R), p(W, H - R)),
        arc([W - R, H - R], 0.0),
        Segment::line(p(W - R, H), p(R, H)),
        arc([R, H - R], FRAC_PI_2),
        Segment::line(p(0.0, H - R), p(0.0, R)),
        arc([R, R], PI),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(T));
    let mut cx = PlainCx::new();
    scx_make::extrude(&region, &Frame::WORLD, span, &mut cx.cx(&doc))
        .unwrap()
        .body
}

/// The edges lying wholly at height `z`.
fn ring(b: &Brep, z: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=8).all(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 8.0;
                (curve.point(t).z - z).abs() < 1e-9
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn blended(b: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Brep {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The closed form of the module doc.
fn truth() -> f64 {
    let (a0, a1, a2) = (
        W * H - (4.0 - PI) * R * R,
        -2.0 * (W + H) + 2.0 * (4.0 - PI) * R,
        PI,
    );
    let antiderivative = |d: f64| a0 * d + a1 * d * d / 2.0 + a2 * d * d * d / 3.0;
    let s = 2.0_f64.sqrt();
    let zc = T - S * s;
    // the arc: int A(5 - 5 cos t) 5 cos t dt over [0, pi/4], from int cos = sqrt 2 / 2,
    // int cos^2 = pi/8 + 1/4 and int cos^3 = 5 sqrt 2 / 12
    let arc = S * (a0 + S * a1 + S * S * a2) * s / 2.0
        - S * S * (a1 + 2.0 * S * a2) * (PI / 8.0 + 0.25)
        + S * S * S * a2 * 5.0 * s / 12.0;
    a0 * zc + arc + antiderivative(S) - antiderivative(S - S / s)
}

#[test]
fn a_round_along_a_chamfered_rounded_outline_builds() {
    let b = block();
    let top = ring(&b, T);
    assert_eq!(top.len(), 8, "{top:?}");
    let chamfered = blended(
        &b,
        top,
        Size::Chamfer(Chamfer::Equal(mm(S))),
        Section::Chord,
    );
    let foot = ring(&chamfered, T - S);
    assert_eq!(foot.len(), 8, "{foot:?}");
    let got = blended(&chamfered, foot, Size::Radius(mm(S)), Section::Circle);
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
    let (v, want) = (vol(&got), truth());
    assert!(
        ((v - want) / want).abs() < 1e-9,
        "{v} vs the closed form {want}"
    );
}
