// Written for solidcorex. Apache-2.0.
//! The rim of a hole in the face of a round that is a spindle band (row `PF11229`, issue #2121), and
//! a post's foot on it, chamfered (row `PF11237`, issue #2188).
//!
//! A drum (radius 10, `z` 2 to 22) with a conical pocket from below, its ceiling a disc of radius
//! 2.5 at `z = 15`, has the ceiling's edge rounded 4: the ball circles the axis at
//! `m = 4.5 - 2 sqrt 5 = 0.0279`, less than its radius, so the round is a band of a spindle
//! torus. A hole of radius 1.5 on the axis, 20 deep, opens in that band. The hole's own seam parts
//! the rim in two beside the band's: two arcs, either of which stands for the whole rim.
//!
//! Every volume is closed form. The meridian section turned about the axis holds
//! `pi` times the integral of `rho^2 dz` round it (Pappus), and the pieces are lines and circles.

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{cone, cylinder};

/// The first round's radius, the hole's, and the height of the first ball's centre.
const F: f64 = 4.0;
const HOLE: f64 = 1.5;
const UP: f64 = 11.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The body's own axes at height `z`, turned `turn` degrees about its axis.
fn at(place: &Frame, z: f64, turn: f64) -> Frame {
    let (s, c) = fmath::sin_cos(turn.to_radians());
    Frame::new(
        place.to_world(Point3::new(0.0, 0.0, z)),
        place.dir_to_world(Vec3::Z),
        place.dir_to_world(Vec3::new(c, s, 0.0)),
    )
    .unwrap()
}

fn join(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(Proofs::Prove, |cx| boolean(a, b, op, cx).unwrap().body)
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    join(a, b, BooleanOp::Subtract)
}

/// The edge that passes `p`.
fn edge_through(b: &Brep, p: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for i in 0..=720 {
            let t = interval.min() + interval.length() * f64::from(i) / 720.0;
            let d = (curve.point(t) - p).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 2e-2, "{best:?}");
    best.1.unwrap()
}

/// The drum with its ceiling's edge rounded.
fn drum(place: &Frame) -> Brep {
    drum_of(place, F)
}

/// [`drum`] with the ceiling's edge rounded `f`.
fn drum_of(place: &Frame, f: f64) -> Brep {
    let doc = Document::default();
    let solid = cylinder(&at(place, 2.0, 0.0), mm(10.0), mm(20.0), &doc);
    let pocket = cone(&at(place, 0.0, 0.0), [mm(10.0), mm(2.5)], mm(15.0), &doc);
    let b = cut(&solid.unwrap().body, &pocket.unwrap().body);
    let e = edge_through(&b, place.to_world(Point3::new(0.0, 2.5, 15.0)));
    rounded(&b, vec![e], f, Proofs::Prove)
}

/// `b` with the hole, its seam `turn` degrees round.
fn holed(b: &Brep, place: &Frame, turn: f64) -> Brep {
    let doc = Document::default();
    let hole = cylinder(&at(place, 0.0, turn), mm(HOLE), mm(20.0), &doc);
    cut(b, &hole.unwrap().body)
}

/// `b` with a post of the hole's radius hanging from the ceiling to `z = 10`.
fn posted(b: &Brep, place: &Frame) -> Brep {
    posted_of(b, place, HOLE, 0.0)
}

/// [`posted`] with a post of `radius`, its seam `turn` degrees round.
fn posted_of(b: &Brep, place: &Frame, radius: f64, turn: f64) -> Brep {
    let doc = Document::default();
    let post = cylinder(&at(place, 10.0, turn), mm(radius), mm(10.0), &doc);
    join(b, &post.unwrap().body, BooleanOp::Union)
}

/// The rounds `r` on `edges`: one sound solid.
fn rounded(b: &Brep, edges: Vec<EdgeId>, r: f64, proofs: Proofs) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blended(b, ask, &format!("r {r} {proofs:?}"), proofs)
}

/// The chamfer `d` on `edge`: one sound solid.
fn chamfered(b: &Brep, edge: EdgeId, d: f64, proofs: Proofs) -> Brep {
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    blended(b, ask, &format!("chamfer {d} {proofs:?}"), proofs)
}

fn blended(b: &Brep, ask: BlendAsk, what: &str, proofs: Proofs) -> Brep {
    let got = with_cx(proofs, |cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
        .done
        .body;
    let class = with_cx(Proofs::Prove, |cx| {
        scx_check::check(&got, cx, Scope::Import).unwrap().class
    });
    assert_eq!(class, Class::Solid, "{what}");
    got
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

/// `pi` times the integral of `rho^2 dz` along the circle of radius `r` about `(m, _)`, from the
/// angle `a` to `b` (from the way out of the axis, up).
fn arc(m: f64, r: f64, a: f64, b: f64) -> f64 {
    let whole = |t: f64| {
        let (s, c) = fmath::sin_cos(t);
        m * m * s + m * r * (t + s * c) + r * r * (s - s * s * s / 3.0)
    };
    PI * r * (whole(b) - whole(a))
}

/// The same along the straight line from `(p, y)` to `(q, z)`.
fn line([p, y]: [f64; 2], [q, z]: [f64; 2]) -> f64 {
    PI * (z - y) * (p * p + p * q + q * q) / 3.0
}

/// The distance of the first ball's centre from the axis.
fn m() -> f64 {
    4.5 - 2.0 * 5.0_f64.sqrt()
}

/// The angle on the band from straight up to the hole's rim, and the rim's height.
fn rim() -> (f64, f64) {
    let t = fmath::asin((HOLE - m()) / F);
    (t, UP + F * fmath::cos(t))
}

/// The drum with its hole, unrounded.
fn before() -> f64 {
    let (m, (t, z)) = (m(), rim());
    // the pocket outside the hole's radius, from below: the cone, the band to the rim, the hole's
    // wall up to its floor at 20
    let (sn, cs) = (1.0 / 5.0_f64.sqrt(), 2.0 / 5.0_f64.sqrt());
    let touch = [m + F * cs, UP + F * sn];
    let wall = fmath::atan2(sn, cs);
    2000.0 * PI
        - line([9.0, 2.0], touch)
        - arc(m, F, wall, FRAC_PI_2 - t)
        - line([HOLE, z], [HOLE, 20.0])
}

/// What a round `r` of the rim takes off: between the hole's wall, the ball and the band.
fn taken(r: f64) -> f64 {
    let (m, (t, z)) = (m(), rim());
    let c = HOLE + r;
    let h = UP + ((F + r) * (F + r) - (c - m) * (c - m)).sqrt();
    // the foot on the band lies on the line of the two balls' centres
    let foot = fmath::atan2(c - m, h - UP);
    let ball = arc(c, r, PI, 1.5 * PI - foot);
    -(line([HOLE, z], [HOLE, h]) + ball + arc(m, F, FRAC_PI_2 - foot, FRAC_PI_2 - t))
}

fn holds(b: &Brep, want: f64, by: f64, what: &str) {
    let got = vol(b);
    assert!((got - want).abs() < by, "{what}: {got}, not {want}");
}

/// The reporter's and the pin's figure for a round of 1 is 4766.48446, by hand and by the pin's
/// own integral.
#[test]
fn the_closed_forms_are_the_known_volumes() {
    assert!((before() - 4_767.117_046).abs() < 1e-5, "{}", before());
    let one = before() - taken(1.0);
    assert!((one - 4_766.484_456).abs() < 1e-5, "{one}");
}

/// Each arc of the rim picked alone, and both in either order, is the whole rim wherever the
/// hole's seam stands. The rail past the band's own seam stayed on the next turn of its net: the
/// face was refused as open by a turn, or written a turn outside its surface with no volume.
fn each_pick(place: &Frame, turn: f64, sizes: &[f64], by: f64) {
    let b = holed(&drum(place), place, turn);
    let (_, z) = rim();
    let on = |deg: f64| {
        let (s, c) = fmath::sin_cos(deg.to_radians());
        edge_through(&b, place.to_world(Point3::new(HOLE * c, HOLE * s, z)))
    };
    let (one, other) = (on(0.5 * turn), on(0.5 * turn + 180.0));
    assert_ne!(one, other);
    for &r in sizes {
        for picks in [vec![one], vec![other], vec![one, other], vec![other, one]] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("seam {turn}, {picks:?}, r {r}, {proofs:?}");
                let got = rounded(&b, picks.clone(), r, proofs);
                holds(&got, before() - taken(r), by, &what);
            }
        }
    }
}

#[test]
fn either_arc_of_the_rim_is_the_whole_rim() {
    each_pick(&Frame::WORLD, 35.13, &[0.01, 1.0, 2.0], 2e-5);
}

#[test]
fn either_arc_is_the_whole_rim_with_the_holes_seam_opposite() {
    each_pick(&Frame::WORLD, 180.0, &[0.01, 1.0, 2.0], 2e-5);
}

#[test]
fn either_arc_is_the_whole_rim_with_the_holes_seam_three_quarters_round() {
    each_pick(&Frame::WORLD, 270.0, &[0.01, 1.0, 2.0], 2e-5);
}

#[test]
fn either_arc_is_the_whole_rim_turned_and_far_out() {
    let z = Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0);
    let turned = Frame::new(Point3::new(3.0, -7.0, 5.0), z, Vec3::X).unwrap();
    each_pick(&turned, 35.13, &[1.0], 2e-5);
    let far = Frame::new(Point3::new(2e3, -3e3, 1e3), z, Vec3::X).unwrap();
    each_pick(&far, 270.0, &[1.0], 2e-4);
}

/// The drum with its post, less the pocket, and with the foot chamfered `d`: each foot of the chamfer
/// is `d` along its own face from the edge, along the band's arc and down the post.
fn chamfer_volume(d: f64) -> f64 {
    let (m, (t, z)) = (m(), rim());
    let far = t + d / F;
    let (s, c) = fmath::sin_cos(far);
    let added = arc(m, F, FRAC_PI_2 - far, FRAC_PI_2 - t)
        + line([HOLE, z], [HOLE, z - d])
        + line([HOLE, z - d], [m + F * s, UP + F * c]);
    // the hole is 20 deep: its volume above the rim put back, and the post under it
    before() + PI * HOLE * HOLE * (20.0 - 10.0) + added.abs()
}

/// The reporter's figures, each by an integral of theirs and of ours.
#[test]
fn the_chamfers_closed_forms_are_the_known_volumes() {
    for (d, want) in [
        (0.5, 4_839.003_693),
        (1.0, 4_842.977_573),
        (2.0, 4_860.701_106),
        (2.9, 4_887.933_633),
    ] {
        let got = chamfer_volume(d);
        assert!((got - want).abs() < 1e-6, "{d}: {got}");
    }
}

/// The chamfer at the post's foot is a cone in closed form, up to the size its foot runs out on the
/// band (2.921): marched, a size of 2 cost seconds.
fn each_chamfer(place: &Frame, sizes: &[f64], by: f64) {
    let b = posted(&drum(place), place);
    let (_, z) = rim();
    let foot = edge_through(&b, place.to_world(Point3::new(-HOLE, 0.0, z)));
    for &d in sizes {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = chamfered(&b, foot, d, proofs);
            holds(&got, chamfer_volume(d), by, &format!("{d}, {proofs:?}"));
            let cones = got
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Cone(_)))
                .count();
            assert_eq!(cones, 2, "{d}, {proofs:?}: the pocket's and the chamfer's");
        }
    }
}

#[test]
fn a_chamfer_at_a_posts_foot_on_the_band_is_its_closed_form() {
    each_chamfer(&Frame::WORLD, &[0.01, 0.5, 1.0, 2.0, 2.9, 2.92], 2e-6);
}

#[test]
fn a_chamfer_on_the_band_is_its_closed_form_turned_and_far_out() {
    let z = Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0);
    let turned = Frame::new(Point3::new(3.0, -7.0, 5.0), z, Vec3::X).unwrap();
    each_chamfer(&turned, &[0.5, 2.9], 2e-6);
    let far = Frame::new(Point3::new(2e3, -3e3, 1e3), z, Vec3::X).unwrap();
    each_chamfer(&far, &[1.0], 2e-4);
}

/// The first round's ball passes its axis at 1.5451: the round of 1.545 is a ring torus, the next a
/// spindle's band. A chamfer at the foot of a post of radius 2 is the same on both but for what the
/// two rounds differ by. The figures are the reporter's.
#[test]
fn a_chamfer_is_the_same_on_a_ring_and_on_a_spindles_band() {
    const POST: f64 = 2.0;
    for (f, want) in [(1.545, 4_856.433_522), (1.5451, 4_856.433_752)] {
        let b = posted_of(&drum_of(&Frame::WORLD, f), &Frame::WORLD, POST, 0.0);
        let m = 2.5 - 0.5 * f * (5.0_f64.sqrt() - 1.0);
        let z = 15.0 - f + (f * f - (POST - m) * (POST - m)).sqrt();
        let foot = edge_through(&b, Point3::new(-POST, 0.0, z));
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = chamfered(&b, foot, 0.6, proofs);
            holds(&got, want, 2e-6, &format!("{f}, {proofs:?}"));
        }
    }
}

/// The foot in two arcs, the post's seam away from the band's: one chamfer all round. The edge is
/// stored as a spline 5e-8 off its circle, and the cone is read off it at an arc's middle, so the
/// volume may be off by that over the cone's 90 or so square millimetres.
#[test]
fn a_chamfer_of_a_foot_in_two_arcs_is_its_closed_form() {
    let (_, z) = rim();
    for turn in [35.13_f64, 180.0, 270.0] {
        let b = posted_of(&drum(&Frame::WORLD), &Frame::WORLD, HOLE, turn);
        let (s, c) = fmath::sin_cos((0.5 * turn).to_radians());
        let foot = edge_through(&b, Point3::new(HOLE * c, HOLE * s, z));
        for d in [0.01, 1.0, 2.9, 2.92] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let got = chamfered(&b, foot, d, proofs);
                holds(
                    &got,
                    chamfer_volume(d),
                    5e-6,
                    &format!("{turn}, {d}, {proofs:?}"),
                );
            }
        }
    }
}
