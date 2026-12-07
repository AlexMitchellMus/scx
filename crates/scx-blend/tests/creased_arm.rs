// Written for solidcorex. Apache-2.0.
//! Rounds whose bands never meet, one of them ending at a crease (the pin's
//! `a_round_ending_at_a_crease_is_not_refused_over_rounds_it_never_reaches`, SolidCraft
//! #16729, row `PF711`; TG55).
//!
//! The creased wall and arm: a block `x` -10..12, `y` 0..12, `z` 0..16 cut back to a wall at
//! `y = 10` that turns 4 degrees about the vertical at `x = crease` (the plane `y = 10` for
//! `x > crease`, `y = 10 + (crease - x) tan 4` for `x < crease`), and an arm `x` 0..12,
//! `y` 10..16, `z` 0..8 joined against it. Three rounds of r 0.87: A where the arm's top meets
//! the straight wall (`x` 2.5..12), which ends at the crease, where its edge runs on 4 degrees
//! off line into the short piece on the turned wall; B where the arm's end face `x = 0` meets
//! the turned wall; C, the arm's top end edge at `x = 0`. A's band on the arm's top lies on
//! `x >= 2.5` and C's on `x <= 0.87`: the rounds never meet.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods // the closed forms are the test's own reference
)]

use core::f64::consts::FRAC_PI_4;

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Contacts, Scope};
use scx_make::block;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

const R: f64 = 0.87;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn tan4() -> f64 {
    fmath::tan(4.0_f64.to_radians())
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn boxed(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    with_cx(|cx| block(&frame, size, cx)).unwrap().body
}

fn creased_wall_arm(crease: f64) -> Brep {
    let (s, c) = fmath::sin_cos(4.0_f64.to_radians());
    // the box x -30..0, y 0..20 turned 4 degrees clockwise about z and moved to (crease, 10)
    let turned = Frame::new(
        Point3::new(crease - 30.0 * c, 10.0 + 30.0 * s, -1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, -s, 0.0),
    )
    .unwrap();
    let turned = with_cx(|cx| block(&turned, [30.0, 20.0, 18.0].map(mm), cx))
        .unwrap()
        .body;
    with_cx(|cx| {
        let base = boxed([-10.0, 0.0, 0.0], [12.0, 12.0, 16.0]);
        let straight = boxed([crease, 10.0, -1.0], [crease + 20.0, 20.0, 17.0]);
        let cut = boolean(&base, &straight, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let cut = boolean(&cut, &turned, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let arm = boxed([0.0, 10.0, 0.0], [12.0, 16.0, 8.0]);
        boolean(&cut, &arm, BooleanOp::Union, cx).unwrap().body
    })
}

/// The edge passing nearest `q`, by points along each edge's curve.
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best: Option<(f64, EdgeId)> = None;
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for i in 0..=512 {
            let t = interval.min() + interval.length() * f64::from(i) / 512.0;
            let d = (curve.point(t) - q).length();
            if best.is_none_or(|(bd, _)| d < bd) {
                best = Some((d, e.id()));
            }
        }
    }
    let (d, e) = best.unwrap();
    assert!(d < 0.1, "no edge near {q:?}");
    e
}

fn mass(b: &Brep) -> f64 {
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

const EDGE_A: [f64; 3] = [6.0, 10.0, 8.0];
const EDGE_C: [f64; 3] = [0.0, 13.0, 8.0];

/// The part rounded at the edges through `points` (none: as it is): the body, or the refusal.
fn rounded(crease: f64, points: &[[f64; 3]]) -> Result<Brep, InsertError> {
    let part = creased_wall_arm(crease);
    if points.is_empty() {
        return Ok(part);
    }
    let edges = points.iter().map(|&p| edge_at(&part, p)).collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(R)),
        section: Section::Circle,
    };
    let body = with_cx(|cx| blend_with(&part, &[ask], &BlendOptions::default(), cx))?
        .done
        .body;
    with_cx(|cx| {
        let found = scx_check::check(&body, cx, Scope::Import).unwrap();
        assert!(found.list.is_empty(), "{points:?}: {:?}", found.list);
        scx_check::contract(&body, cx, Contacts::Refused).unwrap();
    });
    Ok(body)
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// The closed forms: the body before is the block less both cuts and the arm less its overlap
/// with the block (the wedge between the turned wall and `y = 10` over `0 <= x <= 2.5`),
/// `4096 + 1225 t` (`t = tan 4`). A, a concave round of a right angle 9.5 long, adds
/// `9.5 a r^2` (`a = 1 - pi/4`). C, a convex one, runs from the turned wall to the arm's side
/// `y = 16`; a point of its section `u` from its edge lies `6 - (2.5 - u) t` long, so it takes
/// `(6 - 2.5 t) a r^2 + t m r^3` (`m = 5/6 - pi/4`, the section's moment about its edge). A with
/// C, whose bands never meet, builds, and what each changes adds up; with the crease at
/// `x = 0.5`, A's band on the arm's top starts at 0.5, inside C's: the bands do overlap there.
#[test]
fn a_round_ending_at_a_crease_is_not_refused_over_rounds_it_never_reaches() {
    let (t, a, m) = (tan4(), 1.0 - FRAC_PI_4, 5.0 / 6.0 - FRAC_PI_4);
    let edge_b = [0.0, 10.0 + 2.5 * t, 4.0];
    let v0 = 4096.0 + 1225.0 * t;
    let gain_a = 9.5 * a * R * R;
    let loss_c = (6.0 - 2.5 * t) * a * R * R + t * m * R * R * R;
    let before = rounded(2.5, &[]).unwrap();
    assert!(rel(mass(&before), v0) < 1e-12, "before: {}", mass(&before));
    // each alone: a round meeting nothing
    let alone_a = rounded(2.5, &[EDGE_A]);
    let alone_c = rounded(2.5, &[EDGE_C]);
    let b_and_c = rounded(2.5, &[edge_b, EDGE_C]);
    let a_and_c = rounded(2.5, &[EDGE_A, EDGE_C]);
    let all = rounded(2.5, &[EDGE_A, edge_b, EDGE_C]);
    let alone_a = alone_a.expect("A alone builds");
    let alone_c = alone_c.expect("C alone builds");
    let b_and_c = b_and_c.expect("B with C builds");
    assert!(
        rel(mass(&alone_a), v0 + gain_a) < 1e-9,
        "A: {}",
        mass(&alone_a)
    );
    assert!(
        rel(mass(&alone_c), v0 - loss_c) < 1e-9,
        "C: {}",
        mass(&alone_c)
    );
    let a_and_c = a_and_c.expect("A with C builds");
    assert!(
        rel(mass(&a_and_c), v0 + gain_a - loss_c) < 1e-9,
        "A C: {}",
        mass(&a_and_c)
    );
    let all = all.expect("A with B and C builds");
    // A alone + B and C alone - the body before
    assert!(
        rel(mass(&all), mass(&alone_a) + mass(&b_and_c) - mass(&before)) < 1e-9,
        "A B C: {}",
        mass(&all)
    );
    // the pin's value for it, 4183.775516041 (B and C's corner patch has no closed form:
    // MEASURED); scx reads 4183.7754753, 1e-8 of it away, inside the 1e-7 held here
    assert!(
        rel(mass(&all), 4_183.775_516_040_999) < 1e-7,
        "A B C: {}",
        mass(&all)
    );
    // crease at 0.5: the bands overlap
    let overlapping = rounded(0.5, &[EDGE_A, EDGE_C]);
    assert!(overlapping.is_err(), "crease 0.5, A with C builds");
}
