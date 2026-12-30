// Written for solidcorex. Apache-2.0.
//! A round of a short plate's top edge that ends at a post standing higher than the plate (row
//! `PF12843`, issue #3566).
//!
//! **The part.** A plate `x` -2.5 to `x1`, `y` 0 to 12, `z` 0 to 30, joined with an upright cylinder of
//! radius 8 about (-2.5, 6), `z` 0 to `h`. The edge at `y` = 0 runs from the post to the plate's end;
//! the post cuts the edge at `x1` in two, and the piece from `y` = 0 is taken.
//!
//! **What is right.** The post's wall stands there above the plate, so the round ends on it whatever
//! [`SurfaceExtension`] says of faces that stop. The choice is the caller's only where the post is
//! level with the plate.
//!
//! **Truth.** The round takes the plate less the post: at each distance `t` from the edge's wall the
//! depth `r - sqrt(2 r t - t^2)` times the length of plate left beside the post there.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, SurfaceExtension, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

const MODES: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];
const CHOICES: [SurfaceExtension; 3] = [
    SurfaceExtension::Tangent,
    SurfaceExtension::Follow,
    SurfaceExtension::FollowUnlessLevel,
];
const POST: f64 = 8.0;
const TOP: f64 = 30.0;

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The plate to `x1` joined with the post to `h`.
fn part(x1: f64, h: f64) -> Brep {
    let mm = Length::from_mm;
    let at = |y| Frame::new(Point3::new(-2.5, y, 0.0), Vec3::Z, Vec3::X).unwrap();
    with_cx(Proofs::Prove, |cx| {
        let size = [mm(x1 + 2.5), mm(12.0), mm(TOP)];
        let plate = scx_make::block(&at(0.0), size, cx).unwrap().body;
        let post = scx_make::cylinder(&at(6.0), mm(POST), mm(h), cx)
            .unwrap()
            .body;
        boolean(&plate, &post, BooleanOp::Union, cx).unwrap().body
    })
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Pick {
    /// The edge at `y` = 0.
    Side,
    /// The piece of the edge at `x1` from `y` = 0 to the post.
    End,
}

/// The top edge through the point the pick is known by.
fn picked(b: &Brep, pick: Pick, x1: f64) -> EdgeId {
    let mut all = b.edges().filter(|e| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let m = curve.point(interval.mid());
        (m.z - TOP).abs() < 1e-6
            && match pick {
                Pick::Side => m.y.abs() < 1e-6 && m.x > 0.0,
                Pick::End => (m.x - x1).abs() < 1e-6 && m.y < 6.0,
            }
    });
    let one = all.next().unwrap().id();
    assert!(all.next().is_none());
    one
}

/// The integral of `f` over `[a, b]`, the steps crowded toward both ends.
fn integral(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let n = 20_000_u32;
    let at = |i: u32| {
        let u = (f64::from(i) + 0.5) / f64::from(n);
        let t = u * u * (3.0 - 2.0 * u);
        f(a + (b - a) * t) * 6.0 * u * (1.0 - u) / f64::from(n) * (b - a)
    };
    (0..n).map(at).sum()
}

/// Half the post's chord at `d` from its axis.
fn chord(d: f64) -> f64 {
    (POST * POST - d * d).max(0.0).sqrt()
}

/// The part's volume with the round of `r` (`0`: as it is).
fn truth(x1: f64, h: f64, pick: Pick, r: f64) -> f64 {
    let w = x1 + 2.5;
    let shared = integral(|y| w.min(chord(y - 6.0)), 0.0, 12.0);
    let whole = (PI * POST * POST + 12.0 * w - shared) * TOP + PI * POST * POST * (h - TOP);
    let left = |t: f64| match pick {
        Pick::Side => w - chord(t - 6.0),
        Pick::End => 6.0 - chord(w - t),
    };
    let depth = |t: f64| r - (2.0 * r * t - t * t).max(0.0).sqrt();
    whole - integral(|t| left(t).max(0.0) * depth(t), 0.0, r)
}

fn volume_of(b: &Brep) -> f64 {
    let rel = RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let got = volume(b, rel, &mut scratch, &mut budget, &Stop::new());
    got.unwrap().value
}

fn rounded(b: &Brep, edge: EdgeId, r: f64, end: SurfaceExtension, proofs: Proofs) -> Brep {
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        surface_extension: end,
        ..BlendOptions::default()
    };
    with_cx(proofs, |cx| {
        let made = blend_with(b, std::slice::from_ref(&ask), &opts, cx);
        made.unwrap_or_else(|e| panic!("{r} {end:?} {proofs:?}: {e}"))
            .done
            .body
    })
}

fn holds(x1: f64, h: f64, pick: Pick, r: f64) {
    let b = part(x1, h);
    let edge = picked(&b, pick, x1);
    let want = truth(x1, h, pick, r);
    for end in CHOICES {
        for proofs in MODES {
            let what = format!("x1 {x1} h {h} {pick:?} r {r} {end:?} {proofs:?}");
            let made = rounded(&b, edge, r, end, proofs);
            let got = volume_of(&made);
            assert!((got - want).abs() < 2e-4, "{what}: {got} for {want}");
            let found = with_cx(Proofs::Prove, |cx| scx_check::check(&made, cx, Scope::Full));
            let found = found.unwrap();
            assert!(found.is_clean(), "{what}: {found:?}");
            assert_eq!(found.class, Class::Solid, "{what}");
        }
    }
}

/// On both sides of the sizes at which the round's inner line passes the place where the plate's end
/// meets the post, 3.8306, and of the 4.15 up to which the round once ended flat.
#[test]
fn the_side_edge_ends_on_the_post_at_every_size() {
    for r in [2.0, 3.8, 3.84, 4.0, 4.15, 4.2, 5.0] {
        holds(5.2, 40.0, Pick::Side, r);
    }
}

#[test]
fn the_end_edge_ends_on_the_post_at_every_size() {
    for r in [2.0, 2.5, 3.0, 3.8, 4.2, 5.0, 5.9] {
        holds(5.2, 40.0, Pick::End, r);
    }
}

#[test]
fn a_little_higher_post_and_other_plates_are_the_same() {
    for (x1, h, pick, r) in [
        (5.2, 30.01, Pick::Side, 4.0),
        (5.2, 31.0, Pick::Side, 4.0),
        (5.0, 40.0, Pick::End, 3.0),
        (3.5, 40.0, Pick::Side, 3.0),
        (4.5, 40.0, Pick::Side, 4.0),
        (7.0, 40.0, Pick::Side, 4.0),
    ] {
        holds(x1, h, pick, r);
    }
}

/// A post level with the plate stops at its wall, so the end is the caller's to choose, as before.
#[test]
fn at_a_level_post_the_choice_still_decides() {
    let b = part(20.0, TOP);
    let edge = picked(&b, Pick::Side, 20.0);
    let on_post = truth(20.0, TOP, Pick::Side, 3.0);
    for proofs in MODES {
        let of = |end| volume_of(&rounded(&b, edge, 3.0, end, proofs));
        let follow = of(SurfaceExtension::Follow);
        assert!((follow - on_post).abs() < 2e-4, "{proofs:?}: {follow}");
        let tangent = of(SurfaceExtension::Tangent);
        assert!(
            (tangent - on_post - 0.251918).abs() < 2e-4,
            "{proofs:?}: {tangent}"
        );
    }
}
