// Written for solidcorex. Apache-2.0.
//! `PF1892`: a round's tool cut from a fin whose far side is a cylinder, the tool's rail line
//! a hair inside the far rim circle. The fin is `x >= 0` inside the z cylinder of radius 10
//! about `(-9, 0)`, `|y| <= 4`, `0 <= z <= 5`: 1 thick at `y = 0`. The tool is the corner the
//! round of radius `r` on the fin's top edge at `x = 0` takes off, the block `[0, r]` across,
//! `[5 - r, 5]` up, less the y cylinder of radius `r` about `(r, 5 - r)`. Its rail, the line
//! `x = r` on the top, crosses the far rim circle twice, `2 sqrt(20 (1 - r))` apart; at
//! `r = 0.99999` that is 0.028, and the circle stays within the coincidence of the tool's
//! cylinder between the crossings. Each crossing ends one section of the tool's cylinder
//! with the fin's far face, and each is a point of its own. The volume taken off is the
//! tool's section clipped by the far face, integrated along `y`.
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder};

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn op(a: &Brep, b: &Brep, o: BooleanOp, doc: Document) -> Brep {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, o, &mut cx).unwrap_or_else(|e| panic!("{o:?}: {e:?}"));
    let rep = scx_check::check(&done.body, &mut cx, scx_check::Scope::Import).unwrap();
    assert_eq!(rep.class, scx_check::Class::Solid, "{o:?}: {rep:?}");
    done.body
}

fn vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The area of the tool's section `x <= x_max`: `r x - (G(x - r) - G(-r))`, `G` the
/// antiderivative of `sqrt(r^2 - u^2)`.
fn corner_area(r: f64, x_max: f64) -> f64 {
    let x = x_max.min(r);
    let g = |u: f64| 0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * (u / r).asin());
    r * x - (g(x - r) - g(-r))
}

/// `f` over `[a, b]` by 8-point Gauss-Legendre on `n` equal panels.
fn gauss(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    const X: [f64; 4] = [
        0.183_434_642_495_649_8,
        0.525_532_409_916_329,
        0.796_666_477_413_626_7,
        0.960_289_856_497_536_3,
    ];
    const W: [f64; 4] = [
        0.362_683_783_378_362,
        0.313_706_645_877_887_3,
        0.222_381_034_453_374_5,
        0.101_228_536_290_376_3,
    ];
    let h = (b - a) / n as f64;
    let mut s = 0.0;
    for i in 0..n {
        let m = a + h * (i as f64 + 0.5);
        for (x, w) in X.iter().zip(W) {
            s += w * (f(m - 0.5 * h * x) + f(m + 0.5 * h * x));
        }
    }
    s * 0.5 * h
}

#[test]
fn a_rail_crossing_the_far_rim_twice_within_the_coincidence_cuts_both_ends() {
    let doc = Document::default();
    let r = 0.99999;
    let fin = op(
        &block(
            &frame([0.0, -4.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            [mm(3.0), mm(8.0), mm(5.0)],
            &doc,
        )
        .unwrap()
        .body,
        &cylinder(
            &frame([-9.0, 0.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            mm(10.0),
            mm(7.0),
            &doc,
        )
        .unwrap()
        .body,
        BooleanOp::Intersect,
        doc,
    );
    let tool = op(
        &block(
            &frame([0.0, -5.0, 5.0 - r], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            [mm(r), mm(10.0), mm(r)],
            &doc,
        )
        .unwrap()
        .body,
        &cylinder(
            &frame([r, -6.0, 5.0 - r], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]),
            mm(r),
            mm(12.0),
            &doc,
        )
        .unwrap()
        .body,
        BooleanOp::Subtract,
        doc,
    );
    let cut = op(&fin, &tool, BooleanOp::Subtract, doc);
    let taken = vol(&fin) - vol(&cut);
    // The far face's x at y, and the crossings of the rail with it.
    let far = |y: f64| -9.0 + (100.0 - y * y).sqrt();
    let y0 = (100.0 - (9.0 + r) * (9.0 + r)).sqrt();
    let a = |y: f64| corner_area(r, far(y));
    let want = 2.0 * gauss(a, y0, 4.0, 400) + 2.0 * y0 * corner_area(r, r);
    assert!(
        (taken - want).abs() <= 1e-9 * want,
        "{taken} against {want}"
    );
}
