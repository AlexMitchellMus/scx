// Written for solidcorex. Apache-2.0.
//! Row `PF1542`, the `extended_surface_7_LShape_I` feature Boolean: the base less the feature
//! body, as `scx_local::separate` hands them over (the body lies inside the base and shares
//! its walls).
//!
//! Each wall's half cylinder (radius 10.8573, axis along z) meets a round of radius 2 along
//! the floor (axis along y) at a corner where both end, and their axes stand `R - r` apart
//! with square directions: the tangent tee, but off it by a rounding (`1.1e-14` apart too
//! far on one wall, `1.3e-29` rad off square on the other). Off the tee the general path
//! traced the field to its rounding floor at the node and stalled (`SsiPair`, `Unresolved`);
//! the nodal closed form now takes cylinders near the tee and states how far.
//!
//! The pin builds the difference; the body lies inside the base, so its volume is theirs
//! less.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};

fn read(text: &str) -> Brep {
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    volume(b, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

#[test]
fn the_base_less_a_body_on_two_near_tees_builds() {
    let a = read(include_str!("data/pf1542/lshape-a.txt"));
    let b = read(include_str!("data/pf1542/lshape-b.txt"));
    let doc = Document::default();
    let out = boolean(&a, &b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let (got, want) = (vol(&out), vol(&a) - vol(&b));
    assert!((got - want).abs() <= 1e-9 * vol(&a), "{got} vs {want}");
    let found = scx_check::check(&out, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(found.class, Class::Solid);
    assert!(found.list.is_empty(), "{:?}", found.list);
}
