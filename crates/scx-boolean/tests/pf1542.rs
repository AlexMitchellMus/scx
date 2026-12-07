// Written for solidcorex. Apache-2.0.
//! Booleans the defeature replay's feature bodies ask (row `PF1542`), each pair of operands
//! as `scx_local::separate` hands it over:
//!
//! - the torii fillet group's base and body (`fillet_group_torii_fillet_b_rb23`): the
//!   section of the base's bottom round (a cylinder along y) with the body's corner wall (a
//!   cylinder along z) reaches its far end on the wall's net exactly where the wall's angle
//!   is at its most, and that falls on a knot line of the net. There the curve dips into the
//!   sliver piece past the knot and straight back, crossing the knot line twice 1.7e-7
//!   apart, closer than the crossings' slack: one piece holds the dip, the other the ends of
//!   two arcs. Linked in their order along the edge (either pairing makes the one chain).
//!
//! The pin builds both differences; their volumes add up to the pin's feature volume.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};

fn read(text: &str) -> Brep {
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

fn subtract(a: &Brep, b: &Brep) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc)).map(|d| d.body)
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    volume(b, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

fn solid(b: &Brep) {
    let doc = Document::default();
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(found.class, Class::Solid);
    assert!(found.list.is_empty(), "{:?}", found.list);
}

/// The pin's feature volume (`into_feature_breps`): what the closure filled and what the
/// feature stood out with.
const PIN_FEATURE: f64 = 674.371_643_094_226_1;

#[test]
fn a_section_dipping_across_a_knot_line_at_its_extreme_is_one_chain() {
    let base = read(include_str!("data/pf1542/torii-base.txt"));
    let body = read(include_str!("data/pf1542/torii-body.txt"));
    let filled = subtract(&base, &body).unwrap();
    solid(&filled);
    let stood = subtract(&body, &base).unwrap();
    let got = vol(&filled)
        + if stood.faces().next().is_some() {
            vol(&stood)
        } else {
            0.0
        };
    assert!(
        (got - PIN_FEATURE).abs() <= 1e-6 * PIN_FEATURE,
        "{got} vs {PIN_FEATURE}"
    );
}
