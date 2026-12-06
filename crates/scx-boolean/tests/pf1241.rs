// Written for solidcorex. Apache-2.0.
//! Row `PF1241`: the base less the feature body that `scx_local::separate` asks on the
//! feature-executive extrusion fixtures (`add_by_faces_extrusion`, `multi_feature_extrusion`,
//! `multi_feature_adv_extrusion`, feature 2), the operands as `separate` made them.
//!
//! The base's side wall is a NURBS extrusion whose height is its `v` (degree 1, knot lines at
//! `z = 0` and `z = 10`), and the body's bottom and top planes hold those knot lines. The
//! wall's window reaches a rounding past each (its pcurves give `v` of `-4.4e-16` and
//! `10 + 2.2e-13`): the slivers past the knots stalled the general intersector
//! (`SsiPair`, `Unresolved`), until the window was moved onto the knots
//! (`scx_ssi::general`'s `onto_knots`).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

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

/// The base less the body is the notch the defeature closed: a quarter of the r 2 cylinder
/// about `(10, 10)`, 10 high, so `10 pi`; with the body (the base's intersection with it) it
/// makes up the base. The pin's feature body from these operands matches within 1e-8
/// (`t_defeature_replay`'s `+features_match` on the three cases).
#[test]
fn the_extrusion_base_less_its_body_on_the_wall_s_knot_lines_is_the_notch() {
    let a = read(include_str!("data/pf1241/extrusion-a.txt"));
    let b = read(include_str!("data/pf1241/extrusion-b.txt"));
    let doc = Document::default();
    let op = |op| {
        boolean(&a, &b, op, &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
            .body
    };
    let less = op(BooleanOp::Subtract);
    let common = op(BooleanOp::Intersect);
    let class = scx_check::check(&less, &mut PlainCx::new().cx(&doc), Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
    assert_eq!(less.faces().count(), 5);
    let notch = 10.0 * PI;
    assert!((vol(&less) - notch).abs() <= 1e-9 * notch, "{}", vol(&less));
    let whole = vol(&a);
    assert!(
        (vol(&less) + vol(&common) - whole).abs() <= 1e-9 * whole,
        "{} + {} against {whole}",
        vol(&less),
        vol(&common)
    );
}
