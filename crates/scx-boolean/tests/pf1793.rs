// Written for solidcorex. Apache-2.0.
//! Row `PF1793`: SolidCraft's
//! `concave_chord_and_g2_rounds_run_on_past_where_their_face_turns_into_a_round` (G2 r 5): the
//! rounded body less the body it was carried on, both as SolidCraft hands them to the Boolean
//! (scx records). The round's profile edge on the plane z = -24 ends on the carried body's rim
//! arc in G2 contact: within 1e-14 of each other over the first 2e-4 mm and within the 1e-5
//! reach for 0.07 mm. The edge-edge solve placed a tangent hit 2e-5 along, where the angles are
//! enclosed to 7e-13 at both points, so stage 3 refused `TouchUndecided`. The edge parts from
//! the arc past the hit, so the hit is the vertex's touch (`points::one_touch`).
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

/// The difference is a solid of the volume the round adds: the carried body lies inside the
/// rounded one (the pin's #18166 test on its own bodies of this case: the cut takes exactly the
/// carried body's volume).
#[test]
fn a_g2_round_less_the_body_it_was_carried_on_is_the_round_s_material() {
    let rounded = read(include_str!("data/pf1793/rounded.txt"));
    let carried = read(include_str!("data/pf1793/carried.txt"));
    let doc = Document::default();
    let less = boolean(
        &rounded,
        &carried,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap_or_else(|e| panic!("{e}"))
    .body;
    let class = scx_check::check(&less, &mut PlainCx::new().cx(&doc), Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
    let want = vol(&rounded) - vol(&carried);
    assert!(
        (vol(&less) - want).abs() <= 1e-9 * vol(&rounded),
        "{} against {want}",
        vol(&less)
    );
}
