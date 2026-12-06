// Written for solidcorex. Apache-2.0.
//! A round of 0.2 on the top rim of a drafted ellipse (the pin's
//! `a_round_on_the_top_rim_of_a_drafted_ellipse_matches_its_closed_form`, #21547, its second
//! case: half-axes 7.5 and 2.5, taper 40 degrees, height 6) on the pin's own input body, as
//! its test captured it. The rim is a tangent chain of four edges between the top and four
//! drafted B-spline walls. At the chain's joins the rail along each rim edge crosses onto the
//! next wall, the walls meeting there at a kink of about a micro-radian: too slight for
//! Krawczyk's test to prove the near-double root, and not smooth. The crossing is read as
//! the rail's foot crossing the support's iso line that the joining edge lies on, exact
//! whatever the angle (row PF1602, blend-pt3 slice 3). Before, each such crossing refused the
//! round as undecided.

use std::io::Read as _;

use serde_json::Value as Json;

use super::pin_record::tree;
use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_num::budget::Stop;
use scx_num::units::Length;
use scx_surface::blend::Section;

/// The pin test's input body.
fn drafted_ellipse() -> Brep {
    let doc = Document::default();
    let gz = std::fs::File::open(
        super::pin_cases::pin_tests().join("fillets/bodies/935783ef0e865822.bodies.json.gz"),
    )
    .unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let all: serde_json::Map<String, Json> = serde_json::from_str(&text).unwrap();
    let r = scx_import_sc::record::Brep::from_value(&tree(&all["b0"]).unwrap()).unwrap();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_import_sc::open(&r, scx_import_sc::Trust::Heal, &mut cx)
        .unwrap()
        .body
}

#[test]
fn a_round_on_the_top_rim_of_a_drafted_ellipse_builds_at_the_pins_volume() {
    let body = drafted_ellipse();
    // the rim: the edges of the top, the face at z = 6
    let rim: Vec<_> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=8).all(|i| {
                let p = curve.point(interval.evaluate(f64::from(i) / 8.0));
                (p.z - 6.0).abs() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .map(|e| e.id())
        .collect();
    assert_eq!(rim.len(), 4, "{rim:?}");
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: rim,
        size: Size::Radius(Length::from_mm(0.2)),
        section: Section::Circle,
    };
    let made = blend(&body, &[ask], &mut cx).unwrap().done.body;
    let report = scx_check::check(&made, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&made, &mut cx, Contacts::Refused).unwrap();
    // the pin's body
    let v = scx_mass::volume(
        &made,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    assert!((v - 1017.301623).abs() < 1e-5, "{v}");
}
