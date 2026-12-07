// Written for solidcorex. Apache-2.0.
//! The concave rounds of the pin's mirrored ring (`a_round_along_a_whole_circle_builds_alike_on_both_ends_of_a_mirrored_ring`,
//! solidcraft#12175) on the pin's own input body, as its test captured it: a ring (radii 17.5
//! and 7.5, z -10 to 10) joined by a tab (x 10 to 60, y -10 to 10, z -5 to 5). The tab's two
//! upright edges at the ring and its four arcs there are rounded at 2. At each of the tab's
//! four corners on the ring an upright round (a cylinder) and an arc round (a torus) turn
//! across the tab's long edge, which is convex: their side rails reach it apart, so the
//! torus is the deeper round, and the cylinder's side rail meets it only past its own end,
//! below the tab, where the rails on the ring cross past their runs too (row PF1602,
//! blend-pt4 slice 1). Before, that turn refused (`blend_corner_solve`, rounds apart).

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
fn ring_and_tab() -> Brep {
    let doc = Document::default();
    let gz = std::fs::File::open(
        super::pin_cases::pin_tests().join("fillets/bodies/e1a985df38299a25.bodies.json.gz"),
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
fn the_concave_rounds_of_the_mirrored_ring_turn_across_the_tabs_long_edges() {
    let body = ring_and_tab();
    // the tab's edges on the ring's outer cylinder: two upright lines at y = -10 and 10, and
    // the arcs at z = -5 and 5
    let on_ring: Vec<_> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=8).all(|i| {
                let p = curve.point(interval.evaluate(f64::from(i) / 8.0));
                (scx_num::fmath::hypot(p.x, p.y) - 17.5).abs() < 1e-6
                    && p.x > 0.0
                    && ((p.z.abs() - 5.0).abs() < 1e-6 || (p.y.abs() - 10.0).abs() < 1e-6)
            }),
            EdgeShape::Collapsed => false,
        })
        .map(|e| e.id())
        .collect();
    assert_eq!(on_ring.len(), 6, "{on_ring:?}");
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: on_ring,
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    };
    let made = blend(&body, &[ask], &mut cx).unwrap().done.body;
    let report = scx_check::check(&made, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&made, &mut cx, Contacts::Refused).unwrap();
    let v = scx_mass::volume(
        &made,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    // the pin's body for the same six rounds (its `blend_ordered`, read by a pin probe)
    assert!((v - 24449.122658698).abs() < 1e-6, "{v}");
}
