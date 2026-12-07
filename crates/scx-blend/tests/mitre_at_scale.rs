// Written for solidcorex. Apache-2.0.
//! Row PF1791: a mitre of two rounds holds at any scale (the pin's
//! `corner_blends_hold_at_any_scale`). SolidCraft's arc part at 100x (coordinates about
//! 6000 mm): round r 200 on the tip edge and the arc top edge, turned by the mitre.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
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

/// SolidCraft's part at 100x, scaled by `s` about the origin.
fn part(s: f64) -> Brep {
    let text = include_str!("data/mitre_100x.txt");
    let b =
        scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap();
    if s == 1.0 {
        return b;
    }
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(&Affine::uniform_scaling(Point3::ORIGIN, s).unwrap(), &doc)
        .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The edge passing nearest `at`.
fn edge_near(body: &Brep, at: Point3) -> EdgeId {
    body.edges()
        .map(|e| {
            let d = match e.shape() {
                EdgeShape::Curve { curve, interval } => (0..=200)
                    .map(|i| {
                        let t = interval.min() + interval.length() * f64::from(i) / 200.0;
                        (curve.point(t) - at).length()
                    })
                    .fold(f64::INFINITY, f64::min),
                EdgeShape::Collapsed => f64::INFINITY,
            };
            (d, e.id())
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// The volume the mitred round takes off the part at scale `s`.
fn taken(s: f64) -> f64 {
    let b = part(s);
    let picks = [
        Point3::new(6216.666666666666, 0.0, 500.0),
        Point3::new(4731.742426174917, -615.0757595082503, 1000.0),
    ];
    let edges = picks
        .iter()
        .map(|p| edge_near(&b, Point3::new(p.x * s, p.y * s, p.z * s)))
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(200.0 * s)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let done = with_cx(|cx| blend_with(&b, &[ask], &opts, cx))
        .unwrap_or_else(|e| panic!("scale {s}: {e}"));
    vol(&b) - vol(&done.done.body)
}

/// The mitre builds at 1x, 0.5x and 0.2x of SolidCraft's 100x part, and takes off the same
/// volume times the cube of the scale.
#[test]
fn a_mitred_round_holds_at_large_coordinates() {
    let small = taken(0.2) / (0.2 * 0.2 * 0.2);
    for s in [1.0, 0.5] {
        let got = taken(s) / (s * s * s);
        assert!(
            (got - small).abs() <= 1e-9 * small,
            "scale {s}: {got} against {small} at 0.2"
        );
    }
}
