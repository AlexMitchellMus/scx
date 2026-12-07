// Written for solidcorex. Apache-2.0.
//! Row PF1789: SolidCraft's square-to-circle loft (a 40 x 40 square at z 0 to an r 20 circle
//! at z 40), chamfered 1.568 on each of its four creases, the straight edges from the square's
//! corners up to the circle. One crease starts at the closed rim curves' parameter wrap
//! ((-20, -20, 0)); by the loft's symmetry each crease's chamfer takes off the same volume.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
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
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn loft() -> Brep {
    let text = include_str!("data/square_circle_loft.txt");
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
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

/// The four creases, by SolidCraft's picks at z 20; the last starts at the rims' wrap.
fn creases(b: &Brep) -> Vec<EdgeId> {
    let h = 13.535_533_905_932_738;
    [(-h, h), (h, h), (h, -h), (-h, -h)]
        .map(|(x, y)| edge_near(b, Point3::new(x, y, 20.0)))
        .to_vec()
}

/// The chamfer of `edges`, checked a clean solid.
fn chamfered(b: &Brep, edges: Vec<EdgeId>) -> Brep {
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(1.568))),
        section: Section::Chord,
    };
    let body = with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e}"))
        .done
        .body;
    let found = with_cx(|cx| scx_check::check(&body, cx, scx_check::Scope::Import)).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, scx_check::Class::Solid);
    body
}

/// Each crease's chamfer alone builds a clean solid and takes off the same volume, the one at
/// the rims' wrap too (refused `Trim` before: its rim edge's foot at the wrap was read at the
/// curve's other end), and all four together take off four times it.
#[test]
fn every_crease_of_a_square_to_circle_loft_chamfers_alike() {
    let b = loft();
    let whole = vol(&b);
    let edges = creases(&b);
    let off: Vec<f64> = edges
        .iter()
        .map(|e| whole - vol(&chamfered(&b, vec![*e])))
        .collect();
    eprintln!("crease chamfers take off {off:?}");
    // each volume is asked to 1e-9 of the body's, so each difference holds two of those
    let tol = 2e-9 * whole;
    for x in &off {
        assert!((x - off[0]).abs() <= tol, "{off:?}");
    }
    let all = whole - vol(&chamfered(&b, edges));
    assert!(
        (all - 4.0 * off[0]).abs() <= 4.0 * tol,
        "{all} against {off:?}"
    );
}

/// Row PF1811: each crease's chamfer checks clean at `Scope::Full` too. Each loft face beside
/// the crease meets the chamfer along a rail whose pcurve runs slanted across the loft face's
/// box (a tube, not a side band), at an angle closing toward the circle, where the chamfer
/// narrows to the crease's top vertex. Before, each such pair was left undecided
/// (`SsiRefused` `Unresolved` near z 30.4), and one check took about a minute.
#[test]
fn every_crease_chamfer_checks_clean_at_full_scope() {
    let b = loft();
    for e in creases(&b) {
        let body = chamfered(&b, vec![e]);
        let found = with_cx(|cx| scx_check::check(&body, cx, scx_check::Scope::Full)).unwrap();
        assert!(found.is_clean(), "{found:?}");
        assert_eq!(found.class, scx_check::Class::Solid);
    }
}
