// Written for solidcorex. Apache-2.0.
//! A tangent chain rounded through a round's end arc (the pin's #2905,
//! `issue_2905_spline_chamfer.rs`): a 40 x 30 x 20 box with its top front edge rounded 3, and
//! the chain round the side face x = 40: the top edge, the round's end arc and the vertical
//! edge. On one radius it builds, its volume in closed form. On unequal radii the joins at
//! the smooth vertices are unequal joins, refused naming the smaller radius (the pin's
//! `join::unequal_blends`, row `PF1137`).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::Segment;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Span};

const R: f64 = 3.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(b: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

fn round(b: &Brep, edges: &[EdgeId], radii: &[f64]) -> Result<Brep, InsertError> {
    let asks: Vec<BlendAsk> = edges
        .iter()
        .zip(radii)
        .map(|(&e, &r)| BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    with_cx(|cx| blend(b, &asks, cx)).map(|d| d.done.body)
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

/// The box with its top front edge rounded `R`, and the chain round x = 40.
fn rounded() -> (Brep, [EdgeId; 3]) {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(40.0, 0.0)),
        Segment::line(p(40.0, 0.0), p(40.0, 30.0)),
        Segment::line(p(40.0, 30.0), p(0.0, 30.0)),
        Segment::line(p(0.0, 30.0), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let block = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(20.0)), &doc)
        .unwrap()
        .body;
    let top = edge_at(&block, [20.0, 0.0, 20.0]);
    let b = round(&block, &[top], &[R]).unwrap();
    let c = 0.5 * core::f64::consts::SQRT_2 * R;
    let chain = [
        edge_at(&b, [40.0, 16.5, 20.0]),
        edge_at(&b, [40.0, R - c, 20.0 - R + c]),
        edge_at(&b, [40.0, 0.0, 8.5]),
    ];
    (b, chain)
}

/// What a round `r` takes off a convex right-angled edge per length: the square less the
/// quarter disc, its centroid `r (5/6 - pi/4) / (1 - pi/4)` from the edge.
fn section(r: f64) -> (f64, f64) {
    let k = 1.0 - PI / 4.0;
    (k * r * r, r * (5.0 / 6.0 - PI / 4.0) / k)
}

/// One radius on the chain builds a sound solid: two prisms of the section, along 27 and 17,
/// and the section turned a quarter about the arc's axis, its centroid `R - c` from it.
#[test]
fn a_chain_on_one_radius_builds_its_closed_form() {
    let (b, chain) = rounded();
    let before = vol(&b);
    for r in [0.4, 0.473] {
        let got = round(&b, &chain, &[r; 3]).unwrap_or_else(|e| panic!("r {r}: {e:?}"));
        let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "r {r}");
        let (a, c) = section(r);
        let removed = a * (27.0 + 17.0) + 0.5 * PI * (R - c) * a;
        let taken = before - vol(&got);
        assert!(
            (taken - removed).abs() < 1e-7 * before,
            "r {r}: took {taken}, not {removed}"
        );
    }
}

/// Unequal radii on the chain: the joins at the smooth vertices are unequal joins of rounds
/// beside a curved face (the arc's cylinder), which the setback fill does not take (row
/// `BL14e` builds unequal line rounds between planes). Refused as the pin refuses it
/// (`JoinOffsetsDiffer`): the larger round is too large, naming the smaller (row `PF1137`), at
/// which the chain is on one radius and builds (above).
#[test]
fn a_chain_on_unequal_radii_names_the_smaller() {
    let (b, chain) = rounded();
    for (radii, larger) in [([0.4, 0.6, 0.4], &[1][..]), ([0.6, 0.4, 0.6], &[0, 2][..])] {
        match round(&b, &chain, &radii) {
            Err(InsertError::TooLarge { edge, fits, .. }) => {
                assert_eq!(fits, 0.4, "{radii:?}");
                assert!(
                    larger.iter().any(|&i| chain[i] == edge),
                    "{radii:?}: {edge:?}"
                );
            }
            other => panic!("{radii:?}: {:?}", other.map(|got| vol(&got))),
        }
    }
}
