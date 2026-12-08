// Written for solidcorex. Apache-2.0.
//! Row PF1982 (#13911's corner shape): a plate 2 thick whose top outline is an arc of
//! radius 50 into the corner `v`, then one of radius 40 turning `k` further, the two top
//! arcs blended together across the sharp side edge at `v` (their walls are cylinders).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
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

/// The plate turning `k` degrees at `v`, and its two top arcs.
fn plate(k: f64) -> (Brep, [EdgeId; 2]) {
    let k = k.to_radians();
    let p = Point2::new;
    let v = p(0.0, 0.0);
    let (c1, c2) = (p(0.0, 50.0), p(-40.0 * fmath::sin(k), 40.0 * fmath::cos(k)));
    let a = c1 + (v - c1).rotate(-PI / 3.0);
    let e = c2 + (v - c2).rotate(PI / 3.0);
    let doc = Document::default();
    let segs = vec![
        Segment::arc(c1, a, v, Sense::Forward),
        Segment::arc(c2, v, e, Sense::Forward),
        Segment::line(e, p(0.0, 60.0)),
        Segment::line(p(0.0, 60.0), a),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = scx_make::extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let near = |q: Point3| {
        body.edges()
            .find(|x| match x.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - q).length() < 1e-6
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap()
            .id()
    };
    let top = |c: Point2, turn: f64| {
        let m = c + (v - c).rotate(turn);
        near(Point3::new(m.x, m.y, 2.0))
    };
    let edges = [top(c1, -PI / 6.0), top(c2, PI / 6.0)];
    (body, edges)
}

fn blended(k: f64, size: Size, section: Section) -> (Brep, Result<Blended, InsertError>) {
    let (body, edges) = plate(k);
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    let got = with_cx(|cx| blend(&body, &[ask], cx));
    (body, got)
}

/// The pin's answers on this plate (probe at pin 303f928276, `Blend::Round` and
/// `Blend::Chamfer`, `Turn::Auto`): `(k degrees, size, chamfered volume, rounded volume)`.
/// Every one builds 8 faces, the two blends joined, and passes the pin's full check.
const PIN: [(f64, f64, f64, f64); 6] = [
    (1e-3, 0.3, 5415.088047465, 5417.503781819),
    (1e-3, 0.1, 5418.851066743, 5419.119859333),
    (0.02, 0.1, 5418.453005374, 5418.721797963),
    (3.4e-3, 1.0, 5372.412922357, 5399.122256988),
    (0.02, 1.0, 5372.065131624, 5398.774464971),
    (0.1, 0.5, 5405.497587049, 5412.198518482),
];

/// `got` builds the pin's 8 faces, a sound solid under the full check, at the pin's volume.
fn as_pin(k: f64, size: f64, got: Result<Blended, InsertError>, pin: f64) {
    let out = got
        .unwrap_or_else(|e| panic!("k {k} size {size}: {e:?}"))
        .done
        .body;
    let class = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid, "k {k} size {size}");
    assert_eq!(out.faces().count(), 8, "k {k} size {size}");
    let v = vol(&out);
    assert!(
        (v - pin).abs() <= 1e-9 * pin,
        "k {k} size {size}: {v} against the pin's {pin}"
    );
}

/// Rounds joined across the side edge: the section shared at `v` lies on both tori, and
/// every size and turn builds as the pin.
#[test]
fn joined_rounds_across_the_side_edge_build_as_the_pin() {
    for (k, r, _, pin) in PIN {
        let (_, got) = blended(k, Size::Radius(Length::from_mm(r)), Section::Circle);
        as_pin(k, r, got, pin);
    }
}

/// Equal chamfers joined where the first chamfer's section at `v` would stand within the
/// resolution of the second cone (`d k` about 1.7e-6 here): built as the pin, on the
/// cones' common conic as every pair of equal chamfers here is (row PF1982).
#[test]
fn joined_chamfers_within_the_resolution_build_as_the_pin() {
    let (k, d, pin, _) = PIN[1];
    let (_, got) = blended(
        k,
        Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        Section::Chord,
    );
    as_pin(k, d, got, pin);
}

/// Row PF1982: the first chamfer's section (a ruling of its cone) is a chord of the second
/// cone between two of its rulings `d k` apart along the top rail, missing it by about
/// `d k / 8` (4.4e-5 at d 1, k 0.02 degrees), so that section refused `Rib` once past the
/// resolution. The two cones share one quadratic form and meet on a plane: both chamfers
/// end on it, their shared edge the conic both cones hold (`cone_join`), and every size and
/// turn builds as the pin, which builds a tolerant edge there.
#[test]
fn joined_chamfers_across_the_side_edge_build_as_the_pin() {
    for (k, d, pin, _) in PIN {
        let (_, got) = blended(
            k,
            Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
            Section::Chord,
        );
        as_pin(k, d, got, pin);
    }
}
