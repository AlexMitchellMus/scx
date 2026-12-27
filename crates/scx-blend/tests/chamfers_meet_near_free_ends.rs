// Written for solidcorex. Apache-2.0.
//! The pin's #19967 case 4 (`blend_crossing.rs`,
//! `chamfers_overlapping_near_free_ends_build_as_two_features_do`, pin #25865): chamfers
//! ending either side of a short wall, their bands overlapping near both free ends.
//!
//! **Truth.** A chamfer keeps the half-space on the material's side of its plane near its
//! edge, and intersections commute: where each chamfer's edge stays whole while the other is
//! cut, the two built one after the other, in either order, give the one-feature body (the
//! pin's own check). Below about 0.26 the bands do not meet and all three agree. From there
//! the pin builds the one feature in turns (a tangent chain one turn); scx refuses it
//! (`PF1885`, since built), and refused two of the two-feature steps the pin builds (`PF1886`,
//! since built).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, Blended, Chamfer, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The pin's volume of the one feature at 0.4 (#25865's test).
const PIN_04: f64 = 245.846_268_336_935;
/// The pin's volume of the one feature at 0.5.
const PIN_05: f64 = 245.442_112_443_979_82;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

const P: [f64; 2] = [3.995_872_981_732_775, 2.069_540_797_824_006];
const Q: [f64; 2] = [3.325_878_449_210_181, 2.222_280_932_078_408_7];
const V_AT: [f64; 3] = [2.660_702_759_368_145, 1.777_824_745_662_727, 0.0];
const CHAIN_AT: [[f64; 3]; 2] = [
    [4.5, -1.4, 0.0],
    [4.372_152_125_543_98, 1.065_028_540_040_715, 0.0],
];

/// The pin's `notched_arc_block`: a block 5 tall, its outline a tangent chain (the wall x 4.5
/// and the arc r 4.5 on to `P`), a 0.687 wall `PQ`, and the V edge from `Q` to the origin,
/// mirrored on the left.
fn notched_arc_block() -> Brep {
    let doc = Document::default();
    let q = |x: f64, y: f64| Point2::new(x, y);
    let l = |a: [f64; 2], b: [f64; 2]| Segment::line(q(a[0], a[1]), q(b[0], b[1]));
    let o = q(0.0, 0.0);
    let segs = vec![
        l([2.5, -5.0], [2.5, -4.0]),
        l([2.5, -4.0], [3.7, -2.8]),
        l([3.7, -2.8], [4.5, -2.8]),
        l([4.5, -2.8], [4.5, 0.0]),
        Segment::arc(o, q(4.5, 0.0), q(P[0], P[1]), Sense::Forward),
        l(P, Q),
        l(Q, [0.0, 0.0]),
        l([0.0, 0.0], [-Q[0], Q[1]]),
        l([-Q[0], Q[1]], [-P[0], P[1]]),
        Segment::arc(o, q(-P[0], P[1]), q(-4.5, 0.0), Sense::Forward),
        l([-4.5, 0.0], [-4.5, -2.8]),
        l([-4.5, -2.8], [-3.7, -2.8]),
        l([-3.7, -2.8], [-2.5, -4.0]),
        l([-2.5, -4.0], [-2.5, -5.0]),
        l([-2.5, -5.0], [2.5, -5.0]),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(5.0)), &doc)
        .unwrap()
        .body
}

fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let q = Point3::new(at[0], at[1], at[2]);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (0..=64)
                .map(|i| {
                    let t =
                        interval.min() + (interval.max() - interval.min()) * f64::from(i) / 64.0;
                    (curve.point(t) - q).length()
                })
                .fold(f64::INFINITY, f64::min);
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 0.05, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

fn chamfer(body: &Brep, edges: Vec<EdgeId>, d: f64) -> Result<Blended, InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, &[ask], &BlendOptions::default(), &mut cx)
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

fn class(b: &Brep) -> Class {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Import).unwrap().class
}

/// The chain and the V edges of `part`.
fn picks(part: &Brep) -> (Vec<EdgeId>, EdgeId) {
    (
        CHAIN_AT.iter().map(|a| edge_at(part, *a)).collect(),
        edge_at(part, V_AT),
    )
}

/// The one feature, the chain then the V, and the V then the chain, each built solid.
fn three_ways(d: f64) -> [f64; 3] {
    let part = notched_arc_block();
    let (chain, v) = picks(&part);
    let mut all = chain.clone();
    all.push(v);
    let built = |b: Result<Blended, InsertError>, what: &str| {
        let b = b.unwrap_or_else(|e| panic!("{d} {what}: {e:?}")).done.body;
        assert_eq!(class(&b), Class::Solid, "{d} {what}");
        b
    };
    let one = built(chamfer(&part, all, d), "one");
    let first = built(chamfer(&part, chain, d), "chain");
    let chain_v = built(chamfer(&first, vec![edge_at(&first, V_AT)], d), "chain, V");
    let first = built(chamfer(&part, vec![v], d), "V");
    let then = CHAIN_AT.iter().map(|a| edge_at(&first, *a)).collect();
    let v_chain = built(chamfer(&first, then, d), "V, chain");
    [vol(&one), vol(&chain_v), vol(&v_chain)]
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// Bands clear of each other: one feature and either two-feature order give one body.
#[test]
fn chamfers_clear_of_each_other_near_free_ends_build_as_two_features_do() {
    let [one, chain_v, v_chain] = three_ways(0.25);
    assert!(rel(chain_v, one) < 1e-10, "{chain_v} {one}");
    assert!(rel(v_chain, one) < 1e-10, "{v_chain} {one}");
}

/// The pin's case at 0.4: the bands overlap near both free ends; the pin builds the one
/// feature in turns, as the chain then the V do here (245.846268336935), and the V then the
/// chain (`PF1886`: the chain's bottom rail, run on past `P`, leaves onto the V's bevel
/// before the end plane).
#[test]
fn chamfers_overlapping_near_free_ends_build_as_two_features_do() {
    let [one, chain_v, v_chain] = three_ways(0.4);
    assert!(rel(chain_v, one) < 1e-10, "{chain_v} {one}");
    assert!(rel(v_chain, one) < 1e-10, "{v_chain} {one}");
}

/// The pin's case at 0.4, the one feature: built in turns (the chain, a tangent chain, one
/// turn; then the V), the same solid as the chain then the V built as two features, at the
/// pin's volume.
#[test]
fn chamfers_overlapping_near_free_ends_build_in_turns() {
    let part = notched_arc_block();
    let (chain, v) = picks(&part);
    let mut all = chain.clone();
    all.push(v);
    let one = chamfer(&part, all, 0.4).unwrap().done.body;
    assert_eq!(class(&one), Class::Solid);
    let first = chamfer(&part, chain, 0.4).unwrap().done.body;
    let two = chamfer(&first, vec![edge_at(&first, V_AT)], 0.4)
        .unwrap()
        .done
        .body;
    assert!(
        rel(vol(&two), vol(&one)) < 1e-10,
        "{} {}",
        vol(&two),
        vol(&one)
    );
    assert!(rel(vol(&one), PIN_04) < 1e-9, "{}", vol(&one));
    let counts = |b: &Brep| [b.faces().count(), b.edges().count(), b.vertices().count()];
    assert_eq!(counts(&one), counts(&two));
}

/// The pin's case at 0.5 (past the size at which the V's bevel reaches `P`, so the V does
/// not go first): the chain alone, then the V, give the one feature, at the pin's volume
/// (the chain's turned end runs on past `P` through the end face there).
#[test]
fn chamfers_past_p_build_chain_first() {
    let part = notched_arc_block();
    let (chain, v) = picks(&part);
    let mut all = chain.clone();
    all.push(v);
    let one = chamfer(&part, all, 0.5).unwrap().done.body;
    assert_eq!(class(&one), Class::Solid);
    let first = chamfer(&part, chain, 0.5).unwrap().done.body;
    let two = chamfer(&first, vec![edge_at(&first, V_AT)], 0.5)
        .unwrap()
        .done
        .body;
    assert!(
        rel(vol(&two), vol(&one)) < 1e-10,
        "{} {}",
        vol(&two),
        vol(&one)
    );
    assert!(rel(vol(&one), PIN_05) < 1e-9, "{}", vol(&one));
}

/// The pin's case at 0.45 and 0.48 (pin volumes 245.6549068531694, 245.52977711357792): the
/// rails cross near both free ends but not past both (the pin's `near_free_end`, #19967),
/// so the one feature is built in turns as at 0.4, the chain then the V.
#[test]
fn chamfers_crossing_near_free_ends_not_past_them_build_in_turns() {
    for (d, pin) in [
        (0.45, 245.654_906_853_169_4),
        (0.48, 245.529_777_113_577_92),
    ] {
        let part = notched_arc_block();
        let (chain, v) = picks(&part);
        let mut all = chain.clone();
        all.push(v);
        let one = chamfer(&part, all, d)
            .unwrap_or_else(|e| panic!("{d}: {e:?}"))
            .done
            .body;
        assert_eq!(class(&one), Class::Solid, "{d}");
        let first = chamfer(&part, chain, d).unwrap().done.body;
        let two = chamfer(&first, vec![edge_at(&first, V_AT)], d)
            .unwrap()
            .done
            .body;
        assert!(
            rel(vol(&two), vol(&one)) < 1e-10,
            "{d}: {} {}",
            vol(&two),
            vol(&one)
        );
        assert!(rel(vol(&one), pin) < 1e-9, "{d}: {}", vol(&one));
    }
}

/// Past the size at which the chain's chamfer takes the whole wall `PQ` and some of the V's edge
/// (over 0.5; 0.6 to 1.59 build), the one feature is still the chain then the V. The pin refuses
/// it: its turns would cut into each other's edges. Refused here too until row `PF9482`: the arc's
/// rail runs on past `P` and leaves across the V's edge, picked too, before it meets the end plane.
///
/// The volumes are the block's less an integral over its outline of the deeper of the two
/// chamfers' depths, `d` less the distance to the chamfered wall, each chamfer cut at its far end
/// by the end face's plane. The same integral gives the pin's volumes at 0.4 to 0.5 and the
/// chain's own at 1.2 (242.94623865939252, recorded by a pin probe).
#[test]
fn chamfers_past_the_short_wall_build_as_two_features_do() {
    let part = notched_arc_block();
    let (chain, v) = picks(&part);
    let mut all = chain.clone();
    all.push(v);
    for (d, want) in [
        (0.6, 244.953_795_56),
        (1.2, 240.436_945_84),
        (1.5, 237.310_457_00),
    ] {
        let one = chamfer(&part, all.clone(), d)
            .unwrap_or_else(|e| panic!("{d}: {e:?}"))
            .done
            .body;
        assert_eq!(class(&one), Class::Solid, "{d}");
        assert!((vol(&one) - want).abs() < 1e-7, "{d}: {}", vol(&one));
    }
    let alone = chamfer(&part, chain, 1.2).unwrap().done.body;
    assert_eq!(class(&alone), Class::Solid);
    assert!(
        rel(vol(&alone), 242.946_238_659_392_52) < 1e-9,
        "{}",
        vol(&alone)
    );
    let two = chamfer(&alone, vec![edge_at(&alone, V_AT)], 1.2)
        .unwrap()
        .done
        .body;
    assert!((vol(&two) - 240.436_945_84).abs() < 1e-7, "{}", vol(&two));
}

/// Rounds past the short wall, the one feature: as the chamfers, refused until row `PF9482`. The
/// volumes are the same integral with each round's depth, `d - sqrt(d^2 - (d - w)^2)` at `w` from
/// the wall, taken to 2e-6.
#[test]
fn rounds_past_the_short_wall_take_what_each_alone_takes() {
    let part = notched_arc_block();
    let (mut all, v) = picks(&part);
    all.push(v);
    for (d, want) in [(0.6, 245.873_169_10), (1.2, 243.849_664_60)] {
        let ask = BlendAsk {
            edges: all.clone(),
            size: Size::Radius(mm(d)),
            section: Section::Circle,
        };
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let one = blend_with(&part, &[ask], &BlendOptions::default(), &mut cx)
            .unwrap_or_else(|e| panic!("{d}: {e:?}"))
            .done
            .body;
        assert_eq!(class(&one), Class::Solid, "{d}");
        assert!((vol(&one) - want).abs() < 5e-6, "{d}: {}", vol(&one));
    }
}

/// Rounds 0.4 there: the pin refuses them (`TooLarge`, bands overlapping); scx builds them,
/// a solid, the same as the chain rounded and then the V on what it left (the crossing is
/// past both edges' free ends, so neither ball rolls on what the other takes off, as for
/// #22798's rounds built in turns).
#[test]
fn rounds_overlapping_near_free_ends_build_as_the_chain_then_the_v() {
    let part = notched_arc_block();
    let (chain, v) = picks(&part);
    let round = |b: &Brep, edges: Vec<EdgeId>| {
        let ask = BlendAsk {
            edges,
            size: Size::Radius(mm(0.4)),
            section: Section::Circle,
        };
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend_with(b, &[ask], &BlendOptions::default(), &mut cx)
            .unwrap()
            .done
            .body
    };
    let mut all = chain.clone();
    all.push(v);
    let one = round(&part, all);
    assert_eq!(class(&one), Class::Solid);
    let first = round(&part, chain);
    let two = round(&first, vec![edge_at(&first, V_AT)]);
    assert_eq!(class(&two), Class::Solid);
    assert!(
        rel(vol(&one), vol(&two)) < 1e-10,
        "{} {}",
        vol(&one),
        vol(&two)
    );
}
