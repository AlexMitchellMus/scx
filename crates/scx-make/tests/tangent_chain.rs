// Written for solidcorex. Apache-2.0.
//! `scx_bodyq::tangent_edge_chain` and `curve_chain` on bodies that need a Boolean or an open
//! extrusion (the pin's `solidcore-ops` `tests/tangent_chain.rs`; `scx-bodyq`'s own tests
//! have neither, so these five ride here, where both are built):
//!
//! - `a_chain_stops_where_it_would_turn_over`: [`a_chain_stops_where_it_would_turn_over`];
//! - `a_sheet_s_one_face_edges_do_not_join`: [`a_sheets_one_face_edges_do_not_join`];
//! - `a_curve_chain_runs_on_where_a_blend_s_chain_stops`:
//!   [`a_curve_chain_runs_on_where_a_blends_chain_stops`];
//! - `one_pick_follows_the_boss_rim_at_any_part_size`:
//!   [`one_pick_follows_the_boss_rim_at_any_part_size`];
//! - `walls_at_the_asked_angle_are_listed_undecided`: already covered by
//!   `scx-bodyq` `tests/face_chain.rs::the_angle_decides_a_kink` (the same prism, 0.3 degrees).
//!
//! Every expectation is read off the construction, never off scx's own output: the stadium
//! boss's top rim is the four edges of its cap, its base outline at z = 10 the edges lying in
//! that plane about the boss's own footprint.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeSet;

use scx_bodyq::{curve_chain, tangent_edge_chain};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_make::{Span, extrude, extrude_sheet};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Region, Segment};

/// The stadium's height.
const H: f64 = 4.0;
/// SolidCraft's smooth-edge angle, the caller's: half a degree.
const ANGLE: f64 = 0.5 * core::f64::consts::PI / 180.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn doc() -> Document {
    Document::default()
}

/// A stadium outline: two straights `2 half` long, between half circles of radius `r`
/// about `(+-half, cy)`, counter-clockwise from `(-half, cy - r)`.
fn stadium_segments(half: f64, r: f64, cy: f64) -> Vec<Segment> {
    vec![
        Segment::line(p(-half, cy - r), p(half, cy - r)),
        Segment::arc(
            p(half, cy),
            p(half, cy - r),
            p(half, cy + r),
            Sense::Forward,
        ),
        Segment::line(p(half, cy + r), p(-half, cy + r)),
        Segment::arc(
            p(-half, cy),
            p(-half, cy + r),
            p(-half, cy - r),
            Sense::Forward,
        ),
    ]
}

fn at(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The 50 x 10 stadium boss about y = 0, from z = 10 to 20.
fn boss() -> Brep {
    let d = doc();
    let region = Region::new(stadium_segments(20.0, 5.0, 0.0), vec![], d.resolution()).unwrap();
    extrude(
        &region,
        &at(10.0),
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

fn plate(x: [f64; 2], y: [f64; 2]) -> Brep {
    let d = doc();
    let seg = |a: Point2, b: Point2| Segment::line(a, b);
    let c = [p(x[0], y[0]), p(x[1], y[0]), p(x[1], y[1]), p(x[0], y[1])];
    let outer = (0..4).map(|i| seg(c[i], c[(i + 1) % 4])).collect();
    let region = Region::new(outer, vec![], d.resolution()).unwrap();
    extrude(
        &region,
        &at(0.0),
        Span::new(mm(0.0), mm(10.0)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    let d = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

fn chain(body: &Brep, pick: EdgeId) -> scx_bodyq::EdgeChain {
    tangent_edge_chain(
        body,
        &[pick],
        &[],
        scx_bodyq::ChainAngles::one(ANGLE),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn curves(body: &Brep, pick: EdgeId) -> Vec<EdgeId> {
    curve_chain(body, &[pick], ANGLE, &Stop::new()).unwrap()
}

/// The straight edge of `body` between `a` and `b` (either way round).
fn straight(body: &Brep, a: [f64; 3], b: [f64; 3]) -> EdgeId {
    let near = |v: Point3, q: [f64; 3]| v.distance(Point3::new(q[0], q[1], q[2])) < 1e-9;
    body.edges()
        .find(|e| {
            let (s, t) = (e.start().point(), e.end().point());
            (near(s, a) && near(t, b)) || (near(s, b) && near(t, a))
        })
        .map_or_else(
            || panic!("no edge between {a:?} and {b:?}"),
            scx_brep::Edge::id,
        )
}

/// Whether both ends of `e` are at height `z`.
fn at_z(body: &Brep, e: EdgeId, z: f64) -> bool {
    let e = body.edge(e).unwrap();
    [e.start().point(), e.end().point()]
        .iter()
        .all(|q| (q.z - z).abs() < 1e-9)
}

fn set(v: &[EdgeId]) -> BTreeSet<EdgeId> {
    v.iter().copied().collect()
}

/// A plate 80 x 40 x 10 at y >= 0 with the boss on its top about y = 0, so the boss's front
/// half overhangs the plate's front face. The boss's base outline at z = 10 is concave where
/// it stands on the plate (the back straight and the back halves of its end arcs) and convex
/// where it overhangs (the boss's underside meets its wall). At (+-25, 0, 10) each end arc's
/// back quarter runs on tangentially into its front quarter, of the other convexity: a pick
/// of the back straight chains the back straight and the two back quarters, and stops there.
fn overhung() -> Brep {
    union(&plate([-40.0, 40.0], [0.0, 40.0]), &boss())
}

#[test]
fn a_chain_stops_where_it_would_turn_over() {
    let b = overhung();
    let back = straight(&b, [20.0, 5.0, 10.0], [-20.0, 5.0, 10.0]);
    let front = straight(&b, [-20.0, -5.0, 10.0], [20.0, -5.0, 10.0]);
    let got = chain(&b, back);
    assert!(got.undecided.is_empty(), "{got:?}");
    assert_eq!(got.edges[0], back);
    assert_eq!(got.edges.len(), 3, "{got:?}");
    for &e in &got.edges {
        let e = b.edge(e).unwrap();
        for q in [e.start().point(), e.end().point()] {
            // each end is on the base outline's back half: z = 10, y >= 0
            assert!((q.z - 10.0).abs() < 1e-9 && q.y > -1e-9, "{q:?}");
        }
    }
    assert!(!got.edges.contains(&front), "{got:?}");
}

/// The stadium as a sheet (extruded without caps): its top edges have one face each, so a
/// pick of one chains nothing more: an edge not between two faces does not join.
fn stadium_sheet() -> Brep {
    let d = doc();
    let profile = Polycurve::new(stadium_segments(10.0, 5.0, 5.0), d.resolution()).unwrap();
    // the polycurve is closed, so the sheet is a tube open at both ends
    assert!(profile.closed());
    extrude_sheet(
        &profile,
        &at(0.0),
        Span::new(mm(0.0), mm(H)),
        &mut PlainCx::new().cx(&d),
    )
    .unwrap()
    .body
}

#[test]
fn a_sheets_one_face_edges_do_not_join() {
    let b = stadium_sheet();
    let front = straight(&b, [-10.0, 0.0, H], [10.0, 0.0, H]);
    let got = chain(&b, front);
    assert_eq!(got.edges, vec![front], "{got:?}");
    assert!(got.undecided.is_empty(), "{got:?}");
}

/// A curve chain does not care for the faces: the sheet stadium's one-face top edges chain
/// (a blend's chain does not), and so does the overhanging boss's whole base outline,
/// concave and convex (a blend's chain stops where it would turn over).
#[test]
fn a_curve_chain_runs_on_where_a_blends_chain_stops() {
    let sheet = stadium_sheet();
    let front = straight(&sheet, [-10.0, 0.0, H], [10.0, 0.0, H]);
    let got = curves(&sheet, front);
    assert_eq!(got[0], front);
    // the top outline is the four segments' rims, each at height H, one edge a segment
    let top: Vec<EdgeId> = sheet
        .edges()
        .map(scx_brep::Edge::id)
        .filter(|&e| at_z(&sheet, e, H))
        .collect();
    assert_eq!(top.len(), 4, "{top:?}");
    assert_eq!(set(&got), set(&top), "{got:?}");

    let b = overhung();
    let back = straight(&b, [20.0, 5.0, 10.0], [-20.0, 5.0, 10.0]);
    let front = straight(&b, [-20.0, -5.0, 10.0], [20.0, -5.0, 10.0]);
    let got = curves(&b, back);
    assert!(got.contains(&front), "{got:?}");
    for &e in &got {
        assert!(at_z(&b, e, 10.0), "{e:?} is off the base outline");
    }
}

/// A boss on a plate of side 140, 145 and 250 (SolidCraft's
/// `one_chamfer_pick_follows_the_tangent_chain_at_any_part_size`, its #2672): one pick on the
/// boss's top straight edge chains the boss's whole top rim, the edges at z = 20, at every
/// plate size.
#[test]
fn one_pick_follows_the_boss_rim_at_any_part_size() {
    for side in [140.0, 145.0, 250.0] {
        let h = side / 2.0;
        let b = union(&plate([-h, h], [-h, h]), &boss());
        let back = straight(&b, [20.0, 5.0, 20.0], [-20.0, 5.0, 20.0]);
        let got = chain(&b, back);
        assert!(got.undecided.is_empty(), "plate {side}: {got:?}");
        // the rim is every edge of the boss's cap, which lie at z = 20 and nowhere else
        let rim: Vec<EdgeId> = b
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&e| at_z(&b, e, 20.0))
            .collect();
        assert!(rim.len() >= 4, "plate {side}: {rim:?}");
        assert_eq!(set(&got.edges), set(&rim), "plate {side}: {got:?}");
        assert_eq!(got.edges[0], back);
    }
}
