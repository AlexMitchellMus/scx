// Written for solidcorex. Apache-2.0.
//! The pin's T-4583 (`a_chain_round_that_rolls_onto_a_round_its_end_face_misses_names_the_size_that_builds`):
//! the prism of `(0, 0), (200, 0), (100, 100), (0, 100)`, 100 tall, its top front edge rounded
//! 90, leaves a strip of top 10 wide (`90 <= y <= 100`); the slanted face `x + y = 200` meets,
//! in one smooth chain, the front face below the round (an upright edge), the round (an arc)
//! and the strip (the top edge from `(110, 90, 100)` to `(100, 100, 100)`), and that chain is
//! rounded `r`.
//!
//! On the top edge the ball's section is the right-angle corner of the slanted face and the
//! strip: it touches the strip's plane at `y_e - r / sqrt 2`, on the strip only while
//! `r <= 10 sqrt 2`. Past that its rail lies past the strip's smooth edge all along, over the 90
//! round, and the round's end at `(100, 100, 100)` is cut off by the back face, which never meets
//! the 90 round: there is no face for it to end on. The pin (`rolled_end_unbuilt`,
//! `refuse_rolled_ends_unbuilt`) refuses 15, 30 and 60 as too large naming `10 sqrt 2` less its
//! fit margin (0.01) and builds that size and 14. scx builds the two sizes the pin builds and
//! refuses the three it refuses, without naming the size (row PF1900: `RibNeedsGeneral` at 15
//! and 30, `Unrolled` at 60).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::SQRT_2;

use scx_blend::{BlendAsk, BlendOptions, InsertError, Size, blend_with};
use scx_bodyq::closest_to_point;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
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

fn prism(plan: &[[f64; 2]], h: f64) -> Brep {
    let c: Vec<Point3> = [0.0, h]
        .iter()
        .flat_map(|&z| plan.iter().map(move |q| Point3::new(q[0], q[1], z)))
        .collect();
    let n = plan.len();
    let bottom: Vec<usize> = (0..n).rev().collect();
    let top: Vec<usize> = (n..2 * n).collect();
    let sides: Vec<Vec<usize>> = (0..n)
        .map(|i| vec![i, (i + 1) % n, n + (i + 1) % n, n + i])
        .collect();
    let mut rings: Vec<&[usize]> = vec![&bottom, &top];
    rings.extend(sides.iter().map(Vec::as_slice));
    scx_make::polyhedron(&c, &rings, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let at = Point3::new(p[0], p[1], p[2]);
    let near = closest_to_point(b, &[], &edges, at, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    assert!(near.distance.mm() < 1e-3, "{p:?}: {near:?}");
    match near.member {
        scx_brep::Entity::Edge(e) => e,
        other => panic!("{p:?}: {other:?}"),
    }
}

fn rounded_or(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Brep, InsertError> {
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    with_cx(|cx| blend_with(b, &asks, &BlendOptions::default(), cx)).map(|d| d.done.body)
}

fn rounded(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Brep, String> {
    rounded_or(b, edges, r).map_err(|e| format!("{e:?}"))
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The part: the slanted prism with its top front edge rounded 90.
fn part() -> Brep {
    let b = prism(
        &[[0.0, 0.0], [200.0, 0.0], [100.0, 100.0], [0.0, 100.0]],
        100.0,
    );
    let e = edge_at(&b, [100.0, 0.0, 100.0]);
    rounded(&b, vec![e], 90.0).unwrap()
}

/// The slanted face's three edges.
fn chain_edges(b: &Brep) -> Vec<EdgeId> {
    let h = 45.0 * SQRT_2;
    [
        [110.0 + h, 90.0 - h, 10.0 + h],
        [200.0, 0.0, 5.0],
        [105.0, 95.0, 100.0],
    ]
    .map(|p| edge_at(b, p))
    .to_vec()
}

/// The slanted face's chain rounded `r`.
fn chain(b: &Brep, r: f64) -> Result<Brep, String> {
    rounded(b, chain_edges(b), r)
}

/// The radius the pin names for the chain: `10 sqrt 2` less its fit margin.
const NAMED: f64 = 10.0 * SQRT_2 - 0.01;

/// The pin builds 14 and the size it names, each one sound solid less than the part; the larger
/// round takes more.
#[test]
fn a_chain_round_whose_rail_stays_on_the_strip_builds() {
    let b = part();
    let before = vol(&b);
    let mut last = before;
    for r in [14.0, NAMED] {
        let c = chain(&b, r).unwrap_or_else(|e| panic!("r {r}: {e}"));
        let class = with_cx(|cx| scx_check::check(&c, cx, Scope::Full).unwrap().class);
        assert_eq!(class, Class::Solid, "r {r}");
        let v = vol(&c);
        assert!(v < last, "r {r}: {v} after {last}");
        last = v;
    }
}

/// The pin refuses the chain at 15, 30 and 60 as too large, naming [`NAMED`]: scx refuses all
/// three, but not naming the size the chain takes.
#[test]
fn a_chain_round_past_the_strip_is_refused() {
    let b = part();
    for r in [15.0, 30.0, 60.0] {
        assert!(chain(&b, r).is_err(), "r {r}");
    }
}

/// The pin's refusal names the size that builds: [`NAMED`], or up to `sqrt 2` times its
/// tolerance (1e-4) more, the bisection's reading of a contact off the strip (PF1900).
#[test]
fn a_chain_round_past_the_strip_is_refused_naming_the_size_that_builds() {
    let b = part();
    let mut failed = Vec::new();
    for r in [15.0, 30.0, 60.0] {
        match rounded_or(&b, chain_edges(&b), r) {
            Err(InsertError::TooLarge { fits, .. })
                if (NAMED - 1e-9..=NAMED + SQRT_2 * 1e-4).contains(&fits) => {}
            other => failed.push(format!("r {r}: {:?}", other.map(|_| ()))),
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The strip's slanted top edge and the top's edge x = 0, in one blend. They share no vertex,
/// but the x = 0 edge's ends lie on the strip, the face the slanted edge's round rolls off,
/// so the pin's `round_apart` takes them as not apart and asks `rolled_end_unbuilt` though
/// the slanted edge's faces are prismatic (two planes).
fn top_and_left(b: &Brep) -> Vec<EdgeId> {
    [[105.0, 95.0, 100.0], [0.0, 95.0, 100.0]]
        .map(|p| edge_at(b, p))
        .to_vec()
}

/// The pin refuses the two rounds at 15 and 30 as too large on the slanted edge, naming
/// 14.132192192 (`RailLeavesFace`, the pin probe): [`NAMED`] within the bisection's reading,
/// as for the chain.
#[test]
fn rounds_apart_by_vertex_but_on_the_strip_are_refused_naming_the_size_that_builds() {
    let b = part();
    let top = edge_at(&b, [105.0, 95.0, 100.0]);
    for r in [15.0, 30.0] {
        match rounded_or(&b, top_and_left(&b), r) {
            Err(InsertError::TooLarge { edge, fits, .. }) => {
                assert_eq!(edge, top, "r {r}");
                assert!(
                    (NAMED - 1e-9..=NAMED + SQRT_2 * 1e-4).contains(&fits),
                    "r {r}: {fits}"
                );
            }
            other => panic!("r {r}: {:?}", other.map(|_| ())),
        }
    }
}

/// The top's edge x = 0 alone, rounded `r`: its rail on the side wall runs on past the strip's
/// end at y = 90 to the wall's rim, the 90 round's arc, at `y = 90 - sqrt(180 r - r^2)`, 13 to
/// 48 past an edge 10 long; the round is cut there by the 90 round's surface (PF1957). The
/// pin builds each size (the pin probe's volumes, which `(1 - pi / 4) r^2` over the edge's 10
/// plus a quadrature of the corner past the strip under the 90 round's surface matches to 2e-4).
#[test]
fn the_top_edge_round_runs_on_down_the_side_wall_to_the_rim() {
    let b = part();
    let left = edge_at(&b, [0.0, 95.0, 100.0]);
    for (r, pin) in [
        (1.0, 1187286.3909517785),
        (5.0, 1187167.7805861540),
        (9.0, 1186819.9374920567),
        (14.0, 1185979.7663908040),
        (30.0, 1179465.9627335849),
    ] {
        let c = rounded(&b, vec![left], r).unwrap_or_else(|e| panic!("r {r}: {e}"));
        let class = with_cx(|cx| scx_check::check(&c, cx, Scope::Full).unwrap().class);
        assert_eq!(class, Class::Solid, "r {r}");
        let v = vol(&c);
        assert!(
            (v - pin).abs() <= 1e-6,
            "r {r}: {v} against the pin's {pin}"
        );
    }
}

/// The pair at 14, both on the strip: the pin builds it (the pin probe), and so does scx now
/// its x = 0 round runs on to the rim.
#[test]
fn rounds_apart_by_vertex_but_on_the_strip_build_at_14() {
    let b = part();
    let c = rounded(&b, top_and_left(&b), 14.0).unwrap();
    let class = with_cx(|cx| scx_check::check(&c, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
    let v = vol(&c);
    let pin = 1184127.1505890898;
    assert!((v - pin).abs() <= 1e-6, "{v} against the pin's {pin}");
}
