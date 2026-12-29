// Written for solidcorex. Apache-2.0.
//! Two edges opposite each other at a corner of four, blended in one request (row `PF11575`): the
//! upright of a box and the leaning edge of a loft on it whose top is turned, or two sides of the
//! outline where the loft stands on the box.
//!
//! The volumes of the first two edges are worked out apart from the kernel: the part is cut in
//! sections square to the leaning edge, each section's outline read from the box's planes and the
//! loft's bilinear walls, and the area outside either blend summed over the sections. A round's
//! outline there is the envelope of the balls whose centres are solved to touch both walls; a
//! chamfer's is the line between the points its size along each wall from the edge.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::loft::{Loft, Section as LoftSection, loft};
use scx_num::budget::Stop;
use scx_num::fmath::{cos, sin};
use scx_surface::blend::Section;

use crate::sc::{block, edges_at, frame, mm, polygon, union, vol, with_cx};

const UP: [f64; 3] = [0.0, 0.0, 1.0];
const X: [f64; 3] = [1.0, 0.0, 0.0];
/// The middle of the box's upright under the corner `(10, 10, 0)`.
const UPRIGHT: [f64; 3] = [10.0, 10.0, -5.0];

/// A box 20 x 20 x 10 under `z = 0` and on it a loft 12 high to a square of 14 turned by `turn`
/// degrees; with the middle of the loft's edge from `(10, 10, 0)`.
fn part(turn: f64) -> (Brep, [f64; 3]) {
    let (s, c) = (sin(turn.to_radians()), cos(turn.to_radians()));
    let base = [[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]];
    let top = base.map(|[x, y]: [f64; 2]| [0.7 * (x * c - y * s), 0.7 * (x * s + y * c)]);
    let sections = [
        LoftSection::new(frame([0.0; 3], UP, X), polygon(&base)),
        LoftSection::new(frame([0.0, 0.0, 12.0], UP, X), polygon(&top)),
    ];
    let above = with_cx(|cx| loft(&sections, &Loft::new(), cx).unwrap().body);
    let body = union(&block([-10.0, -10.0, -10.0], [20.0, 20.0, 10.0]), &above);
    let middle = [0.5 * (10.0 + top[2][0]), 0.5 * (10.0 + top[2][1]), 6.0];
    (body, middle)
}

fn sampled<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The edges at `picks`, each with its own size, in one request.
fn at_once(b: &Brep, picks: &[([f64; 3], Size)]) -> Result<Brep, InsertError> {
    let asks: Vec<BlendAsk> = picks
        .iter()
        .map(|(at, size)| BlendAsk {
            edges: edges_at(b, &[*at]),
            size: size.clone(),
            section: match size {
                Size::Chamfer(_) => Section::Chord,
                _ => Section::Circle,
            },
        })
        .collect();
    sampled(|cx| blend(b, &asks, cx).map(|d| d.done.body))
}

fn round(r: f64) -> Size {
    Size::Radius(mm(r))
}

fn chamfer(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(mm(d)))
}

/// `b` is a clean solid of `faces` faces and volume `want` within `off`.
fn is(case: &str, b: &Brep, faces: usize, want: f64, off: f64) {
    let report = sampled(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
    assert_eq!(b.faces().len(), faces, "{case}");
    let v = vol(b);
    assert!((v - want).abs() < off, "{case}: {v}, {want}");
}

/// Rounds of one radius and of two, either edge picked first: the part less both rounds, and the
/// body that two requests make.
#[test]
fn an_upright_and_the_twisted_edge_over_it_are_rounded_in_one_request() {
    let (b, over) = part(15.0);
    for (below, above, want) in [
        (1.0, 1.0, 7461.1152),
        (2.0, 2.0, 7447.1577),
        (0.5, 1.5, 7459.3969),
    ] {
        let picks = [(UPRIGHT, round(below)), (over, round(above))];
        let case = format!("{below} and {above}");
        let one = at_once(&b, &picks).unwrap();
        is(&case, &one, 12, want, 1e-3);
        let turned = at_once(&b, &[picks[1].clone(), picks[0].clone()]).unwrap();
        is(&format!("{case}, turned"), &turned, 12, want, 1e-3);
        let two = at_once(&at_once(&b, &picks[..1]).unwrap(), &picks[1..]).unwrap();
        assert!((vol(&one) - vol(&two)).abs() < 1e-4, "{case}");
    }
}

/// Chamfers: the one on the loft's walls keeps its size along the whole edge, so it is cut
/// before the upright's. The other way round it takes 0.047 too much at 1, 0.33 at 2.
#[test]
fn an_upright_and_the_twisted_edge_over_it_are_chamfered_in_one_request() {
    let (b, over) = part(15.0);
    for (d, want) in [(1.0, 7454.3227), (2.0, 7419.9096)] {
        for picks in [[UPRIGHT, over], [over, UPRIGHT]] {
            let one = at_once(&b, &picks.map(|p| (p, chamfer(d)))).unwrap();
            is(&format!("{d}, {picks:?}"), &one, 12, want, 1e-3);
        }
    }
}

/// Two radii where every wall is flat: the axes of the two rounds pass apart.
#[test]
fn an_upright_and_the_edge_over_it_are_rounded_by_two_radii() {
    let (b, over) = part(0.0);
    let one = at_once(&b, &[(UPRIGHT, round(0.5)), (over, round(1.5))]).unwrap();
    is("0.5 and 1.5", &one, 12, 7497.9493, 1e-3);
}

/// Two sides of the outline the loft stands on, both on curved walls: the rounds are built
/// one after the other, and chamfers, each of which would move the other's edge, are refused.
#[test]
fn two_sides_of_a_twisted_foot_are_rounded_and_not_chamfered() {
    let (b, _) = part(8.0);
    let sides = [[0.0, 10.0, 0.0], [10.0, 0.0, 0.0]];
    let one = at_once(&b, &sides.map(|p| (p, round(1.0)))).unwrap();
    let first = at_once(&b, &[(sides[1], round(1.0))]).unwrap();
    let two = at_once(&first, &[(sides[0], round(1.0))]).unwrap();
    is("foot", &one, 12, vol(&two), 1e-4);
    assert!(at_once(&b, &sides.map(|p| (p, chamfer(1.0)))).is_err());
}
