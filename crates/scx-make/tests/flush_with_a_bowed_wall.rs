// Written for solidcorex. Apache-2.0.
//! A box whose side runs beside a bowed wall of a block, the two up to 5e-4 apart, their feet on
//! one floor (PF11658). Where the wall's foot is recorded to 0.01 the box's straight edge and the
//! foot are one edge, and the line kept for both stands off the wall, a net, by its bow: that
//! distance is the edge's record. Where the foot is recorded exact the two are two edges and the
//! sliver between them is cut as drawn.
//!
//! Every volume is the drawn section's area over the height.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Proofs, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

const HEIGHT: f64 = 5.0;
/// How far the foot of the wall is recorded to, where it is loose.
const LOOSE: f64 = 0.01;

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn line(start: Point2, end: Point2) -> Segment {
    Segment::Line { start, end }
}

fn prism(sides: Vec<Segment>) -> Brep {
    let doc = Document::default();
    let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
    let span = Span::new(Length::ZERO, Length::from_mm(HEIGHT));
    let cx = &mut PlainCx::new();
    extrude(&region, &Frame::WORLD, span, &mut cx.cx(&doc))
        .unwrap()
        .body
}

/// The block 10 by 10 whose wall at x = 10 leaves that plane by `bow` times a cubic: to one
/// side all along, or out over its first half and in over its second.
fn block(bow: f64, turns: bool) -> Brep {
    let second = if turns { -bow } else { bow };
    prism(vec![
        line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::Cubic {
            start: p(10.0, 0.0),
            c1: p(10.0 + bow, 10.0 / 3.0),
            c2: p(10.0 + second, 20.0 / 3.0),
            end: p(10.0, 10.0),
        },
        line(p(10.0, 10.0), p(0.0, 10.0)),
        line(p(0.0, 10.0), p(0.0, 0.0)),
    ])
}

/// The box from x = 4 to the plane x = 10, longer than the block along y.
fn tool() -> Brep {
    let at = [p(4.0, -5.0), p(10.0, -5.0), p(10.0, 15.0), p(4.0, 15.0)];
    let to = at.iter().cycle().skip(1);
    prism(at.iter().zip(to).map(|(a, b)| line(*a, *b)).collect())
}

/// `body` with the wall's two curved feet recorded to [`LOOSE`].
fn loosened(body: &Brep) -> Brep {
    let feet: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve: Curve::Nurbs(n), .. } if n.degree() == 3)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(feet.len(), 2);
    let mut d = body.edit();
    for e in feet {
        d.edge_mut(e).unwrap().accuracy = Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(LOOSE)).unwrap(),
            basis: Basis::Measured,
        }));
    }
    d.finish(&Document::default()).unwrap().0
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs) -> Result<f64, BooleanError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = boolean(a, b, op, cx)?;
    let found = scx_check::check(&made.body, cx, Scope::Full).unwrap();
    assert_eq!(found.class, Class::Solid, "{op:?} {proofs:?}: {found:?}");
    Ok(volume(&made.body))
}

/// The areas between the wall and the plane, out of the block's side of it and into it: the
/// cubic stands off it by `3 bow s (1 - s)`, turning by that times `1 - 2 s`, over a length
/// of 10.
fn lobes(bow: f64, turns: bool) -> [f64; 2] {
    if turns {
        [10.0 * 3.0 * bow / 32.0; 2]
    } else {
        [10.0 * bow / 2.0, 0.0]
    }
}

fn all_ways(turns: bool, loose: bool) {
    for bow in [6e-4, 2e-3] {
        let (drawn, tool) = (block(bow, turns), tool());
        let block = if loose { loosened(&drawn) } else { drawn };
        let [out, into] = lobes(bow, turns);
        let common = HEIGHT * (60.0 - into);
        let (whole, own) = (HEIGHT * (100.0 + out - into), HEIGHT * 120.0);
        // one edge for two may take either's side of the lobes
        let held = if loose { HEIGHT * (out + into) } else { 0.0 } + 1e-7;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for (a, b, op, want) in [
                (&block, &tool, BooleanOp::Intersect, common),
                (&tool, &block, BooleanOp::Intersect, common),
                (&block, &tool, BooleanOp::Subtract, whole - common),
                (&tool, &block, BooleanOp::Subtract, own - common),
                (&block, &tool, BooleanOp::Union, whole + own - common),
            ] {
                let got = run(a, b, op, proofs);
                // Between the one edge and the wall it stands for lies all that the box leaves of
                // the block past x = 10: refused by name, not dropped unsaid.
                if loose
                    && !turns
                    && op == BooleanOp::Subtract
                    && core::ptr::eq(a, &raw const block)
                {
                    let skin = |e: &BooleanError| {
                        matches!(
                            e,
                            BooleanError::Refused(BooleanRefusal::ThinnerThanResolution { .. })
                        )
                    };
                    assert!(
                        got.as_ref().is_err_and(skin),
                        "bow {bow} {proofs:?}: {got:?}"
                    );
                    continue;
                }
                let got = got.unwrap_or_else(|e| panic!("bow {bow} {op:?} {proofs:?}: {e}"));
                assert!(
                    (got - want).abs() <= held,
                    "bow {bow} {op:?} {proofs:?}: {got}, want {want} within {held}"
                );
            }
        }
    }
}

#[test]
fn a_loose_foot_bowed_out_is_the_boxs_edge() {
    all_ways(false, true);
}

#[test]
fn a_loose_foot_that_crosses_the_boxs_edge_is_that_edge_on_both_sides() {
    all_ways(true, true);
}

#[test]
fn an_exact_foot_bowed_out_is_cut_as_drawn() {
    all_ways(false, false);
}

#[test]
fn an_exact_foot_that_crosses_the_boxs_edge_is_cut_as_drawn() {
    all_ways(true, false);
}
