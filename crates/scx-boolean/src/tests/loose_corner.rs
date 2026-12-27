// Written for solidcorex. Apache-2.0.
//! Row `PF10178`: a corner of wide recorded accuracy holds the points in its box, not the wires
//! and faces that pass there. The unit block's corner at the origin records `d`; what a Boolean
//! makes of a wire or a small block near it is what it makes beside the block as built.

use scx_brep::{Brep, Document};
use scx_num::cert::{Basis, Recorded};
use scx_num::units::{Accuracy, Length};

use super::wire_operands::{run, segment, wires};
use super::{cuboid, pt, unit};
use crate::BooleanOp;

const OPS: [BooleanOp; 3] = [BooleanOp::Union, BooleanOp::Subtract, BooleanOp::Intersect];

/// The unit block, its corner at the origin recording `d`.
fn loose(d: f64, doc: Document) -> Brep {
    let block = unit(doc);
    let corner = block
        .vertices()
        .find(|v| v.point() == pt([0.0; 3]))
        .unwrap();
    let mut draft = block.edit();
    draft.vertex_mut(corner.id()).unwrap().accuracy = Some(std::sync::Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(d)).unwrap(),
        basis: Basis::Measured,
    }));
    draft.finish(&doc).unwrap().0
}

/// The review's rows: a wire along x in the void below the block, `by` of `d` off it both ways,
/// its middle in the corner's box where `by` is under one. A union keeps it whole in either
/// order; the other operations do with it what they do beside the plain block.
#[test]
fn a_wire_past_a_loose_corner_stays() {
    let doc = Document::default();
    for d in [4e-5, 1e-3, 0.1] {
        let block = loose(d, doc);
        for by in [0.75, 0.95, 1.1] {
            let w = segment([-0.4, -by * d, -by * d], [0.4, -by * d, -by * d], doc);
            for (a, b, wire_first) in [(&block, &w, false), (&w, &block, true)] {
                let name = format!("{d} {by} wire first {wire_first}");
                let out = run(a, b, BooleanOp::Union, doc);
                let got = wires(&out);
                assert_eq!((out.edges().len(), got.len()), (13, 1), "{name}");
                assert!(
                    (got[0].0 - 0.8).abs() < 1e-9 && !got[0].1,
                    "{name}: {got:?}"
                );
                // in the void: a subtraction keeps the first operand's, an intersection none
                let cut = run(a, b, BooleanOp::Subtract, doc);
                assert_eq!(wires(&cut).len(), usize::from(wire_first), "{name}");
                assert!(
                    wires(&run(a, b, BooleanOp::Intersect, doc)).is_empty(),
                    "{name}"
                );
            }
        }
    }
}

/// A wire that does run along the block's edge at the corner is the edge the result has: a union
/// adds none, whether the corner's box holds its middle, all of it or neither.
#[test]
fn a_wire_along_an_edge_of_a_loose_corner_is_that_edge() {
    let doc = Document::default();
    for d in [4e-5, 0.1, 0.6] {
        let block = loose(d, doc);
        for to in [1.0, 0.5, 0.05] {
            let w = segment([0.0; 3], [to, 0.0, 0.0], doc);
            for (a, b) in [(&block, &w), (&w, &block)] {
                let out = run(a, b, BooleanOp::Union, doc);
                assert_eq!(
                    (out.edges().len(), wires(&out).len()),
                    (12, 0),
                    "{d} to {to}"
                );
            }
        }
    }
}

/// A small block near the corner, farther from it than its record but in its box: in the void,
/// in the block, and standing on or sunk into a face. Every operation gives the faces it gives
/// beside the plain block.
#[test]
fn a_small_block_in_a_loose_corners_box_is_placed() {
    let doc = Document::default();
    // (from, to, the faces of a union, of the block less it, of it less the block, common)
    let (lo, hi) = (0.3, 0.39);
    let rows = [
        ([-hi; 3], [-lo; 3], [12, 6, 6, 0]),
        ([lo; 3], [hi; 3], [6, 12, 0, 6]),
        ([lo, lo, -0.09], [hi, hi, 0.0], [11, 6, 6, 0]),
        ([lo, lo, 0.0], [hi, hi, 0.09], [6, 11, 0, 6]),
    ];
    for block in [unit(doc), loose(0.4, doc)] {
        for (from, to, want) in rows {
            let small = cuboid(from, to, doc);
            let faces = |a: &Brep, b: &Brep, op| run(a, b, op, doc).faces().len();
            let [union, cut, common] = OPS.map(|op| faces(&block, &small, op));
            let less = faces(&small, &block, BooleanOp::Subtract);
            assert_eq!([union, cut, less, common], want, "{from:?}");
            assert_eq!(faces(&small, &block, BooleanOp::Union), want[0], "{from:?}");
            assert_eq!(
                faces(&small, &block, BooleanOp::Intersect),
                want[3],
                "{from:?}"
            );
        }
    }
}
