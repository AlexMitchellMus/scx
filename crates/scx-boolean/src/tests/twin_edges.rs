// Written for solidcorex. Apache-2.0.
//! [`glue_twins`] (PF2237): two straight edges of one shape between the same two vertices,
//! one face bounding each in opposite senses, are one edge of the two faces; the same sense,
//! or another shape, stays two edges.

use scx_brep::{Document, Draft, EdgeGeom, EdgeId, EdgeShape};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;

use super::cuboid;
use crate::build::glue_twins;

/// A unit block's draft with its first edge split into twins: the second face's use moved to
/// a new edge of `shape` (the old one's when `None`), its sense flipped when `flip`. Gives
/// the draft, the old edge and the new one.
fn twinned(shape: Option<fn(&EdgeShape) -> EdgeShape>, flip: bool) -> (Draft, EdgeId, EdgeId) {
    let doc = Document::default();
    let mut draft = cuboid([0.0; 3], [1.0; 3], doc).edit();
    let (old, ends, own, second) = {
        let e = draft.edges().next().unwrap();
        let fins: Vec<_> = e.fins().collect();
        assert_eq!(fins.len(), 2);
        (e.id(), e.ends(), e.shape().cloned().unwrap(), fins[1])
    };
    let made = shape.map_or_else(|| own.clone(), |f| f(&own));
    let new = draft.add_edge(EdgeGeom::new(made, ends)).unwrap();
    draft
        .edit_face(second.face, |r| {
            for u in r.loops.iter_mut().flat_map(|lp| lp.uses.iter_mut()) {
                if u.edge == old {
                    u.edge = new;
                    if flip {
                        u.sense = match u.sense {
                            Sense::Forward => Sense::Reversed,
                            Sense::Reversed => Sense::Forward,
                        };
                    }
                }
            }
        })
        .unwrap();
    (draft, old, new)
}

fn fins(draft: &Draft, e: EdgeId) -> Option<usize> {
    draft.edge(e).map(|v| v.fins().count())
}

#[test]
fn twin_straight_edges_used_in_opposite_senses_are_one_edge() {
    let (mut draft, old, new) = twinned(None, false);
    let before = draft.edges().count();
    assert_eq!((fins(&draft, old), fins(&draft, new)), (Some(1), Some(1)));
    glue_twins(&mut draft).unwrap();
    assert_eq!(draft.edges().count(), before - 1);
    let kept = [old, new]
        .into_iter()
        .filter_map(|e| fins(&draft, e))
        .collect::<Vec<_>>();
    assert_eq!(kept, [2], "one edge of the two faces");
}

#[test]
fn twin_straight_edges_used_in_one_sense_stay_apart() {
    let (mut draft, old, new) = twinned(None, true);
    glue_twins(&mut draft).unwrap();
    assert_eq!((fins(&draft, old), fins(&draft, new)), (Some(1), Some(1)));
}

#[test]
fn straight_edges_of_different_shapes_stay_apart() {
    let longer = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => EdgeShape::Curve {
            curve: curve.clone(),
            interval: Extent1d::new(interval.min(), interval.max() + 1e-3).unwrap(),
        },
        EdgeShape::Collapsed => EdgeShape::Collapsed,
    };
    let (mut draft, old, new) = twinned(Some(longer), false);
    glue_twins(&mut draft).unwrap();
    assert_eq!((fins(&draft, old), fins(&draft, new)), (Some(1), Some(1)));
}
