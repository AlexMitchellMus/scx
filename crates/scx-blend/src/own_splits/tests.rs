// Written for solidcorex. Apache-2.0.
//! What comes out and what stays (the module docs' rules).
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, Imprint, Tool, boolean, imprint, split_faces};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

use super::{Clean, out};
use crate::corner::{BlendOptions, SetBack};
use crate::plan::BlendAsk;
use crate::{Chamfer, Size};

fn with_cx<T>(f: impl FnOnce(&mut scx_brep::op::Cx<'_>) -> T) -> T {
    f(&mut PlainCx::new().cx(&Document::default()))
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

fn block(o: [f64; 3], s: [f64; 3]) -> Brep {
    let f = frame(o, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    with_cx(|cx| scx_make::block(&f, s.map(Length::from_mm), cx))
        .unwrap()
        .body
}

/// The edge whose middle is nearest `at`.
fn near(b: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - at).length(),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|a, b| far(a.shape()).total_cmp(&far(b.shape())))
        .unwrap()
        .id()
}

/// `b` with its face that holds the middle of `edge` and lies on z = `z` split by the plane
/// through `o` with normal `n`.
fn split(b: &Brep, z: f64, o: [f64; 3], n: [f64; 3]) -> Brep {
    let on = |s: &Surface| match s {
        Surface::Plane(p) => {
            p.frame().z().as_vec().z.abs() > 0.9 && (p.frame().origin().z - z).abs() < 1e-9
        }
        _ => false,
    };
    let faces: Vec<_> = b
        .faces()
        .filter(|f| on(f.surface()))
        .map(scx_brep::Face::id)
        .collect();
    let tool = Surface::Plane(Plane::new(frame(o, n, [0.0, 0.0, 1.0])));
    with_cx(|cx| split_faces(b, &faces, &[Tool::Surface(&tool)], cx))
        .unwrap()
        .body
}

fn asks(edges: &[EdgeId], size: &Size, section: Section) -> Vec<BlendAsk> {
    edges
        .iter()
        .map(|&e| BlendAsk {
            edges: vec![e],
            size: size.clone(),
            section,
        })
        .collect()
}

fn radius(r: f64) -> Size {
    Size::Radius(Length::from_mm(r))
}

fn cleaned(b: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Option<Clean> {
    with_cx(|cx| out(b, asks, opts, cx))
}

fn plain(b: &Brep, edges: &[EdgeId]) -> Option<Clean> {
    cleaned(
        b,
        &asks(edges, &radius(1.0), Section::Circle),
        &BlendOptions::default(),
    )
}

/// A block whose top is split by x = 10: the front's top edge is in two pieces.
fn split_block() -> (Brep, [EdgeId; 2]) {
    let b = split(
        &block([0.0; 3], [20.0, 10.0, 10.0]),
        10.0,
        [10.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
    );
    let picks = [near(&b, [5.0, 0.0, 10.0]), near(&b, [15.0, 0.0, 10.0])];
    (b, picks)
}

/// The split goes, the two pieces are one edge, and the second ask with its only edge gone is
/// left out. The vertex the split ended at on the back stays: no asked edge is there.
#[test]
fn a_split_between_two_asked_edges_goes_and_they_are_one() {
    let (b, picks) = split_block();
    let c = plain(&b, &picks).unwrap();
    assert_eq!(
        (b.faces().len(), b.edges().len(), b.vertices().len()),
        (7, 15, 10)
    );
    assert_eq!(
        (
            c.body.faces().len(),
            c.body.edges().len(),
            c.body.vertices().len()
        ),
        (6, 13, 9)
    );
    let kept = picks[0].min(picks[1]);
    let place = usize::from(kept != picks[0]);
    assert_eq!(c.asks.len(), 1);
    assert_eq!(
        (c.asks[0].edges.clone(), c.places),
        (vec![kept], vec![place])
    );
}

/// Only one of the pieces asked, sizes that differ, a chamfer and a setback asked leave the
/// body as it is.
#[test]
fn what_is_not_this_step_s_is_left_alone() {
    let (b, picks) = split_block();
    let opts = BlendOptions::default();
    assert!(plain(&b, &picks[..1]).is_none());
    let mut mixed = asks(&picks, &radius(1.0), Section::Circle);
    mixed[1].size = radius(2.0);
    assert!(cleaned(&b, &mixed, &opts).is_none());
    let chamfer = Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0)));
    assert!(cleaned(&b, &asks(&picks, &chamfer, Section::Chord), &opts).is_none());
    let opts = BlendOptions {
        setbacks: vec![SetBack {
            edge: picks[0],
            vertex: None,
            distance: Length::from_mm(2.0),
        }],
        ..BlendOptions::default()
    };
    let same = asks(&picks, &radius(1.0), Section::Circle);
    assert!(cleaned(&b, &same, &opts).is_none());
}

/// Sizes that differ are no bar where no asked edges are joined: three meet at the block's
/// corner, where a split of the top ends.
#[test]
fn a_corner_of_three_asked_edges_loses_its_split_at_any_sizes() {
    let b = split(
        &block([0.0; 3], [20.0, 10.0, 10.0]),
        10.0,
        [0.0; 3],
        [1.0, -2.0, 0.0],
    );
    let picks = [
        near(&b, [10.0, 0.0, 10.0]),
        near(&b, [0.0, 5.0, 10.0]),
        near(&b, [0.0, 0.0, 5.0]),
    ];
    let mut three = asks(&picks, &radius(1.0), Section::Circle);
    three[1].size = radius(2.0);
    let c = cleaned(&b, &three, &BlendOptions::default()).unwrap();
    assert_eq!((c.body.faces().len(), c.body.edges().len()), (6, 12));
    assert_eq!((c.asks, c.places), (three, vec![0, 1, 2]));
}

/// The pin's `a_seam_from_a_corner_that_keeps_its_splits_stays_where_the_other_end_s_come_out`:
/// the stair twin's wall is split from its corner V = 0 to (0, 10, 0). With two asked edges at
/// each end the split stays, since the cliff's rim also ends at V.
#[test]
fn a_split_from_a_corner_that_keeps_its_splits_stays() {
    let part = with_cx(|cx| {
        boolean(
            &block([0.0, -10.0, -10.0], [10.0, 20.0, 10.0]),
            &block([0.0; 3], [10.0, 10.0, 10.0]),
            BooleanOp::Union,
            cx,
        )
    })
    .unwrap()
    .body;
    let tool = block([-5.0, 0.0, 0.0], [5.0, 10.0, 10.0]);
    let b = with_cx(|cx| imprint(&part, &tool, Imprint::EdgesAndFaces, cx))
        .unwrap()
        .body;
    let picks = [
        [0.0, -5.0, 0.0],
        [5.0, 0.0, 0.0],
        [0.0, 10.0, -5.0],
        [0.0, 10.0, 5.0],
    ]
    .map(|p| near(&b, p));
    assert!(plain(&b, &picks).is_none());
    // the two at the back alone take it out
    let c = plain(&b, &picks[2..]).unwrap();
    assert_eq!(c.body.faces().len() + 1, b.faces().len());
}

/// Two passes: a cylinder's wall in two halves by y = 0 and its caps by x = 0. The asked
/// pieces of the top's rim meet at one of the two splits between the halves, which the merge
/// leaves since the other is kept; the second pass holds that vertex, and the bottom's split,
/// where two pieces of its rim are asked, still comes out.
#[test]
fn a_split_the_merge_leaves_holds_its_vertex_only() {
    let disc = with_cx(|cx| {
        scx_make::cylinder(
            &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            Length::from_mm(10.0),
            Length::from_mm(10.0),
            cx,
        )
    })
    .unwrap()
    .body;
    let wall: Vec<_> = disc
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .map(scx_brep::Face::id)
        .collect();
    let tool = Surface::Plane(Plane::new(frame(
        [0.0; 3],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
    )));
    let b = with_cx(|cx| split_faces(&disc, &wall, &[Tool::Surface(&tool)], cx))
        .unwrap()
        .body;
    let b = split(&b, 10.0, [0.0; 3], [1.0, 0.0, 0.0]);
    let b = split(&b, 0.0, [0.0; 3], [1.0, 0.0, 0.0]);
    let counts = |b: &Brep| (b.faces().len(), b.edges().len(), b.vertices().len());
    assert_eq!(counts(&b), (6, 12, 8));
    let h = 10.0 * core::f64::consts::FRAC_1_SQRT_2;
    let top = [near(&b, [h, h, 10.0]), near(&b, [h, -h, 10.0])];
    let bottom = [near(&b, [h, h, 0.0]), near(&b, [-h, h, 0.0])];
    assert!(plain(&b, &top).is_none());
    let c = plain(&b, &[top[0], top[1], bottom[0], bottom[1]]).unwrap();
    assert_eq!(counts(&c.body), (5, 10, 7));
    assert_eq!(c.asks.len(), 3);
}
