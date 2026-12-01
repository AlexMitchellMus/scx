// Written for solidcorex. Apache-2.0.
//! The roll-on past a smooth seam (row `BL47b`) on a part made here.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, BlendFace, FaceEnd, Rib, Size, blend, faces, plan};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::{NetFit, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(profile: &[[f64; 2]], h: f64) -> Brep {
    let n = profile.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

/// The edge whose middle is nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    body.edges()
        .filter_map(|e| {
            if let EdgeShape::Curve { curve, interval } = e.shape() {
                Some(((curve.point(interval.mid()) - at).length(), e.id()))
            } else {
                None
            }
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

fn rounded(body: &Brep, edges: Vec<EdgeId>, r: f64) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut cx).unwrap().done.body
}

fn as_nurbs(body: &Brep, f: FaceId) -> Brep {
    let face = body.faces().find(|x| x.id() == f).unwrap();
    let b = face.uv_box().unwrap();
    let over = Extent2d::from_bounds(
        b.x_interval().min(),
        b.y_interval().min(),
        b.x_interval().max(),
        b.y_interval().max(),
    )
    .unwrap();
    let image = face.surface().to_nurbs(&over).unwrap();
    let mut draft = body.clone().into_draft();
    draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A rib's two end points.
fn rib_ends(rib: &Rib) -> [Point3; 2] {
    let over = rib.over();
    [rib.curve().point(over.min()), rib.curve().point(over.max())]
}

/// Whether two ribs end at the same two points, in either order.
fn same_ends(a: &Rib, b: &Rib) -> bool {
    let ([a0, a1], [b0, b1]) = (rib_ends(a), rib_ends(b));
    let near = |p: Point3, q: Point3| (p - q).length() <= 1e-6;
    (near(a0, b0) && near(a1, b1)) || (near(a0, b1) && near(a1, b0))
}

/// The faces on `e`.
fn faces_on(body: &Brep, e: EdgeId) -> Vec<FaceId> {
    body.edges()
        .find(|x| x.id() == e)
        .unwrap()
        .fins()
        .map(|f| f.face)
        .collect()
}

/// A prism whose oblique wall's top edge is rounded r 3, the round then given as NURBS, and
/// the front face's top edge, the front round's edge and the front wall edge asked r 1. The
/// round's axis runs oblique to the front plane, so the top edge's ball leaves the top across
/// the smooth seam before the join: B7 ends at the crossing and the roll-on piece runs from
/// there to the join on the front plane and the round (row `BL47b`).
#[test]
fn a_front_edge_rolls_on_from_the_seam_crossing_to_the_join_on_the_round() {
    let body = prism(&[[0.0, 0.0], [20.0, 0.0], [16.0, 10.0], [0.0, 10.0]], 10.0);
    let body = rounded(&body, vec![edge_at(&body, [18.0, 5.0, 10.0])], 3.0);
    let round = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let body = as_nurbs(&body, round);
    let e7 = edge_at(&body, [5.0, 0.0, 10.0]);
    let e9 = edge_at(&body, [20.0, 0.0, 3.0]);
    let (f7, f9) = (faces_on(&body, e7), faces_on(&body, e9));
    let front = *f7.iter().find(|f| f9.contains(f)).unwrap();
    let top = *f7.iter().find(|f| **f != front).unwrap();
    let on = |e: &scx_brep::Edge<'_, _>, a: FaceId, b: FaceId| {
        let fs: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        fs.contains(&a) && fs.contains(&b)
    };
    let e8 = body.edges().find(|e| on(e, round, front)).unwrap().id();
    // the smooth seam between the top and the round: a line at z = 10
    let seam = body.edges().find(|e| on(e, round, top)).unwrap();
    let EdgeShape::Curve { curve, interval } = seam.shape() else {
        panic!("the seam is a curve")
    };
    let (s0, s1) = (curve.point(interval.min()), curve.point(interval.max()));

    let ask = BlendAsk {
        edges: vec![e7, e8, e9],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let mut budget = Budget::new(10_000_000);
    let plan = plan(&body, &[ask], mm(1e-4), &mut budget, &Stop::new()).unwrap();
    let made: Vec<BlendFace> = faces(
        &body,
        &plan,
        0,
        mm(1e-4),
        NetFit::Exact,
        &mut budget,
        &Stop::new(),
    )
    .unwrap();
    let rides = |f: &BlendFace, s: FaceId| f.rails().iter().any(|r| r.face() == s);
    let b7 = made
        .iter()
        .find(|f| f.edge() == e7 && rides(f, top))
        .unwrap();
    let piece = made
        .iter()
        .find(|f| f.edge() == e7 && rides(f, round))
        .unwrap();
    let b8 = made.iter().find(|f| f.edge() == e8).unwrap();
    let seam_rib = |f: &BlendFace| {
        f.ends()
            .iter()
            .find_map(|x| match x {
                FaceEnd::Seam { rib, .. } => Some(rib.clone()),
                _ => None,
            })
            .unwrap()
    };
    let join_rib = |f: &BlendFace| -> Vec<Rib> {
        f.ends()
            .iter()
            .filter_map(|x| match x {
                FaceEnd::Join { rib, .. } => Some(rib.clone()),
                _ => None,
            })
            .collect()
    };
    // B7 ends and the piece starts on one section
    let (end7, start) = (seam_rib(b7), seam_rib(piece));
    assert!(same_ends(&end7, &start));
    // closed form: that section's ball touches the front plane (y = 0) and touches the top
    // on the seam line, where the top and the round share their tangent plane
    let [a, b] = rib_ends(&start);
    let (on_front, on_top) = if a.y.abs() < b.y.abs() {
        (a, b)
    } else {
        (b, a)
    };
    assert!(on_front.y.abs() <= 1e-6, "{on_front:?}");
    assert!((on_top.z - 10.0).abs() <= 1e-6, "{on_top:?}");
    let along = (s1 - s0) * (1.0 / (s1 - s0).length());
    let off = (on_top - s0) - along * (on_top - s0).dot(along);
    assert!(off.length() <= 1e-4, "{off:?}");
    // the ball's centre is 1 from the front and 1 below the top: the rib is a quarter
    // circle of radius 1, so its ends are sqrt 2 apart
    assert!(((on_top - on_front).length() - 2f64.sqrt()).abs() <= 1e-6);
    // the piece ends on B8's own section at the join
    let (piece_join, b8_join) = (join_rib(piece), join_rib(b8));
    assert!(
        piece_join
            .iter()
            .any(|x| b8_join.iter().any(|y| same_ends(x, y)))
    );
}
