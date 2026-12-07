// Written for solidcorex. Apache-2.0.
//! `edge_faces_along` on a block: the outward normals are the axes, so each face's number is
//! the direction's component along its axis, exactly.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_blend::{edge_faces_along, sides_kept_along_chains};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made;

fn block() -> Brep {
    made::block(
        &Frame::WORLD,
        [Length::from_mm(10.0); 3],
        &Document::default(),
    )
    .unwrap()
    .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

fn along(body: &Brep, e: EdgeId, dir: Vec3) -> [(FaceId, f64); 2] {
    edge_faces_along(body, e, dir, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

#[test]
fn a_block_edge_gives_each_face_the_direction_along_its_outward_normal() {
    let b = block();
    // the edge along x at y = 0, z = 10: between the top (+z) and the front (-y)
    let e = edge_at(&b, Point3::new(5.0, 0.0, 10.0));
    let up = along(&b, e, Vec3::new(0.0, 0.0, 1.0));
    let front = along(&b, e, Vec3::new(0.0, -1.0, 0.0));
    let mut ups: Vec<f64> = up.iter().map(|x| x.1).collect();
    ups.sort_by(f64::total_cmp);
    assert!(
        ups[0].abs() < 1e-12 && (ups[1] - 1.0).abs() < 1e-12,
        "{up:?}"
    );
    // the face up points out of is the one front does not, and the reverse
    let top = if up[0].1 > up[1].1 { up[0].0 } else { up[1].0 };
    let side = if front[0].1 > front[1].1 {
        front[0].0
    } else {
        front[1].0
    };
    assert_ne!(top, side);
    assert_eq!(up.map(|x| x.0), front.map(|x| x.0), "fin order");
    // a direction into the material points out of neither face
    let into = along(&b, e, Vec3::new(0.0, 1.0, -1.0));
    assert!(into.iter().all(|x| (x.1 + 1.0).abs() < 1e-12), "{into:?}");
    // a diagonal outward splits evenly
    let diag = along(&b, e, Vec3::new(0.0, -2.0, 3.0));
    let mut d: Vec<f64> = diag.iter().map(|x| x.1).collect();
    d.sort_by(f64::total_cmp);
    assert!(
        (d[0] - 2.0).abs() < 1e-12 && (d[1] - 3.0).abs() < 1e-12,
        "{diag:?}"
    );
}

/// Row PF1380: the pin's `faces_along` puts the face of the edge's blend edge use first, the
/// face whose loop, seen from outside, runs against the edge. A probe of the pin's
/// `edge_faces_along` on a block put that face first on all twelve edges, so where both faces
/// lean alike (a direction along the edge) a chamfer takes its first size on the same face as
/// in the pin. The test checks the same rule on every edge of scx's block: `n0 x d` (the first
/// face's outward normal across the edge's direction) points away from that face's middle.
#[test]
fn the_first_face_is_the_pins_the_one_whose_outer_loop_runs_against_the_edge() {
    let b = block();
    let axes = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(0.0, 0.0, -1.0),
    ];
    let mut edges = 0;
    for edge in b.edges() {
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let (mid, quarter) = (interval.mid(), 0.25 * interval.length());
        let m = curve.point(mid);
        let d = curve.point(mid + quarter) - curve.point(mid - quarter);
        // a direction along the edge: both faces lean alike (nought), a tie
        let tie = along(&b, edge.id(), d);
        assert!(tie.iter().all(|x| x.1.abs() < 1e-12), "{tie:?}");
        let first = tie[0].0;
        let n0 = axes
            .into_iter()
            .find(|&a| {
                let l = along(&b, edge.id(), a);
                l.iter().any(|x| x.0 == first && (x.1 - 1.0).abs() < 1e-12)
            })
            .unwrap();
        let centre = Point3::new(5.0, 5.0, 5.0) + n0 * 5.0;
        assert!(
            n0.cross(d).dot(centre - m) < 0.0,
            "edge at {m:?}: the first face (normal {n0:?}) runs with the edge"
        );
        edges += 1;
    }
    assert_eq!(edges, 12);
}

/// The pin's `tied_edges_sharing_a_face_keep_that_face_on_one_side` (#25844): the upright edges
/// either side of a block's face both lean alike along `+z` (both faces vertical), and their fins
/// give the shared face first on one and second on the other, so each on its own would take the
/// shared face's size on one edge and the other size on the other. Kept across the face they
/// share, both take it on the shared face; all four uprights keep the opposite faces alike.
#[test]
fn tied_edges_sharing_a_face_keep_that_face_on_one_side() {
    let b = made::block(
        &Frame::WORLD,
        [
            Length::from_mm(20.0),
            Length::from_mm(10.0),
            Length::from_mm(10.0),
        ],
        &Document::default(),
    )
    .unwrap()
    .body;
    let up = Vec3::new(0.0, 0.0, 1.0);
    let fl = edge_at(&b, Point3::new(0.0, 0.0, 5.0));
    let fr = edge_at(&b, Point3::new(20.0, 0.0, 5.0));
    let br = edge_at(&b, Point3::new(20.0, 10.0, 5.0));
    let bl = edge_at(&b, Point3::new(0.0, 10.0, 5.0));
    let leans = |edges: &[EdgeId]| -> Vec<(EdgeId, [(FaceId, f64); 2])> {
        edges.iter().map(|&e| (e, along(&b, e, up))).collect()
    };
    let shared_of = |a: [(FaceId, f64); 2], c: [(FaceId, f64); 2]| {
        [a[0].0, a[1].0]
            .into_iter()
            .find(|f| *f == c[0].0 || *f == c[1].0)
            .unwrap()
    };

    let pair = leans(&[fl, fr]);
    let shared = shared_of(pair[0].1, pair[1].1);
    // on its own, each edge takes its first fin's face: the shared face on one only
    assert_ne!(pair[0].1[0].0 == shared, pair[1].1[0].0 == shared);
    let first = sides_kept_along_chains(&b, &pair).unwrap();
    assert_eq!(first[0] == shared, first[1] == shared, "{first:?}");

    let all = leans(&[fl, fr, br, bl]);
    let back = shared_of(all[2].1, all[3].1);
    let first = sides_kept_along_chains(&b, &all).unwrap();
    assert_eq!(first[0] == shared, first[1] == shared, "{first:?}");
    assert_eq!(first[2] == back, first[3] == back, "{first:?}");
    assert_eq!(first[0] == shared, first[2] == back, "{first:?}");
}
