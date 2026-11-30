// Written for solidcorex. Apache-2.0.
//! `edge_faces_along` on a block: the outward normals are the axes, so each face's number is
//! the direction's component along its axis, exactly.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_blend::edge_faces_along;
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
