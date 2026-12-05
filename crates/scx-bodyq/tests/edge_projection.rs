// Written for solidcorex. Apache-2.0.
//! A body's edges projected onto a sketch plane (research 88 ops slice 14; the pin's ops
//! `spline_projection` edge readers), on a cylinder whose rims and seam are known: a rim
//! seen along the axis is its circle, seen tilted its ellipse; the seam is parallel to no
//! cap plane and projects along the axis to a point; analytic rims keep their own reading
//! rather than the cylinder support's.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::along_common::doc;
use scx_bodyq::{
    circle_edge_projection, cylinder_edge_projection, edge_has_parallel_projection, project_edges,
    projected_edge,
};
use scx_brep::{EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Seg2, SketchImage, SketchPiece};
use scx_testkit::bodies::made::cylinder;

#[test]
fn a_cylinders_edges_project_onto_cap_and_tilted_planes() {
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(5.0),
        Length::from_mm(12.0),
        &doc(),
    )
    .unwrap();
    let body = &m.body;
    let cap = Frame::new(
        Point3::new(0.0, 0.0, 40.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let a: f64 = 0.5;
    let tilted = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -fmath::sin(a), fmath::cos(a)),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let (mut rims, mut seams) = (0, 0);
    for e in body.edges() {
        let id = e.id();
        let EdgeShape::Curve { curve, .. } = e.shape() else {
            panic!()
        };
        match curve {
            Curve::Circle(_) => {
                rims += 1;
                assert!(edge_has_parallel_projection(body, id, &cap));
                assert!(!edge_has_parallel_projection(body, id, &tilted));
                let read = project_edges(body, &cap, &[id]);
                let [Some(pieces)] = read.as_slice() else {
                    panic!("{read:?}")
                };
                assert!(
                    matches!(pieces.as_slice(), [SketchPiece::Seg(Seg2::Arc { radius, sweep, .. })]
                        if (*radius - 5.0).abs() < 1e-12 && (sweep.abs() - std::f64::consts::TAU).abs() < 1e-12),
                    "{pieces:?}"
                );
                let images = projected_edge(body, id, &tilted, 64, 1e6).unwrap().unwrap();
                assert!(
                    matches!(images.as_slice(), [SketchImage::Ellipse { minor, .. }] if (*minor - 5.0 * fmath::cos(a)).abs() < 1e-9),
                    "{images:?}"
                );
                assert_eq!(
                    circle_edge_projection(body, id, &tilted, 1e6).unwrap(),
                    Some(images)
                );
                // An analytic rim keeps its own reading, not the support's.
                assert_eq!(cylinder_edge_projection(body, id, &cap), None);
            }
            Curve::Line(_) => {
                seams += 1;
                assert!(!edge_has_parallel_projection(body, id, &cap));
                let images = projected_edge(body, id, &cap, 64, 1e6).unwrap().unwrap();
                assert!(
                    matches!(images.as_slice(), [SketchImage::Point(_)]),
                    "{images:?}"
                );
            }
            other => panic!("{other:?}"),
        }
    }
    assert_eq!((rims, seams), (2, 1));
    let missing = EdgeId::from_raw(9999);
    assert_eq!(project_edges(body, &cap, &[missing]), vec![None]);
    assert!(!edge_has_parallel_projection(body, missing, &cap));
    assert_eq!(projected_edge(body, missing, &cap, 64, 1e6).unwrap(), None);
}
