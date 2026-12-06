// Written for solidcorex. Apache-2.0.
//! A body's edges projected onto a sketch plane (research 88 ops slice 14; the pin's ops
//! `spline_projection` edge readers), on a cylinder whose rims and seam are known: a rim
//! seen along the axis is its circle, seen tilted its ellipse; the seam is parallel to no
//! cap plane and projects along the axis to a point; analytic rims keep their own reading
//! rather than the cylinder support's.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::along_common::doc;
use scx_bodyq::{
    circle_edge_projection, cylinder_edge_projection, edge_has_parallel_projection,
    end_tangent_circle_projection, project_edges, projected_edge,
};
use scx_brep::op::PlainCx;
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
    let d = doc();
    let mut plain = PlainCx::new();
    let mut cx = plain.cx(&d);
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
                // a circle keeps its own reading
                assert_eq!(
                    end_tangent_circle_projection(body, id, &cap, &mut cx),
                    Ok(None)
                );
                assert!(edge_has_parallel_projection(body, id, &cap, &mut cx).unwrap());
                assert!(!edge_has_parallel_projection(body, id, &tilted, &mut cx).unwrap());
                let read = project_edges(body, &cap, &[id], &mut cx).unwrap();
                let [Some(pieces)] = read.as_slice() else {
                    panic!("{read:?}")
                };
                assert!(
                    matches!(pieces.as_slice(), [SketchPiece::Seg(Seg2::Arc { radius, sweep, .. })]
                        if (*radius - 5.0).abs() < 1e-12 && (sweep.abs() - std::f64::consts::TAU).abs() < 1e-12),
                    "{pieces:?}"
                );
                let images = projected_edge(body, id, &tilted, 64, 1e6, &mut cx)
                    .unwrap()
                    .unwrap();
                assert!(
                    matches!(images.as_slice(), [SketchImage::Ellipse { minor, .. }] if (*minor - 5.0 * fmath::cos(a)).abs() < 1e-9),
                    "{images:?}"
                );
                assert_eq!(
                    circle_edge_projection(body, id, &tilted, 1e6, &mut cx).unwrap(),
                    Some(images)
                );
                // An analytic rim keeps its own reading, not the support's.
                assert_eq!(cylinder_edge_projection(body, id, &cap), None);
            }
            Curve::Line(_) => {
                seams += 1;
                assert!(!edge_has_parallel_projection(body, id, &cap, &mut cx).unwrap());
                let images = projected_edge(body, id, &cap, 64, 1e6, &mut cx)
                    .unwrap()
                    .unwrap();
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
    assert_eq!(
        project_edges(body, &cap, &[missing], &mut cx).unwrap(),
        vec![None]
    );
    assert!(!edge_has_parallel_projection(body, missing, &cap, &mut cx).unwrap());
    assert_eq!(
        projected_edge(body, missing, &cap, 64, 1e6, &mut cx).unwrap(),
        None
    );
}

/// The reads charge the call's budget and note it on the scratch (PF1390, the pin's
/// `*_within`): a budget too small refuses `Exhausted`, a set stop `Stopped`, and a caller
/// sharing one budget among several calls (the pin's `NET_WORK`) meters them.
#[test]
fn the_reads_charge_the_calls_budget_and_poll_its_stop() {
    use scx_num::budget::{Budget, Exhausted, Stop, Stopped};
    use scx_planar::SketchProjectionError;
    let m = cylinder(
        &Frame::WORLD,
        Length::from_mm(5.0),
        Length::from_mm(12.0),
        &doc(),
    )
    .unwrap();
    let body = &m.body;
    let d = doc();
    let cap = Frame::new(
        Point3::new(0.0, 0.0, 40.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ids: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    let mut plain = PlainCx::new();
    let all = project_edges(body, &cap, &ids, &mut plain.cx(&d)).unwrap();
    let used = plain.charged();
    assert!(used > 0);
    let mut short = PlainCx::with_budget(used - 1);
    assert_eq!(
        project_edges(body, &cap, &ids, &mut short.cx(&d)),
        Err(SketchProjectionError::Exhausted(Exhausted {
            limit: used - 1
        }))
    );
    let mut exact = PlainCx::with_budget(used);
    assert_eq!(project_edges(body, &cap, &ids, &mut exact.cx(&d)), Ok(all));
    let stop = Stop::new();
    stop.set();
    let mut stopped = PlainCx::new();
    assert_eq!(
        project_edges(body, &cap, &ids, &mut stopped.cx_stopping(&d, &stop)),
        Err(SketchProjectionError::Stopped(Stopped))
    );
    // one budget shared by two calls: the second runs out
    let mut shared = Budget::new(used + used / 2);
    let mut cx = PlainCx::new();
    let mut cx = cx.cx(&d);
    assert!(
        cx.metered(&mut shared, |cx| project_edges(body, &cap, &ids, cx))
            .is_ok()
    );
    assert!(matches!(
        cx.metered(&mut shared, |cx| project_edges(body, &cap, &ids, cx)),
        Err(SketchProjectionError::Exhausted(_))
    ));
}
