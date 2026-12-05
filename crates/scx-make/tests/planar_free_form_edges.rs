// Written for solidcorex. Apache-2.0.
//! A planar face bounded by a free-form (NURBS) edge read by scx-boolean's planar layer: the
//! pin's `prism::read::read_pieces` for a planar face's edge, here
//! `scx_planar::edge_segment` called from the face reading (area-surf4 slice 2).
//!
//! Truths: an extruded cubic profile's caps are its region on their planes (the region's own
//! exact area, a cubic segment kept as the cubic it is), with outward normals; a planar
//! Boolean of the section sheet with a square sheet keeps the closed-form areas, its cubic
//! stretch carried as the operand's NURBS curve; the section across the wall is the profile again. No answer is read from the pin.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, planar, planar_faces_on, plane_section_regions, section};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeShape};
use scx_curve::Curve;
use scx_make::{Span, extrude};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::{Plane, Surface};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn frame_at(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// A 10 mm square whose top side is a cubic bulging up to y = 12.25, symmetric about x = 5.
fn bulged() -> Region {
    let outer = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 10.0)),
        Segment::cubic(p(10.0, 10.0), p(7.0, 13.0), p(3.0, 13.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    Region::new(outer, vec![], Document::default().resolution()).unwrap()
}

fn prism(r: &Region, z: [f64; 2]) -> Brep {
    extrude(
        r,
        &frame_at(0.0),
        Span::new(Length::from_mm(z[0]), Length::from_mm(z[1])),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

#[track_caller]
fn near(got: f64, want: f64, tol: f64) {
    assert!(
        (got - want).abs() <= tol * want.abs().max(1.0),
        "{got} against {want}"
    );
}

/// The cubic's bulge over its chord: the Bezier from (10, 10) to (0, 10) through (7, 13),
/// (3, 13) has `y - 10 = 9 t (1 - t)` and `x' = -(9 + 6 t - 6 t^2)`, so the area between it
/// and the chord is `integral_0^1 9 t (1 - t) (9 + 6 t - 6 t^2) dt = 153/10`.
const BULGE: f64 = 15.3;

#[test]
fn a_cubic_capped_prism_s_caps_are_its_region() {
    let r = bulged();
    near(r.area(), 100.0 + BULGE, 1e-12);
    let b = prism(&r, [0.0, 5.0]);
    for (z, up) in [(5.0, 1.0), (0.0, -1.0)] {
        let on = planar_faces_on(&b, &Plane::new(frame_at(z))).unwrap();
        assert_eq!(on.len(), 1, "cap at z = {z}");
        near(on[0].outward.unwrap().z, up, 1e-15);
        near(on[0].region.area(), 100.0 + BULGE, 1e-12);
        // the free-form edge stays the cubic it is: no chords, no line
        let cubics = on[0]
            .region
            .outer()
            .segments()
            .iter()
            .filter(|s| matches!(s, Segment::Cubic { .. }))
            .count();
        assert_eq!(cubics, 1, "cap at z = {z}");
    }
}

#[test]
fn a_cubic_capped_prism_s_section_is_its_region() {
    let doc = Document::default();
    let b = prism(&bulged(), [0.0, 5.0]);
    let got = plane_section_regions(&b, &Plane::new(frame_at(2.5)), &mut PlainCx::new().cx(&doc))
        .unwrap();
    assert_eq!(got.len(), 1);
    near(got[0].area(), 100.0 + BULGE, 1e-12);
}

/// The planar Boolean of a section sheet with the cubic side and a coplanar square sheet
/// over [5, 15]^2: the cubic is cut by its chords and put back exact, its result edges the
/// operand's own NURBS curve over a stretch of it. The square covers the bulged square's
/// corner [5, 10]^2 and the half of the bulge over x in [5, 10] (it is symmetric about
/// x = 5 and below y = 15), so the overlap is 25 + 153/20.
#[test]
fn a_planar_boolean_carries_the_cubic_edge() {
    let doc = Document::default();
    let at = Surface::Plane(Plane::new(frame_at(2.5)));
    let cut = |b: &Brep| section(b, &at, &mut PlainCx::new().cx(&doc)).unwrap().body;
    let bulged = cut(&prism(&bulged(), [0.0, 5.0]));
    let square = Region::new(
        vec![
            Segment::line(p(5.0, 5.0), p(15.0, 5.0)),
            Segment::line(p(15.0, 5.0), p(15.0, 15.0)),
            Segment::line(p(15.0, 15.0), p(5.0, 15.0)),
            Segment::line(p(5.0, 15.0), p(5.0, 5.0)),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let square = cut(&prism(&square, [0.0, 5.0]));
    let overlap = 25.0 + BULGE / 2.0;
    for (op, want) in [
        (BooleanOp::Union, 100.0 + BULGE + 100.0 - overlap),
        (BooleanOp::Intersect, overlap),
        (BooleanOp::Subtract, 100.0 + BULGE - overlap),
    ] {
        let done = planar(&bulged, &square, op, &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
        let on = planar_faces_on(&done.body, &Plane::new(frame_at(2.5))).unwrap();
        let area: f64 = on.iter().map(|f| f.region.area()).sum();
        near(area, want, 1e-9);
        // the cubic's stretch is an edge on the operand's NURBS curve, owing the chords
        let free: Vec<_> = done
            .body
            .edges()
            .filter(|e| {
                matches!(
                    e.shape(),
                    EdgeShape::Curve {
                        curve: Curve::Nurbs(_),
                        ..
                    }
                )
            })
            .collect();
        assert_eq!(free.len(), 1, "{op:?}");
        assert_eq!(
            free[0].accuracy().map(|r| r.basis),
            Some(scx_planar::CHORDED),
            "{op:?}"
        );
    }
}
