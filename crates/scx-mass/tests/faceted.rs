// Written for solidcorex. Apache-2.0.
//! `faceted_volume` (research 78 ME3; the pin's `solidcore-ops` `faceted_volume`, its tests
//! at `faceted.rs:173, :189`): the volumes of polyhedra against their closed forms, exactly (each body on a dyadic grid,
//! so the exact volume is a double and the result, the exact sum rounded once, is it), far
//! from the origin as near it, and a body with a curved face refused by that face.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use std::collections::BTreeMap;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceRecord, RegionId, ShellRecord,
    VertexRecord,
};
use scx_curve::{Curve, Line};
use scx_mass::{MassError, MassRefusal, faceted_volume};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{block, cylinder};

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

const fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3 { x, y, z }
}

fn frame_at(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

/// The solid bounded by `faces`, each a polygon of indices into `points` counter-clockwise
/// seen from outside, its edges lines.
fn polyhedron(points: &[Point3], faces: &[&[usize]]) -> Brep {
    let doc = doc();
    let mut draft = Draft::new();
    let outside = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap();
    let region = draft.add_region(true).unwrap();
    let solid = draft.add_shell(ShellRecord::new(region)).unwrap();
    let vertices: Vec<_> = points
        .iter()
        .map(|&q| draft.add_vertex(VertexRecord::new(q)).unwrap())
        .collect();
    let mut edges: BTreeMap<(usize, usize), EdgeId> = BTreeMap::new();
    for face in faces {
        let mut uses = Vec::new();
        for k in 0..face.len() {
            let (a, b) = (face[k], face[(k + 1) % face.len()]);
            let (lo, hi) = (a.min(b), a.max(b));
            let edge = *edges.entry((lo, hi)).or_insert_with(|| {
                let line = Line::new(points[lo], points[hi] - points[lo]).unwrap();
                let shape = EdgeShape::Curve {
                    curve: Curve::Line(line),
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
                draft
                    .add_edge(EdgeGeom::new(shape, [vertices[lo], vertices[hi]]))
                    .unwrap()
            });
            uses.push((
                edge,
                if a < b {
                    Sense::Forward
                } else {
                    Sense::Reversed
                },
            ));
        }
        let (p0, p1, p2) = (points[face[0]], points[face[1]], points[face[2]]);
        let normal = (p1 - p0).cross(p2 - p0);
        let surface = Surface::Plane(Plane::new(Frame::new(p0, normal, p1 - p0).unwrap()));
        let records = draft.exact_loops(&surface, &[uses], &doc).unwrap();
        draft
            .add_face(FaceRecord::new(surface, [outside, solid], records))
            .unwrap();
    }
    draft.finish(&doc).expect("a closed polyhedron").0
}

fn shifted(points: &[Point3], by: Vec3) -> Vec<Point3> {
    points.iter().map(|&q| q + by).collect()
}

const TETRA_FACES: [&[usize]; 4] = [&[0, 2, 1], &[0, 1, 3], &[0, 3, 2], &[1, 2, 3]];

fn tetra() -> [Point3; 4] {
    [
        p(0.0, 0.0, 0.0),
        p(1.0, 0.0, 0.0),
        p(0.0, 1.0, 0.0),
        p(0.0, 0.0, 1.0),
    ]
}

const OCTA_FACES: [&[usize]; 8] = [
    &[0, 2, 4],
    &[2, 1, 4],
    &[1, 3, 4],
    &[3, 0, 4],
    &[2, 0, 5],
    &[1, 2, 5],
    &[3, 1, 5],
    &[0, 3, 5],
];

/// The octahedron of vertices `±r` on the axes: `+x, -x, +y, -y, +z, -z`.
fn octa(r: f64) -> [Point3; 6] {
    [
        p(r, 0.0, 0.0),
        p(-r, 0.0, 0.0),
        p(0.0, r, 0.0),
        p(0.0, -r, 0.0),
        p(0.0, 0.0, r),
        p(0.0, 0.0, -r),
    ]
}

#[test]
fn a_tetrahedron_is_a_sixth_of_its_box() {
    assert_eq!(
        faceted_volume(&polyhedron(&tetra(), &TETRA_FACES)),
        Ok(1.0 / 6.0)
    );
    let far = shifted(&tetra(), Vec3::new(1048576.25, -3.0, 7.5));
    assert_eq!(
        faceted_volume(&polyhedron(&far, &TETRA_FACES)),
        Ok(1.0 / 6.0)
    );
}

#[test]
fn an_octahedron_is_four_thirds_r_cubed() {
    // r = 3/2: 4/3 * 27/8 = 9/2.
    assert_eq!(
        faceted_volume(&polyhedron(&octa(1.5), &OCTA_FACES)),
        Ok(4.5)
    );
    let far = shifted(&octa(1.5), Vec3::new(-2.0e6, 0.125, 3.0e6));
    assert_eq!(faceted_volume(&polyhedron(&far, &OCTA_FACES)), Ok(4.5));
}

#[test]
fn a_block_is_its_sides_product() {
    // The pin's case: corner (1, -2, 3), sides 2, 3, 4.
    let mm = Length::from_mm;
    let made = block(
        &frame_at(p(1.0, -2.0, 3.0)),
        [mm(2.0), mm(3.0), mm(4.0)],
        &doc(),
    )
    .unwrap();
    assert_eq!(faceted_volume(&made.body), Ok(24.0));
    // A unit cube a billion out: each fan term is of order 1e27, cancelling to 6.
    let made = block(&frame_at(p(1.0e9, -1.0e9, 5.0e8)), [mm(1.0); 3], &doc()).unwrap();
    assert_eq!(faceted_volume(&made.body), Ok(1.0));
}

#[test]
fn a_curved_body_is_refused_by_its_first_face() {
    let made = cylinder(
        &frame_at(p(0.0, 0.0, 0.0)),
        Length::from_mm(1.0),
        Length::from_mm(2.0),
        &doc(),
    )
    .unwrap();
    let first = made.body.faces().next().unwrap().id();
    assert!([made.faces.bottom, made.faces.top, made.faces.wall].contains(&first));
    let err = faceted_volume(&made.body).unwrap_err();
    assert_eq!(
        err,
        MassError::Refused(MassRefusal::NotFaceted { face: first })
    );
    assert_eq!(err.name(), "not_faceted");
}
