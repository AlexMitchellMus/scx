// Written for solidcorex. Apache-2.0.
//! PF1902: a body's faces laid flat ([`flatten`], [`flatten_faces`]), against closed forms. The
//! pin's `solidcore-ops/tests/develop.rs` cases are the fixtures (a cylinder's wall at its
//! neutral radius, a box's face as itself, a sphere's curvature, a depth past the axis, a
//! box's corner); each number is recomputed from the closed form in its test's doc.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_num::frame::Frame;
use scx_num::motion2::Rigid2;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_sheetmetal::{
    ChartRefusal, FaceRefusal, FlatEdge, FlattenError, FlattenRefusal, flatten, flatten_faces,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

fn cylinder(r: f64, h: f64) -> (Brep, FaceId) {
    let doc = Document::default();
    let made = scx_make::cylinder(&frame(), mm(r), mm(h), &mut PlainCx::new().cx(&doc)).unwrap();
    (made.body, made.faces.wall)
}

fn block(size: [f64; 3]) -> (Brep, scx_make::BlockFaces) {
    let doc = Document::default();
    let made = scx_make::block(&frame(), size.map(mm), &mut PlainCx::new().cx(&doc)).unwrap();
    (made.body, made.faces)
}

/// The signed area of a loop of lines (the shoelace over its ends) and the bound its ends'
/// rounding puts on it (each end moved by its bound moves the area by at most that times the
/// loop's length).
fn area(edges: &[FlatEdge]) -> (f64, f64) {
    let mut a = 0.0;
    let mut length = 0.0;
    let mut bound: f64 = 0.0;
    for e in edges {
        let FlatEdge::Line { start, end, ends } = e else {
            panic!("not a line: {e:?}");
        };
        a += 0.5 * (start.x * end.y - end.x * start.y);
        length += (*end - *start).length();
        bound = bound.max(ends[0]).max(ends[1]);
    }
    (a, bound * length)
}

/// A box of lines' corners: its `[min, max]` in x and y.
fn reach(edges: &[FlatEdge]) -> [[f64; 2]; 2] {
    let mut r = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
    for e in edges {
        let ([a, b], _) = e.ends().unwrap();
        for p in [a, b] {
            r[0] = [r[0][0].min(p.x), r[0][1].max(p.x)];
            r[1] = [r[1][0].min(p.y), r[1][1].max(p.y)];
        }
    }
    r
}

/// A cylinder's wall laid flat at a depth is the rectangle of its neutral circumference
/// `2 pi (R + depth)` by its height (the pin's `a_cylinder_wall_lies_flat_at_its_neutral_radius`).
#[test]
fn a_cylinder_wall_lies_flat_at_its_neutral_radius() {
    let (body, wall) = cylinder(10.0, 20.0);
    for (depth, radius) in [(0.0, 10.0), (0.5, 10.5), (-2.0, 8.0)] {
        let flat = flatten(&body, wall, depth, 1e-6).unwrap();
        assert_eq!(flat.flat.loops.len(), 1);
        assert_eq!(flat.flat.loops[0].len(), 4);
        let want = 2.0 * PI * radius * 20.0;
        let (got, bound) = area(&flat.flat.loops[0]);
        assert!(
            (got - want).abs() <= bound + 1e-12 * want,
            "depth {depth}: {got} vs {want}"
        );
        assert!(flat.flat.bound() <= 1e-12, "{}", flat.flat.bound());
        assert_eq!(flat.face, wall);
        assert_eq!(flat.laid.depth, depth);
        assert_eq!(flat.laid.placement, Rigid2::IDENTITY);
        assert!(!flat.laid.mirrored);
    }
}

/// A box's face lies flat as itself, whatever the depth: a plane's chart does not depend on
/// it. The six faces of a 40 x 30 x 20 box are two each of 1200, 800 and 600.
#[test]
fn a_plane_face_lies_flat_as_itself() {
    let (body, faces) = block([40.0, 30.0, 20.0]);
    let all = [
        faces.bottom,
        faces.top,
        faces.sides[0],
        faces.sides[1],
        faces.sides[2],
        faces.sides[3],
    ];
    let want = [1200.0, 1200.0, 800.0, 600.0, 800.0, 600.0];
    for depth in [0.0, 3.0] {
        for (f, w) in all.iter().zip(want) {
            let (got, bound) = area(&flatten(&body, *f, depth, 1e-6).unwrap().flat.loops[0]);
            assert!(
                (got - w).abs() <= bound + 1e-12 * w,
                "{f:?} at {depth}: {got} vs {w}"
            );
        }
    }
}

/// A sphere is refused with its Gaussian curvature `1 / R^2` and its face.
#[test]
fn a_sphere_is_refused_with_its_curvature_and_its_face() {
    let doc = Document::default();
    let made = scx_make::sphere(&frame(), mm(5.0), &mut PlainCx::new().cx(&doc)).unwrap();
    let face = made.faces.face;
    let err = flatten(&made.body, face, 0.0, 1e-6).unwrap_err();
    let FlattenError::At {
        face: at,
        why: FlattenRefusal::Chart(ChartRefusal::NotDevelopable { curvature }),
    } = err
    else {
        panic!("{err:?}");
    };
    assert_eq!(at, face);
    assert!((curvature - 1.0 / 25.0).abs() <= 1e-12, "{curvature}");
}

/// A depth that takes the wall's neutral surface onto or past its axis is refused.
#[test]
fn a_depth_past_the_axis_is_refused() {
    let (body, wall) = cylinder(10.0, 20.0);
    for depth in [-10.0, -12.0] {
        let err = flatten(&body, wall, depth, 1e-6).unwrap_err();
        assert!(
            matches!(
                err,
                FlattenError::At {
                    why: FlattenRefusal::Chart(ChartRefusal::NeutralRadius { .. }),
                    ..
                }
            ),
            "{depth}: {err:?}"
        );
    }
}

/// Two faces of a box meeting at an edge lie edge to edge: the bottom (40 x 30) and the side
/// on `y = 0` (40 x 20) unfold to one 40 x 50 rectangle, the side's image of the shared edge
/// on the bottom's, neither mirrored, and the two meeting only along it (their areas add).
#[test]
fn two_faces_of_a_box_lie_edge_to_edge() {
    let (body, faces) = block([40.0, 30.0, 20.0]);
    let flats = flatten_faces(&body, &[faces.bottom, faces.sides[0]], 0.0, 1e-6).unwrap();
    assert_eq!(flats.len(), 2);
    assert_eq!(flats[0].laid.placement, Rigid2::IDENTITY);
    assert!(
        flats
            .iter()
            .all(|f| !f.laid.mirrored && f.laid.depth == 0.0)
    );
    let [a, b] = [
        reach(&flats[0].flat.loops[0]),
        reach(&flats[1].flat.loops[0]),
    ];
    let width = |r: [[f64; 2]; 2]| [r[0][1] - r[0][0], r[1][1] - r[1][0]];
    let union = [
        [a[0][0].min(b[0][0]), a[0][1].max(b[0][1])],
        [a[1][0].min(b[1][0]), a[1][1].max(b[1][1])],
    ];
    let mut dims = width(union);
    dims.sort_by(f64::total_cmp);
    assert!(
        (dims[0] - 40.0).abs() <= 1e-9 && (dims[1] - 50.0).abs() <= 1e-9,
        "{dims:?}"
    );
    let (sa, _) = area(&flats[0].flat.loops[0]);
    let (sb, _) = area(&flats[1].flat.loops[0]);
    assert!(
        (sa - 1200.0).abs() <= 1e-9 && (sb - 800.0).abs() <= 1e-9,
        "{sa} {sb}"
    );
}

/// A box's three faces at a corner do not lie flat: the third edge's two images part by the
/// corner's missing quarter turn, refused where they are compared.
#[test]
fn a_boxs_corner_is_refused_where_its_third_edge_parts() {
    let (body, faces) = block([40.0, 30.0, 20.0]);
    let err = flatten_faces(
        &body,
        &[faces.bottom, faces.sides[0], faces.sides[3]],
        0.0,
        1e-6,
    )
    .unwrap_err();
    assert!(
        matches!(
            err,
            FlattenError::At {
                why: FlattenRefusal::Face(FaceRefusal::ImagesApart { .. }),
                ..
            }
        ),
        "{err:?}"
    );
}

/// The arguments: no face, a face twice, numbers not finite.
#[test]
fn bad_arguments_are_refused() {
    let (body, faces) = block([4.0, 3.0, 2.0]);
    assert_eq!(
        flatten_faces(&body, &[], 0.0, 1e-6),
        Err(FlattenError::NoFaces)
    );
    assert_eq!(
        flatten_faces(&body, &[faces.top, faces.top], 0.0, 1e-6),
        Err(FlattenError::Repeated(faces.top))
    );
    assert_eq!(
        flatten(&body, faces.top, f64::NAN, 1e-6),
        Err(FlattenError::NotFinite)
    );
    assert_eq!(
        flatten(&body, faces.top, 0.0, 0.0),
        Err(FlattenError::NotFinite)
    );
}
