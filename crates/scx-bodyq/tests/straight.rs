// Written for solidcorex. Apache-2.0.
//! `straight_direction`, `face_straying` and `edge_inward` (pin #22066, PF14) against made
//! bodies whose answers are known in closed form: a block's side faces run along its z in any
//! sense and order, faces of two bodies along the cross of their normals, parallel faces give
//! no direction, a cylinder's wall its axis, its wall and cap no direction at all, a sphere no
//! bound; three plates each tilted inside their band run along a direction inside every band;
//! and the direction into a block's faces from their shared edge is the other face's inward
//! side, a seam and an edge off the face refused.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use scx_bodyq::{
    BodyqError, BodyqRefusal, Straight, StraightBy, edge_inward, face_straying, straight_direction,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{BlockFaces, block, cylinder, sphere};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn zone() -> f64 {
    doc().resolution().zone().mm()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (d, settings, stop) = (doc(), Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn straight(faces: &[(&Brep, FaceId)]) -> Straight {
    with_cx(|cx| straight_direction(faces, cx)).unwrap()
}

fn boxed(frame: &Frame, size: [f64; 3]) -> (Brep, BlockFaces) {
    let made = block(frame, size.map(mm), &doc()).unwrap();
    (made.body, made.faces)
}

fn along(s: Straight) -> (Vec3, StraightBy) {
    match s {
        Straight::Along { direction, by } => (*direction, by),
        other => panic!("{other:?}"),
    }
}

/// brett19's faces (+x, +y, -x) on #22066: z, named by the +y face and the first +x face,
/// whatever the senses and order.
#[test]
fn a_block_s_sides_run_along_its_z_in_any_order() {
    let (b, f) = boxed(&Frame::WORLD, [10.0, 20.0, 5.0]);
    let [_, px, py, nx] = f.sides;
    let got = straight(&[(&b, px), (&b, py), (&b, nx)]);
    assert_eq!(along(got), (Vec3::Z, StraightBy::Planes(1, 0)));
    let got = straight(&[(&b, nx), (&b, py), (&b, px)]);
    assert_eq!(along(got), (Vec3::Z, StraightBy::Planes(1, 0)));
    // parallel faces alone: no direction
    assert_eq!(
        straight(&[(&b, f.top), (&b, f.bottom)]),
        Straight::Undetermined
    );
    assert_eq!(straight(&[]), Straight::Undetermined);
}

/// Faces of two bodies: one block's top (+z) and another's -x side run along y.
#[test]
fn faces_of_two_bodies_run_along_the_cross_of_their_normals() {
    let (a, fa) = boxed(&Frame::WORLD, [10.0, 10.0, 10.0]);
    let moved = Frame::new(Point3::new(30.0, -4.0, 2.0), Vec3::Z, Vec3::X).unwrap();
    let (b, fb) = boxed(&moved, [3.0, 7.0, 2.0]);
    let got = straight(&[(&a, fa.top), (&b, fb.sides[3])]);
    assert_eq!(along(got), (Vec3::Y, StraightBy::Planes(0, 1)));
}

/// A cylinder's wall runs along its axis; with its cap no direction proves both, and the cap's
/// plane is proved to have no band about the axis.
#[test]
fn a_cylinder_wall_runs_along_its_axis_and_not_with_its_cap() {
    let frame = Frame::new(
        Point3::new(1.0, 2.0, 3.0),
        Vec3::new(0.0, 1.0, 1.0),
        Vec3::X,
    )
    .unwrap();
    let c = cylinder(&frame, mm(4.0), mm(9.0), &doc()).unwrap();
    let (direction, by) = along(straight(&[(&c.body, c.faces.wall)]));
    assert_eq!(by, StraightBy::Axis(0));
    let axis = *frame.z();
    assert!(direction.cross(axis).length() < 1e-15, "{direction:?}");
    assert!(direction.y > 0.0);
    assert_eq!(
        straight(&[(&c.body, c.faces.wall), (&c.body, c.faces.top)]),
        Straight::NotStraight { face: 1 }
    );
}

/// A sphere has no bound along any direction: with two block sides it is the face unproved.
#[test]
fn a_sphere_is_unproved() {
    let s = sphere(&Frame::WORLD, mm(3.0), &doc()).unwrap();
    let (b, f) = boxed(&Frame::WORLD, [10.0, 10.0, 10.0]);
    let got = straight(&[(&s.body, s.faces.face), (&b, f.sides[1]), (&b, f.sides[2])]);
    assert_eq!(got, Straight::Unproved { face: 0 });
    // alone it gives no candidate
    assert_eq!(straight(&[(&s.body, s.faces.face)]), Straight::Undetermined);
    // no bound along z either
    let bound = with_cx(|cx| face_straying(&s.body, s.faces.face, Vec3::Z, cx)).unwrap();
    assert_eq!(bound, None);
}

/// `face_straying` of a block's side: zero but for rounding along the side, its normal's
/// share of twice the face's diagonal across it.
#[test]
fn a_plane_strays_by_its_normal_s_share_of_its_size() {
    let (b, f) = boxed(&Frame::WORLD, [3.0, 4.0, 12.0]);
    let side = f.sides[1]; // x = 3, 4 by 12
    let diagonal = 160.0_f64.sqrt();
    let at = |d: Vec3| {
        with_cx(|cx| face_straying(&b, side, d, cx))
            .unwrap()
            .unwrap()
    };
    // along the side only its rounding term: 1024 ulps of twice the diagonal
    let rounding = 1024.0 * f64::EPSILON * 2.0 * diagonal;
    for d in [Vec3::Z, Vec3::new(0.0, 5.0, 5.0)] {
        let e = at(d);
        assert!(e <= rounding * 1.001, "{e}"); // the tight box a hair past the face (its accuracy)
    }
    let tilted = at(Vec3::new(0.6, 0.0, 0.8));
    assert!(
        (tilted / (0.6 * diagonal * 2.0) - 1.0).abs() < 1e-5,
        "{tilted}"
    );
    let refused = with_cx(|cx| face_straying(&b, side, Vec3::new(0.0, 0.0, 0.0), cx));
    assert!(matches!(
        refused,
        Err(BodyqError::Refused(BodyqRefusal::NoDirection))
    ));
    let missing = with_cx(|cx| face_straying(&b, FaceId::from_raw(999), Vec3::Z, cx));
    assert!(matches!(
        missing,
        Err(BodyqError::Refused(BodyqRefusal::NoEntity { .. }))
    ));
}

/// brett19's three faces on #22066 as plates: each a 10 by 10 face tilted off square to y by
/// 0.8 of its band. y is inside every band; the cross product of the two furthest from
/// parallel is not, so the answer is a direction inside every band, along which each face is
/// within the zone.
#[test]
fn plates_tilted_inside_their_bands_run_along_a_direction_inside_them_all() {
    let zone = zone();
    let alpha = 0.8 * zone / (2.0 * 10.0 * 2.0_f64.sqrt() * 1.01);
    let normals = [
        Vec3::new(0.0, alpha, 1.0),
        Vec3::new(1.0, alpha, 0.0),
        Vec3::new(1.0, -alpha, 1.0),
    ];
    let plates: Vec<(Brep, BlockFaces)> = normals
        .iter()
        .enumerate()
        .map(|(k, &n)| {
            let origin = Point3::new(40.0 * k as f64, 0.0, 0.0);
            let frame = Frame::toward_y(origin, n, Vec3::Y).unwrap();
            boxed(&frame, [10.0, 10.0, 1.0])
        })
        .collect();
    let faces: Vec<(&Brep, FaceId)> = plates.iter().map(|(b, f)| (b, f.top)).collect();
    let (direction, by) = along(straight(&faces));
    assert_eq!(by, StraightBy::Bands);
    assert!((direction.length() - 1.0).abs() < 4.0 * f64::EPSILON);
    for &(b, f) in &faces {
        let e = with_cx(|cx| face_straying(b, f, direction, cx))
            .unwrap()
            .unwrap();
        assert!(e <= zone, "{e} > {zone}");
    }
    // the same plates tilted past their bands: no direction
    let wide: Vec<(Brep, BlockFaces)> = normals
        .iter()
        .enumerate()
        .map(|(k, &n)| {
            let n = Vec3::new(n.x, n.y * 1e3, n.z);
            let origin = Point3::new(40.0 * k as f64, 0.0, 0.0);
            let frame = Frame::toward_y(origin, n, Vec3::Y).unwrap();
            boxed(&frame, [10.0, 10.0, 1.0])
        })
        .collect();
    let faces: Vec<(&Brep, FaceId)> = wide.iter().map(|(b, f)| (b, f.top)).collect();
    assert!(
        matches!(straight(&faces), Straight::NotStraight { .. }),
        "{:?}",
        straight(&faces)
    );
}

/// The edge two faces of a body share.
fn shared(body: &Brep, a: FaceId, b: FaceId) -> EdgeId {
    body.edges()
        .find(|e| e.fins().any(|f| f.face == a) && e.fins().any(|f| f.face == b))
        .unwrap()
        .id()
}

/// Into a block's top from its edge with the +x side is -x, and into the side from the same
/// edge is -z; an edge off the face and a cylinder's seam are refused.
#[test]
fn the_direction_into_a_face_from_its_edge_is_the_face_s_inward_side() {
    let (b, f) = boxed(&Frame::WORLD, [10.0, 20.0, 5.0]);
    let e = shared(&b, f.top, f.sides[1]);
    let into = |face: FaceId| *with_cx(|cx| edge_inward(&b, e, face, cx)).unwrap();
    assert!((into(f.top) - Vec3::new(-1.0, 0.0, 0.0)).length() < 1e-15);
    assert!((into(f.sides[1]) - Vec3::new(0.0, 0.0, -1.0)).length() < 1e-15);
    let off = with_cx(|cx| edge_inward(&b, e, f.bottom, cx));
    assert!(matches!(
        off,
        Err(BodyqError::Refused(BodyqRefusal::NotOnFace { .. }))
    ));
    let c = cylinder(&Frame::WORLD, mm(4.0), mm(9.0), &doc()).unwrap();
    let wall = c.faces.wall;
    let seam = c
        .body
        .edges()
        .find(|e| e.fins().filter(|f| f.face == wall).count() == 2)
        .unwrap()
        .id();
    let refused = with_cx(|cx| edge_inward(&c.body, seam, wall, cx));
    assert!(matches!(
        refused,
        Err(BodyqError::Refused(BodyqRefusal::Seam { .. }))
    ));
    // a rim: into the wall from the bottom rim is up, into the cap is toward the axis
    let rim = shared(&c.body, wall, c.faces.bottom);
    let up = *with_cx(|cx| edge_inward(&c.body, rim, wall, cx)).unwrap();
    assert!((up - Vec3::Z).length() < 1e-12, "{up:?}");
    let cap = *with_cx(|cx| edge_inward(&c.body, rim, c.faces.bottom, cx)).unwrap();
    let edge = c.body.edge(rim).unwrap();
    let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
        panic!()
    };
    let p = curve
        .jet::<1>(
            0.5 * interval.min() + 0.5 * interval.max(),
            scx_nurbs::Approach::Above,
        )
        .point;
    let toward = Vec3::new(-p.x, -p.y, 0.0) / 4.0;
    assert!((cap - toward).length() < 1e-12, "{cap:?} {toward:?}");
}
