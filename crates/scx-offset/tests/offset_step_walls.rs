// Written for solidcorex. Apache-2.0.
//! A step wall across an edge between two faces of one plane, one of them moved along its
//! normal (the pin's WR-530 addendum, `is_step_across_edge` / `create_step_wall`, research 88
//! "offset-gaps port slice 2 as built"): the pin's split blocks, a block whose top is split
//! in two along `x = split`, the piece `x < split` moved by `d`. The step adds or takes off
//! the piece's footprint times `d`. Each block also has a blind hole drilled up from the
//! bottom under the other piece (radius 2, 3 deep, `12 pi` off the volume), so the body is
//! not all planes and the step is built by the replacement itself, not the winding-number
//! route of a body of planes.
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Line};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::Join;
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The plane faces at height `z` facing up.
fn tops(b: &Brep, z: f64) -> Vec<FaceId> {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                (p.frame().origin().z - z).abs() < 1e-9 && p.frame().z().as_vec().z.abs() > 0.5
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// A `dx x dy x dz` block, with the blind hole under `(hx, dy / 2)` when `hole`, and its top
/// split along `x = split` (each long top edge cut there, then an edge across the top).
fn split_block(dx: f64, dy: f64, dz: f64, split: f64, hole: Option<f64>) -> Brep {
    let mut body = scx_make::block(
        &at([0.0; 3]),
        [dx, dy, dz].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    if let Some(hx) = hole {
        let cut = scx_make::cylinder(
            &at([hx, dy / 2.0, -1.0]),
            mm(2.0),
            mm(4.0),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        body = with_cx(|cx| boolean(&body, &cut, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    let mut ends = Vec::new();
    for y in [0.0, dy] {
        let e = body
            .edges()
            .find(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
                [a, b]
                    .iter()
                    .all(|p| (p.z - dz).abs() < 1e-9 && (p.y - y).abs() < 1e-9)
                    && (a.x - b.x).abs() > 1.0
            })
            .unwrap();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            unreachable!()
        };
        let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
        let t = interval.min() + (split - a.x) / (b.x - a.x) * (interval.max() - interval.min());
        let id = e.id();
        let cut = with_cx(|cx| scx_local::split_edge(&body, id, t, cx)).unwrap();
        let scx_local::SplitAt::Made { vertex, .. } = cut.at else {
            panic!("no cut")
        };
        body = cut.done.body;
        ends.push(vertex);
    }
    let top = tops(&body, dz)[0];
    let (p, q) = (Point3::new(split, 0.0, dz), Point3::new(split, dy, dz));
    let line = Curve::Line(Line::new(p, q - p).unwrap());
    let made = with_cx(|cx| {
        scx_local::make_edge_in_face(
            &body,
            top,
            [ends[0], ends[1]],
            line,
            Extent1d::new(0.0, 1.0).unwrap(),
            cx,
        )
    })
    .unwrap();
    let body = made.done.body;
    assert_eq!(tops(&body, dz).len(), 2, "the top is split in two");
    body
}

/// The piece of the top at `dz` whose middle lies below `x = split`.
fn low_piece(b: &Brep, dz: f64, split: f64) -> FaceId {
    let pieces: Vec<FaceId> = tops(b, dz)
        .into_iter()
        .filter(|&f| {
            let face = b.face(f).unwrap();
            let xs: Vec<f64> = face.uses().map(|u| u.start().point().x).collect();
            xs.iter().sum::<f64>() / (xs.len() as f64) < split
        })
        .collect();
    assert_eq!(pieces.len(), 1);
    pieces[0]
}

fn moved(b: &Brep, f: FaceId, d: f64) -> Result<Brep, String> {
    with_cx(|cx| {
        scx_offset::offset_faces(b, &[(f, mm(d))], Join::Extend, cx)
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    })
}

/// The moved block holds `want` as a solid of `faces` faces.
fn held(b: &Brep, want: f64, faces: usize, what: &str) {
    let got = vol(b);
    assert!(
        (got - want).abs() <= 1e-9 * want,
        "{what}: volume {got}, want {want}"
    );
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{what}");
    assert_eq!(b.faces().count(), faces, "{what}: faces");
}

/// The fork's shell-12 dump: a 40 x 30 x 10 block, its top split at x = 20, the piece x < 20
/// up 2: 13200 (8 faces), here less the hole (10 faces).
#[test]
fn a_step_up_on_a_split_block_top_is_built() {
    let b = split_block(40.0, 30.0, 10.0, 20.0, None);
    let piece = low_piece(&b, 10.0, 20.0);
    held(&moved(&b, piece, 2.0).unwrap(), 13200.0, 8, "up 2");
    let b = split_block(40.0, 30.0, 10.0, 20.0, Some(30.0));
    let piece = low_piece(&b, 10.0, 20.0);
    held(
        &moved(&b, piece, 2.0).unwrap(),
        13200.0 - 12.0 * PI,
        10,
        "holed, up 2",
    );
}

/// `ops_kernel`'s split block: 60 x 40 x 20, the top split at x = 30, the piece x < 30 up 1
/// (adds 30 x 40 x 1) and down 1 (takes it off), less the hole.
#[test]
fn a_step_up_and_down_on_a_split_block_top_is_built() {
    for (d, want) in [(1.0, 49200.0), (-1.0, 46800.0)] {
        let b = split_block(60.0, 40.0, 20.0, 30.0, Some(45.0));
        let piece = low_piece(&b, 20.0, 30.0);
        held(
            &moved(&b, piece, d).unwrap(),
            want - 12.0 * PI,
            10,
            &format!("holed, by {d}"),
        );
    }
}

/// The pin's split block made as the fork makes it (`split_block` in the pin's WR-530 tests):
/// a `dx x dy x dz` block imprinted with a box over `x > split, z > dz / 2`, so the top is
/// split along `x = split` and the side faces are split by the box's outline too. With the
/// blind hole under `(hx, dy / 2)` when `hole`.
fn imprinted_block(dx: f64, dy: f64, dz: f64, split: f64, hole: Option<f64>) -> Brep {
    let mut body = scx_make::block(
        &at([0.0; 3]),
        [dx, dy, dz].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    if let Some(hx) = hole {
        let cut = scx_make::cylinder(
            &at([hx, dy / 2.0, -1.0]),
            mm(2.0),
            mm(4.0),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        body = with_cx(|cx| boolean(&body, &cut, BooleanOp::Subtract, cx))
            .unwrap()
            .body;
    }
    let tool = scx_make::block(
        &at([split, -1.0, dz / 2.0]),
        [dx, dy + 2.0, dz].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| scx_boolean::imprint(&body, &tool, scx_boolean::Imprint::Edges, cx))
        .unwrap()
        .body;
    assert_eq!(tops(&body, dz).len(), 2, "the top is split in two");
    body
}

/// The piece of the top at `dz` whose middle lies above `x = split`.
fn high_piece(b: &Brep, dz: f64, split: f64) -> FaceId {
    let pieces: Vec<FaceId> = tops(b, dz)
        .into_iter()
        .filter(|&f| {
            let face = b.face(f).unwrap();
            let xs: Vec<f64> = face.uses().map(|u| u.start().point().x).collect();
            xs.iter().sum::<f64>() / (xs.len() as f64) > split
        })
        .collect();
    assert_eq!(pieces.len(), 1);
    pieces[0]
}

/// The pin's `wr_530_step_on_the_imprinted_piece_is_built`: the imprinted block's piece
/// x > 30 (its side neighbours the pieces the imprint split off the side faces) up 1, adding
/// 30 x 40 x 1. The step's ends lie on the imprint's edges across the side faces, which the
/// pin splits there (`split_edges_at_step_corners`). Plain, and with the hole under the
/// other piece so the replacement builds it; and down 1 (takes 30 x 40 x 1 off), where the
/// imprint's edges end at the moved piece's corners instead.
#[test]
fn a_step_on_the_imprinted_piece_is_built() {
    let holed = 12.0 * PI;
    for (hole, d, want) in [
        (None, 1.0, 49200.0),
        (Some(15.0), 1.0, 49200.0 - holed),
        (None, -1.0, 46800.0),
        (Some(15.0), -1.0, 46800.0 - holed),
    ] {
        let b = imprinted_block(60.0, 40.0, 20.0, 30.0, hole);
        let piece = high_piece(&b, 20.0, 30.0);
        let got = moved(&b, piece, d).unwrap();
        let what = format!("imprinted piece by {d}, hole {hole:?}");
        let v = vol(&got);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "{what}: volume {v}, want {want}"
        );
        let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "{what}");
    }
}

/// An `r x h` cylinder whose side is imprinted with a box over `z > cut`: the side split in
/// two by the circle at `cut`.
fn split_cylinder(r: f64, h: f64, cut: f64) -> Brep {
    let body = scx_make::cylinder(
        &at([0.0; 3]),
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let tool = scx_make::block(
        &at([-2.0 * r, -2.0 * r, cut]),
        [4.0 * r, 4.0 * r, h].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| scx_boolean::imprint(&body, &tool, scx_boolean::Imprint::Edges, cx))
        .unwrap()
        .body;
    assert_eq!(body.faces().count(), 4, "the side is split in two");
    body
}

/// The side piece of the split cylinder below `cut` (or above it).
fn side_piece(b: &Brep, cut: f64, below: bool) -> FaceId {
    let pieces: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .filter(|f| {
            let zs: Vec<f64> = f.uses().map(|u| u.start().point().z).collect();
            let (lo, hi) = zs
                .iter()
                .fold((f64::MAX, f64::MIN), |(a, b), &z| (a.min(z), b.max(z)));
            ((lo + hi) / 2.0 < cut) == below
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(pieces.len(), 1);
    pieces[0]
}

/// A step across a circle (the pin's `is_step_across_edge` / `create_step_wall` with curved
/// rails): an r5 x 10 cylinder, its side split at z = 5, one piece moved out or in by 1. The
/// pieces stay coaxial and apart, and the wall between the two circles is the plane annulus
/// at z = 5 (the pin rules it between the circles, a surface of revolution of the same
/// place). The pin builds each as a checked solid of 5 faces (probed on the pin):
/// `pi (lo^2 5 + hi^2 5)`.
#[test]
fn a_step_across_a_circle_on_a_split_cylinder_is_built() {
    for (below, d) in [(true, 1.0), (false, 1.0), (true, -1.0)] {
        let b = split_cylinder(5.0, 10.0, 5.0);
        let piece = side_piece(&b, 5.0, below);
        let moved_r = 5.0 + d;
        let (lo, hi) = if below {
            (moved_r, 5.0)
        } else {
            (5.0, moved_r)
        };
        let want = PI * (lo * lo + hi * hi) * 5.0;
        let what = format!("piece below {below} by {d}");
        let got = moved(&b, piece, d).unwrap_or_else(|e| panic!("{what}: {e}"));
        held(&got, want, 5, &what);
    }
}

/// A 40 x 30 x 10 block whose top is imprinted with an r5 cylinder standing at (20, 15) from
/// z = 5: the top split by the circle into the disk and the rest.
fn disked_block() -> Brep {
    let body = scx_make::block(
        &at([0.0; 3]),
        [40.0, 30.0, 10.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let tool = scx_make::cylinder(
        &at([20.0, 15.0, 5.0]),
        mm(5.0),
        mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| scx_boolean::imprint(&body, &tool, scx_boolean::Imprint::Edges, cx))
        .unwrap()
        .body;
    assert_eq!(tops(&body, 10.0).len(), 2, "the top is split in two");
    body
}

/// A step across a circle on a plane (curved rails between planes): the disked block's disk,
/// or the rest of its top, moved up or down 2. The wall between the two circles is the r5
/// cylinder, its seam a new edge. The pin builds each as a checked solid of 8 faces (probed
/// on the pin): the disk adds or takes off `25 pi 2`, the rest `(1200 - 25 pi) 2`.
#[test]
fn a_step_across_a_circle_on_a_plane_is_built() {
    let disk = 25.0 * PI;
    for (moves_disk, d) in [(true, 2.0), (true, -2.0), (false, 2.0), (false, -2.0)] {
        let b = disked_block();
        let piece = tops(&b, 10.0)
            .into_iter()
            .find(|&f| (b.face(f).unwrap().uses().count() == 1) == moves_disk)
            .unwrap();
        let area = if moves_disk { disk } else { 1200.0 - disk };
        let what = format!("disk {moves_disk} by {d}");
        let got = moved(&b, piece, d).unwrap_or_else(|e| panic!("{what}: {e}"));
        held(&got, 12000.0 + area * d, 8, &what);
    }
}

/// A 40 x 30 x 10 block whose top is imprinted with an r8 cylinder standing at `(cx, cy)`
/// from z = 5, the circle crossing the block's edge: the top split by an open arc into the
/// piece inside the circle and the rest, and each side face the circle crosses split by the
/// imprint's outline (two rulings and the arc at z = 5) into two pieces of one plane.
fn arced_block(cx: f64, cy: f64) -> Brep {
    let body = scx_make::block(
        &at([0.0; 3]),
        [40.0, 30.0, 10.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let tool = scx_make::cylinder(
        &at([cx, cy, 5.0]),
        mm(8.0),
        mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let body = with_cx(|cx| scx_boolean::imprint(&body, &tool, scx_boolean::Imprint::Edges, cx))
        .unwrap()
        .body;
    assert_eq!(tops(&body, 10.0).len(), 2, "the top is split in two");
    body
}

/// The piece of the top at z = 10 inside the circle of radius 8 about `(cx, cy)`.
fn arc_piece(b: &Brep, cx: f64, cy: f64) -> FaceId {
    let pieces: Vec<FaceId> = tops(b, 10.0)
        .into_iter()
        .filter(|&f| {
            let face = b.face(f).unwrap();
            let ps: Vec<Point3> = face.uses().map(|u| u.start().point()).collect();
            let n = ps.len() as f64;
            let (x, y) = ps
                .iter()
                .fold((0.0, 0.0), |(x, y), p| (x + p.x / n, y + p.y / n));
            (x - cx).hypot(y - cy) < 8.0
        })
        .collect();
    assert_eq!(pieces.len(), 1);
    pieces[0]
}

/// A step across an open arc (the pin's `is_step_across_edge` / `create_step_wall` with
/// curved rails ending on side faces, PF1944): the arced block's piece inside the circle
/// moved up or down 2. The wall between the two arcs is the r8 cylinder, its ends on the side
/// faces' imprinted rulings (the pin's `split_edges_at_step_corners`). The step adds or takes
/// off the piece's area times 2: a half disk at (40, 15), a quarter disk at the corner
/// (40, 30), and at (36, 15) the disk less the segment past x = 40 (chord half-width
/// `sqrt(48)`, half-angle `acos(1/2)`). The pin builds each as a checked solid (probed on the
/// pin): faces and volumes 9 12201.061929829746 / 11798.938070170254, 10
/// 12100.530964914873 / 11899.469035085127, 9 12323.508198948533 / 11676.491801051467.
#[test]
fn a_step_across_an_open_arc_is_built() {
    let segment = 64.0 * (PI - 0.5f64.acos()) + 4.0 * 48.0f64.sqrt();
    for (cx, cy, area, faces) in [
        (40.0, 15.0, 32.0 * PI, 9),
        (40.0, 30.0, 16.0 * PI, 10),
        (36.0, 15.0, segment, 9),
    ] {
        for d in [2.0, -2.0] {
            let b = arced_block(cx, cy);
            let piece = arc_piece(&b, cx, cy);
            let what = format!("arc at ({cx}, {cy}) by {d}");
            let got = moved(&b, piece, d).unwrap_or_else(|e| panic!("{what}: {e}"));
            held(&got, 12000.0 + area * d, faces, &what);
        }
    }
}

/// A 40 x 30 x 10 block whose top is imprinted with an r5 cylinder leaning `tilt` degrees
/// from z towards -y, its axis through `(cx, cy, 10)`, standing from z = 5: the top split by
/// an ellipse (semi-axes 5 along x, `5 / cos(tilt)` along y).
fn ellipsed_block(cx: f64, cy: f64, tilt: f64) -> Brep {
    let a = tilt.to_radians();
    let body = scx_make::block(
        &at([0.0; 3]),
        [40.0, 30.0, 10.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let frame = Frame::new(
        Point3::new(cx, cy - 5.0 * a.tan(), 5.0),
        Vec3::new(0.0, a.sin(), a.cos()),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let tool = scx_make::cylinder(
        &frame,
        mm(5.0),
        mm(12.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    with_cx(|cx| scx_boolean::imprint(&body, &tool, scx_boolean::Imprint::Edges, cx))
        .unwrap()
        .body
}

/// A step across a closed ellipse on a plane (the pin's ruled wall between two trimmed
/// ellipses): the ellipsed block's disk, or the rest of its top, moved up or down 2. The wall
/// between the two ellipses is the elliptic cylinder over them (the first rail's procedural
/// extrusion), its seam a new edge. The step adds or takes off the piece's area times 2: the
/// disk `pi 5 (5 / cos 30)`, the rest `1200` less it. The pin builds each as a checked solid
/// (probed on the pin; its imprint leaves the ellipse as two edges, so two walls and 9
/// faces): 12181.379920348963 / 11818.620079651033 for the disk, 14218.620079651033 /
/// 9781.379920348963 for the rest (within 1.6e-8 of the closed form, its walls ruled between
/// NURBS rails).
#[test]
fn a_step_across_a_closed_ellipse_on_a_plane_is_built() {
    let disk = PI * 25.0 / 30f64.to_radians().cos();
    for (moves_disk, d) in [(true, 2.0), (true, -2.0), (false, 2.0), (false, -2.0)] {
        let b = ellipsed_block(20.0, 15.0, 30.0);
        let piece = tops(&b, 10.0)
            .into_iter()
            .find(|&f| (b.face(f).unwrap().uses().count() == 1) == moves_disk)
            .unwrap();
        let area = if moves_disk { disk } else { 1200.0 - disk };
        let what = format!("ellipse disk {moves_disk} by {d}");
        let got = moved(&b, piece, d).unwrap_or_else(|e| panic!("{what}: {e}"));
        held(&got, 12000.0 + area * d, 8, &what);
    }
}

/// A leaning cylinder imprinted across the block's top edge (its section by the top an
/// ellipse cut by the side y = 30 or x = 40): the step across the open ellipse arc, as the
/// pin builds it. Its wall is the elliptic cylinder between the arc and its copy carried down
/// the axis, its ends on the side lines up from the imprint's edges down the side. The half
/// disk moves up only (down, its end would run into the side pieces across the imprint's
/// edges: the pin refuses `LoopsCross`); the rest moves up from either imprint and down from
/// the one on y = 30 (the pin builds it; on x = 40 it refuses `LoopsCross`, and scx refuses
/// too). Truth: the block plus the moved piece's area by the distance, the half disk
/// 25 pi / (2 cos 30) by the section of the r5 cylinder leaning 30 degrees.
#[test]
fn a_step_across_an_open_ellipse_arc_is_built() {
    let half = PI * 25.0 / 30f64.to_radians().cos() / 2.0;
    let cases = [
        ((40.0, 15.0), true, 2.0),
        ((40.0, 15.0), false, 2.0),
        ((20.0, 30.0), true, 2.0),
        ((20.0, 30.0), false, 2.0),
        ((20.0, 30.0), false, -2.0),
    ];
    for ((cx, cy), moves_disk, d) in cases {
        let b = ellipsed_block(cx, cy, 30.0);
        let piece = tops(&b, 10.0)
            .into_iter()
            .find(|&f| (b.face(f).unwrap().uses().count() == 2) == moves_disk)
            .unwrap();
        let area = if moves_disk { half } else { 1200.0 - half };
        let what = format!("ellipse arc at ({cx},{cy}) disk {moves_disk} by {d}");
        let got = moved(&b, piece, d).unwrap_or_else(|e| panic!("{what}: {e}"));
        held(&got, 12000.0 + area * d, 9, &what);
    }
}

/// The four C1 cubic spans of a closed blob (no circle or ellipse), about `(20, 15)`.
const BLOB: [[[f64; 2]; 4]; 4] = [
    [[6.0, 0.0], [6.0, 4.0], [2.0, 6.0], [0.0, 6.0]],
    [[0.0, 6.0], [-2.0, 6.0], [-7.0, 3.0], [-7.0, 0.0]],
    [[-7.0, 0.0], [-7.0, -3.0], [-3.0, -5.0], [0.0, -5.0]],
    [[0.0, -5.0], [3.0, -5.0], [6.0, -4.0], [6.0, 0.0]],
];

/// The point and derivative of the cubic Bézier span `span` at `t`.
fn bezier(span: &[[f64; 2]; 4], t: f64) -> ([f64; 2], [f64; 2]) {
    let s = 1.0 - t;
    let b = [s * s * s, 3.0 * t * s * s, 3.0 * t * t * s, t * t * t];
    let db = [
        -3.0 * s * s,
        3.0 * s * s - 6.0 * t * s,
        6.0 * t * s - 3.0 * t * t,
        3.0 * t * t,
    ];
    let (mut p, mut d) = ([0.0; 2], [0.0; 2]);
    for k in 0..4 {
        for j in 0..2 {
            p[j] += b[k] * span[k][j];
            d[j] += db[k] * span[k][j];
        }
    }
    (p, d)
}

/// Green's `1/2 (x y' - y x')` integrated over `[t0, t1]` of the span: the integrand is of
/// degree 5, so three Gauss points give it exactly (to rounding).
fn green(span: &[[f64; 2]; 4], t0: f64, t1: f64) -> f64 {
    let g = [
        (-(0.6_f64.sqrt()), 5.0 / 9.0),
        (0.0, 8.0 / 9.0),
        (0.6_f64.sqrt(), 5.0 / 9.0),
    ];
    let h = 0.5 * (t1 - t0);
    g.iter()
        .map(|&(x, w)| {
            let (p, d) = bezier(span, t0 + h * (x + 1.0));
            0.5 * h * w * (p[0] * d[1] - p[1] * d[0])
        })
        .sum()
}

/// The blob's area, by Green's theorem over each cubic span.
fn blob_area() -> f64 {
    BLOB.iter().map(|span| green(span, 0.0, 1.0)).sum()
}

/// The `t` where the span's `x`, monotone over it, is `x`: bisection to the last bit.
fn crossing(span: &[[f64; 2]; 4], x: f64) -> f64 {
    let rising = bezier(span, 1.0).0[0] > bezier(span, 0.0).0[0];
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    while hi - lo > f64::EPSILON {
        let mid = 0.5 * (lo + hi);
        if (bezier(span, mid).0[0] < x) == rising {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The blob's area left of its own `x = 4` (a block's side through it, the blob about
/// `(36, 15)` on a 40-wide block): Green over the spans from the first span's crossing round
/// to the last's (the first falls from `x = 6` to 0, the last rises back), closed by the
/// chord up the line `x = 4`, which adds `1/2 x dy`.
fn blob_area_left_of_4() -> f64 {
    let (a, b) = (crossing(&BLOB[0], 4.0), crossing(&BLOB[3], 4.0));
    let curve = green(&BLOB[0], a, 1.0)
        + green(&BLOB[1], 0.0, 1.0)
        + green(&BLOB[2], 0.0, 1.0)
        + green(&BLOB[3], 0.0, b);
    let (ya, yb) = (bezier(&BLOB[0], a).0[1], bezier(&BLOB[3], b).0[1]);
    curve + 0.5 * 4.0 * (ya - yb)
}

/// A 40 x 30 x 10 block whose top is imprinted with the blob about `(cx, 15)` extruded from
/// z = 5 to 15 (one wall, the four spans joined into one cubic B-spline): about `(20, 15)`
/// the top split by a closed NURBS curve, one vertex on it; about `(36, 15)` by an open arc of
/// it from the side `x = 40` round and back, the side split too.
fn blobbed_block(cx: f64) -> Brep {
    let doc = Document::default();
    let body = scx_make::block(
        &at([0.0; 3]),
        [40.0, 30.0, 10.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let pt = |q: [f64; 2]| scx_num::vector2d::Point2::new(q[0] + cx, q[1] + 15.0);
    let spans = BLOB.iter().map(|c| scx_planar::Segment::Cubic {
        start: pt(c[0]),
        c1: pt(c[1]),
        c2: pt(c[2]),
        end: pt(c[3]),
    });
    let region = scx_planar::Region::new(spans.collect(), vec![], doc.resolution()).unwrap();
    let tool = scx_make::extrude_joined(
        &region,
        &[vec![true; 4]],
        &at([0.0; 3]),
        scx_make::Span::new(mm(5.0), mm(15.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| scx_boolean::imprint(&body, &tool, scx_boolean::Imprint::Edges, cx))
        .unwrap()
        .body
}

/// A step across a closed NURBS curve on a plane (the pin's ruled wall between two trimmed
/// NURBS rails, `create_step_wall`): the blobbed block's blob, or the rest of its top, moved
/// up or down 2. The step adds or takes off the piece's area times 2. The pin builds all
/// four (probed on the pin's ops `offset_faces`, the profile one closed cubic NURBS curve
/// of these spans): 12218.9 / 11781.1 for the blob, 14181.1 / 9818.9 for the rest, within
/// 2e-16 of the closed form, 8 faces.
#[test]
fn a_step_across_a_closed_nurbs_curve_on_a_plane_is_built() {
    let blob = blob_area();
    assert!((blob - 109.45).abs() < 1e-12, "blob area {blob}");
    for (moves_blob, d) in [(true, 2.0), (true, -2.0), (false, 2.0), (false, -2.0)] {
        let b = blobbed_block(20.0);
        let piece = tops(&b, 10.0)
            .into_iter()
            .find(|&f| (b.face(f).unwrap().uses().count() == 1) == moves_blob)
            .unwrap();
        let area = if moves_blob { blob } else { 1200.0 - blob };
        let what = format!("blob {moves_blob} by {d}");
        let got = moved(&b, piece, d).unwrap_or_else(|e| panic!("{what}: {e}"));
        held(&got, 12000.0 + area * d, 8, &what);
    }
}

/// A step across an open NURBS arc on a plane (the pin's ruled wall between the two trimmed
/// rails, `create_step_wall`): the blob about `(36, 15)` runs out past the block's side
/// `x = 40`, so the top is split by an open arc of it, ending on the side's top edge. The blob's
/// piece of the top, or the rest, moved up or down 2, adds or takes off that piece's area
/// times 2; each end of the wall lies on the side plane (the wall's rulings there). The pin
/// builds all four (probed on the pin's ops `offset_faces`, the blob at `(36, 15)`):
/// 12195.056972058 / 11804.943027942 for the blob's piece, 14204.943027942 / 9795.056972058
/// for the rest, 9 faces, within 3e-12 of the closed form (its volume's own accuracy).
#[test]
fn a_step_across_an_open_nurbs_arc_on_a_plane_is_built() {
    let inside = blob_area_left_of_4();
    assert!(
        (12000.0 + 2.0 * inside - 12195.056972058).abs() < 1e-9 * 12000.0,
        "blob area left of the side {inside}"
    );
    for (moves_blob, d) in [(true, 2.0), (true, -2.0), (false, 2.0), (false, -2.0)] {
        let b = blobbed_block(36.0);
        // The blob's piece is bounded by the arc and one piece of the side's top edge.
        let piece = tops(&b, 10.0)
            .into_iter()
            .find(|&f| (b.face(f).unwrap().uses().count() == 2) == moves_blob)
            .unwrap();
        let area = if moves_blob { inside } else { 1200.0 - inside };
        let what = format!("open blob {moves_blob} by {d}");
        let got = moved(&b, piece, d).unwrap_or_else(|e| panic!("{what}: {e}"));
        held(&got, 12000.0 + area * d, 9, &what);
    }
}

/// A 40 x 30 x 10 block imprinted (edges) with the box `[10, x1] x [10, 20] x [5, 15]`: the
/// top split by the box's outline into its piece and the rest, and where `x1` passes the side
/// `x = 40`, that side split too by the box's outline (two lines up from z = 5 and the line
/// at z = 5 between them). The pieces' loops turn at notch corners where two of the
/// imprint's edges meet, both steps between the same two faces when a piece moves.
fn rect_block(x1: f64) -> Brep {
    let body = scx_make::block(
        &at([0.0; 3]),
        [40.0, 30.0, 10.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let tool = scx_make::block(
        &at([10.0, 10.0, 5.0]),
        [x1 - 10.0, 10.0, 10.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    with_cx(|cx| scx_boolean::imprint(&body, &tool, scx_boolean::Imprint::Edges, cx))
        .unwrap()
        .body
}

/// The plane face through `on` facing `normal` whose loops lie inside the box `[lo, hi]`
/// (`inside`), or the one whose loops do not (the rest of that plane).
fn plane_piece(
    b: &Brep,
    on: [f64; 3],
    normal: [f64; 3],
    lo: [f64; 3],
    hi: [f64; 3],
    inside: bool,
) -> FaceId {
    let n = Vec3::new(normal[0], normal[1], normal[2]);
    let q = Point3::new(on[0], on[1], on[2]);
    let pieces: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                (p.frame().origin() - q).dot(n).abs() < 1e-9 && p.frame().z().as_vec().dot(n) > 0.5
            }
            _ => false,
        })
        .filter(|f| {
            let within = f.uses().all(|u| {
                let p = u.start().point();
                (0..3).all(|i| {
                    let c = [p.x, p.y, p.z][i];
                    c >= lo[i] - 1e-9 && c <= hi[i] + 1e-9
                })
            });
            within == inside
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(pieces.len(), 1, "one piece through {on:?} inside {inside}");
    pieces[0]
}

/// Steps closed at notch corners, where the moved piece's loop turns between two step edges
/// of the same two faces (PF2013; the pin closes the two walls' gap there,
/// `step_gaps::close_loop_gap`, and splits the edges across at the walls' corners,
/// `split_edges_at_step_corners`): the rect block with the box across the side `x = 40`. The
/// top piece `[10, 40] x [10, 20]`, the rest of the top, the side piece `[10, 20] x [5, 10]`
/// and the rest of the side, each moved up or down 2, add or take off the piece's area times
/// 2, 11 faces. The pin builds all eight (probed on the pin's ops `offset_faces`): 12600 /
/// 11400, 13800 / 10200, 12100 / 11900, 12500 / 11500.
#[test]
fn steps_meeting_at_notch_corners_are_built() {
    // (name, a point on the plane and its normal, the piece's box, inside, area)
    let cases = [
        (
            "top piece",
            [0.0, 0.0, 10.0],
            [0.0, 0.0, 1.0],
            [10.0, 10.0, 10.0],
            [40.0, 20.0, 10.0],
            true,
            300.0,
        ),
        (
            "top rest",
            [0.0, 0.0, 10.0],
            [0.0, 0.0, 1.0],
            [10.0, 10.0, 10.0],
            [40.0, 20.0, 10.0],
            false,
            900.0,
        ),
        (
            "side piece",
            [40.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [40.0, 10.0, 5.0],
            [40.0, 20.0, 10.0],
            true,
            50.0,
        ),
        (
            "side rest",
            [40.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [40.0, 10.0, 5.0],
            [40.0, 20.0, 10.0],
            false,
            250.0,
        ),
    ];
    for (name, on, normal, lo, hi, inside, area) in cases {
        for d in [2.0, -2.0] {
            let b = rect_block(45.0);
            let what = format!("{name} by {d}");
            let piece = plane_piece(&b, on, normal, lo, hi, inside);
            let got = moved(&b, piece, d).unwrap_or_else(|e| panic!("{what}: {e}"));
            held(&got, 12000.0 + area * d, 11, &what);
        }
    }
}

/// Notch corners on a side cut by an imprinted NURBS prism (PF2013): the blobbed block about
/// `(36, 15)` has its side `x = 40` split by the blob's two rulings up from z = 5 and the line
/// at z = 5 between them. The side piece moved out or in 2, or the rest of the side out 2,
/// adds or takes off the piece's area times 2 (its width the blob's chord at x = 40, its
/// height 5), 11 faces. The pin builds those three (probed on the pin's ops `offset_faces`):
/// 12083.705498608 / 11916.294501392 for the piece, 12516.294501392 for the rest. The rest
/// moved in 2 runs the top's arc ends across the moved side: the pin refuses it
/// (`LoopsCross`), and scx refuses it as a change of topology.
#[test]
fn steps_meeting_at_notch_corners_under_a_nurbs_arc_are_built() {
    let (a, b) = (crossing(&BLOB[0], 4.0), crossing(&BLOB[3], 4.0));
    let chord = bezier(&BLOB[0], a).0[1] - bezier(&BLOB[3], b).0[1];
    let piece = 5.0 * chord;
    assert!(
        (12000.0 + 2.0 * piece - 12083.705498608).abs() < 1e-9 * 12000.0,
        "side piece area {piece}"
    );
    let side = |b: &Brep, inside| {
        plane_piece(
            b,
            [40.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [40.0, 0.0, 5.0],
            [40.0, 30.0, 10.0],
            inside,
        )
    };
    for (inside, d, area) in [
        (true, 2.0, piece),
        (true, -2.0, piece),
        (false, 2.0, 300.0 - piece),
    ] {
        let b = blobbed_block(36.0);
        let what = format!("blob side piece {inside} by {d}");
        let got = moved(&b, side(&b, inside), d).unwrap_or_else(|e| panic!("{what}: {e}"));
        held(&got, 12000.0 + area * d, 11, &what);
    }
    let b = blobbed_block(36.0);
    let refused = moved(&b, side(&b, false), -2.0).unwrap_err();
    assert!(
        refused.contains("TopologyChanges"),
        "blob side rest by -2: {refused}"
    );
}

/// Notch corners on a side cut by an imprinted cylinder (PF2013): the arced block about
/// `(cx, 15)` has its side `x = 40` split by the circle's two rulings up from z = 5 and the
/// line at z = 5 between them. The side piece or the rest of the side moved out or in 2 adds
/// or takes off the piece's area times 2 (the piece's width the circle's chord at x = 40,
/// its height 5), 11 faces. The pin (probed on its ops `offset_faces`) builds all but two,
/// each within 1e-9 of the closed form: at 40, 12160, and the rest 12440 / 11560; at 36,
/// 12138.564064606 / 11861.435935394, and the rest 12461.435935394. Where the moved face's
/// arc end at the top would run into the strip the step opens (the piece moved in at 40, the
/// rest moved in at 36), the pin refuses `LoopsCross`, and scx refuses it as a change of
/// topology.
#[test]
fn steps_meeting_at_notch_corners_under_an_arc_are_built() {
    let side = |b: &Brep, inside| {
        plane_piece(
            b,
            [40.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [40.0, 0.0, 5.0],
            [40.0, 30.0, 10.0],
            inside,
        )
    };
    for (cx, inside, d, built) in [
        (40.0, true, 2.0, true),
        (40.0, true, -2.0, false),
        (40.0, false, 2.0, true),
        (40.0, false, -2.0, true),
        (36.0, true, 2.0, true),
        (36.0, true, -2.0, true),
        (36.0, false, 2.0, true),
        (36.0, false, -2.0, false),
    ] {
        let chord = 2.0 * (64.0f64 - (40.0 - cx) * (40.0 - cx)).sqrt();
        let area = if inside {
            5.0 * chord
        } else {
            300.0 - 5.0 * chord
        };
        let b = arced_block(cx, 15.0);
        let what = format!("arc at {cx} side piece {inside} by {d}");
        let got = moved(&b, side(&b, inside), d);
        if built {
            let got = got.unwrap_or_else(|e| panic!("{what}: {e}"));
            held(&got, 12000.0 + area * d, 11, &what);
        } else {
            let refused = got.err().unwrap_or_else(|| panic!("{what}: built"));
            assert!(refused.contains("TopologyChanges"), "{what}: {refused}");
        }
    }
}

/// An r5 x 10 cylinder imprinted with the block `x > 0` from `z = zcut` up: its side split
/// along the rulings at `y = +-5` (and its seam at `x = 5` where the block reaches it), its
/// top (and its bottom, for a block through it) split along `x = 0`.
fn ruled_cylinder(zcut: f64) -> Brep {
    let doc = Document::default();
    let body = scx_make::cylinder(
        &at([0.0; 3]),
        mm(5.0),
        mm(10.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    ruled(&body, zcut)
}

/// A cone r5 -> r2 over height 10 imprinted as [`ruled_cylinder`]: its side split along the
/// rulings at `y = 0` (and its seam at `x > 0` where the block reaches it), its disks along
/// `x = 0`.
fn ruled_cone(zcut: f64) -> Brep {
    let doc = Document::default();
    let body = scx_make::cone(
        &at([0.0; 3]),
        [mm(5.0), mm(2.0)],
        mm(10.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    ruled(&body, zcut)
}

/// `body` imprinted with the block `x > 0` from `z = zcut` up.
fn ruled(body: &Brep, zcut: f64) -> Brep {
    let doc = Document::default();
    let tool = scx_make::block(
        &at([0.0, -10.0, zcut]),
        [10.0, 20.0, 20.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| scx_boolean::imprint(body, &tool, scx_boolean::Imprint::Edges, cx))
        .unwrap()
        .body
}

/// The fraction of a turn the cylinder face `f` of an r5 body spans: a quarter where one of
/// its vertices lies off the plane `x = 0` (the seam at `x = 5`), else a half.
fn turn_of(b: &Brep, f: FaceId) -> f64 {
    let face = b.face(f).unwrap();
    if face.uses().any(|u| u.start().point().x > 1.0) {
        0.25
    } else {
        0.5
    }
}

/// Steps between pieces of one curved surface (PF2018, the pin's `is_step_across_edge` /
/// `create_step_wall`): an r5 x 10 cylinder imprinted with the block `x > 0`, its side split
/// along two rulings (a half and two quarters, the seam between them) and its top and
/// bottom along `x = 0`. Every face moved out or in by 1: a side piece's rulings step to the
/// radial plane strip between the old and new radius (the pin's ruled wall between the two
/// rulings), and a disk half's split line steps with ends on the side pieces of one cylinder
/// (the wall meets it in the ruling). Closed form: a side piece spanning a fraction `t` of a
/// turn adds `t pi ((5 + d)^2 - 25) 10`, a disk half `d 25 pi / 2`. The pin builds all 14 at
/// these volumes (probe, 12-08): 958.185759345 / 644.026493986 (half), 871.791961371 /
/// 714.712328692 (quarters), 824.668071567 / 746.128255228 (disk halves).
#[test]
fn steps_between_pieces_of_a_cylinder_split_along_rulings_are_built() {
    let b = ruled_cylinder(-5.0);
    assert_eq!(b.faces().count(), 7);
    let base = 250.0 * PI;
    for f in b.faces().map(scx_brep::Face::id).collect::<Vec<_>>() {
        for d in [1.0, -1.0] {
            let (want, faces) = match b.face(f).unwrap().surface() {
                Surface::Cylinder(_) => {
                    let r = 5.0 + d;
                    (base + turn_of(&b, f) * PI * (r * r - 25.0) * 10.0, 9)
                }
                _ => (base + d * 12.5 * PI, 8),
            };
            let what = format!("{f:?} by {d}");
            let got = moved(&b, f, d).unwrap_or_else(|e| panic!("{what}: {e}"));
            held(&got, want, faces, &what);
        }
    }
}

/// The disks of a cylinder with a notch piece cut off its side (the block `x > 0, z > 5`
/// imprinted): the top's halves step along `x = 0` with ends on the side's pieces of one
/// cylinder (a ruling each), and the whole bottom moves as before. Closed form: `250 pi` plus
/// `d 25 pi / 2` for a top half, `d 25 pi` for the bottom; the pin builds these (probe, 12-08:
/// 824.668071567 / 746.128255228 for a top half).
#[test]
fn disk_steps_beside_a_notched_cylinder_side_are_built() {
    let b = ruled_cylinder(5.0);
    assert_eq!(b.faces().count(), 6);
    let base = 250.0 * PI;
    let mut halves = 0;
    for f in b.faces().map(scx_brep::Face::id).collect::<Vec<_>>() {
        let Surface::Plane(p) = b.face(f).unwrap().surface() else {
            continue;
        };
        let top = p.frame().origin().z > 5.0;
        halves += usize::from(top);
        for d in [1.0, -1.0] {
            let (want, faces) = if top {
                (base + d * 12.5 * PI, 7)
            } else {
                (base + d * 25.0 * PI, 6)
            };
            let what = format!("{f:?} by {d}");
            let got = moved(&b, f, d).unwrap_or_else(|e| panic!("{what}: {e}"));
            held(&got, want, faces, &what);
        }
    }
    assert_eq!(halves, 2);
}

/// The side pieces of a cylinder with a notch piece cut off its side (PF2019, the block
/// `x > 0, z > 5` imprinted: the notch split by the seam at `x = 5` into two quarters, the
/// rest of the side round below `z = 5` and half round above). A piece moved out or in by 1
/// steps along its rulings (the radial plane strip) and along the arc at `z = 5` (the plane
/// annulus sector between the old arc at the two radii); the steps meet at corners where
/// the ruling meets the arc, and at the seam's end where the arc steps meet the seam's (the
/// mitre, the lower seam going to the new vertex). Closed form: a piece spanning a turn
/// fraction `t` over height `h` adds `t h pi ((5 + d)^2 - 25)` (a quarter `t h = 5 / 4`, the
/// rest `10 / 2 + 5 = 7.5`). The pin builds all six (probe, 12-08): quarters 828.595062384 /
/// 750.055246045, the rest 1044.579557319 / 573.340659280.
#[test]
fn side_steps_of_a_notched_cylinder_are_built() {
    let b = ruled_cylinder(5.0);
    let base = 250.0 * PI;
    let mut sides = 0;
    for f in b.faces().map(scx_brep::Face::id).collect::<Vec<_>>() {
        let face = b.face(f).unwrap();
        let Surface::Cylinder(_) = face.surface() else {
            continue;
        };
        sides += 1;
        let notch = face.uses().all(|u| u.start().point().z > 4.0);
        let (th, faces) = if notch { (1.25, 9) } else { (7.5, 9) };
        for d in [1.0, -1.0] {
            let want = base + th * PI * ((5.0 + d) * (5.0 + d) - 25.0);
            let what = format!("{f:?} (notch {notch}) by {d}");
            let got = moved(&b, f, d).unwrap_or_else(|e| panic!("{what}: {e}"));
            held(&got, want, faces, &what);
        }
    }
    assert_eq!(sides, 3);
}

/// `body` imprinted with the slab `z > z0` (a 20 x 20 block from `z0` up).
fn split_at(body: &Brep, z0: f64) -> Brep {
    let doc = Document::default();
    let tool = scx_make::block(
        &at([-10.0, -10.0, z0]),
        [20.0, 20.0, 20.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| scx_boolean::imprint(body, &tool, scx_boolean::Imprint::Edges, cx))
        .unwrap()
        .body
}

/// The volume `2 pi` times the first moment about the axis of the meridian polygon `p`
/// (radius, height), by Pappus.
fn revolved(p: &[(f64, f64)]) -> f64 {
    let mut s = 0.0;
    for (i, &(x0, y0)) in p.iter().enumerate() {
        let (x1, y1) = p[(i + 1) % p.len()];
        s += (x0 + x1) * (x0 * y1 - x1 * y0);
    }
    (2.0 * PI * s / 6.0).abs()
}

/// A ring step between the two pieces of a sphere split by a circle (PF2020): an r5 sphere
/// imprinted by `z > 2`, the cap or the rest moved out or in by 1. The rails are the circle
/// scaled about the centre onto each new sphere and the wall the cone through the centre
/// between them (the pin's ruled wall between the two offset circles), so the solid is two
/// ball sectors: the cap's solid angle is 0.3 of the sphere (`(1 - 2/5) / 2`), and a piece
/// moved by `d` holds its share of the r`(5 + d)` ball. The pin builds all four (probe,
/// 12-08): cap 637.952748189 / 446.943914851, rest 790.424711643 / 344.737433854.
#[test]
fn a_ring_step_between_pieces_of_a_sphere_is_built() {
    let doc = Document::default();
    let ball = scx_make::sphere(&at([0.0; 3]), mm(5.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let b = split_at(&ball, 2.0);
    assert_eq!(b.faces().count(), 2);
    let ball = |r: f64| 4.0 / 3.0 * PI * r * r * r;
    for f in b.faces().map(scx_brep::Face::id).collect::<Vec<_>>() {
        let cap = b.face(f).unwrap().uses().all(|u| u.start().point().z > 1.0);
        let share = if cap { 0.3 } else { 0.7 };
        for d in [1.0, -1.0] {
            let want = share * ball(5.0 + d) + (1.0 - share) * ball(5.0);
            let what = format!("{f:?} (cap {cap}) by {d}");
            let got = moved(&b, f, d).unwrap_or_else(|e| panic!("{what}: {e}"));
            held(&got, want, 3, &what);
        }
    }
}

/// A ring step between the two pieces of a cone split by a circle (PF2020): a cone r5 -> r2
/// over height 10 imprinted by `z > 5` (the circle of radius 3.5), each piece moved out or in
/// by 1. The rails are the circle carried along the cone's normal onto each new cone and the
/// wall the cone of normal lines between them (the pin's ruled wall), its disk extended to
/// the moved cone. Closed form by Pappus over the meridian polygon: the moved side's line is
/// the old one carried by `d` along the unit normal `(1, 0.3) / sqrt(1.09)`, meeting its
/// disk's plane at radius `5 + d sqrt(1.09)` (bottom) or `2 + d sqrt(1.09)` (top). The pin
/// builds all eight (probe, 12-08: the top piece 511.798923870 / 332.661181415).
#[test]
fn a_ring_step_between_pieces_of_a_cone_is_built() {
    let doc = Document::default();
    let cone = scx_make::cone(
        &at([0.0; 3]),
        [mm(5.0), mm(2.0)],
        mm(10.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let b = split_at(&cone, 5.0);
    assert_eq!(b.faces().count(), 4);
    let q = 1.09_f64.sqrt();
    let mut cones = 0;
    for f in b.faces().map(scx_brep::Face::id).collect::<Vec<_>>() {
        let Surface::Cone(_) = b.face(f).unwrap().surface() else {
            continue;
        };
        cones += 1;
        let top = b.face(f).unwrap().uses().any(|u| u.start().point().z > 6.0);
        for d in [1.0, -1.0] {
            let p = (3.5 + d / q, 5.0 + 0.3 * d / q);
            let want = if top {
                revolved(&[
                    (0.0, 0.0),
                    (5.0, 0.0),
                    (3.5, 5.0),
                    p,
                    (2.0 + d * q, 10.0),
                    (0.0, 10.0),
                ])
            } else {
                revolved(&[
                    (0.0, 0.0),
                    (5.0 + d * q, 0.0),
                    p,
                    (3.5, 5.0),
                    (2.0, 10.0),
                    (0.0, 10.0),
                ])
            };
            let what = format!("{f:?} (top {top}) by {d}");
            let got = moved(&b, f, d).unwrap_or_else(|e| panic!("{what}: {e}"));
            held(&got, want, 5, &what);
        }
    }
    assert_eq!(cones, 2);
}

/// The volume change of a cone r5 -> r2 over height 10 (`V0`) with its side moved by `d`
/// along the normal, by Pappus: the side's line carried along the unit normal
/// `(1, 0.3) / sqrt(1.09)`, meeting the disks' planes at radius `5 + d sqrt(1.09)` and
/// `2 + d sqrt(1.09)`. With `split`, the change below and above `z = split` apart, the two
/// parts parted by the normal line through the side's point there.
fn cone_side_gain(d: f64, split: Option<f64>) -> [f64; 2] {
    let q = 1.09_f64.sqrt();
    let v0 = revolved(&[(0.0, 0.0), (5.0, 0.0), (2.0, 10.0), (0.0, 10.0)]);
    let Some(z) = split else {
        let all = revolved(&[
            (0.0, 0.0),
            (5.0 + d * q, 0.0),
            (2.0 + d * q, 10.0),
            (0.0, 10.0),
        ]);
        return [all - v0, 0.0];
    };
    let r = 5.0 - 0.3 * z;
    let p = (r + d / q, z + 0.3 * d / q);
    let below = revolved(&[
        (0.0, 0.0),
        (5.0 + d * q, 0.0),
        p,
        (r, z),
        (2.0, 10.0),
        (0.0, 10.0),
    ]);
    let above = revolved(&[
        (0.0, 0.0),
        (5.0, 0.0),
        (r, z),
        p,
        (2.0 + d * q, 10.0),
        (0.0, 10.0),
    ]);
    [below - v0, above - v0]
}

/// The volume change of the same cone with its bottom (`top` false) or top disk moved out by
/// `d`: the frustum carried on to the new plane.
fn cone_disk_gain(d: f64, top: bool) -> f64 {
    let v0 = revolved(&[(0.0, 0.0), (5.0, 0.0), (2.0, 10.0), (0.0, 10.0)]);
    let moved = if top {
        [
            (0.0, 0.0),
            (5.0, 0.0),
            (2.0 - 0.3 * d, 10.0 + d),
            (0.0, 10.0 + d),
        ]
    } else {
        [(0.0, -d), (5.0 + 0.3 * d, -d), (2.0, 10.0), (0.0, 10.0)]
    };
    revolved(&moved) - v0
}

/// Steps between pieces of one cone split along rulings (PF2018 for cones, the pin's
/// `is_step_across_edge` / `create_step_wall`): a cone r5 -> r2 over height 10 imprinted with
/// the block `x > 0`, its side split into a half and two quarters (the seam between them) and
/// its disks into halves. Every face moved out or in by 1: a side piece's rulings step to the
/// plane strip through the axis between the old and new cone (the pin's ruled wall between
/// the two moved rulings), a disk half's split line steps with ends on the side's pieces of
/// one cone. Closed form: a side piece spanning a fraction `t` of a turn changes the volume by
/// `t` times the whole side's move ([`cone_side_gain`]), a disk half by half the disk's
/// ([`cone_disk_gain`]). The pin builds only the bottom halves moved out (probe, 12-08:
/// 450.080271517, as here) and refuses the rest as not a manifold solid; scx builds all 14.
#[test]
fn steps_between_pieces_of_a_cone_split_along_rulings_are_built() {
    let b = ruled_cone(-5.0);
    assert_eq!(b.faces().count(), 7);
    let v0 = revolved(&[(0.0, 0.0), (5.0, 0.0), (2.0, 10.0), (0.0, 10.0)]);
    for f in b.faces().map(scx_brep::Face::id).collect::<Vec<_>>() {
        for d in [1.0, -1.0] {
            let (want, faces) = match b.face(f).unwrap().surface() {
                Surface::Cone(_) => (v0 + turn_of(&b, f) * cone_side_gain(d, None)[0], 9),
                Surface::Plane(p) => {
                    let top = p.frame().origin().z > 5.0;
                    (v0 + 0.5 * cone_disk_gain(d, top), 8)
                }
                other => panic!("unexpected face {other:?}"),
            };
            let what = format!("{f:?} by {d}");
            let got = moved(&b, f, d).unwrap_or_else(|e| panic!("{what}: {e}"));
            held(&got, want, faces, &what);
        }
    }
}

/// A cone with a notch piece cut off its side (PF2019 for cones: the block `x > 0, z > 5`
/// imprinted, the notch split by the seam into two quarters, the rest of the side round below
/// `z = 5` and half round above, the top in halves). A side piece steps along its rulings
/// (the plane strip through the axis) and along the arc at `z = 5` (the cone of normal lines
/// between the arc carried along the normal onto each new cone), meeting at corners and at the
/// seam's mitre; the top halves step along `x = 0`. Closed form ([`cone_side_gain`] parted at
/// `z = 5`, [`cone_disk_gain`]): a quarter changes by a quarter of the part above, the rest by
/// the part below and half the part above, a top half by half the top's move, the bottom by
/// the bottom's. The pin builds only the bottom (probe, 12-08: 491.753498066 / 334.485369828,
/// as here) and refuses the rest as not a manifold solid; scx builds all 12.
#[test]
fn steps_of_a_notched_cone_are_built() {
    let b = ruled_cone(5.0);
    assert_eq!(b.faces().count(), 6);
    let v0 = revolved(&[(0.0, 0.0), (5.0, 0.0), (2.0, 10.0), (0.0, 10.0)]);
    let mut quarters = 0;
    for f in b.faces().map(scx_brep::Face::id).collect::<Vec<_>>() {
        let face = b.face(f).unwrap();
        let quarter = face.uses().all(|u| u.start().point().z > 4.0);
        quarters += usize::from(quarter && matches!(face.surface(), Surface::Cone(_)));
        for d in [1.0, -1.0] {
            let (want, faces) = match face.surface() {
                Surface::Cone(_) => {
                    let [below, above] = cone_side_gain(d, Some(5.0));
                    if quarter {
                        (v0 + 0.25 * above, 9)
                    } else {
                        (v0 + below + 0.5 * above, 10)
                    }
                }
                Surface::Plane(p) if p.frame().origin().z > 5.0 => {
                    (v0 + 0.5 * cone_disk_gain(d, true), 7)
                }
                Surface::Plane(_) => (v0 + cone_disk_gain(d, false), 6),
                other => panic!("unexpected face {other:?}"),
            };
            let what = format!("{f:?} by {d}");
            let got = moved(&b, f, d).unwrap_or_else(|e| panic!("{what}: {e}"));
            held(&got, want, faces, &what);
        }
    }
    assert_eq!(quarters, 2);
}

/// The middles of face `f`'s edges (its poles left out).
fn edge_mids(b: &Brep, f: FaceId) -> Vec<Point3> {
    b.face(f)
        .unwrap()
        .uses()
        .filter_map(|u| match u.edge().shape() {
            EdgeShape::Curve { curve, interval } => Some(curve.point(interval.mid())),
            EdgeShape::Collapsed => None,
        })
        .collect()
}

/// An r5 sphere imprinted with the block `x > 0` from `z = zcut` up.
fn ruled_sphere(zcut: f64) -> Brep {
    let doc = Document::default();
    let ball = scx_make::sphere(&at([0.0; 3]), mm(5.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    ruled(&ball, zcut)
}

/// Steps along meridians between pieces of one sphere (PF2018 for spheres): an r5 sphere
/// imprinted with the block `x > 0`, its face split into the half `x < 0` and two quarters
/// (the seam between them), every piece pole to pole. A piece moved out or in by 1 steps along
/// its meridians: the rails are the meridian scaled about the centre onto each new sphere,
/// the wall the plane sector between them; at each pole the steps meet in a mitre whose line
/// up the end is the axis, the pole's collapsed edge going with the moved piece and a new one
/// staying for the others. Every wall runs through the centre, so a piece spanning a share `t`
/// of the solid angle holds `t` of the r`(5 + d)` ball and `1 - t` of the r5 one. The pin
/// builds all six at these volumes (probe, 12-08): half 714.188729916 / 395.840674352,
/// quarters 618.893752757 / 459.719724975. Moving the half, its two walls are one plane and
/// come out as one face (4 faces; the pin keeps 5).
#[test]
fn meridian_steps_between_pieces_of_a_sphere_are_built() {
    let b = ruled_sphere(-10.0);
    assert_eq!(b.faces().count(), 3);
    let ball = |r: f64| 4.0 / 3.0 * PI * r * r * r;
    for f in b.faces().map(scx_brep::Face::id).collect::<Vec<_>>() {
        let quarter = edge_mids(&b, f).iter().any(|p| p.x > 1.0);
        let (t, faces) = if quarter { (0.25, 5) } else { (0.5, 4) };
        for d in [1.0, -1.0] {
            let want = t * ball(5.0 + d) + (1.0 - t) * ball(5.0);
            let what = format!("{f:?} (quarter {quarter}) by {d}");
            let got = moved(&b, f, d).unwrap_or_else(|e| panic!("{what}: {e}"));
            held(&got, want, faces, &what);
        }
    }
}

/// A sphere with a notch piece cut off it (the block `x > 0, z > 2` imprinted: the notch split
/// by the seam into two pieces, the rest pole to pole). A piece moved by 1 steps along the arc
/// at `z = 2` (the cone of normal lines through the centre between the arc scaled onto each
/// new sphere) and along the meridians, meeting at corners where a meridian meets the arc, at
/// the seam's mitre and at the pole. The cap above `z = 2` is 0.3 of the solid angle, the notch
/// half of it, so a notch piece spans 0.075 and the rest 0.85; a piece spanning `t` holds `t`
/// of the r`(5 + d)` ball and `1 - t` of the r5 one. The pin builds all six at these volumes
/// (probe, 12-08): the rest 847.601697939 / 306.410003480, notch pieces 552.187268746 /
/// 504.435060411.
#[test]
fn steps_of_a_notched_sphere_are_built() {
    let b = ruled_sphere(2.0);
    assert_eq!(b.faces().count(), 3);
    let ball = |r: f64| 4.0 / 3.0 * PI * r * r * r;
    let mut notch = 0;
    for f in b.faces().map(scx_brep::Face::id).collect::<Vec<_>>() {
        let piece = edge_mids(&b, f).iter().all(|p| p.z > 1.9);
        notch += usize::from(piece);
        let t = if piece { 0.075 } else { 0.85 };
        for d in [1.0, -1.0] {
            let want = t * ball(5.0 + d) + (1.0 - t) * ball(5.0);
            let what = format!("{f:?} (notch {piece}) by {d}");
            let got = moved(&b, f, d).unwrap_or_else(|e| panic!("{what}: {e}"));
            held(&got, want, 6, &what);
        }
    }
    assert_eq!(notch, 2);
}
