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
