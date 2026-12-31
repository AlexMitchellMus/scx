// Written for solidcorex. Apache-2.0.
//! A ring or a ball whose one face is cut in pieces, every piece moved out together (issue #1252): the pieces
//! go by one surface, so the edges between them stay on it. The direct move gives what the offset gives,
//! whose volume is the whole ring's or ball's.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_base::error::ErrorKind;
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_local::Motion;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::powi;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces};
use scx_surface::{Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let mut p = PlainCx::new();
    f(&mut p.cx(&d))
}

fn all(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

/// Every face of `b` cut by the plane through the origin square to `n`.
fn split(b: &Brep, n: Vec3) -> Brep {
    split_at(b, Point3::ORIGIN, n)
}

/// Every face of `b` cut by the plane through `at` square to `n`.
fn split_at(b: &Brep, at: Point3, n: Vec3) -> Brep {
    let x = if n.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let s = Surface::Plane(Plane::new(Frame::new(at, n, x).unwrap()));
    run(|cx| split_faces(b, &all(b), &[Tool::Surface(&s)], cx))
        .unwrap()
        .body
}

/// `b` passes the full check, has the faces of `was` and the volume `want`.
fn is(b: &Brep, was: &Brep, want: f64, name: &str) {
    let checked = run(|cx| scx_check::check(b, cx, scx_check::Scope::Full)).unwrap();
    assert!(checked.list.is_empty(), "{name}: {:?}", checked.list);
    whole(b, was, want, name);
}

/// `b` has the faces of `was` and the volume `want`.
fn whole(b: &Brep, was: &Brep, want: f64, name: &str) {
    let acc = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let v = scx_mass::volume(b, acc, &mut scratch, &mut budget, &Stop::new());
    let v = v.unwrap().value;
    assert!((v - want).abs() < 1e-5, "{name}: {v} not {want}");
    assert_eq!(all(b), all(was), "{name}");
}

/// Every face of `b` moved out by `by`, by the offset and by the direct move, to the volume `want`.
fn moved(b: &Brep, by: f64, want: f64, name: &str) {
    for promoted in [true, false] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            moved_in(b, by, want, (promoted, proofs), name);
        }
    }
}

/// [`moved`] with nets read as what they are or not, and in one proof mode.
fn moved_in(b: &Brep, by: f64, want: f64, (promoted, proofs): (bool, Proofs), name: &str) {
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promoted);
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let name = format!("{name} by {by}, promoted {promoted}, {proofs:?}");
    let asks: Vec<_> = all(b).into_iter().map(|f| (f, mm(by))).collect();
    let offset = offset_faces(b, &asks, Join::Extend, cx);
    let offset = offset.unwrap_or_else(|e| panic!("offset {name}: {e:?}"));
    is(&offset.body, b, want, &format!("offset {name}"));
    let moved = direct::move_faces(b, &all(b), Motion::Offset(mm(by)), cx);
    let moved = moved.unwrap_or_else(|e| panic!("move {name}: {e:?}"));
    // the same way as the offset's, whose body is checked
    whole(&moved.body, b, want, &format!("move {name}"));
}

fn ring() -> Brep {
    run(|cx| scx_make::torus(&Frame::WORLD, mm(10.), mm(3.), cx))
        .unwrap()
        .body
}

/// The volume of a ring of tube radius `r` about a circle of radius 10 (Pappus).
fn of_ring(r: f64) -> f64 {
    2. * PI * PI * 10. * r * r
}

/// The tube cut across, its seam on the cut and beside it, and the ring cut round its middle.
#[test]
fn a_ring_in_pieces_is_moved_as_the_whole_ring() {
    let ring = ring();
    let turned = Vec3::new(0.8, 0.6, 0.);
    for (n, name) in [
        (Vec3::X, "across"),
        (Vec3::Y, "along the seam"),
        (turned, "turned"),
        (Vec3::Z, "round"),
    ] {
        let b = split(&ring, n);
        assert!(b.faces().len() > 1, "{name}");
        for by in [0.5, -0.5] {
            moved(&b, by, of_ring(3. + by), name);
        }
    }
}

/// The ring turned about its axis by `a`, its seam with it.
fn turned_ring(a: f64) -> Brep {
    let x = Vec3::new(scx_num::fmath::cos(a), scx_num::fmath::sin(a), 0.);
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, x).unwrap();
    run(|cx| scx_make::torus(&frame, mm(10.), mm(3.), cx))
        .unwrap()
        .body
}

/// The ring, its seam turned by `seam`, cut by the plane through `at` square to `n` and moved out by `by`.
fn cut_beside(at: Point3, n: Vec3, seam: f64, by: f64) {
    let b = split_at(&turned_ring(seam), at, n);
    assert!(b.faces().len() > 1);
    for settings in [(true, Proofs::Prove), (false, Proofs::Sample)] {
        moved_in(
            &b,
            by,
            of_ring(3. + by),
            settings,
            &format!("cut at {at:?}, seam {seam}"),
        );
    }
}

/// Planes beside the axis cut the tube on curves that are no circles: twice through the tube, through its
/// inside alone, and aslant. The seam runs through the cut (at 1.3 the first, at 0 the second, at both the
/// third) and away from it.
mod beside_the_axis {
    use super::{Point3, Vec3, cut_beside};

    macro_rules! cuts {
        ($($name:ident: $at:expr, $n:expr, $seam:expr, $by:expr;)*) => {
            $(#[test]
            fn $name() {
                cut_beside($at, $n, $seam, $by);
            })*
        };
    }

    const TUBE: Point3 = Point3::new(2., 0., 0.);
    const INSIDE: Point3 = Point3::new(8., 0., 0.);
    const ASLANT: Vec3 = Vec3::new(0.1, 0., 1.);

    cuts! {
        through_the_tube_out: TUBE, Vec3::X, 0., 0.5;
        through_the_tube_in: TUBE, Vec3::X, 0., -0.5;
        through_the_tube_and_the_seam_out: TUBE, Vec3::X, 1.3, 0.5;
        through_the_tube_and_the_seam_in: TUBE, Vec3::X, 1.3, -0.5;
        in_the_tube_out: INSIDE, Vec3::X, 1.3, 0.5;
        in_the_tube_in: INSIDE, Vec3::X, 1.3, -0.5;
        in_the_tube_and_the_seam_out: INSIDE, Vec3::X, 0., 0.5;
        in_the_tube_and_the_seam_in: INSIDE, Vec3::X, 0., -0.5;
        aslant_out: Point3::ORIGIN, ASLANT, 0., 0.5;
        aslant_in: Point3::ORIGIN, ASLANT, 0., -0.5;
        aslant_with_the_seam_turned_out: Point3::ORIGIN, ASLANT, 1.3, 0.5;
        aslant_with_the_seam_turned_in: Point3::ORIGIN, ASLANT, 1.3, -0.5;
    }
}

/// The ring on one spline surface, its seam turned.
#[test]
fn a_ring_on_one_spline_is_moved_as_the_ring() {
    for seam in [0., 1.3] {
        let b = scx_bodyq::nurbs_twin(&turned_ring(seam), &[]).unwrap().body;
        assert_eq!(b.faces().len(), 1);
        for by in [0.5, -0.5] {
            moved(&b, by, of_ring(3. + by), &format!("spline, seam {seam}"));
        }
    }
}

/// The ring on one spline grown beside a loose cube 1 away: short of the cube both stand, each in its place. Into
/// it, and past its corners where the cube is inside the ring, the offset is refused: never a ring with the cube
/// left in it.
#[test]
fn a_ring_on_one_spline_grows_beside_a_loose_cube() {
    let at = Frame::new(Point3::new(14., -0.5, -0.5), Vec3::Z, Vec3::X).unwrap();
    let cube = run(|cx| scx_make::block(&at, [mm(1.); 3], cx))
        .unwrap()
        .body;
    let both = |cx: &mut Cx<'_>| boolean(&ring(), &cube, BooleanOp::Union, cx);
    let b = scx_bodyq::nurbs_twin(&run(both).unwrap().body, &[])
        .unwrap()
        .body;
    assert_eq!(b.faces().len(), 7);
    let alone = |f: &scx_brep::Face<'_>| {
        (f.uses()).all(|u| u.edge().fins().all(|other| other.face == f.id()))
    };
    let face = b.faces().find(alone).unwrap().id();
    let grown = |by: f64| run(|cx| offset_faces(&b, &[(face, mm(by))], Join::Extend, cx));
    is(&grown(0.5).unwrap().body, &b, of_ring(3.5) + 1., "short");
    // the cube's far corners are 5.033 from the middle of the tube
    for by in [1.5, 2.5] {
        let e = grown(by).unwrap_err();
        let kind = e.kind();
        assert!(
            matches!(kind, ErrorKind::Refused | ErrorKind::Unsupported),
            "{by}: {e:?}"
        );
    }
}

/// The ring cut by the plane through `at` square to `n`, every piece on a spline of its own.
fn on_splines(at: Point3, n: Vec3, seam: f64) -> Brep {
    let b = split_at(&turned_ring(seam), at, n);
    scx_bodyq::nurbs_twin(&b, &[]).unwrap().body
}

/// The pieces of the ring on splines, cut across and round its middle.
#[test]
fn a_spline_ring_in_pieces_is_moved_as_the_whole_ring() {
    for (n, name) in [(Vec3::X, "across"), (Vec3::Z, "round")] {
        let b = on_splines(Point3::ORIGIN, n, 1.3);
        for by in [0.5, -0.5] {
            moved(&b, by, of_ring(3. + by), &format!("splines, {name}"));
        }
    }
}

/// The pieces on splines, cut beside the axis, moved out.
#[test]
fn a_spline_ring_cut_beside_its_axis_is_moved_out() {
    let b = on_splines(Point3::new(2., 0., 0.), Vec3::X, 0.);
    let settings = (true, Proofs::Prove);
    moved_in(&b, 0.5, of_ring(3.5), settings, "splines, beside");
}

/// The pieces on splines, cut beside the axis through the seam, moved in: one is so short that its axis is
/// read a little off the others'.
#[test]
fn a_spline_ring_cut_beside_its_axis_through_the_seam_is_moved_in() {
    let b = on_splines(Point3::new(2., 0., 0.), Vec3::X, 1.3);
    let settings = (false, Proofs::Sample);
    moved_in(&b, -0.5, of_ring(2.5), settings, "splines, beside");
}

/// Two nets about one axis that meet in a sharp edge are no pieces of one ring: the lens two balls share, each
/// face offset by 0.2, is the lens of the two balls grown so. The direct move has no such edge between nets.
#[test]
fn a_lens_of_two_nets_keeps_its_sharp_edge() {
    let ball = |z| {
        let frame = Frame::new(Point3::new(0., 0., z), Vec3::Z, Vec3::X).unwrap();
        run(|cx| scx_make::sphere(&frame, mm(5.), cx)).unwrap().body
    };
    let lens = run(|cx| boolean(&ball(3.), &ball(-3.), BooleanOp::Intersect, cx));
    let b = scx_bodyq::nurbs_twin(&lens.unwrap().body, &[])
        .unwrap()
        .body;
    assert_eq!(b.faces().len(), 2);
    // two caps, each as high as the radius less 3
    let of_lens = |r: f64| 2. / 3. * PI * powi(r - 3., 2) * (2. * r + 3.);
    whole(&b, &b, of_lens(5.), "lens");
    let asks: Vec<_> = all(&b).into_iter().map(|f| (f, mm(0.2))).collect();
    let made = run(|cx| offset_faces(&b, &asks, Join::Extend, cx)).unwrap();
    is(&made.body, &b, of_lens(5.2), "lens");
    let made = run(|cx| direct::move_faces(&b, &all(&b), Motion::Offset(mm(0.2)), cx));
    assert!(made.is_err());
}

/// A ball in two halves, cut through its poles and round its middle.
#[test]
fn a_ball_in_pieces_is_moved_as_the_whole_ball() {
    let ball = run(|cx| scx_make::sphere(&Frame::WORLD, mm(5.), cx))
        .unwrap()
        .body;
    for (n, name) in [(Vec3::X, "through the poles"), (Vec3::Z, "round")] {
        let b = split(&ball, n);
        assert!(b.faces().len() > 1, "{name}");
        for by in [0.5, -0.5] {
            moved(&b, by, 4. / 3. * PI * powi(5. + by, 3), name);
        }
    }
}

/// Beside the ring, a block whose top is cut in two: one half moved alone builds a step between flat faces.
#[test]
fn one_half_of_a_cut_top_steps() {
    let block = run(|cx| scx_make::block(&Frame::WORLD, [mm(10.); 3], cx));
    let b = split_at(&block.unwrap().body, Point3::new(4., 0., 0.), Vec3::X);
    let on_top = |f: &scx_brep::Face<'_>| {
        let far = |p: Point3| p.x < 4. + 1e-9 && (p.z - 10.).abs() < 1e-9;
        f.uses().all(|u| far(u.start().point()))
    };
    let top = b.faces().find(on_top).unwrap().id();
    let made = run(|cx| direct::move_faces(&b, &[top], Motion::Offset(mm(0.5)), cx)).unwrap();
    let checked = run(|cx| scx_check::check(&made.body, cx, scx_check::Scope::Full)).unwrap();
    assert!(checked.list.is_empty(), "{:?}", checked.list);
    let acc = scx_mass::RelAccuracy::new(1e-10).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let v = scx_mass::volume(&made.body, acc, &mut scratch, &mut budget, &Stop::new());
    let v = v.unwrap().value;
    assert!((v - 1020.).abs() < 1e-9, "{v}");
}

mod step;
