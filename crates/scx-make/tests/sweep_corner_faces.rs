// Written for solidcorex. Apache-2.0.
//! Every face a cornered sweep makes is named (PF1706, SolidCraft 12-07): a corner next to an
//! arc piece leaves what its runs' leads keep past the mitre and the faces its cuts leave on
//! the mitre plane, which are no piece's wall. They are named by corner in
//! [`SweepFaces::corners`], so walls, caps and corners together name each face of the body.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;
use std::collections::BTreeSet;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, FaceId};
use scx_make::{Path, PathFrame, Piece, Shape, SweepFaces, Wall, sweep, sweep_open};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Polycurve, Region, Segment};

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn square(h: f64) -> Vec<Segment> {
    let q = Point2::new;
    let c = [q(-h, -h), q(h, -h), q(h, h), q(-h, h)];
    (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect()
}

/// 20 along `+x`, then a quarter turn of radius 10 leaving along `+y`: about `+x` (out of the
/// corner's plane, rising into `+z`); or 20 of an arc of radius 1000 about `+z` (in it), whose runs
/// meet on the mitre plane but for 1e-7 of the volume (PF10913).
fn path(out_of_plane: bool) -> Path {
    let arc = if out_of_plane {
        Piece::Arc {
            centre: p(20.0, 0.0, 10.0),
            axis: UnitVec3::X,
            start: p(20.0, 0.0, 0.0),
            angle: FRAC_PI_2,
        }
    } else {
        Piece::Arc {
            centre: p(-980.0, 0.0, 0.0),
            axis: UnitVec3::Z,
            start: p(20.0, 0.0, 0.0),
            angle: 0.02,
        }
    };
    let line = Piece::Line {
        from: Point3::ORIGIN,
        to: p(20.0, 0.0, 0.0),
    };
    Path::new(&[line, arc], doc().resolution()).unwrap()
}

fn plane() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap()
}

/// Each face the roles name, and the corner faces alone.
fn named(f: &SweepFaces) -> (BTreeSet<FaceId>, Vec<FaceId>) {
    let mut all: BTreeSet<FaceId> = f.start.iter().chain(f.end.iter()).copied().collect();
    for w in f.walls.iter().flatten().flatten() {
        match w {
            Wall::Face(x) => {
                all.insert(*x);
            }
            Wall::Split { before, after } => {
                all.extend([*before, *after]);
            }
            Wall::Pieces(fs) => all.extend(fs.iter().copied()),
            Wall::OnAxis | Wall::Buried => {}
        }
    }
    let mut corner = Vec::new();
    for c in &f.corners {
        corner.extend(c.leads.iter().flatten().flatten().copied());
        corner.extend(c.mitre.iter().copied());
    }
    (all, corner)
}

/// The roles name every face of `body` and no other, a corner face never also a wall or a
/// cap; returns how many faces the corners name.
#[track_caller]
fn every_face_named(body: &Brep, f: &SweepFaces) -> usize {
    let (mut all, corner) = named(f);
    for c in &corner {
        assert!(all.insert(*c), "{c:?} named twice: {f:?}");
    }
    let faces: BTreeSet<FaceId> = body.faces().map(scx_brep::Face::id).collect();
    assert_eq!(all, faces, "{f:?}");
    assert!(f.corners.iter().all(|c| c.piece == 1), "{:?}", f.corners);
    corner.len()
}

/// The gist's square of half-width 2 round a corner into an arc out of the corner's plane:
/// 12 faces, two of them on the mitre plane (the runs' sections there differ); and in the
/// corner's plane, where the runs' walls meet on one curve (PF11426), the arc run's lead alone
/// keeps a face. In the plane the body is the mitred
/// one (PF3469), 4 high: the band to the mitre line `x + y = 20` (`4 * 20`, its lead's wedge
/// past the joint included), the annulus sector (`4 * 20`) less its part short of the mitre next
/// to the corner (between the mitre line and the inner circle, up to `y` where they meet) and the
/// arc run's lead's wedge past the mitre (`2 * 2 / 2`).
#[test]
fn a_square_round_a_corner_into_an_arc_names_its_corner_faces() {
    for (out, corners) in [(true, 2), (false, 1)] {
        let r = Region::new(square(2.0), Vec::new(), doc().resolution()).unwrap();
        let m = sweep(
            &r,
            &plane(),
            &path(out),
            &PathFrame::Shaped(Shape::PLAIN),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        assert_eq!(every_face_named(&m.body, &m.faces), corners, "out {out}");
        crate::sweep_corner_beside_arc::assert_cut_flat(&path(out), &m.faces.warnings);
        if !out {
            let (mid, r) = (1000.0_f64, 998.0_f64);
            let y = 0.5 * (mid - (2.0 * r * r - mid * mid).sqrt());
            let under = 0.5 * (y * (r * r - y * y).sqrt() + r * r * scx_num::fmath::asin(y / r));
            let short = mid * y - 0.5 * y * y - under;
            let want = 4.0 * (80.0 + 80.0 - short + 2.0);
            let got = volume(&m.body);
            assert!((got - want).abs() <= 1e-6 * want, "volume {got} vs {want}");
        }
    }
}

fn volume(b: &Brep) -> f64 {
    let spec = scx_mass::MassSpec::new(scx_mass::RelAccuracy::new(1e-10).unwrap());
    scx_mass::mass(
        b,
        &spec,
        &mut scx_brep::op::Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &scx_num::budget::Stop::new(),
    )
    .unwrap()
    .volume
}

/// The gist's circle of radius 2 out of the corner's plane: 7 faces, the arc run's lead keeping
/// a piece of cylinder and the mitre plane two faces.
#[test]
fn a_circle_round_a_corner_into_an_arc_names_its_corner_faces() {
    let circle = Segment::circle(Point2::new(0.0, 0.0), 2.0, Sense::Forward);
    let r = Region::new(vec![circle], Vec::new(), doc().resolution()).unwrap();
    let m = sweep(
        &r,
        &plane(),
        &path(true),
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    assert_eq!(every_face_named(&m.body, &m.faces), 3);
    crate::sweep_corner_beside_arc::assert_cut_flat(&path(true), &m.faces.warnings);
    let c = &m.faces.corners[0];
    assert_eq!(c.leads.iter().flatten().flatten().count(), 1);
    assert_eq!(c.mitre.len(), 2);
}

/// An open chain round the same corners: the sheet's faces are each named too.
#[test]
fn an_open_chain_round_a_corner_into_an_arc_names_every_face() {
    let q = Point2::new;
    let chain = Polycurve::new(
        vec![
            Segment::line(q(-2.0, -2.0), q(2.0, -2.0)),
            Segment::line(q(2.0, -2.0), q(2.0, 2.0)),
        ],
        doc().resolution(),
    )
    .unwrap();
    for out in [true, false] {
        let m = sweep_open(
            &chain,
            &plane(),
            &path(out),
            &PathFrame::Shaped(Shape::PLAIN),
            &mut PlainCx::new().cx(&doc()),
        )
        .unwrap();
        every_face_named(&m.body, &m.faces);
    }
}

/// A circle round the corner checks clean, sweep and check (`out`: the arc out of the
/// corner's plane).
fn circle_corner_checks_clean(out: bool) {
    let circle = Segment::circle(Point2::new(0.0, 0.0), 2.0, Sense::Forward);
    let r = Region::new(vec![circle], Vec::new(), doc().resolution()).unwrap();
    let m = sweep(
        &r,
        &plane(),
        &path(out),
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap_or_else(|e| panic!("out {out}: {e}"));
    crate::sweep_corner_beside_arc::assert_cut_flat(&path(out), &m.faces.warnings);
    let found = scx_check::check(
        &m.body,
        &mut PlainCx::new().cx(&doc()),
        scx_check::Scope::Full,
    )
    .unwrap();
    assert!(found.list.is_empty(), "out {out}: {found:?}");
    assert!(
        found.undecided.is_empty(),
        "out {out}: {:?}",
        found.undecided
    );
    assert_eq!(found.class, scx_check::Class::Solid, "out {out}");
}

/// A circle round the corner in its plane checks clean (PF1723 slice 2): the line
/// run's axis passes through the arc run's torus's centre square to its axis, and the
/// union's pair and the check's are the square-axes closed form (the union refused at the
/// tangent node before; at the check's bar, a sixteenth of the allowance, the spans beside
/// the nodes are bounded by the curves' smoothness in the cylinder's angle).
#[test]
fn a_circle_round_a_corner_in_its_plane_checks_clean() {
    circle_corner_checks_clean(false);
}

/// The same out of the corner's plane (axes parallel): the union's pair is the closed form
/// (PF1723 slice 1), and the check's pair of the line run's wall against the tube is too
/// (slice 3: the spans beside the tangent nodes bounded by the signed root's smoothness,
/// where the general method's answer landed at the allowance). The arc run's lead against
/// the tube touches it along the start meridian (the cylinder's axis square to the torus's
/// and tangent to its centre circle, of the tube's radius): the touching closed form
/// (PF1751) gives that meridian as a contact and the crossing loop's stretches the tube's uv
/// box lets in, where the general method refused `Unresolved` at `(20, 0, -2)`. The pin
/// refuses this sweep (and the in-plane one): its body fails its own check
/// (`NotSolidBecause(Invalid)`, 303f928276).
#[test]
fn a_circle_round_a_corner_into_an_arc_checks_clean() {
    circle_corner_checks_clean(true);
}
