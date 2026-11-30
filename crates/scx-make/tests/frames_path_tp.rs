// Written for solidcorex. Apache-2.0.
//! The pin's sweep path tests (`curve/path.rs`, research 81 §33) judged against closed forms on
//! `frames::Path`, the one path of typed pieces that replaced the pin's line, arc and segment
//! dispatch (research 75 `MK7a`, §13.7).
//!
//! Where the two differ on purpose: the pin's `path_as_segments` said `Not` for a kink and for a
//! closed path; a `Path` keeps a kink as a mitred corner and a closed path as a closed one, so
//! these tests check the corner's angle and the closure instead. A run past a whole turn is a
//! valid arc here (up to `MAX_TURNS`), not a refusal. The plane half of the pin's square test
//! (`point_off_plane_of`) has no counterpart: no `plane_of` is built (81 §33).

#![allow(
    missing_docs,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_brep::Document;
use scx_make::{FrameError, Path, Piece};
use scx_num::vector3d::{Point3, UnitVec3};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn line(a: Point3, b: Point3) -> Piece {
    Piece::Line { from: a, to: b }
}

fn arc(centre: Point3, axis: UnitVec3, start: Point3, angle: f64) -> Piece {
    Piece::Arc {
        centre,
        axis,
        start,
        angle,
    }
}

fn new(pieces: &[Piece]) -> Result<Path, FrameError> {
    Path::new(pieces, Document::default().resolution())
}

/// Along x to (2, 0, 0), then a quarter turn of radius 1 about +z through (3, 1, 0): tangent
/// at the joint, so one smooth path of length `2 + pi/2` turning its tangent by `pi/2`.
#[test]
fn a_line_into_a_tangent_arc_is_one_smooth_path() {
    let l = line(p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0));
    let a = arc(p(2.0, 1.0, 0.0), UnitVec3::Z, p(2.0, 0.0, 0.0), FRAC_PI_2);
    let path = new(&[l, a]).unwrap();
    assert_eq!(path.corners().count(), 0);
    assert!((path.length() - (2.0 + FRAC_PI_2)).abs() <= 1e-14);
    assert!((path.tangent_turn() - FRAC_PI_2).abs() <= 1e-15);
    let starts: Vec<f64> = path.joints().map(|(_, f, _)| f).collect();
    assert_eq!(starts.len(), 2);
    assert!((starts[1] - 2.0 / (2.0 + FRAC_PI_2)).abs() <= 1e-15);
    // The same arc about -z leaves the joint along -x: straight back along the line.
    let back = arc(p(2.0, 1.0, 0.0), -UnitVec3::Z, p(2.0, 0.0, 0.0), FRAC_PI_2);
    assert_eq!(
        new(&[l, back]).unwrap_err(),
        FrameError::DoublesBack { index: 1 }
    );
}

/// A kink between lines is a corner of the angle between them; an arc of no run is refused; an
/// arc whose start meets the line but turns back is refused as doubling back.
#[test]
fn a_kink_is_a_corner_of_its_angle_and_a_backward_or_empty_arc_is_refused() {
    let along = line(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0));
    let up = line(p(4.0, 0.0, 0.0), p(4.0, 4.0, 0.0));
    let kinked = new(&[along, up]).unwrap();
    let corners: Vec<f64> = kinked.corners().map(|c| c.angle).collect();
    assert_eq!(corners.len(), 1);
    assert!((corners[0] - FRAC_PI_2).abs() <= 1e-15);
    let none = arc(p(4.0, 2.0, 0.0), UnitVec3::Z, p(4.0, 0.0, 0.0), 0.0);
    assert!(matches!(
        new(&[along, none]).unwrap_err(),
        FrameError::Piece(_)
    ));
    let turned = arc(p(4.0, 2.0, 0.0), -UnitVec3::Z, p(4.0, 0.0, 0.0), FRAC_PI_2);
    assert_eq!(
        new(&[along, turned]).unwrap_err(),
        FrameError::DoublesBack { index: 1 }
    );
    // Past a whole turn is still an arc (a helix-like winding is allowed up to `MAX_TURNS`).
    let more = arc(p(4.0, 2.0, 0.0), UnitVec3::Z, p(4.0, 0.0, 0.0), TAU + 1e-6);
    let wound = new(&[along, more]).unwrap();
    assert!((wound.tangent_turn() - (TAU + 1e-6)).abs() <= 1e-14);
}

/// Two half circles about one axis close a circle: no corner, length `2 pi r`, the tangent
/// turned a whole turn, ends together.
#[test]
fn two_half_circles_are_one_closed_smooth_path() {
    let d = Document::default();
    let r = 1.0;
    let first = arc(p(0.0, 0.0, 0.0), UnitVec3::Z, p(r, 0.0, 0.0), PI);
    let second = arc(p(0.0, 0.0, 0.0), UnitVec3::Z, p(-r, 0.0, 0.0), PI);
    let path = Path::new(&[first, second], d.resolution()).unwrap();
    assert_eq!(path.corners().count(), 0);
    assert!((path.length() - TAU * r).abs() <= 1e-14);
    assert!((path.tangent_turn() - TAU).abs() <= 1e-15);
    assert!(path.is_closed(d.resolution()));
}

/// The four sides of a square close; three do not. Each joint is a right-angle corner.
#[test]
fn a_square_closes_and_three_of_its_sides_do_not() {
    let d = Document::default();
    let c = [
        p(0.0, 0.0, 0.0),
        p(2.0, 0.0, 0.0),
        p(2.0, 2.0, 0.0),
        p(0.0, 2.0, 0.0),
    ];
    let sides: Vec<Piece> = (0..4).map(|i| line(c[i], c[(i + 1) % 4])).collect();
    let square = Path::new(&sides, d.resolution()).unwrap();
    assert!(square.is_closed(d.resolution()));
    assert_eq!(square.corners().count(), 3);
    assert!(
        square
            .corners()
            .all(|k| (k.angle - FRAC_PI_2).abs() <= 1e-15)
    );
    assert!((square.length() - 8.0).abs() <= 1e-15);
    let open = Path::new(&sides[..3], d.resolution()).unwrap();
    assert!(!open.is_closed(d.resolution()));
}
