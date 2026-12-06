// Written for solidcorex. Apache-2.0.
// After SolidCraft's kernel crate at the pin (303f928276): `build.rs` `loft_regions_by`, the
// hole pairing (its `loft_region_tests.rs` cases are lofts through it; these hold the pairing).
//! Loft holes paired across sections by position ([`pair_holes`], KC-17): nearest scaled
//! centroid, the same whichever way round the sections are given, ties refused.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::Document;
use scx_make::loft::{HoledSection, LoftError, LoftRefusal, MAX_HOLES, pair_holes};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

fn res() -> f64 {
    Document::default().resolution().zone().mm()
}

/// The counter-clockwise square of half-side `h` about `(x, y)`.
fn square(x: f64, y: f64, h: f64) -> Vec<Segment> {
    let c = [(-h, -h), (h, -h), (h, h), (-h, h)].map(|(a, b)| Point2::new(x + a, y + b));
    (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect()
}

fn at(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// A section at height `z`, scaled `s` about the origin, with holes at `holes`.
fn section(z: f64, s: f64, holes: &[(f64, f64)]) -> HoledSection {
    HoledSection {
        frame: at(z),
        outer: square(0.0, 0.0, 5.0 * s),
        holes: holes
            .iter()
            .map(|&(x, y)| square(x * s, y * s, 0.5 * s))
            .collect(),
    }
}

/// Holes given in another order in the next section, which is twice the size, pair by their
/// place in the outline; giving the sections last first pairs the same loops.
#[test]
fn holes_pair_by_their_scaled_place() {
    let a = section(0.0, 1.0, &[(-2.0, 0.0), (2.0, 0.0), (0.0, 3.0)]);
    let b = section(10.0, 2.0, &[(0.0, 3.0), (2.0, 0.0), (-2.0, 0.0)]);
    let c = section(20.0, 1.0, &[(2.0, 0.0), (0.0, 3.0), (-2.0, 0.0)]);
    let paired = pair_holes(&[a.clone(), b.clone(), c.clone()], res()).unwrap();
    assert_eq!(paired, vec![vec![0, 1, 2], vec![2, 1, 0], vec![2, 0, 1]]);
    // last first: matched from the same end, so each section's list is the same
    let back = pair_holes(&[c, b, a], res()).unwrap();
    assert_eq!(back, vec![vec![2, 0, 1], vec![2, 1, 0], vec![0, 1, 2]]);
}

/// A hole of the section before exactly between two of the next has no nearest: refused.
#[test]
fn a_tie_is_refused() {
    let a = section(0.0, 1.0, &[(0.0, 0.0), (0.0, 3.0)]);
    let b = section(10.0, 1.0, &[(-2.0, 0.0), (2.0, 0.0)]);
    let e = pair_holes(&[a, b], res()).unwrap_err();
    assert!(
        matches!(
            e,
            LoftError::Refused(LoftRefusal::HolesAmbiguous { section: 1 })
        ),
        "{e:?}"
    );
}

/// Two holes of the section before nearest the same hole of the next: refused.
#[test]
fn a_hole_taken_twice_is_refused() {
    let a = section(0.0, 1.0, &[(-2.0, 0.0), (-1.0, 0.0)]);
    let b = section(10.0, 1.0, &[(-2.0, 0.0), (3.0, 3.0)]);
    let e = pair_holes(&[a, b], res()).unwrap_err();
    assert!(
        matches!(
            e,
            LoftError::Refused(LoftRefusal::HolesAmbiguous { section: 1 })
        ),
        "{e:?}"
    );
}

/// Sections with different hole counts, one section, or too many holes are refused.
#[test]
fn counts_are_checked_first() {
    let a = section(0.0, 1.0, &[(-2.0, 0.0), (2.0, 0.0)]);
    let b = section(10.0, 1.0, &[(-2.0, 0.0)]);
    let e = pair_holes(&[a.clone(), b], res()).unwrap_err();
    assert!(
        matches!(
            e,
            LoftError::Refused(LoftRefusal::Loops {
                section: 1,
                count: 2
            })
        ),
        "{e:?}"
    );
    let e = pair_holes(&[a], res()).unwrap_err();
    assert!(
        matches!(
            e,
            LoftError::Refused(LoftRefusal::TooFewSections { count: 1 })
        ),
        "{e:?}"
    );
    let many: Vec<(f64, f64)> = (0..=MAX_HOLES).map(|i| (i as f64 * 1e-3, 0.0)).collect();
    let e = pair_holes(&[section(0.0, 1.0, &many), section(1.0, 1.0, &many)], res()).unwrap_err();
    assert!(
        matches!(e, LoftError::Refused(LoftRefusal::TooManyHoles { .. })),
        "{e:?}"
    );
}

/// Sections without holes pair trivially.
#[test]
fn no_holes_pair_to_nothing() {
    let paired = pair_holes(&[section(0.0, 1.0, &[]), section(5.0, 1.0, &[])], res()).unwrap();
    assert_eq!(paired, vec![Vec::<usize>::new(), Vec::new()]);
}
