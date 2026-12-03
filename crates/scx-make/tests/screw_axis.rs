// Written for solidcorex. Apache-2.0.
//! `screw` about an axis out of the region's plane (research 88 `PT41b`), on the scenarios of
//! solidcore #23310: a section sketched across the axis, or on a plane parallel to the axis
//! but off it, builds (as the app's 0.50 built it), and only one that would sweep back over
//! itself is refused.
//!
//! - Across the axis: each slice square to the axis is the region turned, a twisted
//!   extrusion. Cavalieri: the volume is the area times the height.
//! - On a plane parallel to the axis at distance `e`: per radian a point moves
//!   `k x (p - o) + lambda k`, whose part across the plane is the point's distance `x` along
//!   the plane from the line nearest the axis. The volume is `2 pi n A x_bar`, the same as
//!   the region on the plane through the axis.
//! - Centred on that line, `x` takes both signs over the region: the sweep would pass back
//!   over itself, [`ScrewFault::Along`].

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_make::{MakeError, Refusal, Screw, ScrewAxis, ScrewFault, Walls, screw};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::check::{Tolerance, violations};

/// The world `z` axis through the origin.
fn z_axis() -> ScrewAxis {
    ScrewAxis {
        origin: Point3::ORIGIN,
        direction: Vec3::Z,
    }
}

/// The world `XY` plane: across the `z` axis.
fn xy() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

/// The world `XZ` plane moved `offset` along `+y`: the region's `x` is world `x`, its `y`
/// world `z`.
fn xz(offset: f64) -> Frame {
    let f = Frame::new(Point3::new(0.0, offset, 0.0), -Vec3::Y, Vec3::X).unwrap();
    assert!((f.y().z - 1.0).abs() < 1e-15, "{:?}", f.y());
    f
}

fn disk(c: [f64; 2], r: f64) -> Region {
    Region::new(
        vec![Segment::circle(Point2::new(c[0], c[1]), r, Sense::Forward)],
        vec![],
        Document::default().resolution(),
    )
    .unwrap()
}

fn rectangle(lo: [f64; 2], hi: [f64; 2]) -> Region {
    let p = [
        [lo[0], lo[1]],
        [hi[0], lo[1]],
        [hi[0], hi[1]],
        [lo[0], hi[1]],
    ];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (p[i % 4], p[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    Region::new(segs, vec![], Document::default().resolution()).unwrap()
}

fn motion(pitch: f64, turns: f64) -> Screw {
    Screw {
        pitch,
        turns,
        law: vec![],
        walls: Walls::Pieces,
    }
}

fn make(region: &Region, plane: &Frame, m: &Screw) -> Brep {
    let made = screw(
        region,
        plane,
        z_axis(),
        m,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert!(
        made.faces.basis
            == Some(Basis::Sampled {
                owed: Owed::HelixTilt
            }),
        "{:?}",
        made.faces.basis
    );
    let b = made.body;
    let tol = Tolerance {
        space: Document::default().resolution().approx().mm(),
        ..Tolerance::default()
    };
    let bad = violations(&b.edit(), tol);
    assert!(bad.is_empty(), "{bad:?}");
    b
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn assert_volume(b: &Brep, want: f64, what: &str) {
    let got = volume(b);
    assert!(
        ((got - want) / want).abs() < 1e-6,
        "{what}: volume {got}, want {want}"
    );
}

/// solidcore #23310 (`coil_profile_plane_across_the_axis_is_a_twisted_extrusion`): a disk
/// of diameter 4 at 20 on `XY`, 3 turns at pitch 8 about `z`: `pi 2^2 . 24 = 96 pi`.
#[test]
fn a_disk_across_the_axis_is_a_twisted_extrusion() {
    let b = make(&disk([20.0, 0.0], 2.0), &xy(), &motion(8.0, 3.0));
    assert_volume(&b, 96.0 * PI, "disk across");
}

/// solidcore #23310 (`coil_profile_plane_across_the_axis_cuts_a_twisted_groove`): the
/// groove's 1 x 1 square on `XY`, 3 turns at pitch 8: area 1 times height 24.
#[test]
fn a_square_across_the_axis_is_its_area_times_the_height() {
    let b = make(
        &rectangle([18.0, 1.0], [19.0, 2.0]),
        &xy(),
        &motion(8.0, 3.0),
    );
    assert_volume(&b, 24.0, "square across");
}

/// solidcore #23310 (`coil_profile_plane_parallel_to_the_axis_off_it_builds`): `XZ` offset
/// 5, a disk of diameter 4 at 20, 3 turns at pitch 8: `2 pi . 3 . 4 pi . 20 = 480 pi^2`; and
/// `XZ` offset 3, a disk of radius 1 at 10, 5 turns at pitch 4: `100 pi^2`.
#[test]
fn a_disk_on_a_plane_parallel_to_the_axis_off_it_keeps_pappus() {
    let b = make(&disk([20.0, 0.0], 2.0), &xz(5.0), &motion(8.0, 3.0));
    assert_volume(&b, 480.0 * PI * PI, "offset 5");
    let b = make(&disk([10.0, 0.0], 1.0), &xz(3.0), &motion(4.0, 5.0));
    assert_volume(&b, 100.0 * PI * PI, "offset 3");
}

/// solidcore #23310 (`coil_profile_that_would_sweep_over_itself_is_refused`): the disk
/// centred on the line nearest the axis, its speed across the plane from -2 to 2.
#[test]
fn a_disk_that_would_sweep_over_itself_is_refused() {
    let got = screw(
        &disk([0.0, 0.0], 2.0),
        &xz(5.0),
        z_axis(),
        &motion(8.0, 3.0),
        &mut PlainCx::new().cx(&Document::default()),
    );
    assert!(
        matches!(
            got,
            Err(MakeError::Refused(Refusal::Screw(ScrewFault::Along)))
        ),
        "{got:?}"
    );
}
