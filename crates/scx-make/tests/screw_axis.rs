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
use scx_make::{MakeError, Refusal, Screw, ScrewAxis, ScrewFault, screw};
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
    // Square to the axis, a region of lines, arcs and circles is read in closed form
    // (PF1756); otherwise the clearance from the axis is sampled.
    let want = (plane.z().cross(Vec3::Z).length() > 1e-9).then_some(Basis::Sampled {
        owed: Owed::HelixTilt,
    });
    assert!(made.faces.basis == want, "{:?}", made.faces.basis);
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

/// `p` turned by `k` notches (30 degrees each) about the origin.
fn notch_turn(p: Point2, k: usize) -> Point2 {
    #[allow(clippy::cast_precision_loss)]
    let a = (30.0 * k as f64).to_radians();
    let (s, c) = scx_num::fmath::sin_cos(a);
    Point2::new(c * p.x - s * p.y, s * p.x + c * p.y)
}

/// SolidCraft's notched r 30 circle (PF1739): twelve 90 degree V notches with R2 roots, notch
/// `k` on the ray at `90 + 30 k` degrees, its flanks the lines `y = 25 +- x` turned, its root
/// the r 2 arc about `(0, 25 + 2 sqrt 2)` tangent to both.
fn notched() -> Region {
    let x_out = 0.5 * (-25.0 + (625.0_f64 + 550.0).sqrt());
    let r2 = core::f64::consts::SQRT_2;
    let out_r = Point2::new(x_out, 25.0 + x_out);
    let out_l = Point2::new(-x_out, 25.0 + x_out);
    let in_r = Point2::new(r2, 25.0 + r2);
    let in_l = Point2::new(-r2, 25.0 + r2);
    let root = Point2::new(0.0, 25.0 + 2.0 * r2);
    let mut segs = Vec::new();
    for k in 0..12 {
        segs.push(Segment::line(notch_turn(out_r, k), notch_turn(in_r, k)));
        segs.push(Segment::arc(
            notch_turn(root, k),
            notch_turn(in_r, k),
            notch_turn(in_l, k),
            Sense::Reversed,
        ));
        segs.push(Segment::line(notch_turn(in_l, k), notch_turn(out_l, k)));
        segs.push(Segment::arc(
            Point2::new(0.0, 0.0),
            notch_turn(out_l, k),
            notch_turn(out_r, (k + 1) % 12),
            Sense::Forward,
        ));
    }
    Region::new(segs, vec![], Document::default().resolution()).unwrap()
}

/// PF1755 (SolidCraft's twisted notched sweep, PF1739): the notched r 30 circle round the `z`
/// axis through its centre, rising 15 over a 30 degree turn (pitch 180, a twelfth of a turn).
/// The pin's `screw_sweep` builds it; it reaches all the way round the axis, which the
/// sampled reach check refused (`Around`), but every copy rises off the plane, so no copy meets
/// another. Cavalieri: the area times 15. 48 walls and two caps.
#[test]
fn a_notched_disk_round_the_axis_is_a_twisted_extrusion() {
    let region = notched();
    let b = make(&region, &xy(), &motion(180.0, 1.0 / 12.0));
    assert_eq!(b.faces().count(), 50);
    let checked = scx_check::check(
        &b,
        &mut PlainCx::new().cx(&Document::default()),
        scx_check::Scope::Import,
    )
    .unwrap();
    assert_eq!(checked.class, scx_check::Class::Solid, "{checked:?}");
    // The pin's screw sweep: 38289.8597924006 (its controlled sweep 38289.8597896185).
    let (got, want) = (volume(&b), region.area() * 15.0);
    eprintln!("notched twist volume {got:.10}, area times 15 {want:.10}");
    assert!(((got - want) / want).abs() < 1e-9, "{got} vs {want}");
}

/// PF1755: a disk centred on the axis, three turns at pitch 8: `pi 2^2 . 24`, whatever the
/// turns (each copy rises off the plane).
#[test]
fn a_disk_round_the_axis_is_a_twisted_extrusion() {
    let b = make(&disk([0.0, 0.0], 2.0), &xy(), &motion(8.0, 3.0));
    assert_volume(&b, 96.0 * PI, "disk round");
}

/// PF1755: an axis at 45 degrees through a disk's centre. Every copy crosses the plane one way
/// when the rise across it, `lambda cos 45`, outruns the turn's, `r sin 45`; then the volume
/// is the turn times the area times the speed across the plane at the centroid (on the
/// axis): `2 pi n . pi r^2 . lambda cos 45`, which is `n p pi r^2 cos 45`.
#[test]
fn a_disk_round_a_leaning_axis_sweeps_its_area_times_the_rise_across() {
    let lean = ScrewAxis {
        origin: Point3::ORIGIN,
        direction: Vec3::new(1.0, 0.0, 1.0),
    };
    let made = screw(
        &disk([0.0, 0.0], 2.0),
        &xy(),
        lean,
        &motion(40.0, 0.75),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let want = 0.75 * 40.0 * PI * 4.0 * core::f64::consts::FRAC_1_SQRT_2;
    assert_volume(&made.body, want, "leaning disk");
}

/// PF1755: a long strip through the point where a 45 degree axis meets its plane. Its own
/// speed across the plane keeps one sign (`Along` holds), but turned its far ends could cross
/// back, so the sampled reach check still decides, and it reaches round the axis: `Around`.
#[test]
fn a_strip_round_a_leaning_axis_that_could_turn_back_is_refused() {
    let lean = ScrewAxis {
        origin: Point3::ORIGIN,
        direction: Vec3::new(1.0, 0.0, 1.0),
    };
    let got = screw(
        &rectangle([-20.0, -1.0], [20.0, 1.0]),
        &xy(),
        lean,
        &motion(TAU_3, 0.1),
        &mut PlainCx::new().cx(&Document::default()),
    );
    assert!(
        matches!(
            got,
            Err(MakeError::Refused(Refusal::Screw(
                ScrewFault::Around { .. }
            )))
        ),
        "{got:?}"
    );
}

/// A pitch of `6 pi`: a rise of 3 per radian.
const TAU_3: f64 = 6.0 * PI;

/// The notched disk swept 15 up `z` with a twist of `degrees`, as SolidCraft asks it
/// (`PathFrame::Shaped`, perpendicular, no end scale).
fn twisted(degrees: f64) -> scx_make::Made<scx_make::SweepFaces> {
    let doc = Document::default();
    let path = scx_make::Path::new(
        &[scx_make::Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, 15.0),
        }],
        doc.resolution(),
    )
    .unwrap();
    let frame = scx_make::PathFrame::Shaped(scx_make::Shape {
        twist: degrees.to_radians(),
        ..scx_make::Shape::PLAIN
    });
    scx_make::sweep(
        &notched(),
        &xy(),
        &path,
        &frame,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
}

/// PF1756: a straight twisted sweep is the screw it is. SolidCraft's notched disk twisted 30
/// degrees up 15: the r 30 rims, centred on the axis, are cylinders; the flanks and roots the
/// screw's procedural walls, carried exactly with no fitted net; nothing sampled. Solid, 50
/// faces, the area times 15, and the end cap turned by the twist, right-handed about `z`
/// (positive twist) or left-handed (negative).
#[test]
fn a_straight_twisted_sweep_is_a_screw() {
    let region = notched();
    for degrees in [30.0, -30.0] {
        let made = twisted(degrees);
        assert_eq!(made.faces.basis, None);
        let b = made.body;
        assert_eq!(b.faces().count(), 50);
        let cylinders = b
            .faces()
            .filter(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
            .count();
        assert_eq!(cylinders, 12, "{degrees}");
        let checked = scx_check::check(
            &b,
            &mut PlainCx::new().cx(&Document::default()),
            scx_check::Scope::Import,
        )
        .unwrap();
        assert_eq!(checked.class, scx_check::Class::Solid, "{checked:?}");
        let (got, want) = (volume(&b), region.area() * 15.0);
        assert!(((got - want) / want).abs() < 1e-9, "{got} vs {want}");
        // The flank's outer end of notch 0, turned by the twist at the top.
        let x_out = 0.5 * (-25.0 + (625.0_f64 + 550.0).sqrt());
        let (s, c) = scx_num::fmath::sin_cos(degrees.to_radians());
        let p = Point2::new(x_out, 25.0 + x_out);
        let top = Point3::new(c * p.x - s * p.y, s * p.x + c * p.y, 15.0);
        assert!(
            b.vertices().any(|v| (v.point() - top).length() < 1e-9),
            "{degrees}: no vertex at {top:?}"
        );
    }
}
