// Written for solidcorex. Apache-2.0.
//! Seat frames, start candidates and the measures of a face, against closed forms and
//! invariants (research 79 TE8): the seat's origin lies on the face's axis at its end, its
//! plane is square to the axis, the pick lands on the cylinder, the face runs on from the free
//! end the way `inward` says.
#![allow(clippy::panic, clippy::indexing_slicing)] // a test helper names the case it fails on

use core::f64::consts::{FRAC_PI_2, PI};

use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_teeth::seat::{
    Cutting, Inward, RoundFace, angle_zero, axis_gap, centre_angle, chord_gap, copy_turn,
    lies_inward, moved_out, nearer_start, off_cylinder, quarter_turn_in, seat_frame,
    start_candidates, turned_sense,
};
use scx_teeth::{TeethError, TeethRefusal};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// A repeatable stream of numbers in `[-1, 1)`.
struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }
}

fn face() -> RoundFace {
    RoundFace::new(p(1.0, 2.0, 0.0), Vec3::Z, 10.0, 0.0, 30.0).unwrap_or_else(|e| panic!("{e}"))
}

fn near(a: Point3, b: Point3, tol: f64) -> bool {
    (a - b).length() <= tol
}

fn world() -> Frame {
    Frame::WORLD
}

#[test]
fn angle_zero_follows_the_world_axes() {
    let z = |v: Vec3| v.normalized().unwrap_or_else(|| panic!("no direction"));
    // The closest world axis decides; the axis is turned to its positive side; x is the
    // reference direction of that axis with the axis's part taken out.
    for (axis, turned, x) in [
        (Vec3::Z, Vec3::Z, Vec3::X),
        (-Vec3::Z, Vec3::Z, Vec3::X),
        (Vec3::X, Vec3::X, Vec3::Y),
        (-Vec3::X, Vec3::X, Vec3::Y),
        (Vec3::Y, Vec3::Y, Vec3::Z),
        (-Vec3::Y, Vec3::Y, Vec3::Z),
    ] {
        let (gx, gt) = angle_zero(z(axis)).unwrap_or_else(|e| panic!("{e}"));
        assert_eq!((*gx, *gt), (x, turned));
    }
    // A tie goes Z, then X, then Y.
    let (_, t) = angle_zero(z(Vec3::new(1.0, 0.0, 1.0))).unwrap_or_else(|e| panic!("{e}"));
    assert!(t.z > 0.7 && t.x > 0.7);
    let (x, t) = angle_zero(z(Vec3::new(1.0, 1.0, 0.0))).unwrap_or_else(|e| panic!("{e}"));
    assert!(t.x > 0.0 && x.dot(*t).abs() < 1e-15);
    // Any unit axis: x is a unit vector square to the turned axis, which lies on the positive
    // side of the world axis it is closest to.
    let mut r = Lcg(7);
    for _ in 0..2000 {
        let a = Vec3::new(r.next(), r.next(), r.next());
        let Some(a) = a.normalized() else { continue };
        let (x, t) = angle_zero(a).unwrap_or_else(|e| panic!("{e}"));
        assert!((x.length() - 1.0).abs() < 1e-15);
        assert!(x.dot(*t).abs() < 1e-15, "{a:?}");
        let along = [t.x, t.y, t.z];
        let big = along.iter().fold(0.0_f64, |m, c| m.max(c.abs()));
        assert!(along.contains(&big), "{a:?}");
        assert!(along.iter().all(|c| *c <= big) || big > 0.0);
        // The turned axis is the axis or its opposite.
        assert!(((*t - *a).length() < 1e-15) || ((*t + *a).length() < 1e-15));
    }
}

/// The face's own axis, an end of it and the pick, for a sweep of askew faces.
fn faces() -> Vec<RoundFace> {
    let mut r = Lcg(11);
    let mut out = Vec::new();
    while out.len() < 300 {
        let axis = Vec3::new(r.next(), r.next(), r.next());
        if axis.normalized().is_none() {
            continue;
        }
        let start = 20.0 * r.next();
        let end = start + 1.0 + 20.0 * (r.next().abs());
        let point = p(30.0 * r.next(), 30.0 * r.next(), 30.0 * r.next());
        if let Ok(f) = RoundFace::new(point, axis, 0.5 + 10.0 * r.next().abs(), start, end) {
            out.push(f);
        }
    }
    out
}

#[test]
fn a_seat_has_its_free_end_its_plane_and_the_pick_on_the_face() {
    let mut r = Lcg(5);
    for f in faces() {
        for with_start in [false, true] {
            let pick = p(40.0 * r.next(), 40.0 * r.next(), 40.0 * r.next());
            let start = with_start.then(|| f.axis_point() + *f.axis() * (f.start() + 0.1));
            let seat = seat_frame(&f, pick, start).unwrap_or_else(|e| panic!("{e}"));
            let scale = 1.0 + f.start().abs().max(f.end().abs()) + f.axis_point().x.abs();
            // The origin is on the face's axis, at the end the start (or the pick) is nearer.
            let o = seat.plane.origin();
            let d = o - f.axis_point();
            let along = d.dot(*f.axis());
            let across = (d - *f.axis() * along).length();
            assert!(across <= 1e-13 * scale, "origin {across} off the axis");
            let at_start = nearer_start(&f, start.unwrap_or(pick));
            let end = if at_start { f.start() } else { f.end() };
            assert!((along - end).abs() <= 1e-13 * scale);
            // The plane is square to the axis; angle 0 is square to it; the frame is unit.
            assert!(seat.plane.z().cross(*f.axis()).length() < 1e-14);
            assert!(seat.plane.x().dot(*seat.plane.z()).abs() < 1e-14);
            // The face runs on from the free end the way `inward` says, for its whole length.
            let far = o + *seat.plane.z() * (seat.inward.sign() * seat.room);
            let other = f.axis_point() + *f.axis() * (if at_start { f.end() } else { f.start() });
            assert!(near(far, other, 1e-12 * scale), "inward {:?}", seat.inward);
            assert_eq!(seat.room, f.length());
            // The pick is brought onto the cylinder, along its radius (same height on the axis).
            assert!(off_cylinder(&f, seat.at) <= 1e-12 * scale);
            let (a, b) = (pick - f.axis_point(), seat.at - f.axis_point());
            assert!((a.dot(*f.axis()) - b.dot(*f.axis())).abs() <= 1e-12 * scale);
        }
    }
    // The plain case, by hand: the free end is the far end for a pick near it, the plane
    // there, the face running back along -Z.
    let seat = seat_frame(&face(), p(11.0, 2.0, 29.0), None).unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(seat.plane.origin(), p(1.0, 2.0, 30.0));
    assert_eq!((*seat.plane.x(), *seat.plane.z()), (Vec3::X, Vec3::Z));
    assert_eq!(seat.inward, Inward::Against);
    assert_eq!(seat.at, p(11.0, 2.0, 29.0));
    // A start at the other end turns it round, whatever the pick; a pick on the axis stays.
    let seat = seat_frame(&face(), p(1.0, 2.0, 29.0), Some(p(5.0, 2.0, 1.0)))
        .unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(seat.plane.origin(), p(1.0, 2.0, 0.0));
    assert_eq!(seat.inward, Inward::Along);
    assert_eq!(seat.at, p(1.0, 2.0, 29.0));
    // A tie in the distance to the two ends is the start's.
    assert!(nearer_start(&face(), p(0.0, 0.0, 15.0)));
}

#[test]
fn a_face_refuses_what_has_no_axis_or_no_size() {
    let no_axis = |a: Vec3| RoundFace::new(p(0.0, 0.0, 0.0), a, 1.0, 0.0, 1.0);
    for a in [
        Vec3::ZERO,
        Vec3::new(f64::NAN, 0.0, 1.0),
        Vec3::new(f64::INFINITY, 0.0, 0.0),
    ] {
        assert!(matches!(
            no_axis(a),
            Err(TeethError::Refused(TeethRefusal::NoAxis))
        ));
    }
    // A short axis is an axis: it has a direction.
    assert!(no_axis(Vec3::new(0.0, 0.0, 1e-12)).is_ok());
    let sized = |r: f64, s: f64, e: f64| RoundFace::new(p(0.0, 0.0, 0.0), Vec3::Z, r, s, e);
    for (r, s, e) in [
        (0.0, 0.0, 1.0),
        (-1.0, 0.0, 1.0),
        (f64::NAN, 0.0, 1.0),
        (1.0, 1.0, 1.0),
        (1.0, 2.0, 1.0),
        (1.0, f64::NAN, 1.0),
        (1.0, 0.0, f64::INFINITY),
        (1.0, -f64::MAX, f64::MAX),
    ] {
        assert!(
            matches!(
                sized(r, s, e),
                Err(TeethError::Refused(TeethRefusal::OutOfRange { .. }))
            ),
            "{r} {s} {e}"
        );
    }
    assert!(RoundFace::new(p(f64::NAN, 0.0, 0.0), Vec3::Z, 1.0, 0.0, 1.0).is_err());
    // A pick that is not a point has no seat.
    for pick in [p(f64::NAN, 0.0, 0.0), p(0.0, f64::INFINITY, 0.0)] {
        assert!(seat_frame(&face(), pick, None).is_err());
        assert!(seat_frame(&face(), Vec3::X.to_point(), Some(pick)).is_err());
        assert!(start_candidates(&face(), pick, Cutting::Shaft).is_err());
    }
    // Hostile magnitudes give a seat or a refusal, never a panic.
    for h in [1e300, -1e300, 1e-300, f64::MAX, f64::MIN_POSITIVE, 0.0] {
        if let Ok(f) = RoundFace::new(
            p(h, 0.0, h),
            Vec3::new(h, 1.0, h),
            1.0 + h.abs().min(1e10),
            -h.abs(),
            1.0,
        ) {
            let _ = seat_frame(&f, p(h, h, h), None);
            let _ = start_candidates(&f, p(h, h, h), Cutting::Bore);
        }
    }
}

#[test]
fn the_start_is_looked_for_beside_the_rim_then_on_the_axis() {
    // Closed forms on the face about the line (1, 2, z), radius 10, angle 0 along +X.
    let shaft = start_candidates(&face(), p(11.0, 2.0, 3.0), Cutting::Shaft)
        .unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(
        shaft,
        [
            p(6.0, 2.0, 0.0),
            p(8.5, 2.0, 0.0),
            p(10.0, 2.0, 0.0),
            p(1.0, 2.0, 0.0)
        ]
    );
    let bore = start_candidates(&face(), p(11.0, 2.0, 29.0), Cutting::Bore)
        .unwrap_or_else(|e| panic!("{e}"));
    assert_eq!(bore[0], p(16.0, 2.0, 30.0));
    assert_eq!(bore[3], p(1.0, 2.0, 30.0));
    // Askew faces: the last is on the axis at the end, the rest are in the end's plane at
    // 1/2, 3/4 and 9/10 of the radius from the axis (a bore: 3/2, 5/4, 11/10).
    for f in faces() {
        let pick = f.axis_point() + *f.axis() * f.end();
        let shaft = start_candidates(&f, pick, Cutting::Shaft).unwrap_or_else(|e| panic!("{e}"));
        let bore = start_candidates(&f, pick, Cutting::Bore).unwrap_or_else(|e| panic!("{e}"));
        let scale = 1.0 + f.end().abs() + f.axis_point().x.abs();
        for (set, shares) in [(shaft, [0.5, 0.75, 0.9]), (bore, [1.5, 1.25, 1.1])] {
            for (c, share) in set.iter().zip(shares) {
                let d = *c - f.axis_point();
                let across = (d - *f.axis() * d.dot(*f.axis())).length();
                assert!((across - share * f.radius()).abs() <= 1e-12 * scale);
                assert!((d.dot(*f.axis()) - f.end()).abs() <= 1e-12 * scale);
            }
            assert!(near(set[3], pick, 1e-12 * scale));
        }
    }
}

#[test]
fn a_point_moves_out_from_the_axis() {
    let plane = Frame::new(p(1.0, 2.0, 30.0), Vec3::Z, Vec3::X).unwrap_or_else(|| panic!("frame"));
    assert!(near(
        moved_out(&plane, p(1.0, 12.0, 25.0), 1.5),
        p(1.0, 13.5, 25.0),
        1e-15
    ));
    // On the axis it stays.
    let on_axis = p(1.0, 2.0, 7.0);
    assert_eq!(moved_out(&plane, on_axis, 3.0), on_axis);
    // Any point: its distance from the axis grows by `by`, its height is kept.
    let mut r = Lcg(3);
    for _ in 0..500 {
        let q = p(10.0 * r.next(), 10.0 * r.next(), 10.0 * r.next());
        let moved = moved_out(&plane, q, 2.0);
        let (a, b) = (q - plane.origin(), moved - plane.origin());
        assert!((b.z - a.z).abs() < 1e-14);
        let (da, db) = (fmath::hypot(a.x, a.y), fmath::hypot(b.x, b.y));
        assert!(((db - da) - 2.0).abs() < 1e-13 || da == 0.0);
    }
}

#[test]
fn lines_chords_and_boxes_are_measured() {
    let o = p(0.0, 0.0, 0.0);
    let gap = axis_gap(
        o,
        Vec3::Z.normalized().unwrap_or_else(|| panic!("z")),
        p(3.0, 4.0, 9.0),
        Vec3::Z,
    );
    assert_eq!((gap.lean, gap.off), (0.0, 5.0));
    let z = Vec3::Z.normalized().unwrap_or_else(|| panic!("z"));
    assert_eq!(axis_gap(o, z, o, Vec3::X).lean, 1.0);
    let chord = chord_gap(z, o, p(3.0, 0.0, 4.0));
    assert_eq!((chord.length, chord.lean), (5.0, 3.0));
    let angle = centre_angle(&world(), p(-1.0, 1.0, 0.0), p(1.0, 3.0, 5.0));
    assert_eq!(angle, FRAC_PI_2);
    // The angle of a box about the origin at angle `a` is `a`, in the frame's own turn.
    for k in -7..=7 {
        let a = f64::from(k) * 0.4;
        let c = p(5.0 * fmath::cos(a), 5.0 * fmath::sin(a), 1.0);
        let got = centre_angle(&world(), c - Vec3::splat(1.0), c + Vec3::splat(1.0));
        assert!((got - a).abs() < 1e-14, "{a}");
    }
}

/// A box of half-size 1 about the point at `angle` and radius 10, height 2.
fn about(angle: f64) -> (Point3, Point3) {
    let (s, c) = fmath::sin_cos(angle);
    let centre = p(10.0 * c, 10.0 * s, 2.0);
    (centre - Vec3::splat(1.0), centre + Vec3::splat(1.0))
}

#[test]
fn a_copy_turned_about_the_axis_shows_which_way_it_went() {
    assert_eq!(copy_turn(0.5, 1.5, Sense::Forward), 1.0);
    assert_eq!(copy_turn(0.5, 1.5, Sense::Reversed), -1.0);
    // A quarter turn tells; none, half a turn and a whole turn do not, nor angles that are not
    // numbers.
    let (min, max) = about(FRAC_PI_2);
    assert!(turned_sense(&world(), min, max, 0.0, FRAC_PI_2).is_some());
    for to in [0.0, PI, 2.0 * PI, 1e-4, f64::NAN, f64::INFINITY] {
        assert_eq!(turned_sense(&world(), min, max, 0.0, to), None, "{to}");
    }
    // A tool about angle 0 turned to the space at a quarter turn: a box about +Y lies where it
    // should, a box about -Y (the quarter turn the other way) lies turned back.
    let sense = |at: f64, from: f64, to: f64| {
        let (min, max) = about(at);
        turned_sense(&world(), min, max, from, to)
    };
    assert_eq!(sense(FRAC_PI_2, 0.0, FRAC_PI_2), Some(Sense::Forward));
    assert_eq!(sense(-FRAC_PI_2, 0.0, FRAC_PI_2), Some(Sense::Reversed));
    // From a space at 1 to one at 2.5: the mirror is at -0.5.
    assert_eq!(sense(-0.5, 1.0, 2.5), Some(Sense::Reversed));
    assert_eq!(sense(2.5, 1.0, 2.5), Some(Sense::Forward));
}

#[test]
fn a_quarter_turn_goes_into_the_shaft() {
    assert_eq!(quarter_turn_in(Inward::Along, Sense::Forward), FRAC_PI_2);
    assert_eq!(quarter_turn_in(Inward::Against, Sense::Forward), -FRAC_PI_2);
    assert_eq!(quarter_turn_in(Inward::Against, Sense::Reversed), FRAC_PI_2);
    let plane = Frame::new(p(0.0, 0.0, 1.0), Vec3::Z, Vec3::X).unwrap_or_else(|| panic!("frame"));
    let lies =
        |inward, min, max| lies_inward(&plane, inward, min, max).unwrap_or_else(|e| panic!("{e}"));
    // Reaching 4 past the plane along +Z and 3 back: inward along +Z, not along -Z.
    let (min, max) = (p(-1.0, -1.0, -2.0), p(1.0, 1.0, 5.0));
    assert!(lies(Inward::Along, min, max));
    assert!(!lies(Inward::Against, min, max));
    // As far each way: inward either way.
    let (min, max) = (p(-1.0, -1.0, -1.0), p(1.0, 1.0, 3.0));
    assert!(lies(Inward::Along, min, max));
    assert!(lies(Inward::Against, min, max));
    // A box that is not a box of numbers is refused, not taken to lie inward.
    assert!(lies_inward(&plane, Inward::Along, p(f64::NAN, 0.0, 0.0), max).is_err());
}
