// Written for solidcorex. Apache-2.0.
//! Flat faces against planes, and shapes standing off them (PF5069, research 107 slice S3):
//! SolidCraft's `cad_geom::plane_geom` tests, on scx's types.

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, FRAC_PI_6};

use scx_algo::geom::datum::sketch_plane;
use scx_algo::geom::flat_face::{
    FaceOntoPlane, FlatOutline, Rim, face_onto_plane, flush_gap, looks_the_same_way,
};
use scx_algo::geom::plane_gap::{Endless, Gap, PlaneGapError, gap_of_levels};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};

const O: Point3 = Point3::ORIGIN;
const UP: UnitVec3 = UnitVec3::Z;
const GROUND: Endless = Endless {
    point: O,
    normal: UP,
};
/// The largest `1 + cos` the app takes as facing.
const FACING: f64 = 2e-4;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    Vec3::new(x, y, z).normalized().unwrap_or(UP)
}

fn plane(origin: Point3, normal: UnitVec3) -> Frame {
    sketch_plane(origin, *normal).unwrap_or_else(|e| unreachable!("a plane: {e}"))
}

/// A level plane keeps sketch x along world X, facing up or down; an upright one has sketch x
/// level and y uphill; 0.9 of the way up is still by the level rule's other side.
#[test]
fn a_sketch_plane_has_the_apps_axes() {
    for (n, x, y) in [
        (UP, Vec3::X, Vec3::Y),
        (-UP, Vec3::X, -Vec3::Y),
        (UnitVec3::X, Vec3::Y, Vec3::Z),
        (UnitVec3::Y, -Vec3::X, Vec3::Z),
    ] {
        let f = plane(p(1.0, 2.0, 3.0), n);
        assert_eq!((f.origin(), f.z()), (p(1.0, 2.0, 3.0), n));
        assert!((*f.x() - x).length() < 1e-15, "{n:?}: {:?}", f.x());
        assert!((*f.y() - y).length() < 1e-15, "{n:?}: {:?}", f.y());
    }
    let slope = plane(O, unit(1.0, 0.0, 1.0));
    assert!(slope.x().z.abs() < 1e-15 && slope.y().z > 0.7);
    assert!(sketch_plane(O, Vec3::new(0.0, 0.0, 0.0)).is_err());
    assert!(sketch_plane(p(f64::NAN, 0.0, 0.0), Vec3::Z).is_err());
}

/// A saved sketch keeps its axes: a unit normal whose z is 0.9 to the bit is by the rule for a
/// slope (made unit again it would read 0.9000000000000001, and its axes a quarter turn on), as is
/// its reverse; one past 0.9 is level. A normal under scx's zero has no plane.
#[test]
fn a_normal_at_the_level_threshold_keeps_its_axes() {
    let at = Vec3::new(0.435_889_894_354_067_2, 0.0, 0.9);
    let past = Vec3::new(0.435_889_894_354_067_2, 0.0, 0.9_f64.next_up());
    for (n, x) in [
        (at, Vec3::Y),
        (-at, -Vec3::Y),
        (past, Vec3::new(0.9, 0.0, -0.435_889_894_354_067_2)),
        (-past, Vec3::new(0.9, 0.0, -0.435_889_894_354_067_2)),
    ] {
        let f = sketch_plane(O, n).unwrap_or_else(|e| unreachable!("a plane: {e}"));
        assert!((*f.z() - n).length() < 1e-15, "{n:?}: {:?}", f.z());
        assert!((*f.x() - x).length() < 1e-15, "{n:?}: {:?}", f.x());
    }
    assert!(sketch_plane(O, at * 1e-13).is_err());
    assert!(sketch_plane(O, at * 1e-11).is_ok());
}

/// Turning a frame a quarter about its normal takes x to y and y to -x, and keeps the rest.
#[test]
fn a_frame_turns_about_its_normal() {
    let f = plane(p(1.0, 2.0, 3.0), unit(1.0, 2.0, 2.0));
    let q = f.turned(FRAC_PI_2).expect("a frame");
    assert_eq!(q.origin(), f.origin());
    assert!((*q.z() - *f.z()).length() < 1e-15);
    assert!((*q.x() - *f.y()).length() < 1e-15);
    assert!((*q.y() + *f.x()).length() < 1e-15);
    let level = plane(O, UP).turned(FRAC_PI_6).expect("a frame");
    let (cos, sin) = (3_f64.sqrt() / 2.0, 0.5);
    assert!((*level.x() - Vec3::new(cos, sin, 0.0)).length() < 1e-15);
    assert_eq!(f.turned(f64::NAN), None);
}

/// A parallel target, facing either way, is an offset along the face's normal.
#[test]
fn a_parallel_target_is_an_offset() {
    for n in [UP, -UP] {
        let onto = face_onto_plane(p(5.0, 5.0, 10.0), UP, &plane(p(0.0, 0.0, 15.0), n));
        assert_eq!(onto, Some(FaceOntoPlane::Offset(5.0)));
    }
}

/// A target at 45 degrees, its normal either way round: the face turns by 45 degrees, still
/// faces up, and its points land on the target.
#[test]
fn a_tilted_target_turns_the_face_onto_it() {
    let at = p(5.0, 5.0, 15.0);
    for n in [
        unit(1.0, 0.0, 1.0),
        unit(-1.0, 0.0, -1.0),
        unit(-1.0, 0.0, 1.0),
    ] {
        let t = plane(p(0.0, 0.0, 15.0), n);
        let Some(FaceOntoPlane::Turn {
            origin,
            axis,
            angle,
            translate,
        }) = face_onto_plane(at, UP, &t)
        else {
            panic!("a turn for {n:?}");
        };
        assert!((angle - FRAC_PI_4).abs() < 1e-12, "{angle}");
        assert!(Vec3::Z.rotate_vec_about_axis(axis, angle).z > 0.0);
        for q in [at, p(0.0, 0.0, 15.0), p(10.0, 10.0, 15.0)] {
            let landed = origin + (q - origin).rotate_vec_about_axis(axis, angle) + translate;
            assert!(
                t.to_local(landed).z.abs() < 1e-9,
                "{q:?} lands at {landed:?}"
            );
        }
    }
}

/// The height bound takes its own value and the alignment bound does not; a place along the
/// plane makes no difference.
#[test]
fn a_face_is_the_plane_by_its_side_and_its_height() {
    let f = plane(p(3.0, 5.0, 7.0), UP);
    let on =
        |z: f64, n: UnitVec3, cos: f64| looks_the_same_way(&f, p(100.0, -20.0, z), n, cos, 0.25);
    assert!(on(7.25, UP, 0.5) && on(6.75, UP, 0.5));
    assert!(!on(7.5, UP, 0.5) && !on(7.0, -UP, 0.5));
    assert!(!on(7.0, UP, 1.0) && !on(7.0, UnitVec3::X, 0.0));
}

/// The square 0 to 10 at height `z`, by its corners.
fn square(z: f64, normal: UnitVec3) -> FlatOutline {
    FlatOutline {
        normal,
        points: [(0.0, 0.0), (10.0, 0.0), (10.0, 10.0), (0.0, 10.0)]
            .map(|(x, y)| p(x, y, z))
            .to_vec(),
        rims: Vec::new(),
    }
}

/// Rims of these radii about `(x, 0, z)`: a disc, or with two a ring. It has no points.
fn rims(x: f64, z: f64, radii: &[f64], normal: UnitVec3) -> FlatOutline {
    let centre = p(x, 0.0, z);
    let rims = radii.iter().map(|&radius| Rim { centre, radius }).collect();
    FlatOutline {
        normal,
        points: Vec::new(),
        rims,
    }
}

/// A bottom face over a top face it overlaps: the gap is its height above the top's plane,
/// negative below it, and moving it by minus the gap puts it on the plane.
#[test]
fn a_facing_overlapping_face_is_its_height_above_the_plane() {
    let top = square(10.0, UP).flush_target().expect("a target");
    let by = Vec3::new(3.0, 0.0, 0.0);
    assert_eq!(flush_gap(&square(11.5, -UP), by, &top, FACING), Some(1.5));
    let none = Vec3::new(0.0, 0.0, 0.0);
    assert_eq!(flush_gap(&square(9.0, -UP), none, &top, FACING), Some(-1.0));
}

/// Facing the same way, tilted past the tolerance, or side by side with no overlap: no snap; an
/// empty outline is no target.
#[test]
fn faces_that_do_not_face_or_overlap_do_not_snap() {
    let top = square(10.0, UP).flush_target().expect("a target");
    let none = Vec3::new(0.0, 0.0, 0.0);
    let snaps = |n: UnitVec3, by| flush_gap(&square(12.0, n), by, &top, FACING).is_some();
    assert!(snaps(-UP, none));
    assert!(!snaps(UP, none));
    assert!(!snaps(unit(0.1, 0.0, -1.0), none));
    assert!(!snaps(-UP, Vec3::new(20.0, 0.0, 0.0)));
    assert_eq!(rims(0.0, 0.0, &[], UP).flush_target(), None);
    assert_eq!(rims(0.0, 0.0, &[], UP).centre(), None);
}

/// Two discs of radii 5 and 4 meet while their rims overlap (6 apart), not 12 apart.
#[test]
fn off_centre_discs_meet_by_their_rims() {
    let base = rims(0.0, 10.0, &[5.0], UP)
        .flush_target()
        .expect("a target");
    let none = Vec3::new(0.0, 0.0, 0.0);
    let gap = |x: f64| flush_gap(&rims(x, 10.5, &[4.0], -UP), none, &base, FACING);
    assert_eq!(gap(6.0), Some(0.5));
    assert_eq!(gap(12.0), None);
}

/// A rectangle's centre is its middle, a disc's and a ring's the circles' own.
#[test]
fn an_outlines_centre_is_the_middle_of_what_it_covers() {
    let middle = square(5.0, UP).centre().expect("a centre");
    assert!(middle.distance(p(5.0, 5.0, 5.0)) < 1e-12, "{middle:?}");
    for radii in [&[5.0][..], &[5.0, 3.0]] {
        let c = rims(4.0, 2.0, radii, unit(1.0, 0.0, 1.0));
        let c = c.centre().expect("a centre");
        assert!(c.distance(p(4.0, 0.0, 2.0)) < 1e-12, "{c:?}");
    }
}

/// Points as triangles of no size.
fn points<const N: usize>(ps: [Point3; N]) -> [[Point3; 3]; N] {
    ps.map(|q| [q; 3])
}

/// A segment through the plane is 0 from it where it crosses; a corner on the plane touches it;
/// pieces on both sides that never meet it stand off by the nearer one.
#[test]
fn a_shape_stands_off_a_plane_by_its_nearest_corner_or_crosses_it() {
    let through = GROUND
        .nearest_of([[p(30.0, 40.0, -5.0), p(30.0, 40.0, 5.0), p(36.0, 40.0, 5.0)]])
        .expect("a gap");
    assert_eq!(through.distance, 0.0);
    assert_eq!(through.on_plane, p(30.0, 40.0, 0.0));
    assert_eq!(through.on_shape, through.on_plane);

    let touching = GROUND.nearest_of(points([p(1.0, 1.0, 0.0), p(1.0, 1.0, 4.0)]));
    assert_eq!(touching.map(|s| s.distance), Ok(0.0));

    let apart = GROUND
        .nearest_of(points([p(1.0, 1.0, -3.0), p(1.0, 1.0, 2.0)]))
        .expect("a gap");
    assert_eq!(apart.distance, 2.0);
    assert_eq!(apart.on_plane, p(1.0, 1.0, 0.0));
    assert_eq!(apart.on_shape, p(1.0, 1.0, 2.0));
}

/// The farthest of some points, on either side of the plane.
#[test]
fn the_farthest_point_may_lie_on_either_side() {
    let far = GROUND
        .farthest_of([p(1.0, 1.0, -3.0), p(1.0, 1.0, 2.0)])
        .expect("a distance");
    assert_eq!((far.distance, far.on_plane), (3.0, p(1.0, 1.0, 0.0)));
    assert_eq!(far.on_shape, p(1.0, 1.0, -3.0));
}

/// Coordinates further apart than the largest double still give a stand where its distance and its
/// foot are doubles; where either is past the largest, it is refused.
#[test]
fn a_stand_of_doubles_is_found_however_far_apart_the_coordinates() {
    let m = f64::MAX;
    let from = |point: Point3, normal: UnitVec3, to: Point3| {
        let plane = Endless { point, normal };
        plane.farthest_of([to])
    };
    // twice the largest double apart along x, 1 along the normal
    let wide = from(p(-m, 0.0, 0.0), UnitVec3::Y, p(m, 1.0, 0.0)).expect("a stand");
    assert_eq!((wide.distance, wide.on_plane), (1.0, p(m, 0.0, 0.0)));
    // the normal along (1, -1.25, 0), 2 m apart along x and m along y: the height is
    // (2 - 1.25) m / sqrt(2.5625), the foot (1 - 0.75 / 2.5625, 0.9375 / 2.5625) m
    let slanted = Vec3::new(1.0, -1.25, 0.0)
        .normalized()
        .expect("a direction");
    let s = from(p(-m, -m, 0.0), slanted, p(m, 0.0, 0.0)).expect("a stand");
    assert!((s.distance / m - 0.75 / 2.5625_f64.sqrt()).abs() < 1e-12);
    assert!((s.on_plane.x / m - 1.8125 / 2.5625).abs() < 1e-12, "{s:?}");
    assert!((s.on_plane.y / m - 0.9375 / 2.5625).abs() < 1e-12, "{s:?}");
    assert_eq!((s.on_plane.z, s.on_shape), (0.0, p(m, 0.0, 0.0)));
    let refused = Err(PlaneGapError::NotFinite);
    // the distance is past the largest double
    assert_eq!(from(p(-m, 0.0, 0.0), UnitVec3::X, p(m, 0.0, 0.0)), refused);
    // the distance is a double, the foot's z is (1 + 1.92 / 3.44) m
    let n = Vec3::new(1.0, 1.0, -1.2).normalized().expect("a direction");
    assert_eq!(from(p(-m, -m, -m), n, p(m, m, m)), refused);
    // and so for the nearest point: the plain height is 0.6 m / sqrt(3.44), the foot's
    // z (1 + 0.72 / 3.44) m
    let through = Endless {
        point: O,
        normal: n,
    };
    assert_eq!(through.nearest_of([[p(0.9 * m, 0.9 * m, m); 3]]), refused);
}

/// The plane runs on for ever: points far along it stand off by their height alone, whichever
/// side they are on and whichever way it faces.
#[test]
fn a_plane_runs_on_for_ever() {
    let above = GROUND
        .nearest_of(points([p(30.0, 40.0, 5.0), p(40.0, 50.0, 15.0)]))
        .expect("a gap");
    assert_eq!((above.distance, above.on_plane), (5.0, p(30.0, 40.0, 0.0)));
    assert_eq!(above.on_shape, p(30.0, 40.0, 5.0));
    let below = GROUND.nearest_of(points([p(1.0, 2.0, -7.0), p(1.0, 2.0, -3.0)]));
    assert_eq!(below.map(|s| s.distance), Ok(3.0));
    let over = Endless {
        point: p(0.0, 0.0, 2.0),
        normal: -UP,
    };
    let gap = over.nearest_of(points([p(9.0, 9.0, 5.0)]));
    assert_eq!(gap.map(|s| s.distance), Ok(3.0));
}

/// A ball farther off than the search's own step behind the plane (1e4) is still found.
#[test]
fn a_ball_farther_off_than_the_search_steps_is_found() {
    let (bounds, closest) = ball(2e4);
    let far = GROUND.farthest_in(&bounds, 2e4 - 5.0, 2e4 + 5.0, &closest);
    let far = far.expect("a point");
    assert!((far.distance - (2e4 + 5.0)).abs() < 1e-6, "{far:?}");
}

/// Nothing to measure, or a corner that is not a number, is refused by name.
#[test]
fn nothing_to_measure_gives_no_gap() {
    assert_eq!(GROUND.nearest_of([]), Err(PlaneGapError::Empty));
    assert_eq!(GROUND.farthest_of([]), Err(PlaneGapError::Empty));
    let nan = p(0.0, 0.0, f64::NAN);
    assert_eq!(
        GROUND.nearest_of(points([nan])),
        Err(PlaneGapError::NotFinite)
    );
    assert_eq!(GROUND.farthest_of([nan]), Err(PlaneGapError::NotFinite));
}

#[test]
fn levels_give_the_gap_and_the_side() {
    assert_eq!(gap_of_levels(2.0, 5.0), Gap::Above(2.0));
    assert_eq!(gap_of_levels(-5.0, -2.0), Gap::Below(2.0));
    assert_eq!(gap_of_levels(-1.0, 1.0), Gap::Meets);
}

/// The nearest point of the ball of radius 5 about (7, 0, `z`), and the box round it.
fn ball(z: f64) -> (Extent3d, impl Fn(Point3) -> Option<Point3>) {
    let c = p(7.0, 0.0, z);
    let r = Vec3::new(5.0, 5.0, 5.0);
    let bounds = Extent3d::spanning(c - r, c + r).unwrap_or_else(|| unreachable!("a box"));
    (bounds, move |q: Point3| {
        Some(c + (q - c) * (5.0 / q.distance(c)))
    })
}

/// A ball is searched from its box: its lowest point, its farthest on whichever side is farther,
/// and a point it shares with the plane; no answer for a level it never reaches.
#[test]
fn a_surface_is_searched_from_its_box() {
    let (bounds, closest) = ball(20.0);
    let low = GROUND.lowest_in(&bounds, 15.0, &closest).expect("a point");
    assert!(low.distance(p(7.0, 0.0, 15.0)) < 1e-3, "{low:?}");
    assert_eq!(GROUND.lowest_in(&bounds, 1.0, &closest), None);
    let far = GROUND.farthest_in(&bounds, 15.0, 25.0, &closest);
    let far = far.expect("a point");
    assert!((far.distance - 25.0).abs() <= 1e-6, "{far:?}");
    assert!(far.on_shape.distance(p(7.0, 0.0, 25.0)) < 1e-3, "{far:?}");
    assert_eq!(GROUND.meet_in(&bounds, &closest), None);

    let (bounds, closest) = ball(-3.0);
    let far = GROUND.farthest_in(&bounds, -8.0, 2.0, &closest);
    let far = far.expect("a point");
    assert!((far.distance - 8.0).abs() <= 1e-6, "{far:?}");
    let on = GROUND.meet_in(&bounds, &closest).expect("they meet");
    assert!(on.z.abs() <= 1e-7, "{on:?}");
    assert!((on.distance(p(7.0, 0.0, -3.0)) - 5.0).abs() < 1e-12);
}

/// A plane whose point lies 2^36 out, where a coordinate rounds to 1.5e-5: the plane searched from,
/// through the level 3, is itself 4.9e-6 off it, and the shape's flat run lies at that same height,
/// so the search stops there. That is not the level 3, which only the run's far end reaches, and is
/// no answer, on either side of the plane.
#[test]
fn a_farthest_point_is_held_to_the_level_asked_for() {
    let out = 68_719_476_736.0; // 2^36
    let x = out + 2.4;
    let top = (3.0 - 0.8 * (x - out)) / 0.6;
    let run = [p(x, -100.0, 1.8), p(x, 100.0, 1.8), p(x, 101.0, top)];
    let closest = |q: Point3| {
        run.windows(2)
            .map(|w| {
                let along = w[1] - w[0];
                let t = (q - w[0]).dot(along) / along.dot(along);
                w[0] + along * t.clamp(0.0, 1.0)
            })
            .min_by(|a, b| a.distance(q).total_cmp(&b.distance(q)))
    };
    let bounds = Extent3d::spanning(p(x, -100.0, 1.8), p(x, 101.0, top.max(1.8)))
        .unwrap_or_else(|| unreachable!("a box"));
    let normal = unit(0.8, 0.0, 0.6);
    for (normal, sign) in [(normal, 1.0), (-normal, -1.0)] {
        let plane = Endless {
            point: p(out, 0.0, 0.0),
            normal,
        };
        let (flat, far) = (sign * plane.height(run[0]), sign * plane.height(run[2]));
        assert!(
            (far - 3.0).abs() < 1e-9 && far - flat > 4e-6,
            "{flat} {far}"
        );
        let (a, b) = (sign * flat, sign * 3.0);
        assert_eq!(
            plane.farthest_in(&bounds, a.min(b), a.max(b), closest),
            None
        );
    }
}

/// A cut is itself read back with a rounding, and not moved by a micrometre, turned over, or
/// through another point of the same plane.
#[test]
fn a_cut_is_the_same_to_a_rounding_only() {
    let cut = Endless {
        point: p(20.0, 0.0, 0.0),
        normal: UnitVec3::X,
    };
    let at = |x: f64, y: f64| Endless {
        point: p(x, y, 0.0),
        ..cut
    };
    assert!(cut.is_same_cut(&at(20.0 + 1e-12, 0.0)));
    assert!(!cut.is_same_cut(&at(20.001, 0.0)));
    assert!(!cut.is_same_cut(&at(20.0, 5.0)));
    let over = Endless {
        normal: -cut.normal,
        ..cut
    };
    assert!(!cut.is_same_cut(&over));
}
