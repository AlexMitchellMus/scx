// Written for solidcorex. Apache-2.0.
//! Truth tests for solidcore ops-level rows (research 81 §51, TP-ops-a): a body in contact
//! with itself, the verdict against a tolerance the gap equals, the tolerances a contact
//! refuses, and the principal curvatures of a plane and of a cylinder's cap, each against
//! its closed form.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::type_complexity
)]

#[path = "along_common/mod.rs"]
mod along_common;

use along_common::doc;
use scx_bodyq::{BodyqError, BodyqRefusal, Contact, ContactError, contact, principal_curvatures};
use scx_brep::Brep;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Aim;
use scx_testkit::bodies::made::{block, cylinder, sphere};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn cube(o: [f64; 3], size: f64) -> Brep {
    block(&at(o[0], o[1], o[2]), [mm(size); 3], &doc())
        .unwrap()
        .body
}

fn ball(c: [f64; 3], r: f64) -> Brep {
    sphere(&at(c[0], c[1], c[2]), mm(r), &doc()).unwrap().body
}

fn run(a: &Brep, b: &Brep, aim: Aim) -> Contact {
    contact(a, b, aim, &mut Budget::new(1_000_000), &Stop::new()).unwrap()
}

/// A body meets itself: its boundary is at gap zero from itself and the interiors overlap,
/// so the verdict is `Some(true)` at any tolerance; and the two do not change.
#[test]
fn a_body_meets_itself_at_any_tolerance() {
    let a = cube([0.0; 3], 3.0);
    for tol in [1e-12, 1e-6, 1.0] {
        let c = run(&a, &a, Aim::Against(tol));
        assert_eq!(c.meets(tol), Some(true), "{tol}: {c:?}");
    }
    let s = ball([0.0; 3], 2.0);
    assert_eq!(run(&s, &s, Aim::Against(1e-6)).meets(1e-6), Some(true));
}

/// Two cubes one apart: a tolerance of exactly the gap is the bracket's, so neither answer is
/// given (`None`); a hair either side is decided the closed-form way.
#[test]
fn a_tolerance_equal_to_the_gap_is_undecided_and_a_hair_either_side_is_decided() {
    let (a, b) = (cube([0.0; 3], 1.0), cube([2.0, 0.0, 0.0], 1.0));
    let aim = Aim::Decide {
        allowance: 1.0,
        width: 1e-6,
    };
    let c = run(&a, &b, aim);
    let g = c.closest.gap;
    assert!(g.lower() <= 1.0 && 1.0 <= g.upper(), "{c:?}");
    assert_eq!(c.meets(1.0), None, "{c:?}");
    for (tol, want) in [(1.0 - 1e-3, false), (1.0 + 1e-3, true)] {
        let c = run(&a, &b, Aim::Against(tol));
        assert_eq!(c.meets(tol), Some(want), "{tol}: {c:?}");
    }
}

/// Each pair of a batch is decided with its own tolerance: a ball touching a box, a ball half
/// a unit from another, and a box four units away.
#[test]
fn each_pair_is_answered_with_its_own_tolerance() {
    let a = ball([0.0; 3], 1.0);
    let touching = cube([1.0, -1.0, -1.0], 2.0);
    let near = ball([2.5, 0.0, 0.0], 1.0); // 0.5 apart
    let far = cube([5.0, 0.0, 0.0], 1.0); // 4 apart
    let cases: [(&Brep, f64, bool); 4] = [
        (&touching, 1e-6, true),
        (&near, 0.1, false),
        (&near, 0.6, true),
        (&far, 1.0, false),
    ];
    for (other, tol, want) in cases {
        let c = run(&a, other, Aim::Against(tol));
        assert_eq!(c.meets(tol), Some(want), "{tol}: {c:?}");
    }
}

/// A width or an allowance that is not finite, or not above zero (a width) or below zero (an
/// allowance), is refused as a tolerance, never answered.
#[test]
fn an_aim_that_is_not_a_tolerance_is_refused() {
    let (a, b) = (cube([0.0; 3], 1.0), cube([2.0, 0.0, 0.0], 1.0));
    let refused = Err(ContactError::Query(BodyqError::Refused(
        BodyqRefusal::Tolerance,
    )));
    for aim in [
        Aim::Width(0.0),
        Aim::Width(-1.0),
        Aim::Width(f64::NAN),
        Aim::Width(f64::INFINITY),
        Aim::Against(-1.0),
        Aim::Against(f64::NAN),
        Aim::Against(f64::INFINITY),
    ] {
        assert_eq!(
            contact(&a, &b, aim, &mut Budget::new(1_000_000), &Stop::new()),
            refused,
            "{aim:?}"
        );
    }
}

fn principal(
    body: &Brep,
    f: scx_brep::FaceId,
    p: [f64; 3],
) -> Result<scx_bodyq::Principal, BodyqError> {
    principal_curvatures(
        body,
        f,
        Point3::new(p[0], p[1], p[2]),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// A plane has a curvature, zero twice, not no value; a cylinder's flat cap likewise, both
/// for a point on it and for one off it (the foot is the projection).
#[test]
fn a_plane_reads_zero_curvature_twice_not_no_value() {
    let m = block(&Frame::WORLD, [mm(4.0), mm(3.0), mm(2.0)], &doc()).unwrap();
    for (face, p) in [
        (m.faces.top, [1.0, 1.0, 2.0]),
        (m.faces.top, [2.0, 1.5, 5.0]),
        (m.faces.bottom, [3.0, 2.0, -1.0]),
        (m.faces.sides[1], [4.0, 1.0, 1.0]),
    ] {
        let p = principal(&m.body, face, p).unwrap();
        assert_eq!(
            (p.k1, p.k2, p.gaussian, p.mean),
            (0.0, 0.0, 0.0, 0.0),
            "{p:?}"
        );
    }
    let can = cylinder(&Frame::WORLD, mm(3.0), mm(7.0), &doc()).unwrap();
    for (face, z) in [(can.faces.top, 7.0), (can.faces.bottom, 0.0)] {
        let p = principal(&can.body, face, [1.0, 1.0, z]).unwrap();
        assert_eq!((p.k1, p.k2), (0.0, 0.0), "{p:?}");
    }
    // the wall of the same can still bends by 1 / r near its rim
    let p = principal(&can.body, can.faces.wall, [3.0, 0.0, 6.9]).unwrap();
    assert!(
        (p.k1 - 1.0 / 3.0).abs() <= 1e-12 && p.k2.abs() <= 1e-12,
        "{p:?}"
    );
}

/// A point inside a ball projects to the same foot as the one on its ray outside, so the ball
/// reads `1/r` twice from either.
#[test]
fn a_point_inside_a_ball_reads_the_curvature_at_its_foot() {
    let s = sphere(&Frame::WORLD, mm(2.5), &doc()).unwrap();
    let out = principal(&s.body, s.faces.face, [1.0, 1.0, 1.0]).unwrap();
    let inside = principal(&s.body, s.faces.face, [0.3, 0.3, 0.3]).unwrap();
    assert!((out.k1 - 0.4).abs() <= 1e-12 && (out.k2 - 0.4).abs() <= 1e-12);
    assert!((inside.k1 - out.k1).abs() <= 1e-12 && (inside.mean - out.mean).abs() <= 1e-12);
}

// ---- rays: the face a ray meets, against the planes and spheres it crosses

use scx_bodyq::{RayPicked, pick};
use scx_brep::{Entity, EntityKind};

fn go(body: &Brep, o: [f64; 3], d: [f64; 3], want: EntityKind, aperture: f64) -> Vec<RayPicked> {
    pick(
        body,
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(d[0], d[1], d[2]),
        want,
        mm(aperture),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn is_near(p: Point3, q: [f64; 3]) -> bool {
    (p.x - q[0]).abs() <= 1e-9 && (p.y - q[1]).abs() <= 1e-9 && (p.z - q[2]).abs() <= 1e-9
}

/// A box [0, 30] x [0, 20] x [0, 10]: a ray meets the faces whose planes it crosses, the
/// nearest first, at the plane's depth along the ray. From outside, the first is the near wall;
/// from inside, the walls ahead only, the one behind never.
#[test]
fn a_ray_at_a_box_meets_the_faces_whose_planes_it_crosses_nearest_first() {
    let b = block(&Frame::WORLD, [mm(30.0), mm(20.0), mm(10.0)], &doc())
        .unwrap()
        .body;
    // (origin, direction, the first hit's point, its depth)
    let cases: [([f64; 3], [f64; 3], [f64; 3], f64); 5] = [
        ([-7.0, 5.0, 4.0], [1.0, 0.0, 0.0], [0.0, 5.0, 4.0], 7.0),
        ([10.0, 26.0, 4.0], [0.0, -1.0, 0.0], [10.0, 20.0, 4.0], 6.0),
        ([12.0, 5.0, 16.0], [0.0, 0.0, -1.0], [12.0, 5.0, 10.0], 6.0),
        ([12.0, 5.0, 4.0], [1.0, 0.0, 0.0], [30.0, 5.0, 4.0], 18.0),
        ([12.0, 5.0, 4.0], [0.0, -1.0, 0.0], [12.0, 0.0, 4.0], 5.0),
    ];
    for (o, d, at, depth) in cases {
        let hits = go(&b, o, d, EntityKind::Face, 0.0);
        let first = &hits[0];
        assert!(is_near(first.at, at), "{o:?} {d:?}: {first:?}");
        assert!((first.depth - depth).abs() <= 1e-9, "{first:?}");
        assert_eq!(first.distance, 0.0);
        assert!(
            hits.windows(2).all(|w| w[0].depth <= w[1].depth),
            "{hits:?}"
        );
    }
    // from inside along +x: the wall at 30 ahead (18), and not the wall at 0 behind
    let inside = go(&b, [12.0, 5.0, 4.0], [1.0, 0.0, 0.0], EntityKind::Face, 0.0);
    assert_eq!(inside.len(), 1, "{inside:?}");
}

/// A ray crossing a face's plane outside its trim does not meet that face: on the box [0, 2]^3
/// the ray from (-1.5, 6, 1) along (0.6, -0.8, 0) crosses x = 0 at (0, 4, 1), above the face,
/// then meets y = 2 at (1.5, 2, 1) after 5 (a 3-4-5 triangle), and no other face.
#[test]
fn a_ray_through_a_faces_plane_outside_its_trim_misses_that_face() {
    let b = block(&Frame::WORLD, [mm(2.0); 3], &doc()).unwrap().body;
    let hits = go(
        &b,
        [-1.5, 6.0, 1.0],
        [0.6, -0.8, 0.0],
        EntityKind::Face,
        0.0,
    );
    assert!(hits.iter().all(|h| h.at.y <= 2.0 + 1e-9), "{hits:?}");
    assert!(is_near(hits[0].at, [1.5, 2.0, 1.0]), "{hits:?}");
    assert!((hits[0].depth - 5.0).abs() <= 1e-9, "{hits:?}");
    // a cylinder's cap: a ray down through (2, 1) meets the top at its height; through (4, 4),
    // sqrt(32) from the axis of a radius-5 can, it meets nothing
    let can = cylinder(&Frame::WORLD, mm(5.0), mm(3.0), &doc())
        .unwrap()
        .body;
    let down = go(
        &can,
        [2.0, 1.0, 13.0],
        [0.0, 0.0, -1.0],
        EntityKind::Face,
        0.0,
    );
    assert!(
        is_near(down[0].at, [2.0, 1.0, 3.0]) && (down[0].depth - 10.0).abs() <= 1e-9,
        "{down:?}"
    );
    assert!(
        go(
            &can,
            [4.0, 4.0, 13.0],
            [0.0, 0.0, -1.0],
            EntityKind::Face,
            0.0
        )
        .is_empty()
    );
}

/// A ray through an edge of a box, and through a corner, meets every face there once, all at
/// the one depth.
#[test]
fn a_ray_through_an_edge_or_a_corner_meets_every_face_there_once() {
    let b = block(&Frame::WORLD, [mm(10.0); 3], &doc()).unwrap().body;
    let edge = go(
        &b,
        [-5.0, -5.0, 5.0],
        [1.0, 1.0, 0.0],
        EntityKind::Face,
        0.0,
    );
    let corner = go(
        &b,
        [-1.0, -1.0, -1.0],
        [1.0, 1.0, 1.0],
        EntityKind::Face,
        0.0,
    );
    for (hits, faces, depth) in [(edge, 2, 50.0_f64.sqrt()), (corner, 3, 3.0_f64.sqrt())] {
        let mut ids: Vec<Entity> = hits.iter().map(|h| h.entity).collect();
        let before = ids.len();
        ids.sort_by_key(|e| format!("{e:?}"));
        ids.dedup();
        assert_eq!(before, ids.len(), "once each: {hits:?}");
        // the faces at the point, whichever order they come in: those whose plane holds it
        assert!(hits.len() >= faces, "{hits:?}");
        for h in hits.iter().take(faces) {
            assert!((h.depth - depth).abs() <= 1e-9, "{h:?}");
        }
    }
}

/// A ray through a ball meets its near side first, at the foot the chord leaves: a ray along
/// +z through (1.72, 2.96) is 1.2 off the axis of the radius-2 sphere about (1, 2, 3) (a 3-4-5
/// triangle scaled by 0.24), so it meets the sphere at z = 3 - 1.6 = 1.4 (11.4 along from
/// z = -10) and leaves at 4.6.
#[test]
fn a_ray_through_a_ball_meets_its_near_side_then_its_far_side() {
    let s = sphere(&at(1.0, 2.0, 3.0), mm(2.0), &doc()).unwrap().body;
    let hits = go(
        &s,
        [1.72, 2.96, -10.0],
        [0.0, 0.0, 1.0],
        EntityKind::Face,
        0.0,
    );
    assert_eq!(hits.len(), 2, "{hits:?}");
    assert!(
        is_near(hits[0].at, [1.72, 2.96, 1.4]) && (hits[0].depth - 11.4).abs() <= 1e-9,
        "{hits:?}"
    );
    assert!(
        is_near(hits[1].at, [1.72, 2.96, 4.6]) && (hits[1].depth - 14.6).abs() <= 1e-9,
        "{hits:?}"
    );
    // on the sphere, both: |p - c| = r
    for h in &hits {
        let d = h.at - Point3::new(1.0, 2.0, 3.0);
        assert!((d.length() - 2.0).abs() <= 1e-9, "{h:?}");
    }
}

/// A ray across a tube meets its wall twice, nearest first, a chord apart: radius 5 about z,
/// the ray along +x at height 2 and offset 3 from the axis is 2 sqrt(25 - 9) = 8 apart.
#[test]
fn a_ray_across_a_tube_meets_both_walls_nearest_first() {
    let t = cylinder(&Frame::WORLD, mm(5.0), mm(10.0), &doc()).unwrap();
    let hits = go(
        &t.body,
        [-20.0, 3.0, 2.0],
        [1.0, 0.0, 0.0],
        EntityKind::Face,
        0.0,
    );
    let wall: Vec<_> = hits
        .iter()
        .filter(|h| h.entity == Entity::Face(t.faces.wall))
        .collect();
    assert_eq!(wall.len(), 2, "{hits:?}");
    assert!(
        (wall[0].depth - (20.0 - 4.0)).abs() <= 1e-9
            && (wall[1].depth - (20.0 + 4.0)).abs() <= 1e-9
    );
    assert!(is_near(wall[0].at, [-4.0, 3.0, 2.0]));
}

/// A ray beside a 10 mm box, down x = 5, y = -3 from z = 4: of the box's edges the one along x
/// at y = z = 0 is nearest, at (5, 0, 0), 3 from the ray's (5, -3, 0).
#[test]
fn a_ray_beside_a_box_is_nearest_the_edge_it_passes() {
    let b = block(&Frame::WORLD, [mm(10.0); 3], &doc()).unwrap().body;
    let hits = go(
        &b,
        [5.0, -3.0, 4.0],
        [0.0, 0.0, -1.0],
        EntityKind::Edge,
        3.5,
    );
    let nearest = hits
        .iter()
        .min_by(|a, c| a.distance.total_cmp(&c.distance))
        .unwrap();
    assert!((nearest.distance - 3.0).abs() <= 1e-9, "{nearest:?}");
    assert!(is_near(nearest.at, [5.0, 0.0, 0.0]), "{nearest:?}");
}
