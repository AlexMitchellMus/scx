// Written for solidcorex. Apache-2.0.
//! 3-D sketch wires (`scx_planar::wire3d`, research 88 PT40), judged against closed forms:
//! the faces of a pyramid, a hole nested in a tilted plane, flat loops, the round of a corner
//! (setback `r / tan(θ/2)`, centre on the bisector `r / sin(θ/2)` away, tangent to both
//! lines) and the pin's refusals typed.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::pedantic,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_num::budget::{Budget, Stop};
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::wire3d::{
    CornerRefusal, Plane3, PlaneLine, Wire3, arc_from_3_points, fillet_corner,
    find_planar_3d_profiles, round_corner,
};

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn sketch_plane() -> Plane3 {
    Plane3::new(
        p3(0.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap()
}

fn wire(id: &str, pts: &[Point3]) -> Wire3 {
    Wire3 {
        id: id.to_string(),
        points: pts.to_vec(),
    }
}

fn find(lines: &[PlaneLine], wires: &[Wire3]) -> Vec<scx_planar::wire3d::Profile3D> {
    let mut budget = Budget::unlimited();
    find_planar_3d_profiles(
        lines,
        wires,
        sketch_plane(),
        Resolution::DEFAULT,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
}

fn near(x: f64, y: f64, tol: f64) {
    assert!((x - y).abs() <= tol, "{x} vs {y}");
}

fn near3(a: Point3, b: Point3, tol: f64) {
    assert!(a.distance(b) <= tol, "{a:?} vs {b:?}");
}

#[test]
fn a_vertical_square_wire_is_a_profile_in_its_own_plane() {
    let w = wire(
        "w1",
        &[
            p3(0.0, 0.0, 0.0),
            p3(0.0, 10.0, 0.0),
            p3(0.0, 10.0, 10.0),
            p3(0.0, 0.0, 10.0),
            p3(0.0, 0.0, 0.0),
        ],
    );
    let found = find(&[], &[w]);
    assert_eq!(found.len(), 1);
    let f = &found[0];
    near(f.area, 100.0, 1e-9);
    near3(f.centroid, p3(0.0, 5.0, 5.0), 1e-9);
    assert_eq!(f.outer_curves, vec!["w1".to_string()]);
    assert!(f.hole_curves.is_empty());
    // the plane is the x = 0 plane
    near(f.plane.normal().x.abs(), 1.0, 1e-12);
}

#[test]
fn the_sides_of_a_pyramid_are_four_tilted_profiles() {
    let base = [
        (p3(0.0, 0.0, 0.0), p3(10.0, 0.0, 0.0)),
        (p3(10.0, 0.0, 0.0), p3(10.0, 10.0, 0.0)),
        (p3(10.0, 10.0, 0.0), p3(0.0, 10.0, 0.0)),
        (p3(0.0, 10.0, 0.0), p3(0.0, 0.0, 0.0)),
    ];
    let lines: Vec<PlaneLine> = base
        .iter()
        .enumerate()
        .map(|(i, (a, b))| PlaneLine {
            id: format!("l{i}"),
            a: Point2::new(a.x, a.y),
            b: Point2::new(b.x, b.y),
        })
        .collect();
    let apex = p3(5.0, 5.0, 5.0);
    let wires: Vec<Wire3> = base
        .iter()
        .enumerate()
        .map(|(i, (a, _))| wire(&format!("e{i}"), &[*a, apex]))
        .collect();
    let found = find(&lines, &wires);
    assert_eq!(found.len(), 4, "{found:?}");
    for f in &found {
        // base 10, slant height sqrt(5^2 + 5^2): area 25 sqrt 2; centroid a third of the way up
        near(f.area, 25.0 * 2.0_f64.sqrt(), 1e-9);
        near(f.centroid.z, 5.0 / 3.0, 1e-9);
        assert_eq!(f.outer_curves.len(), 3);
    }
}

#[test]
fn a_loop_bounded_only_by_in_plane_lines_is_not_listed() {
    let lines: Vec<PlaneLine> = [
        ((0.0, 0.0), (10.0, 0.0)),
        ((10.0, 0.0), (10.0, 10.0)),
        ((10.0, 10.0), (0.0, 0.0)),
    ]
    .iter()
    .enumerate()
    .map(|(i, (a, b))| PlaneLine {
        id: format!("l{i}"),
        a: Point2::new(a.0, a.1),
        b: Point2::new(b.0, b.1),
    })
    .collect();
    // a wire that hangs off the triangle bounds nothing
    let hanging = wire("h", &[p3(10.0, 10.0, 0.0), p3(10.0, 10.0, 7.0)]);
    assert!(find(&lines, &[hanging]).is_empty());
    assert!(find(&lines, &[]).is_empty());
}

#[test]
fn a_flat_wire_loop_in_the_sketch_plane_is_a_profile() {
    let w = wire(
        "f",
        &[
            p3(0.0, 0.0, 0.0),
            p3(6.0, 0.0, 0.0),
            p3(6.0, 4.0, 0.0),
            p3(0.0, 4.0, 0.0),
            p3(0.0, 0.0, 0.0),
        ],
    );
    let found = find(&[], &[w]);
    assert_eq!(found.len(), 1);
    near(found[0].area, 24.0, 1e-9);
    near3(found[0].centroid, p3(3.0, 2.0, 0.0), 1e-9);
}

#[test]
fn an_inner_loop_in_a_tilted_plane_is_a_hole() {
    // the plane y = z, squares of side 10 and 4 about its middle
    let sq = |id: &str, h: f64| {
        let corner = |u: f64, v: f64| p3(u, v, v);
        wire(
            id,
            &[
                corner(-h, -h),
                corner(h, -h),
                corner(h, h),
                corner(-h, h),
                corner(-h, -h),
            ],
        )
    };
    let found = find(&[], &[sq("outer", 5.0), sq("inner", 2.0)]);
    // the inner square alone is a profile too; the outer one has it as a hole
    let big = found
        .iter()
        .find(|f| f.outer_curves == vec!["outer".to_string()])
        .unwrap();
    assert_eq!(big.hole_curves, vec![vec!["inner".to_string()]]);
    // the plane y = z stretches the v side by sqrt 2
    let k = 2.0_f64.sqrt();
    near(big.area, (100.0 - 16.0) * k, 1e-8);
    assert!(
        found.iter().any(
            |f| f.outer_curves == vec!["inner".to_string()] && (f.area - 16.0 * k).abs() < 1e-8
        )
    );
}

#[test]
fn an_open_wire_bounds_nothing() {
    let w = wire(
        "o",
        &[
            p3(0.0, 0.0, 0.0),
            p3(0.0, 10.0, 0.0),
            p3(0.0, 10.0, 10.0),
            p3(0.0, 0.0, 10.0),
        ],
    );
    assert!(find(&[], &[w]).is_empty());
}

#[test]
fn a_square_corner_is_rounded_by_a_quarter_circle() {
    // the pin's own worked case: lines (0,0,0)-(100,0,0)-(100,0,80), radius 20
    let (round, arc) = fillet_corner(
        p3(100.0, 0.0, 0.0),
        p3(0.0, 0.0, 0.0),
        p3(100.0, 0.0, 80.0),
        20.0,
    )
    .unwrap();
    near(round.setback, 20.0, 1e-9);
    near3(round.on_a, p3(80.0, 0.0, 0.0), 1e-9);
    near3(round.on_b, p3(100.0, 0.0, 20.0), 1e-9);
    near3(arc.centre, p3(80.0, 0.0, 20.0), 1e-9);
    near(arc.radius, 20.0, 1e-9);
    near(arc.sweep(), FRAC_PI_2, 1e-9);
}

#[test]
fn the_round_is_tangent_to_both_lines_at_any_angle() {
    for deg in [20.0_f64, 60.0, 90.0, 135.0, 170.0] {
        let t = deg.to_radians();
        let corner = p3(1.0, 2.0, 3.0);
        let (a, b) = (
            p3(61.0, 2.0, 3.0),
            p3(1.0 + 50.0 * t.cos(), 2.0 + 50.0 * t.sin(), 3.0),
        );
        let r = 3.0;
        let (round, arc) = fillet_corner(corner, a, b, r).unwrap();
        near(round.setback, r / (0.5 * t).tan(), 1e-9);
        // the centre stands r / sin(theta / 2) from the corner and r from each line
        near(corner.distance(arc.centre), r / (0.5 * t).sin(), 1e-9);
        near(arc.radius, r, 1e-9);
        let from_line = |far: Point3| {
            let d = (far - corner).normalized().unwrap();
            let v = arc.centre - corner;
            (v - Vec3::from(d) * v.dot(Vec3::from(d))).length()
        };
        near(from_line(a), r, 1e-9);
        near(from_line(b), r, 1e-9);
        // the arc is the one that turns the way the lines do: its sweep is pi - theta
        near(arc.sweep(), PI - t, 1e-8);
        // the middle point is the arc's nearest to the corner
        near(corner.distance(round.middle), r / (0.5 * t).sin() - r, 1e-9);
    }
}

#[test]
fn what_cannot_be_rounded_is_refused_by_cause() {
    let c = p3(0.0, 0.0, 0.0);
    let (a, b) = (p3(100.0, 0.0, 0.0), p3(0.0, 0.0, 80.0));
    let Err(CornerRefusal::TooLarge {
        needs,
        which,
        length,
    }) = fillet_corner(c, a, b, 80.0)
    else {
        panic!()
    };
    near(needs, 80.0, 1e-9);
    assert_eq!((which, length), (1, 80.0));
    assert!(matches!(
        fillet_corner(c, a, b, 1e12),
        Err(CornerRefusal::TooLarge { .. })
    ));
    for r in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            fillet_corner(c, a, b, r).unwrap_err(),
            CornerRefusal::BadRadius
        );
    }
    assert_eq!(
        round_corner(c, c, b, 5.0).unwrap_err(),
        CornerRefusal::NoLength
    );
    // one straight line, and back along each other
    assert_eq!(
        round_corner(
            p3(10.0, 0.0, 5.0),
            p3(0.0, 0.0, 0.0),
            p3(20.0, 0.0, 10.0),
            2.0
        )
        .unwrap_err(),
        CornerRefusal::Straight
    );
    assert_eq!(
        round_corner(
            p3(10.0, 0.0, 5.0),
            p3(0.0, 0.0, 0.0),
            p3(4.0, 0.0, 2.0),
            2.0
        )
        .unwrap_err(),
        CornerRefusal::OnEachOther
    );
    // lines that barely turn: within a millionth of a radian they are one straight line, and
    // at a hundred-thousandth the arc would be 0.0002 mm long, too slight to say its circle
    for (turn, want) in [
        (1e-8_f64, CornerRefusal::Straight),
        (1e-5, CornerRefusal::TooSlight),
    ] {
        let far = p3(100.0 + 100.0 * turn.cos(), 100.0 * turn.sin(), 0.0);
        let e = fillet_corner(p3(100.0, 0.0, 0.0), p3(0.0, 0.0, 0.0), far, 20.0).unwrap_err();
        assert_eq!(e, want);
    }
}

#[test]
fn three_points_give_their_circle_or_none() {
    let arc = arc_from_3_points(p3(1.0, 0.0, 0.0), p3(0.0, 1.0, 0.0), p3(-1.0, 0.0, 0.0)).unwrap();
    near3(arc.centre, p3(0.0, 0.0, 0.0), 1e-12);
    near(arc.radius, 1.0, 1e-12);
    near(arc.sweep(), PI, 1e-12);
    near3(arc.normal.to_point(), p3(0.0, 0.0, 1.0), 1e-12);
    near3(arc.at(PI / 2.0), p3(0.0, 1.0, 0.0), 1e-12);
    assert!(arc_from_3_points(p3(0.0, 0.0, 0.0), p3(1.0, 0.0, 0.0), p3(2.0, 0.0, 0.0)).is_none());
    assert!(arc_from_3_points(p3(0.0, 0.0, 0.0), p3(0.0, 0.0, 0.0), p3(2.0, 0.0, 0.0)).is_none());
}

#[test]
fn from_normal_picks_the_pins_axes() {
    // horizontal planes keep world X; others use Z x n
    let h = Plane3::from_normal(p3(0.0, 0.0, 3.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    near3(h.x.to_point(), p3(1.0, 0.0, 0.0), 1e-12);
    near3(h.y.to_point(), p3(0.0, 1.0, 0.0), 1e-12);
    let v = Plane3::from_normal(p3(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    near3(v.x.to_point(), p3(0.0, 1.0, 0.0), 1e-12);
    near3(v.y.to_point(), p3(0.0, 0.0, 1.0), 1e-12);
    assert!(Plane3::from_normal(p3(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 0.0)).is_none());
}
