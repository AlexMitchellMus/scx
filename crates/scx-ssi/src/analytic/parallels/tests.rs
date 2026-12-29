// Written for solidcorex. Apache-2.0.
//! An elliptic section turned about z against every kind on that axis: how many circles there
//! are is worked out by hand, and each is held to both surfaces and to `n_a x n_b` by evaluation.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::UnitVec3;
use scx_surface::{Cone, Cylinder, Generator, Plane, Procedural, Revolution, Sphere, Torus};

use super::*;
use crate::analytic::IntersectionCurve;

const TOL: f64 = 1e-5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn extent([u0, u1]: [f64; 2], [v0, v1]: [f64; 2]) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

/// The ellipse about `(rho, z)`, half axes 6 out and 14 along the axis, from its outermost point,
/// turned about z from the half-plane at `deg`.
fn ring_at([rho, z]: [f64; 2], deg: f64) -> Surface {
    let (sn, cs) = fmath::sin_cos(deg.to_radians());
    let g = Generator::Conic {
        origin: Point3::new(rho * cs, rho * sn, z),
        a: Vec3::new(6.0 * cs, 6.0 * sn, 0.0),
        b: Vec3::new(0.0, 0.0, 14.0),
    };
    let r = Revolution::from_generator(
        &g,
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::ORIGIN,
        UnitVec3::Z,
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
}

fn all() -> Extent2d {
    extent([0.0, 1.0], [0.0, 1.0])
}

/// The whole turn of `s`, and `[v0, v1]` along it.
fn turned_over(s: &Surface, v: [f64; 2]) -> Extent2d {
    extent([0.0, s.domain().u.period().unwrap()], v)
}

fn upright(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

fn bar(r: f64) -> (Surface, Extent2d) {
    beside(0.0, r)
}

fn beside(x: f64, r: f64) -> (Surface, Extent2d) {
    let c = Cylinder::new(upright([x, 0.0, 0.0]), mm(r), Sense::Forward).unwrap();
    let s = Surface::Cylinder(c);
    let e = turned_over(&s, [-20.0, 20.0]);
    (s, e)
}

/// The curves of the pair both ways round, each held to both surfaces and to the cross product of
/// their normals.
fn circles(a: (&Surface, &Extent2d), b: (&Surface, &Extent2d)) -> Vec<IntersectionCurve> {
    let foot = |s: &Surface, p: Point3| {
        s.invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
            .unwrap()
            .foot()
            .at
    };
    let mut out = Vec::new();
    for ((a, ae), (b, be)) in [(b, a), (a, b)] {
        let (curves, points) = match meet(a, ae, b, be, TOL, TOL) {
            Some(Intersection::Pieces { curves, points }) => (curves, points),
            Some(Intersection::Empty) => (Vec::new(), Vec::new()),
            other => panic!("not told: {other:?}"),
        };
        assert!(points.is_empty(), "{points:?}");
        for c in &curves {
            // a touch runs half-way between the two
            let off = if c.contact == Contact::Tangent {
                0.5 * TOL
            } else {
                1e-9
            };
            for f in [0.0, 0.31, 0.5, 0.77, 1.0] {
                let t = c.span.min() + f * c.span.length();
                let p = c.curve.point(t);
                let mut normals = Vec::new();
                for s in [a, b] {
                    let uv = foot(s, p);
                    assert!((s.point(uv) - p).length() < off, "{c:?} at {t}");
                    normals.push(s.normal(uv, [Approach::Above; 2]).unwrap().as_vec());
                }
                if c.contact == Contact::Transversal {
                    let [_, along] = [p, c.curve.point(t + 1e-6)];
                    let along = along - p;
                    assert!(
                        normals[0].cross(normals[1]).dot(along) > 0.0,
                        "{c:?} at {t}"
                    );
                }
            }
        }
        out = curves;
    }
    out
}

#[test]
fn an_elliptic_ring_meets_a_bar_and_a_plane_and_a_ring_and_a_ball_and_a_cone() {
    let ring = ring_at([25.0, 0.0], 0.0);
    let flat = |z: f64| {
        let e = extent([-60.0, 60.0], [-60.0, 60.0]);
        (Surface::Plane(Plane::new(upright([0.0, 0.0, z]))), e)
    };
    let ball = Sphere::new(upright([0.0; 3]), mm(26.0), Sense::Forward).unwrap();
    let torus = Torus::new(upright([0.0; 3]), mm(25.0), mm(8.0), Sense::Forward).unwrap();
    let cone = Cone::new(upright([0.0; 3]), mm(25.0), 0.2, Sense::Forward).unwrap();
    let over = |s: Surface, v: [f64; 2]| {
        let e = turned_over(&s, v);
        (s, e)
    };
    let cases = [
        ("bar through the ellipse's tips", bar(25.0), 2),
        ("bar inside", bar(21.0), 2),
        ("bar clear of it", bar(18.9), 0),
        ("bar round it", bar(31.1), 0),
        ("plane", flat(5.0), 2),
        ("plane through the middle", flat(0.0), 2),
        ("plane over it", flat(14.1), 0),
        ("ball", over(Surface::Sphere(ball), [0.0, 1.0]), 2),
        ("torus", over(Surface::Torus(torus), [0.0, 1.0]), 4),
        ("cone", over(Surface::Cone(cone), [-20.0, 20.0]), 2),
    ];
    for (what, (s, e), n) in cases {
        let found = circles((&ring, &all()), (&s, &e));
        assert_eq!(found.len(), n, "{what}: {found:?}");
        for c in &found {
            assert_eq!(c.contact, Contact::Transversal, "{what}");
            assert!((c.span.length() - TAU).abs() < 1e-12, "{what}");
        }
    }
}

/// The two crossings of the bar at the ellipse's own tips stand at its height to the rounding.
#[test]
fn a_ring_centred_on_the_wall_crosses_it_at_its_tips() {
    let (s, e) = bar(25.0);
    for deg in [0.0, 0.6131, 90.0, 180.0] {
        let mut z: Vec<f64> = circles((&ring_at([25.0, 0.0], deg), &all()), (&s, &e))
            .iter()
            .map(|c| c.curve.point(0.0).z)
            .collect();
        z.sort_by(f64::total_cmp);
        assert!(
            (z[0] + 14.0).abs() < 1e-9 && (z[1] - 14.0).abs() < 1e-9,
            "{deg}: {z:?}"
        );
    }
}

/// Two such rings, one with a net in place of its record: the two ellipses cross at two places
/// halfway between their centres.
#[test]
fn two_elliptic_rings_on_one_axis_cross_in_circles() {
    let (a, b) = (ring_at([25.0, 0.0], 0.0), ring_at([25.0, 8.0], 40.0));
    let Surface::Procedural(p) = &b else {
        panic!("a record")
    };
    let net = Surface::Nurbs(Arc::new(p.to_nurbs(&all()).unwrap()));
    for s in [&b, &net] {
        let found = circles((&a, &all()), (s, &all()));
        assert_eq!(found.len(), 2);
        for c in &found {
            assert!((c.curve.point(0.3).z - 4.0).abs() < 1e-9);
        }
    }
}

/// A ring turned part of the way keeps the part of each circle over its own angles.
#[test]
fn part_of_a_turn_keeps_part_of_each_circle() {
    let ring = ring_at([25.0, 0.0], 30.0);
    let (s, e) = bar(25.0);
    // the second quarter turn from the half-plane at 30 degrees
    let part = extent([0.25, 0.5], [0.0, 1.0]);
    let found = circles((&ring, &part), (&s, &e));
    assert_eq!(found.len(), 2);
    for c in &found {
        assert!((c.span.length() - FRAC_PI_2).abs() < 1e-9, "{c:?}");
        let p = c.curve.point(c.span.mid());
        let deg = fmath::atan2(p.y, p.x).to_degrees().rem_euclid(360.0);
        assert!((deg - 165.0).abs() < 1e-6, "{deg}");
    }
}

/// A bar that the ellipse's inner end dips into: under the zone one touch, over it two crossings
/// (D190: a wall exactly that thin stays).
#[test]
fn a_dip_under_the_zone_is_one_touch_and_a_deeper_one_two_crossings() {
    for (depth, n, contact) in [
        (4e-6, 1, Contact::Tangent),
        (1.2e-5, 2, Contact::Tangent),
        (1e-2, 2, Contact::Tangent),
    ] {
        let (s, e) = bar(25.0);
        let ring = ring_at([31.0 - depth, 0.0], 0.0);
        let found = circles((&ring, &all()), (&s, &e));
        assert_eq!(found.len(), n, "{depth}: {found:?}");
        assert!(found.iter().all(|c| c.contact == contact), "{depth}");
    }
    // Exactly the zone, to the rounding of its place: one touch or two crossings is not told.
    let (s, e) = bar(25.0);
    for depth in [1e-5, 1e-5 - 1e-15, 1e-5 + 1e-15] {
        let ring = ring_at([31.0 - depth, 0.0], 0.0);
        assert!(meet(&ring, &all(), &s, &e, TOL, TOL).is_none(), "{depth:e}");
    }
}

/// An axis a hair off the bar's is read on it and told; one further off is the general method's.
#[test]
fn an_axis_beside_the_bars_is_told_or_left() {
    let ring = ring_at([25.0, 0.0], 0.0);
    let (s, e) = beside(1e-6, 25.0);
    let Some(Intersection::Pieces { curves, .. }) = meet(&ring, &all(), &s, &e, TOL, TOL) else {
        panic!("not told")
    };
    assert_eq!(curves.len(), 2);
    assert!(
        curves
            .iter()
            .all(|c| c.near >= mm(1e-6) && c.near <= mm(1.1e-6))
    );
    let (s, e) = beside(1e-4, 25.0);
    assert!(meet(&ring, &all(), &s, &e, TOL, TOL).is_none());
}

/// What of [`circles`] tells two answers apart: height, where each starts and ends, whole or not.
fn told(found: &[IntersectionCurve]) -> Vec<[f64; 4]> {
    let mut out: Vec<[f64; 4]> = found
        .iter()
        .map(|c| {
            let deg = |t: f64| {
                let p = c.curve.point(t);
                fmath::atan2(p.y, p.x).to_degrees().rem_euclid(360.0)
            };
            let mid = deg(c.span.mid());
            let whole = c.span.length() >= super::super::clip::FULL_TURN;
            let from = if whole { 0.0 } else { mid };
            let r = c.curve.point(0.0);
            [r.z, fmath::hypot(r.x, r.y), c.span.length(), from]
        })
        .collect();
    out.sort_by(|a, b| a[0].total_cmp(&b[0]));
    out
}

/// The same part of a turn asked for from any period of it is the same part of each circle: whole
/// turns that start on the seam and off it, parts that run over it and parts that do not, on the
/// record, on its net that repeats, and on that net with its two directions swapped.
#[test]
fn a_window_whole_turns_off_the_domain_is_the_same_window() {
    for deg in [0.0, 20.0, 180.0] {
        let ring = ring_at([25.0, 0.0], deg);
        let Surface::Procedural(p) = &ring else {
            panic!("a record")
        };
        let net = p.to_nurbs(&all()).unwrap();
        let net = net.with_period(ParamAxis::U).unwrap();
        assert_eq!(net.period(ParamAxis::U), Some(1.0));
        let across = net.swapped();
        assert_eq!(across.period(ParamAxis::V), Some(1.0));
        let kinds = [
            (ring, false),
            (Surface::Nurbs(Arc::new(net)), false),
            (Surface::Nurbs(Arc::new(across)), true),
        ];
        let (s, e) = bar(25.0);
        for (kind, (ring, swapped)) in kinds.iter().enumerate() {
            let over = |[t0, t1]: [f64; 2]| {
                let (turn, along) = ([t0, t1], [0.0, 1.0]);
                let on = if *swapped {
                    extent(along, turn)
                } else {
                    extent(turn, along)
                };
                told(&circles((ring, &on), (&s, &e)))
            };
            for [t0, t1] in [
                [0.0, 1.0],
                [0.001, 1.001],
                [0.6131, 1.6131],
                [0.25, 0.5],
                [0.1, 0.9],
                [0.7, 1.4],
                [0.001, 1.0],
            ] {
                let turn = 360.0 * (t1 - t0);
                for k in [-1000.0, -4.0, -3.0, -1.0, 0.0, 1.0, 2.0, 3.0, 7.0, 1000.0] {
                    let what = format!("{deg}, kind {kind}, {t0}..{t1} and {k} turns");
                    let found = over([t0 + k, t1 + k]);
                    assert_eq!(found.len(), 2, "{what}: {found:?}");
                    for ([z, r, long, mid], at) in found.into_iter().zip([-14.0, 14.0]) {
                        assert!((z - at).abs() < 1e-9 && (r - 25.0).abs() < 1e-9, "{what}");
                        // The parameter is the turn's only at the quarters, so a part is held to
                        // the ends' own places.
                        if turn >= 360.0 - 1e-9 {
                            assert!((long - TAU).abs() < 1e-9, "{what}: {long}");
                            continue;
                        }
                        let place = |t: f64| {
                            let t = t.rem_euclid(1.0);
                            let at = if *swapped {
                                Point2::new(0.0, t)
                            } else {
                                Point2::new(t, 0.0)
                            };
                            let p = ring.point(at);
                            fmath::atan2(p.y, p.x).to_degrees()
                        };
                        let (from, to) = (place(t0), place(t1));
                        let want = (to - from).rem_euclid(360.0);
                        let off = (long.to_degrees() - want).abs();
                        assert!(off < 1e-8, "{what}: {long} for {want}");
                        let off = (mid - from - 0.5 * want + 180.0).rem_euclid(360.0) - 180.0;
                        assert!(off.abs() < 1e-8, "{what}: middle at {mid}");
                    }
                }
            }
        }
    }
}

/// The section's own seam likewise: a window along it that is whole periods off.
#[test]
fn a_window_along_the_section_may_be_periods_off_too() {
    let ring = ring_at([25.0, 0.0], 20.0);
    let (s, e) = bar(25.0);
    assert_eq!(ring.domain().v.period(), Some(1.0));
    for k in [-3.0, 0.0, 1.0, 5.0] {
        // the ellipse from its outermost point: its tips are a quarter and three quarters on
        for ([v0, v1], n) in [
            ([0.0, 1.0], 2),
            ([0.3, 1.3], 2),
            ([0.1, 0.5], 1),
            ([0.8, 1.1], 0),
            ([0.7, 1.4], 2),
        ] {
            let on = extent([0.0, 1.0], [v0 + k, v1 + k]);
            let found = circles((&ring, &on), (&s, &e));
            assert_eq!(found.len(), n, "{v0}..{v1} and {k}: {found:?}");
        }
    }
}

/// Where an extent's ends round by more than the tolerance allows on the circle, or it leaves a turn
/// that does not repeat, no part of a circle is told.
#[test]
fn a_turn_whose_ends_are_not_told_is_left() {
    let ring = ring_at([25.0, 0.0], 0.0);
    let (s, e) = bar(25.0);
    let far = extent([1e12, 1e12 + 0.25], [0.0, 1.0]);
    assert!(meet(&ring, &far, &s, &e, TOL, TOL).is_none());
    let marks = [0.0, 0.25, 0.5, 0.75, 1.0];
    assert!(Held::of([0.5, 1.5], &marks, None).is_none());
    assert!(Held::of([0.5, 0.5], &marks, Some(1.0)).is_none());
    let held = Held::of([3.0, 4.0], &marks, Some(1.0)).unwrap();
    assert!(held.whole && held.steps.len() == 9);
}

/// The farthest any point of `c` stands from either surface.
fn farthest(c: &IntersectionCurve, on: [&Surface; 2]) -> f64 {
    let mut most = 0.0_f64;
    for i in 0..=48 {
        let p = c
            .curve
            .point(c.span.min() + c.span.length() * f64::from(i) / 48.0);
        for s in on {
            let uv = s
                .invert(p, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            most = most.max((s.point(uv.foot().at) - p).length());
        }
    }
    most
}

/// A touch across a gap or a dip stands off both surfaces, and says by how much at most, on one axis
/// and on two a hair apart.
#[test]
fn a_touch_states_its_distance_from_the_surfaces() {
    for (dip, aside) in [
        (5e-6, 0.0),
        (-5e-6, 0.0),
        (5e-6, 2e-6),
        (-5e-6, 2e-6),
        (0.0, 2e-6),
    ] {
        let ring = ring_at([31.0 - dip, 0.0], 0.0);
        let (s, e) = beside(aside, 25.0);
        for (a, ae, b, be) in [(&ring, &all(), &s, &e), (&s, &e, &ring, &all())] {
            let Some(Intersection::Pieces { curves, .. }) = meet(a, ae, b, be, TOL, TOL) else {
                panic!("not told: {dip} {aside}")
            };
            assert_eq!(curves.len(), 1, "{dip} {aside}");
            let c = &curves[0];
            assert_eq!(c.contact, Contact::Tangent);
            let (off, said) = (farthest(c, [a, b]), c.on_surfaces.unwrap().mm());
            assert!(off <= said, "{dip} {aside}: {off} over {said}");
            assert!(said <= dip.abs() + aside + 1e-9, "{dip} {aside}: {said}");
            assert_eq!(c.near.mm(), said);
        }
    }
}

/// Two axes 2e-6 apart: the dip is that much deeper on one side of them than on the other. Where it
/// is thinner than the resolution on the one and not on the other, neither one touch nor two
/// crossings is right all the way round.
#[test]
fn a_dip_on_both_sides_of_the_resolution_is_left() {
    let (s, e) = beside(2e-6, 25.0);
    let of = |dip: f64| {
        let ring = ring_at([31.0 - dip, 0.0], 0.0);
        let one = meet(&ring, &all(), &s, &e, TOL, TOL);
        let two = meet(&s, &e, &ring, &all(), TOL, TOL);
        let count = |x: Option<Intersection>| match x {
            Some(Intersection::Pieces { curves, .. }) => Some(curves.len()),
            Some(Intersection::Empty) => Some(0),
            _ => None,
        };
        let (one, two) = (count(one), count(two));
        assert_eq!(one, two, "{dip}");
        one
    };
    assert_eq!(of(7.9e-6), Some(1));
    for dip in [8.1e-6, 9.5e-6, 1e-5, 1.001e-5, 1.1e-5, 1.19e-5] {
        assert_eq!(of(dip), None, "{dip}");
    }
    assert_eq!(of(1.21e-5), Some(2));
}

/// The same for a corner of the section that dips in: its two crossings are never one touch, and are
/// told apart only where the dip is the resolution all the way round.
#[test]
fn a_corner_that_dips_in_by_the_resolution_on_one_side_alone_is_left() {
    let ring = |dip: f64| {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
        let at = 25.0 - dip;
        let points = vec![
            [at + 6.0, 0.0, -14.0],
            [at, 0.0, 0.0],
            [at + 6.0, 0.0, 14.0],
        ];
        let g = Generator::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let r = Revolution::from_generator(&g, over, Point3::ORIGIN, UnitVec3::Z).unwrap();
        Surface::Procedural(Arc::new(Procedural::new(r).unwrap()))
    };
    for (aside, dip, n) in [
        (0.0, 1.001e-5, Some(2)),
        (0.0, 0.1, Some(2)),
        (2e-6, 1.001e-5, None),
        (2e-6, 1.19e-5, None),
        (2e-6, 1.21e-5, Some(2)),
    ] {
        let (s, e) = beside(aside, 25.0);
        let ring = ring(dip);
        let found = match meet(&ring, &all(), &s, &e, TOL, TOL) {
            Some(Intersection::Pieces { curves, .. }) => Some(curves.len()),
            Some(Intersection::Empty) => Some(0),
            _ => None,
        };
        assert_eq!(found, n, "{aside} {dip}");
    }
}
