// Written for solidcorex. Apache-2.0.
//! Issue 610. Check the returned body against the two offset circles, and its net
//! against both equations of the moving sphere, independently of the blend solver.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_blend::{BetweenAsk, BetweenError, EdgeLaw, MadeBetween, MadeBlend, Size};
use scx_bodyq::{Tangency, nurbs_twin, tangent_all_along};
use scx_brep::op::Outcome;
use scx_brep::{Brep, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Size as DefSize, StationCache};

use crate::between_faces::{ask, bosses, centre, refused, run, section_area, walls};
use crate::between_tapered::{TURN, frustum};
use crate::sc::b3::{
    block, close, cut, cylinder, extrude_on, full_clean, mm, p2, p3, plane_xy, polygon, shells,
    union, vol,
};

fn sides(body: &Brep, [a, b]: [f64; 2], d: f64) -> [Vec<FaceId>; 2] {
    [walls(body, [0.0, 0.0], a), walls(body, [d, 0.0], b)]
}

fn varying(b: &Brep, sides: [Vec<FaceId>; 2], start: f64, values: &[f64]) -> BetweenAsk {
    let from = b
        .vertices()
        .find(|v| (v.point().z - start).abs() < 1e-8)
        .unwrap()
        .id();
    let values: Vec<_> = values.iter().copied().map(mm).collect();
    let law = EdgeLaw::new(Measure::Radius, LawRound::RollingBall, &values, from).unwrap();
    // Exercise the raw variant even in the constant case. Size::law already reduces it.
    BetweenAsk {
        size: Size::Law(Arc::new(law)),
        ..ask(sides, 1.0)
    }
}

#[test]
fn a_constant_law_keeps_the_analytic_body_and_names() {
    let b = bosses([15.0; 2], 40.0, [30.0; 2]);
    let sides = sides(&b, [15.0; 2], 40.0);
    let scalar = run(&b, &[ask(sides.clone(), 10.0)]).unwrap();
    let out = run(&b, &[varying(&b, sides, 0.0, &[10.0; 4])]).unwrap();
    assert_eq!(
        scx_record::write_text(out.body()).unwrap(),
        scx_record::write_text(scalar.body()).unwrap()
    );
    assert_eq!(out.made, scalar.made);
    close(
        vol(out.body()) - vol(&b),
        3_748.963_723,
        1e-8,
        "known constant filling",
    );
}

#[test]
fn one_height_without_material_names_the_distance_from_either_start() {
    // At R = 12 and D = 36 the waist closes at r = 7.5. Over 32 mm this law
    // is exactly 7.5 + (h - 11)^2 / 256, with no change of sign to find.
    let b = bosses([12.0; 2], 36.0, [32.0, 38.0]);
    let sides = sides(&b, [12.0; 2], 36.0);
    let mut values = [7.972_656_25, 6.597_656_25, 9.222_656_25];
    for (start, want) in [(0.0, 11.0), (32.0, 21.0)] {
        let request = varying(&b, sides.clone(), start, &values);
        let e = refused(&b, &[request]);
        assert_eq!(e.kind(), ErrorKind::Refused);
        let BetweenError::RollsThroughAt { ask: 0, height } = e else {
            panic!("{e:?}")
        };
        assert!((height.mm() - want).abs() < 1e-10, "{e}");
        assert!(e.to_string().contains(&height.mm().to_string()));
        values.reverse();
    }
}

#[test]
fn the_second_of_two_stationary_radii_is_an_isolated_touch() {
    // r = 7.5 + 3 (u - a)^2 (u + b) has a maximum before its minimum at a.
    // Both end rates are positive. Neither the endpoints nor a sign test finds it.
    let body = bosses([12.0; 2], 36.0, [32.0; 2]);
    let (a, b) = (355.0 / 512.0, 1.0 / 16.0);
    let first = 7.5 + 3.0 * a * a * b;
    let step = a * a - 2.0 * a * b;
    let values = [
        first,
        first + step,
        first + 2.0 * step + b - 2.0 * a,
        7.5 + 3.0 * (1.0 - a) * (1.0 - a) * (1.0 + b),
    ];
    let request = varying(&body, sides(&body, [12.0; 2], 36.0), 0.0, &values);
    let e = refused(&body, &[request]);
    let BetweenError::RollsThroughAt { ask: 0, height } = e else {
        panic!("{e:?}")
    };
    assert!((height.mm() - 32.0 * a).abs() < 1e-10, "{e}");
}

#[test]
fn a_cap_cut_cannot_continue_the_ball_through_the_gap() {
    let b = bosses([12.0; 2], 36.0, [32.0; 2]);
    let request = varying(&b, sides(&b, [12.0; 2], 36.0), 0.0, &[7.501, 10.0]);
    assert!(matches!(refused(&b, &[request]), BetweenError::LawExtent));
}

#[test]
fn the_start_has_to_name_an_end_of_the_overlap() {
    let b = bosses([15.0; 2], 40.0, [30.0, 41.0]);
    let request = varying(&b, sides(&b, [15.0; 2], 40.0), 41.0, &[8.0, 10.0]);
    assert!(matches!(
        refused(&b, &[request]),
        BetweenError::LawStart { ask: 0 }
    ));
}

/// Identify the adjacent cylinder of every rail segment in the result. A seam can
/// split either contact, so counting two smooth edges alone would miss a lost rail.
fn both_rails(b: &Brep, round: &MadeBetween) {
    let mut touched = [false; 2];
    for u in b.face(round.face()).unwrap().uses() {
        let edge = u.edge();
        let other = edge.fins().find(|f| f.face != round.face()).unwrap().face;
        let Surface::Cylinder(c) = b.face(other).unwrap().surface() else {
            continue;
        };
        let t =
            tangent_all_along(b, edge.id(), TURN, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(matches!(t, Tangency::Tangent { .. }), "{t:?}");
        touched[usize::from(c.frame().origin().x > 1.0)] = true;
    }
    assert_eq!(touched, [true; 2]);
}

#[test]
fn the_moving_sphere_and_its_derivative_hold_across_both_rounds() {
    // The overlap starts 7 mm up and ends at the shorter boss. The end slopes vanish.
    let plate = block([-60.0, -60.0, -3.0], [100.0, 60.0, 7.0]);
    let radii = [15.0; 2];
    for [a, b] in [[0.0, 0.5], [0.25, 0.8], [0.1, 0.45]] {
        let left = frustum([0.0, 0.0, 7.0], radii, 30.0, a);
        let right = frustum([40.0, 0.0, 7.0], radii, 36.0, b);
        let body = union(&union(&plate, &left), &right);
        let sides = sides(&body, radii, 40.0);
        let request = varying(&body, sides.clone(), 7.0, &[8.0, 8.0, 10.0, 10.0]);
        let out = run(&body, &[request]).unwrap();
        full_clean(out.body(), "cubic law");
        assert_eq!(shells(out.body()), 1);
        assert_eq!(out.made.len(), 2);
        let added = vol(out.body()) - vol(&body);
        let constant = |r| 30.0 * section_area(radii, 40.0, [r; 2]);
        assert!(constant(8.0) < added && added < constant(10.0), "{added}");
        for (m, sign) in out.made.iter().zip([1.0, -1.0]) {
            both_rails(out.body(), m);
            assert_eq!(m.ask(), 0);
            for (wall, f) in sides.iter().zip(m.between()) {
                assert!(wall.contains(&f));
            }
            let MadeBlend::Rolled(def) = m.blend() else {
                panic!("no roll")
            };
            let DefSize::Law(law) = def.size() else {
                panic!("no law")
            };
            let face = out.body().face(m.face()).unwrap();
            let surface = face.surface();
            let vs = surface.net().unwrap().domain().y_interval();
            let tol = body.resolution().zone().mm();
            for u in [0.125, 0.25, 0.5, 0.75, 0.875] {
                let p = law.origin() + u / law.scale();
                let s = def.station_in(p, &mut StationCache::new()).unwrap();
                let z = 7.0 + 30.0 * u;
                let r = 8.0 + 2.0 * u * u * (3.0 - 2.0 * u);
                let rate = 12.0 * u * (1.0 - u) / 30.0;
                let y = sign * ((15.0 + r) * (15.0 + r) - 400.0).sqrt();
                let c = p3(20.0, y, z);
                let velocity = Vec3::new(0.0, (15.0 + r) * rate / y, 1.0);
                assert!((s.centre() - c).length() < tol);
                assert!((s.radius() - r).abs() < tol);
                let feet = [0.0, 40.0].map(|x| {
                    let axis = p3(x, 0.0, z);
                    axis + (c - axis) * (15.0 / (15.0 + r))
                });
                for (got, want) in s.feet().into_iter().zip(feet) {
                    assert!((got - want).length() < tol);
                }
                for v in [vs.min(), vs.mid(), vs.max()] {
                    let q = surface.point(p2(p, v));
                    let d = q - c;
                    assert!((d.length() - r).abs() < tol, "sphere at {q:?}");
                    assert!(
                        (d.dot(velocity) + r * rate).abs() < tol * velocity.length(),
                        "envelope at {q:?}"
                    );
                    if v == vs.mid() && u == 0.5 {
                        assert!((q.z - (7.0 + 15.722_900_582_548_265)).abs() < tol, "{q:?}");
                    }
                }
            }
        }
    }
}

#[test]
fn nonzero_end_slopes_cut_the_caps_between_unequal_bosses() {
    let radii = [15.0, 10.0];
    let b = bosses(radii, 35.0, [30.0; 2]);
    let mut sides = sides(&b, radii, 35.0);
    sides.reverse();
    let request = varying(&b, sides, 30.0, &[8.0, 10.0]);
    let out = run(&b, &[request]).unwrap();
    full_clean(out.body(), "linear law from the top");
    assert_eq!(out.made.len(), 2);
    for m in &out.made {
        both_rails(out.body(), m);
        let MadeBlend::Rolled(def) = m.blend() else {
            panic!("no roll")
        };
        let DefSize::Law(law) = def.size() else {
            panic!("no law")
        };
        for h in [0.0, 6.0, 24.0, 30.0] {
            let t = law.origin() + h / (30.0 * law.scale());
            let s = def.station_in(t, &mut StationCache::new()).unwrap();
            let [x, y] = centre(radii, 35.0, 8.0 + h / 15.0);
            let want = p3(x, s.centre().y.signum() * y, 30.0 - h);
            assert!((s.centre() - want).length() < b.resolution().zone().mm());
            assert!(s.feet()[0].x > s.feet()[1].x);
        }
    }
}

/// A radius law `c` at the fraction `u` of the height.
fn at(c: &[f64], u: f64) -> f64 {
    let mut b = c.to_vec();
    for k in (1..b.len()).rev() {
        for i in 0..k {
            b[i] = b[i] * (1.0 - u) + b[i + 1] * u;
        }
    }
    b[0]
}

/// The volume between two walls of `radii` whose axes stand `d` apart and the balls of `law`
/// over the height `h`, by its own integration: at a height `z` the filling reaches as far out
/// as the innermost of all the balls leaves it, whichever height their centres stand at.
fn volume(radii: [f64; 2], d: f64, h: f64, law: &[f64]) -> f64 {
    const NODES: [(f64, f64); 5] = [
        (-0.906_179_845_938_664, 0.236_926_885_056_189),
        (-0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.0, 0.568_888_888_888_889),
        (0.538_469_310_105_683, 0.478_628_670_499_366),
        (0.906_179_845_938_664, 0.236_926_885_056_189),
    ];
    let over = |n: usize, f: &dyn Fn(f64) -> f64| -> f64 {
        let n_f = n as f64;
        (0..n)
            .flat_map(|i| NODES.map(|(t, w)| f((i as f64 + 0.5 + 0.5 * t) / n_f) * 0.5 * w / n_f))
            .sum()
    };
    let edge = |x: f64, z: f64| {
        let y = |c: f64| {
            let r = at(law, c / h);
            let [cx, cy] = centre(radii, d, r);
            let deep = r * r - (x - cx) * (x - cx) - (z - c) * (z - c);
            if deep < 0.0 { 1e9 } else { cy - deep.sqrt() }
        };
        let far = 0.6 * at(law, z / h);
        let step = far / 30.0;
        let near = (-30..=30)
            .map(|i| z + step * f64::from(i))
            .min_by(|a, b| y(*a).total_cmp(&y(*b)))
            .unwrap();
        let (mut lo, mut hi) = (near - step, near + step);
        for _ in 0..70 {
            let third = 0.381_966_011_250_105 * (hi - lo);
            if y(lo + third) < y(hi - third) {
                hi -= third;
            } else {
                lo += third;
            }
        }
        y(f64::midpoint(lo, hi))
    };
    let [ra, rb] = radii;
    over(16, &|u| {
        let (z, r) = (u * h, at(law, u));
        let [x, _] = centre(radii, d, r);
        let (from, to) = (x * ra / (ra + r), d - (d - x) * rb / (rb + r));
        // over each wall the places crowd towards its side, where its height has a root
        let a = over(8, &|s| {
            let x = ra - (ra - from) * s * s;
            (edge(x, z) - (ra * ra - x * x).max(0.0).sqrt()) * 2.0 * s * (ra - from)
        });
        let b = over(8, &|s| {
            let x = d - rb + (to - d + rb) * s * s;
            let wall = (rb * rb - (d - x) * (d - x)).max(0.0).sqrt();
            (edge(x, z) - wall) * 2.0 * s * (to - d + rb)
        });
        let gap = d - ra - rb;
        2.0 * h * (a + b + over(8, &|s| edge(ra + gap * s, z) * gap))
    })
}

#[test]
fn the_added_volume_is_what_every_ball_leaves() {
    // a constant ball first: its own area times the height
    let radii = [15.0; 2];
    close(
        volume(radii, 40.0, 30.0, &[10.0; 2]),
        30.0 * section_area(radii, 40.0, [10.0; 2]),
        1e-8,
        "the integration",
    );
    for (radii, d, law) in [
        ([15.0, 15.0], 40.0, vec![8.0, 10.0]),
        ([15.0, 15.0], 40.0, vec![10.0, 7.0, 9.0]),
        ([15.0, 15.0], 40.0, vec![8.0, 11.0, 8.5, 9.0]),
        ([15.0, 10.0], 35.0, vec![8.0, 10.0]),
    ] {
        let b = bosses(radii, d, [30.0, 41.0]);
        let want = volume(radii, d, 30.0, &law);
        let turned: Vec<_> = law.iter().rev().copied().collect();
        for (start, values) in [(0.0, &law), (30.0, &turned)] {
            let what = format!("{radii:?} {values:?} from {start}");
            let request = varying(&b, sides(&b, radii, d), start, values);
            let out = run(&b, &[request]).unwrap();
            full_clean(out.body(), &what);
            close(vol(out.body()) - vol(&b), want, 1e-6, &what);
        }
    }
}

#[test]
fn the_same_round_between_spline_copies() {
    let b = bosses([15.0; 2], 40.0, [30.0; 2]);
    let request = varying(&b, sides(&b, [15.0; 2], 40.0), 0.0, &[8.0, 10.0]);
    let net = nurbs_twin(&b, &[]).unwrap().body;
    let out = run(&net, std::slice::from_ref(&request)).unwrap();
    full_clean(out.body(), "twin");
    let want = volume([15.0; 2], 40.0, 30.0, &[8.0, 10.0]);
    close(vol(out.body()) - vol(&net), want, 1e-6, "twin");
    for m in &out.made {
        for (wall, f) in request.sides.iter().zip(m.between()) {
            assert!(wall.contains(&f));
        }
    }
}

/// `b` with a notch 0.25 wide and 2 high in the first wall's front, at an angle from the line
/// towards the second wall, about the height `z`.
fn notched(b: &Brep, degrees: f64, z: f64) -> Brep {
    let turn = degrees.to_radians();
    let (c, s) = (fmath::cos(turn), fmath::sin(turn));
    let on = |r: f64, w: f64| [r * c - w * s, r * s + w * c];
    let outline = [
        on(14.0, -0.125),
        on(16.0, -0.125),
        on(16.0, 0.125),
        on(14.0, 0.125),
    ];
    let tool = extrude_on(&plane_xy(), polygon(&outline), Vec::new(), z - 1.0, z + 1.0);
    cut(b, &tool)
}

/// At the height 5 the ball of 8 to 10 mm touches at 31.0 degrees from the bottom start and at
/// 35.8 from the top, at 25 the other way round. The widest ball touches at 36.9 at any height.
#[test]
fn a_notch_counts_where_the_round_reaches_it() {
    let plain = bosses([15.0; 2], 40.0, [30.0; 2]);
    for (degrees, z, clear) in [
        (35.0, 5.0, [true, false]),
        (35.0, 25.0, [false, true]),
        (30.0, 5.0, [false, false]),
        (38.0, 5.0, [true, true]),
    ] {
        let b = notched(&plain, degrees, z);
        for (start, clear) in [0.0, 30.0].into_iter().zip(clear) {
            let what = format!("{degrees} degrees at {z}, from {start}");
            // the notch parts the wall's rim nowhere, but may part its face
            let request = varying(&b, sides(&b, [15.0; 2], 40.0), start, &[8.0, 10.0]);
            if !clear {
                let e = refused(&b, &[request]);
                assert!(
                    matches!(
                        e,
                        BetweenError::InTheWay { .. } | BetweenError::WallCut { .. }
                    ),
                    "{what}: {e:?}"
                );
                continue;
            }
            let out = run(&b, &[request]).unwrap();
            full_clean(out.body(), &what);
            let want = volume([15.0; 2], 40.0, 30.0, &[8.0, 10.0]);
            close(vol(out.body()) - vol(&b), want, 1e-6, &what);
        }
    }
}

/// Over a radius that rises to a peak the balls' touching circles close up on the side of the
/// gap, until they cross at `10, 10 + 3.371, 10` mm over 6 mm (found apart from this crate, by
/// the height of the circles' points against the height of the centre).
#[test]
fn a_round_that_would_turn_over_on_itself_is_refused() {
    let (radii, d) = ([15.0; 2], 31.0);
    let b = bosses(radii, d, [6.0; 2]);
    for (peak, folds) in [(12.5, false), (13.45, true), (15.0, true)] {
        let law = [10.0, peak, 10.0];
        let request = varying(&b, sides(&b, radii, d), 0.0, &law);
        if folds {
            let e = refused(&b, &[request]);
            assert!(matches!(e, BetweenError::LawExtent), "{peak}: {e:?}");
            continue;
        }
        let out = run(&b, &[request]).unwrap();
        full_clean(out.body(), "just short of a fold");
        let want = volume(radii, d, 6.0, &law);
        close(
            vol(out.body()) - vol(&b),
            want,
            1e-6,
            "just short of a fold",
        );
    }
}

#[test]
fn a_law_these_walls_do_not_take_is_named() {
    let b = bosses([15.0; 2], 40.0, [30.0; 2]);
    let sides = sides(&b, [15.0; 2], 40.0);
    let request = varying(&b, sides.clone(), 0.0, &[8.0, 10.0]);
    let Size::Law(law) = &request.size else {
        panic!("no law")
    };
    let values = [8.0, 10.0].map(mm);
    let other = |measure, round| {
        let law = EdgeLaw::new(measure, round, &values, law.from()).unwrap();
        BetweenAsk {
            size: Size::Law(Arc::new(law)),
            ..request.clone()
        }
    };
    let near = BetweenAsk {
        near: Some(p3(20.0, 5.0, 3.0)),
        ..request.clone()
    };
    for asks in [
        vec![other(Measure::ChordWidth, LawRound::RollingBall)],
        vec![other(Measure::Radius, LawRound::CrossSection)],
        vec![near],
        vec![request.clone(), request.clone()],
        vec![request.clone(), ask(sides.clone(), 8.0)],
    ] {
        let e = refused(&b, &asks);
        assert!(matches!(e, BetweenError::SizeKind { .. }), "{e:?}");
    }
    for bad in [-1.0, f64::NAN, f64::INFINITY] {
        let values = [8.0, bad].map(scx_num::units::Length::from_mm);
        let made = EdgeLaw::new(Measure::Radius, LawRound::RollingBall, &values, law.from());
        assert!(made.is_err(), "{bad}");
    }
}

/// `b` with a notch over the heights 1 to 29 in the first wall's front, whose nearer side is
/// the upright edge at `angle` from the line towards the second wall.
fn sided_notch(b: &Brep, angle: f64) -> Brep {
    let (c, s) = (fmath::cos(angle), fmath::sin(angle));
    let on = |r: f64, w: f64| [r * c - w * s, r * s + w * c];
    let outline = [on(14.0, 0.0), on(16.0, 0.0), on(16.0, 1.0), on(14.0, 1.0)];
    let tool = extrude_on(&plane_xy(), polygon(&outline), Vec::new(), 1.0, 29.0);
    cut(b, &tool)
}

/// A law whose widest contact lies between stations: `10 - 8 (t - 129/256)^2` over 30 mm peaks
/// at 129/256 of the height. A cut that the contact passes by 0.00003 mm there alone is in the
/// way, and one that stays as far beyond is not, whatever the shape of its edge, on the walls'
/// own surfaces and on their spline copies.
#[test]
fn a_cut_is_judged_where_the_round_stands_widest() {
    let peak = 129.0 / 256.0;
    let least = 10.0 - 8.0 * peak * peak;
    let law = [least, least + 8.0 * peak, least + 16.0 * peak - 8.0];
    let turned = [law[2], law[1], law[0]];
    let plain = bosses([15.0; 2], 40.0, [30.0; 2]);
    let want = volume([15.0; 2], 40.0, 30.0, &law);
    let widest = fmath::acos(20.0 / 25.0);
    // a round hole into the wall at the height of the peak, whose edge is no line or circle
    let drilled = |angle: f64| {
        let turn = angle + fmath::asin(1.0 / 15.0);
        let way = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
        let from = [way.x * 10.0, way.y * 10.0, 30.0 * peak];
        cut(&plain, &cylinder(from, [way.x, way.y, 0.0], 1.0, 10.0))
    };
    for off in [-2e-6, 2e-6] {
        for (what, b) in [
            ("upright", sided_notch(&plain, widest + off)),
            ("round", drilled(widest + off)),
        ] {
            // a copy with a hole of another shape is not read as its cylinder
            let net = (what == "upright").then(|| nurbs_twin(&b, &[]).unwrap().body);
            let named = sides(&b, [15.0; 2], 40.0);
            for (copy, b) in [("plain", Some(&b)), ("copy", net.as_ref())] {
                let Some(b) = b else { continue };
                for (start, values) in [(0.0, &law), (30.0, &turned)] {
                    let what = format!("{what} {copy} {off} from {start}");
                    let request = varying(b, named.clone(), start, values);
                    if off < 0.0 {
                        let e = refused(b, &[request]);
                        assert!(
                            matches!(
                                e,
                                BetweenError::InTheWay { .. }
                                    | BetweenError::WallCut { .. }
                                    | BetweenError::EndNotSquare { .. }
                            ),
                            "{what}: {e:?}"
                        );
                        continue;
                    }
                    let out = run(b, &[request]).unwrap();
                    full_clean(out.body(), &what);
                    close(vol(out.body()) - vol(b), want, 1e-6, &what);
                }
            }
        }
    }
}
