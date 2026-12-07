// Written for solidcorex. Apache-2.0.
//! The walls one screw stands on a profile face's edges that meet at a corner (BB2: brep-bench
//! `fine-thread-with-sharp-crests`), against the definitions: every curve's points lie on both
//! walls' screw sweeps, the corner's path, the crossing of lines at two heights, a top edge
//! against an upright edge's wall a turn on, and pairs that do not meet.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Closed, Procedural, Surface};

use super::{Contact, Intersection, IntersectionCurve, intersect};

/// The fine thread's three turns of the pitch-1 screw about `z`.
const TURN: f64 = 6.0 * PI;
const LAMBDA: f64 = 1.0 / TAU;

/// The pitch-1 screw sweep about `z` over [`TURN`] of `o + t d`, `t` in `[0, 1]`.
fn wall(o: Point3, d: Vec3) -> Surface {
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    let m = scx_surface::Screw::new(
        Point3::ORIGIN,
        Vec3::Z,
        1.0,
        Extent1d::new(0.0, TURN).unwrap(),
        None,
        res,
    )
    .unwrap();
    let sweep = scx_surface::Sweep::new(
        &Curve::Line(Line::new(o, d).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
        m,
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()))
}

fn whole() -> Extent2d {
    Extent2d::from_bounds(0.0, 0.0, TURN, 1.0).unwrap()
}

fn ask(a: &Surface, b: &Surface) -> Closed<Intersection> {
    let acc = Accuracy::new(Length::from_mm(1e-9)).unwrap();
    let res = Resolution::new(Length::from_mm(1e-5)).unwrap();
    intersect(a, &whole(), b, &whole(), [acc, acc], res)
}

fn curves(x: Closed<Intersection>) -> Vec<IntersectionCurve> {
    match x {
        Closed::Solved(Intersection::Pieces { curves, points }) => {
            assert!(points.is_empty());
            curves
        }
        other => panic!("{other:?}"),
    }
}

/// How far `p` is off the definition of the screw sweep of the level segment from `a` to `b`
/// (both at one height): over each turn `phi` that brings `p`'s plan onto the segment's
/// line, the height off `a.z + lambda phi` and the plan distance past the segment's ends. The
/// wall is nearly level, so its height is the well-conditioned measure (brought back by the
/// angle `z / lambda`, a height error of `e` moves the plan by `r e / lambda`).
fn off_level(p: Point3, a: Point3, b: Point3) -> f64 {
    let d = b - a;
    let n = Vec3::new(-d.y, d.x, 0.0) * (1.0 / fmath::hypot(d.x, d.y));
    let rho = fmath::hypot(p.x, p.y);
    let w = fmath::acos(((n.x * a.x + n.y * a.y) / rho).clamp(-1.0, 1.0));
    let base = fmath::atan2(p.y, p.x) - fmath::atan2(n.y, n.x);
    [base - w, base + w]
        .into_iter()
        .map(|phi| {
            let k = (((p.z - a.z) / LAMBDA - phi) / TAU).round();
            let phi = phi + TAU * k;
            let (s, c) = fmath::sin_cos(-phi);
            let q = Point3::new(p.x * c - p.y * s, p.x * s + p.y * c, a.z);
            let t = (q - a).dot(d) / d.dot(d);
            let past = d.length() * (t - t.clamp(0.0, 1.0)).abs();
            fmath::hypot((p.z - a.z - LAMBDA * phi).abs(), past)
        })
        .fold(f64::INFINITY, f64::min)
}

/// The distance of `p` from the definition of the screw sweep of the upright segment from
/// `a` (its top, at `top`) down `depth`: from the cylinder of `a`'s radius, and past the band
/// of heights at `p`'s angle.
fn off_upright(p: Point3, a: Point3, depth: f64) -> f64 {
    let radial = (fmath::hypot(p.x, p.y) - fmath::hypot(a.x, a.y)).abs();
    // The band's top at `p`'s angle, a whole number of turns on: the screw of `a` by the
    // angle from it, and the height above that within `[-depth, 0]` modulo the pitch.
    let turn = (fmath::atan2(p.y, p.x) - fmath::atan2(a.y, a.x)).rem_euclid(TAU);
    let mut best = f64::INFINITY;
    for k in 0..3 {
        let top = a.z + LAMBDA * (turn + TAU * f64::from(k));
        let past = (p.z - top).max(top - depth - p.z).max(0.0);
        best = best.min(past);
    }
    radial.max(best)
}

/// Points along `c` (ends and inside).
fn along(c: &IntersectionCurve) -> Vec<Point3> {
    (0..=16)
        .map(|i| {
            c.curve
                .point(c.span.min() + c.span.length() * f64::from(i) / 16.0)
        })
        .collect()
}

#[test]
fn two_top_edges_meeting_at_a_corner_meet_along_its_path() {
    // The fine thread's top face: its outer edge y = -12 and its side edge x = 8, at z = 0.2.
    let (p, q, r) = (
        Point3::new(-8.0, -12.0, 0.2),
        Point3::new(8.0, -12.0, 0.2),
        Point3::new(8.0, -4.5, 0.2),
    );
    let a = wall(p, q - p);
    let b = wall(q, r - q);
    let cs = curves(ask(&a, &b));
    let [c] = &cs[..] else { panic!("{cs:?}") };
    assert_eq!(c.contact, Contact::Transversal);
    for x in along(c) {
        let off = [off_level(x, p, q), off_level(x, q, r)];
        assert!(off.iter().all(|&o| o <= 1e-5), "{x:?} {off:?}");
        assert!(
            (fmath::hypot(x.x, x.y) - 208f64.sqrt()).abs() <= 1e-9,
            "{x:?}"
        );
    }
    let ends = [c.curve.point(c.span.min()), c.curve.point(c.span.max())];
    assert!(ends.iter().any(|e| e.distance(q) <= 1e-9), "{ends:?}");
    // The other order runs the other way.
    let back = curves(ask(&b, &a));
    let [d] = &back[..] else { panic!("{back:?}") };
    let (s, t) = (c.curve.point(c.span.min()), d.curve.point(d.span.max()));
    assert!(s.distance(t) <= 1e-9, "{s:?} {t:?}");
}

#[test]
fn a_top_edge_and_a_bottom_edge_meet_where_the_screw_brings_one_to_the_other() {
    // The top outer edge (z = 0.2) and the side face's bottom edge (z = -0.7): the bottom
    // edge's wall reaches z = 0.2 0.9 turns on, where its ruling crosses y = -12 at
    // x = 1.1700334839339854; that point's path, over the turns both walls reach.
    let (p, q) = (Point3::new(-8.0, -12.0, 0.2), Point3::new(8.0, -12.0, 0.2));
    let (s, e) = (Point3::new(8.0, -12.0, -0.7), Point3::new(8.0, -4.5, -0.7));
    let theta = 0.9 * TAU;
    let (sn, cs) = fmath::sin_cos(theta);
    let y = (-12.0 - 8.0 * sn) / cs;
    let x0 = Point3::new(8.0 * cs - y * sn, -12.0, 0.2);
    let a = wall(p, q - p);
    let b = wall(s, e - s);
    let cs = curves(ask(&a, &b));
    let [c] = &cs[..] else { panic!("{cs:?}") };
    for x in along(c) {
        let off = [off_level(x, p, q), off_level(x, s, e)];
        assert!(off.iter().all(|&o| o <= 1e-5), "{x:?} {off:?}");
    }
    let ends = [c.curve.point(c.span.min()), c.curve.point(c.span.max())];
    assert!(
        ends.iter().any(|e| e.distance(x0) <= 1e-9),
        "{ends:?} {x0:?}"
    );
    // It ends where the bottom edge's wall does, a turn's 0.9 short of the first's end.
    assert!(
        ends.iter()
            .any(|e| (e.z - (0.2 + LAMBDA * (TURN - theta))).abs() <= 1e-5),
        "{ends:?}"
    );
}

#[test]
fn parallel_edges_at_one_height_do_not_meet() {
    // The top face's two radial edges x = -8 and x = 8.
    let a = wall(Point3::new(-8.0, -4.5, 0.2), Vec3::new(0.0, -7.5, 0.0));
    let b = wall(Point3::new(8.0, -12.0, 0.2), Vec3::new(0.0, 7.5, 0.0));
    assert!(matches!(ask(&a, &b), Closed::Solved(Intersection::Empty)));
}

#[test]
fn a_top_edge_meets_an_upright_edge_s_wall_at_the_corner_and_a_turn_on() {
    // The top outer edge against the upright edge at (8, -12) from z = 0.2 down 0.9: both of
    // the top edge's ends are at that edge's radius. The corner (8, -12) is on it over the
    // whole turn; the far end (-8, -12) meets it where the band, turned 360 - 67.38 degrees
    // on, holds its height.
    let (p, q) = (Point3::new(-8.0, -12.0, 0.2), Point3::new(8.0, -12.0, 0.2));
    let a = wall(p, q - p);
    let b = wall(q, Vec3::new(0.0, 0.0, -0.9));
    let cs = curves(ask(&a, &b));
    assert_eq!(cs.len(), 2, "{cs:?}");
    for c in &cs {
        assert_eq!(c.contact, Contact::Transversal);
        for x in along(c) {
            let off = [off_level(x, p, q), off_upright(x, q, 0.9)];
            assert!(off.iter().all(|&o| o <= 1e-5), "{x:?} {off:?}");
        }
    }
    let starts: Vec<Point3> = cs
        .iter()
        .flat_map(|c| [c.curve.point(c.span.min()), c.curve.point(c.span.max())])
        .collect();
    assert!(starts.iter().any(|e| e.distance(p) <= 1e-9), "{starts:?}");
    assert!(starts.iter().any(|e| e.distance(q) <= 1e-9), "{starts:?}");
    // Either order: the same curves, run the other way.
    let other = curves(ask(&b, &a));
    assert_eq!(other.len(), 2);
}

#[test]
fn an_upright_edge_off_the_top_edge_s_radius_is_apart() {
    // The upright edge at (8, -4.5) (radius 9.18) against the top outer edge, which stays
    // farther than 12 from the axis.
    let a = wall(Point3::new(-8.0, -12.0, 0.2), Vec3::new(16.0, 0.0, 0.0));
    let b = wall(Point3::new(8.0, -4.5, 0.2), Vec3::new(0.0, 0.0, -0.9));
    assert!(matches!(ask(&a, &b), Closed::Solved(Intersection::Empty)));
}

/// Each curve's given pcurves lift onto their walls within their stated gaps of the curve
/// (sweep-solid7: the fitter reads them in place of a foot per sample, whose warm foot on the
/// second wall's net sat past its acceptance): the corner's path, the crossing of a top edge
/// and a bottom edge a turn's 0.9 on, and a top edge against an upright edge, in either order.
/// The second wall's gap holds both nets' bounds, the first's its own.
#[test]
fn the_corner_curves_carry_exact_pcurves_on_both_walls() {
    let top = (Point3::new(-8.0, -12.0, 0.2), Point3::new(8.0, -12.0, 0.2));
    let pairs = [
        (top, (top.1, Point3::new(8.0, -4.5, 0.2))),
        (
            top,
            (Point3::new(8.0, -12.0, -0.7), Point3::new(8.0, -4.5, -0.7)),
        ),
        (top, (top.1, top.1 + Vec3::new(0.0, 0.0, -0.9))),
    ];
    for ((p, q), (r, s)) in pairs {
        let (a, b) = (wall(p, q - p), wall(r, s - r));
        for (x, y) in [(&a, &b), (&b, &a)] {
            let cs = curves(ask(x, y));
            assert!(!cs.is_empty());
            for c in &cs {
                for (k, surface) in [x, y].into_iter().enumerate() {
                    let given = c.pcurves[k].as_ref().expect("given");
                    let gap = given.gap.mm();
                    assert!(gap > 0.0 && gap <= 2e-5, "{gap}");
                    for i in 0..=64 {
                        let t = c.span.min() + c.span.length() * f64::from(i) / 64.0;
                        let uv = given.curve.point(t, scx_nurbs::Approach::Above).unwrap();
                        let on = surface.point(scx_num::vector2d::Point2::new(uv[0], uv[1]));
                        let miss = on.distance(c.curve.point(t));
                        assert!(miss <= gap, "pair {k} t {t}: {miss} over {gap}");
                    }
                }
            }
        }
    }
}
