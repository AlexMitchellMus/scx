// Written for solidcorex. Apache-2.0.
//! `intersect_curve` and `curve_on_surface` for a screw's path of a point against a wall of
//! the same screw of a line square to or along its axis (BB2: the fine thread's corner paths
//! against the next prism's walls): overlaps in closed form, not undecided on the net.
//!
//! Truth, independent of the intersector: the screw is rigid, so the path of a point at a
//! generator's end lies on that generator's wall over the turns both reach, and a path at a
//! radius the wall never reaches (an upright generator's) misses it; each overlap's points are
//! checked against the definition's helix of the generator's end, at the angle the point's plan
//! gives (the net's rotation is exact, its lift within the approximation).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{atan2, sin_cos};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{
    CurveSurfaceHit, OnSurface, Procedural, Screw, Surface, Sweep, curve_on_surface,
    intersect_curve, reads_exactly_along,
};

const TURN: f64 = 6.0 * PI;

fn res() -> Resolution {
    Resolution::new(Length::from_mm(1e-5)).unwrap()
}

fn screw() -> Screw {
    Screw::new(
        Point3::ORIGIN,
        Vec3::Z,
        1.0,
        Extent1d::new(0.0, TURN).unwrap(),
        None,
        res(),
    )
    .unwrap()
}

/// The pitch-1 screw sweep about `z` over three turns of `o + t d`, `t` in `[0, 1]`.
fn wall(o: Point3, d: Vec3) -> Surface {
    let sweep = Sweep::new(
        &Curve::Line(Line::new(o, d).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
        screw(),
    )
    .unwrap();
    Surface::Procedural(Arc::new(Procedural::new(sweep).unwrap()))
}

fn path(p: Point3, back: bool) -> Curve {
    let n = screw().path(p).unwrap();
    Curve::Nurbs(Arc::new(if back { n.reversed() } else { n }))
}

fn hits(c: &Curve, s: &Surface, se: &Extent2d) -> Vec<CurveSurfaceHit> {
    let Curve::Nurbs(n) = c else { panic!() };
    let ce = n.domain();
    assert!(reads_exactly_along(c, &ce, s));
    intersect_curve(
        c,
        &ce,
        s,
        se,
        res(),
        &mut Budget::new(1 << 20),
        &Stop::new(),
    )
    .unwrap()
}

/// The fine thread's top face's radial edge `x = -8` (from `y = -4.5` to `-12`, at `z = 0.2`):
/// the path of its outer end lies on its wall all the way, and on a piece of the wall trimmed
/// to the last part of its turn, over that part, either way the curve runs; it lies on the
/// definition there.
#[test]
fn the_path_of_a_generator_s_end_lies_on_its_wall() {
    let (o, d) = (Point3::new(-8.0, -4.5, 0.2), Vec3::new(0.0, -7.5, 0.0));
    let s = wall(o, d);
    for back in [false, true] {
        let c = path(o + d, back);
        let whole = Extent2d::from_bounds(0.0, 0.0, TURN, 1.0).unwrap();
        let got = hits(&c, &s, &whole);
        let [CurveSurfaceHit::Overlap { t }] = got[..] else {
            panic!("{got:?}")
        };
        assert!((t.length() - TURN).abs() <= 1e-9, "{t:?}");
        let lo = 13.742368686691488;
        let part = Extent2d::from_bounds(lo, 0.0, TURN, 1.0).unwrap();
        let got = hits(&c, &s, &part);
        let [CurveSurfaceHit::Overlap { t }] = got[..] else {
            panic!("{got:?}")
        };
        let (a, b) = if back {
            (-t.max(), -t.min())
        } else {
            (t.min(), t.max())
        };
        assert!((a - lo).abs() <= 1e-9 && (b - TURN).abs() <= 1e-9, "{t:?}");
        for i in 0..=32 {
            let x = t.min() + t.length() * f64::from(i) / 32.0;
            let q = c.point(x);
            // The definition's helix of the generator's end at the angle the plan gives (the
            // rotation is exact; the height picks the turn): the wall holds it.
            let e = o + d;
            let rough = (q.z - 0.2) * TAU;
            let plan = atan2(q.y, q.x) - atan2(e.y, e.x);
            let theta = plan + TAU * ((rough - plan) / TAU).round();
            let (sin, cos) = sin_cos(theta);
            let on = Point3::new(
                e.x * cos - e.y * sin,
                e.x * sin + e.y * cos,
                e.z + theta / TAU,
            );
            assert!(on.distance(q) <= 1e-5, "{x}: {}", on.distance(q));
        }
        let Curve::Nurbs(n) = &c else { panic!() };
        let proved = curve_on_surface(
            &c,
            &n.domain(),
            &s,
            &part,
            res(),
            &mut Budget::new(1 << 20),
            &Stop::new(),
        )
        .unwrap();
        assert!(
            matches!(proved, OnSurface::Proved(ref v) if v.len() == 1),
            "{proved:?}"
        );
    }
}

/// A point raised or moved off a level generator's line by much more than the tolerance has a
/// path apart from its wall; a point a little off it, within the plan's drift over the turns
/// the tolerance allows, is undecided, never a lost overlap.
#[test]
fn a_path_off_a_level_wall_misses_it() {
    let (o, d) = (Point3::new(-8.0, -4.5, 0.2), Vec3::new(0.0, -7.5, 0.0));
    let s = wall(o, d);
    let whole = Extent2d::from_bounds(0.0, 0.0, TURN, 1.0).unwrap();
    // Beside the generator at its height: the plan misses the line by 0.5.
    let c = path(Point3::new(-7.5, -8.0, 0.2), false);
    assert!(hits(&c, &s, &whole).is_empty());
}

/// An upright generator (the fine thread's corner `(8, -12)` from `z = 0.2` down `0.9`): the
/// path of its top lies on its wall over the whole turn, and the path of a point at another
/// radius misses it.
#[test]
fn an_upright_wall_holds_its_top_s_path_and_misses_another_radius() {
    let (o, d) = (Point3::new(8.0, -12.0, 0.2), Vec3::new(0.0, 0.0, -0.9));
    let s = wall(o, d);
    let whole = Extent2d::from_bounds(0.0, 0.0, TURN, 1.0).unwrap();
    let got = hits(&path(o, false), &s, &whole);
    let [CurveSurfaceHit::Overlap { t }] = got[..] else {
        panic!("{got:?}")
    };
    assert!((t.length() - TURN).abs() <= 1e-9, "{t:?}");
    assert!(hits(&path(Point3::new(8.0, -4.5, 0.2), false), &s, &whole).is_empty());
}
