// Written for solidcorex. Apache-2.0.
//! Row PF2010 (SolidCraft): an r2 round along the rim of a U slot whose wall runs out through
//! a block's rounded corner.
//!
//! The block is `[-50, 50] x [-50, 50] x [0, 20]` with every edge rounded 10. As the block is
//! 20 tall, the top and bottom rounds of each side meet at `z = 10` and each vertical corner
//! keeps only its corner patches, all on the sphere of radius 10 about `(+-40, +-40, 10)`. A
//! square `[-40, 40]^2` is cut through it and the side `x > 40` between `y = +-40` cut away,
//! which leaves a U open towards `+x`; its two inner vertical corners at `x = -40` are rounded
//! 22. Each slot wall `y = +-40` passes through the centre of the corner sphere beyond it, so
//! past `x = 40` the wall's rim is a half circle on that sphere, and the rim runs on tangent
//! into the top and bottom planes.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let frame = Frame::new(Point3::new(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
    let size = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]].map(mm);
    made::block(&frame, size, &Document::default())
        .unwrap()
        .body
}

fn rounded(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Brep, scx_blend::InsertError> {
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|d| d.done.body)
}

/// The edge whose curve passes nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let far = |s: &EdgeShape| match s {
        EdgeShape::Curve { curve, interval } => (0..=256)
            .map(|i| (curve.point(interval.evaluate(f64::from(i) / 256.0)) - at).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| far(a.shape()).total_cmp(&far(b.shape())))
        .unwrap()
        .id()
}

/// The U part before the r2 round: the slot `x > -40, |y| < 40` cut, then its inner corners.
fn part() -> Result<Brep, scx_blend::InsertError> {
    let b = block([-50.0, -50.0, 0.0], [50.0, 50.0, 20.0]);
    let all: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let b = rounded(&b, all, 10.0).unwrap();
    let slot = block([-40.0, -40.0, -5.0], [160.0, 40.0, 25.0]);
    let b = with_cx(|cx| boolean(&b, &slot, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let b = rounded(&b, vec![edge_at(&b, [-40.0, -40.0, 10.0])], 22.0)?;
    rounded(&b, vec![edge_at(&b, [-40.0, 40.0, 10.0])], 22.0)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The r2 round of the rim loop through the corner sphere's edge at `(45, -40, 18.66)`, the
/// loop the edge runs on into within half a degree.
fn rim_round(b: &Brep) -> Result<Brep, scx_blend::InsertError> {
    let e = edge_at(b, [45.0, -40.0, 18.66]);
    let chain = scx_bodyq::tangent_edge_chain(
        b,
        &[e],
        &[],
        0.5f64.to_radians(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(chain.undecided.is_empty(), "{:?}", chain.undecided);
    rounded(b, chain.edges, 2.0)
}

/// The independent oracle: the volume an r2 rolling ball takes off Brett's part (`w = 40`).
///
/// Every edge of the part that is not smooth is on the rim loop, and every curvature radius
/// of its faces is at least 10 (convex) or 22 (concave), so the rounded part is the part's
/// opening by a ball of radius 2: the union of the balls of radius 2 inside it. The part is
/// `K1` (the square `[-40, 40]^2` at `z = 10` grown by 10) less the slot prism over
/// `{dist((x, y), R) < 22}`, `R = [-18, inf) x [-18, 18]`. The balls' centres are the part
/// eroded by 2: the square grown by 8, less the prism over `Q = {dist((x, y), R) < 24}`.
///
/// The part and the opening are symmetric about `z = 10` and every opening column runs
/// through `z = 10`, so the removed length of the column over `p` is twice the solid's top
/// less the opening's top. The opening's top is that of the square grown by 10 (the solid's
/// own) when the centre under the solid's top point, `p - 2 n`, is outside `Q`. Otherwise the
/// best centre lies on `Q`'s boundary (the height reached is concave over the centres' disc
/// and the unconstrained best is inside `Q`): a one-parameter search along that boundary
/// (sampled, then golden section; infeasible points are scored by how far they are off so
/// the search climbs into the feasible arc). The columns are summed by the midpoint rule on
/// an `h` grid over `x in [-50, 50], y in [-50, 0]`, doubled for `y > 0`.
fn opening_removed(h: f64) -> f64 {
    let n = (50.0 / h).round() as u32;
    let mut total = 0.0;
    for i in 0..2 * n {
        let x = -50.0 + (f64::from(i) + 0.5) * h;
        for j in 0..n {
            total += opening_column(x, -50.0 + (f64::from(j) + 0.5) * h);
        }
    }
    2.0 * total * h * h
}

/// The 2D distance from `(x, y)` to the square `[-40, 40]^2`.
fn off_square(x: f64, y: f64) -> f64 {
    fmath::hypot((x.abs() - 40.0).max(0.0), (y.abs() - 40.0).max(0.0))
}

/// The nearest point of `R = [-18, inf) x [-18, 18]` to `(x, y)`.
fn onto_r(x: f64, y: f64) -> (f64, f64) {
    (x.max(-18.0), y.clamp(-18.0, 18.0))
}

fn off_r(x: f64, y: f64) -> f64 {
    let (a, b) = onto_r(x, y);
    fmath::hypot(x - a, y - b)
}

/// `Q`'s boundary by arc length `t` from `(200, -42)`: the line `y = -42`, the quarter circle
/// of radius 24 about `(-18, -18)`, the line `x = -42`, the quarter about `(-18, 18)`, the
/// line `y = 42`.
fn q_rim(t: f64) -> (f64, f64) {
    use std::f64::consts::{FRAC_PI_2, PI};
    let arc = 12.0 * PI;
    let (t1, t2, t3, t4) = (218.0, 218.0 + arc, 254.0 + arc, 254.0 + 2.0 * arc);
    if t <= t1 {
        (200.0 - t, -42.0)
    } else if t <= t2 {
        let a = -FRAC_PI_2 - (t - t1) / 24.0;
        (-18.0 + 24.0 * fmath::cos(a), -18.0 + 24.0 * fmath::sin(a))
    } else if t <= t3 {
        (-42.0, -18.0 + (t - t2))
    } else if t <= t4 {
        let a = PI - (t - t3) / 24.0;
        (-18.0 + 24.0 * fmath::cos(a), 18.0 + 24.0 * fmath::sin(a))
    } else {
        (-18.0 + (t - t4), 42.0)
    }
}

/// The arc length on `Q`'s boundary of the point nearest `(x, y)` (outside `R`).
fn q_rim_at(x: f64, y: f64) -> f64 {
    use std::f64::consts::{FRAC_PI_2, PI};
    let arc = 12.0 * PI;
    let (a, b) = onto_r(x, y);
    if a > -18.0 && b <= -18.0 {
        200.0 - x
    } else if b <= -18.0 {
        let ang = fmath::atan2(y + 18.0, x + 18.0);
        let ang = if ang > 0.0 { ang - 2.0 * PI } else { ang };
        218.0 + (-FRAC_PI_2 - ang) * 24.0
    } else if b < 18.0 {
        218.0 + arc + (y + 18.0)
    } else if a > -18.0 {
        254.0 + 2.0 * arc + (x + 18.0)
    } else {
        254.0 + arc + (PI - fmath::atan2(y - 18.0, x + 18.0)) * 24.0
    }
}

/// The removed length of the column over `(x, y)`, both halves.
fn opening_column(x: f64, y: f64) -> f64 {
    let ds = off_square(x, y);
    if ds > 10.0 || off_r(x, y) < 22.0 {
        return 0.0;
    }
    let top = (100.0 - ds * ds).sqrt();
    let (cx, cy) = (
        x - 0.2 * (x - x.clamp(-40.0, 40.0)),
        y - 0.2 * (y - y.clamp(-40.0, 40.0)),
    );
    if off_r(cx, cy) >= 24.0 {
        return 0.0;
    }
    let reach = |t: f64| {
        let (bx, by) = q_rim(t);
        let r2 = (bx - x) * (bx - x) + (by - y) * (by - y);
        let d = off_square(bx, by);
        if r2 > 4.0 || d > 8.0 {
            -100.0 - (r2 - 4.0).max(0.0) - (d - 8.0).max(0.0)
        } else {
            (64.0 - d * d).sqrt() + (4.0 - r2).sqrt()
        }
    };
    let at = q_rim_at(x, y);
    let step = 0.1;
    let (mut best_t, mut best) = (at, f64::NEG_INFINITY);
    for k in -26..=26 {
        let t = at + step * f64::from(k);
        let v = reach(t);
        if v > best {
            (best_t, best) = (t, v);
        }
    }
    let golden = 0.5 * (5f64.sqrt() - 1.0);
    let (mut a, mut b) = (best_t - step, best_t + step);
    let (mut c, mut d) = (b - golden * (b - a), a + golden * (b - a));
    let (mut vc, mut vd) = (reach(c), reach(d));
    for _ in 0..40 {
        if vc > vd {
            (b, d, vd) = (d, c, vc);
            c = b - golden * (b - a);
            vc = reach(c);
        } else {
            (a, c, vc) = (c, d, vd);
            d = a + golden * (b - a);
            vd = reach(d);
        }
    }
    let best = best.max(vc).max(vd);
    if best < 0.0 {
        // no ball of radius 2 inside the part reaches the column
        return 2.0 * top;
    }
    2.0 * (top - best).max(0.0)
}

/// Brett's part: the r2 round of the whole 14-edge rim loop builds a valid solid, and takes
/// off the volume of the independent oracle [`opening_removed`].
///
/// The pin refuses it (fillet executive, corner error 1001; docs/12
/// `u-rim-roll-on-across-a-seam`). The part's own volume is closed form: the square grown by
/// 10 (`128000 + 16000 pi + 4000 pi / 3`) less the slot (`20 (6400 - 2 * 22^2 (1 - pi / 4))`
/// within the square, half discs `80 * 50 pi` past it) is `19360 + 25480 pi / 3`.
///
/// The oracle's midpoint sums converge as about `h^1.5` (`h` 0.04, 0.02, 0.01, 0.005:
/// 587.4645, 587.8421, 587.9173, 587.9434); the extrapolation from `h` 0.02 and 0.01 is
/// 587.9585 and from 0.01 and 0.005 587.9577, so 0.01 bounds its error with room. Its column
/// sum at `x = 0` is the straight rims' closed-form section `2 (50 asin(1/4) - sqrt 60 - 2
/// acos(-1/4))`. scx takes off 587.9631.
#[test]
fn brett_s_u_rim_round_takes_off_the_rolling_ball_s_volume() {
    use std::f64::consts::PI;
    let b = part().unwrap();
    let before = vol(&b);
    let exact = 19360.0 + 25480.0 * PI / 3.0;
    assert!(
        (before - exact).abs() <= 1e-6 * exact,
        "{before} vs {exact}"
    );

    let section: f64 = (0..1000)
        .map(|j| opening_column(0.0, -50.0 + (f64::from(j) + 0.5) * 0.01) * 0.01)
        .sum();
    let closed = 2.0 * (50.0 * fmath::asin(0.25) - 60f64.sqrt() - 2.0 * fmath::acos(-0.25));
    assert!((section - closed).abs() <= 1e-3, "{section} vs {closed}");
    let (coarse, fine) = (opening_removed(0.02), opening_removed(0.01));
    let truth = fine + (fine - coarse) / (fmath::powf(2.0, 1.5) - 1.0);

    let out = rim_round(&b).unwrap();
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{:?}", report.list);
    assert_eq!(report.class, scx_check::Class::Solid);
    let removed = before - vol(&out);
    assert!(
        (removed - truth).abs() <= 0.01,
        "removed {removed} vs the oracle's {truth}"
    );
}
