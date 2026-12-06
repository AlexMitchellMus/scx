// Written for solidcorex. Apache-2.0.
//! The 2-D answers that moved when `Vec2::length`, `Point2::distance` and
//! `Vec2::normalized` took `fmath::hypot` (PF1607, research 95 D1) held to the truth, not
//! the pin: they follow the truth, not the pin's bits (reason: D1).
//!
//! The pin unitizes and measures with `sqrt(x*x + y*y)` (three roundings); scx measures with
//! the correctly rounded `hypot` (one rounding) and rounds each component of a unit vector
//! correctly (`Vec2::normalized`, one rounding). The recorded tests (`t_curve` `curve_circle2_*`,
//! `curve_ellipse2_*`, `t_open_conic` `curve_parabola2_jet`, `curve_hyperbola2_jet`, `t_math`
//! `centroid_and_mean_radius`) keep the pin's answers in full where scx's moved and judge them
//! within the tolerance; this test carries the correctness claim. Over each test's own input
//! pool it computes:
//! - scx's answer;
//! - the pin's way: the same evaluation from the axis unitized by `sqrt(x*x + y*y)` (the
//!   frame scx built before PF1607, on which scx matched the pin bit for bit), or the mean
//!   distance by that root;
//! - the truth in double-double (`scx_testkit::dd`, about `2^-100` relative): the exact unit
//!   axis `xh / |xh|`, the true `cos`, `sin`, `cosh`, `sinh` of the parameter, exact sums.
//!
//! Errors are in ulps of the scale of each coordinate's terms (`|o| + |cx x| + |cy y|`, so a
//! coordinate that cancels to zero is judged against the size of what cancelled). scx must
//! be within [`BOUND`] ulps ([`BOUND_HYP`] for the hyperbola, whose `cosh` and `sinh` are
//! within an ulp or two); the unit axis and `v2_unitize`'s units within half an ulp
//! ([`HALF_ULP`]). Each test counts the inputs where scx is nearer the truth than the pin's
//! way, as near, and farther (an input's error is its largest over the coordinates). No unit
//! vector (the axes, `v2_unitize`) and no mean radius may be farther. An evaluated point or
//! derivative may: it rounds again after its axis (the cosine, the products, the sums), and
//! those roundings, not the axis's half ulp, decide which of two near answers lands nearer;
//! it is held to the bound, and its counts are printed. Inputs where the pin's way cannot be
//! rebuilt (`Frame2` would round the pin's axis again) are counted as skipped.

use crate::harness::shard_cases;
use crate::t_curve::{Angle, ConicIn, GoodConic, frame2, sense};
use crate::t_open_conic::OpenT;
use scx_curve::{Circle2, Ellipse2, Hyperbola2, Parabola2};
use scx_num::frame::Frame2;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_nurbs::Approach;
use scx_testkit::dd::{self, Dd};

/// scx's bound, in ulps of a coordinate's term scale, for the circle, ellipse and parabola.
pub const BOUND: f64 = 4.0;
/// The unit vector's bound: half an ulp (correctly rounded), plus the reference's own
/// error (`2^-100` relative, far below `1e-9` ulp).
const HALF_ULP: f64 = 0.5 + 1e-9;
/// The hyperbola's bound (`fmath::cosh` / `sinh` are within an ulp or two of the truth).
const BOUND_HYP: f64 = 8.0;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Circle,
    Ellipse,
    Parabola,
    Hyperbola,
}

/// The pin's unit vector (`Unitize`): `sqrt(x*x + y*y)`, unchanged within `1e-24` of 1.
fn pin_unit(v: Vec2) -> Vec2 {
    let sq = v.x * v.x + v.y * v.y;
    if (sq - 1.0).abs() > scx_num::math::EFF_ZERO_SQ {
        let len = sq.sqrt();
        Vec2::new(v.x / len, v.y / len)
    } else {
        v
    }
}

/// The exact unit of `v` in double-double.
fn true_unit(v: Vec2) -> [Dd; 2] {
    let h = (Dd::prod(v.x, v.x) + Dd::prod(v.y, v.y)).sqrt();
    [Dd::new(v.x) / h, Dd::new(v.y) / h]
}

/// `|g - w|` in ulps of `scale` (floored at the smallest normal).
fn ulps(g: f64, w: Dd, scale: f64) -> f64 {
    let d = (Dd::new(g) - w).abs().to_f64();
    d / (scale.max(f64::MIN_POSITIVE) * f64::EPSILON)
}

/// The point and three derivatives of `kind` on `frame` with sizes `a`, `b` at `t`.
fn scx_jet(kind: Kind, frame: Frame2, c: &GoodConic, t: f64) -> Option<Vec<[f64; 2]>> {
    let (a, b, s) = (Length::from_mm(c.0.a), Length::from_mm(c.0.b), sense(&c.0));
    let j = match kind {
        Kind::Circle => Circle2::new(frame, a, s).ok()?.jet::<3>(t, Approach::Below),
        Kind::Ellipse => Ellipse2::new(frame, a, b, s)
            .ok()?
            .jet::<3>(t, Approach::Below),
        Kind::Parabola => Parabola2::new(frame, a, s)
            .ok()?
            .jet::<3>(t, Approach::Below),
        Kind::Hyperbola => Hyperbola2::new(frame, a, b, s)
            .ok()?
            .jet::<3>(t, Approach::Below),
    };
    let mut v = vec![j.point.to_array()];
    v.extend(j.d.iter().map(|d| d.to_array()));
    Some(v)
}

/// The true point and derivatives, each coordinate with its term scale.
fn truth_jet(kind: Kind, c: &GoodConic, t: f64) -> Vec<[(Dd, f64); 2]> {
    let x = Vec2::new(c.0.xh[0], c.0.xh[1]);
    let u = true_unit(x);
    let sg = sense(&c.0).sign();
    // y: the quarter turn of x, times the sense's sign.
    let v = [-u[1] * sg, u[0] * sg];
    let o = [c.0.o[0], c.0.o[1]];
    let (a, b) = (c.0.a, if kind == Kind::Circle { c.0.a } else { c.0.b });
    let td = Dd::new(t);
    // Each row: the coefficients of u and v.
    let rows: Vec<(Dd, Dd)> = match kind {
        Kind::Circle | Kind::Ellipse => {
            let (sn, cs) = dd::sin_cos(td);
            let (ac, bs, as_, bc) = (cs * a, sn * b, sn * a, cs * b);
            vec![(ac, bs), (-as_, bc), (-ac, -bs), (as_, -bc)]
        }
        Kind::Hyperbola => {
            let (sh, ch) = dd::sinh_cosh(td);
            let (ac, bs, as_, bc) = (ch * a, sh * b, sh * a, ch * b);
            vec![(ac, bs), (as_, bc), (ac, bs), (as_, bc)]
        }
        Kind::Parabola => {
            let f2t = Dd::prod(2.0 * a, t);
            vec![
                (Dd::prod(a, t) * t, f2t),
                (f2t, Dd::new(2.0 * a)),
                (Dd::new(2.0 * a), Dd::new(0.0)),
                (Dd::new(0.0), Dd::new(0.0)),
            ]
        }
    };
    rows.iter()
        .enumerate()
        .map(|(k, &(cu, cv))| {
            core::array::from_fn(|i| {
                let base = if k == 0 { o[i] } else { 0.0 };
                let w = Dd::new(base) + cu * u[i] + cv * v[i];
                let scale = base.abs() + (cu * u[i]).abs().to_f64() + (cv * v[i]).abs().to_f64();
                (w, scale)
            })
        })
        .collect()
}

/// The largest error over the coordinates of `got` (the first `n` rows).
fn worst(got: &[[f64; 2]], want: &[[(Dd, f64); 2]], n: usize) -> f64 {
    let mut e: f64 = 0.0;
    for (g, w) in got.iter().zip(want).take(n) {
        for i in 0..2 {
            e = e.max(ulps(g[i], w[i].0, w[i].1));
        }
    }
    e
}

#[derive(Debug)]
struct Tally {
    nearer: usize,
    same: usize,
    farther: Vec<String>,
    over: Vec<String>,
    /// Whether no input may be farther from the truth than the pin's way (the unit vectors;
    /// an evaluated point rounds again after its axis, so it is held to the bound only).
    never_farther: bool,
    /// Inputs whose pin-way axis scx's frame unitizes again (so the pin's way can't be
    /// rebuilt through `Frame2`), or that do not build.
    skipped: usize,
}

impl Tally {
    fn new(never_farther: bool) -> Self {
        Self {
            nearer: 0,
            same: 0,
            farther: Vec::new(),
            over: Vec::new(),
            never_farther,
            skipped: 0,
        }
    }

    fn add(&mut self, what: String, scx: f64, pin: f64, bound: f64) {
        if scx > bound {
            self.over
                .push(format!("{what}: scx {scx} ulps (bound {bound})"));
        }
        if scx < pin {
            self.nearer += 1;
        } else if scx > pin {
            self.farther
                .push(format!("{what}: scx {scx} ulps, pin's way {pin}"));
        } else {
            self.same += 1;
        }
    }

    fn check(&self, name: &str) {
        println!(
            "hypot truth {name}: {} nearer the truth than the pin's way, {} as near, {} farther, {} skipped",
            self.nearer,
            self.same,
            self.farther.len(),
            self.skipped
        );
        assert!(
            self.over.is_empty(),
            "{name}: over the bound:\n{}",
            self.over.join("\n")
        );
        assert!(
            !self.never_farther || self.farther.is_empty(),
            "{name}: farther from the truth than the pin's way:\n{}",
            self.farther.join("\n")
        );
        assert!(self.nearer > 0, "{name}: no input moved; drop the test");
    }
}

/// `kind`'s point (`rows` 1) or jet (`rows` 4) over the recorded test `seed`'s pool.
fn conic_truth<T: crate::harness::Gen + Clone + core::fmt::Debug>(
    seed: &str,
    kind: Kind,
    rows: usize,
    param: fn(&T) -> f64,
) {
    let cases: Vec<(GoodConic, T)> = shard_cases(seed, (0, 1));
    let bound = if kind == Kind::Hyperbola {
        BOUND_HYP
    } else {
        BOUND
    };
    let mut tally = Tally::new(false);
    let mut axes = Tally::new(true);
    for (c, p) in &cases {
        let t = param(p);
        let Some(f) = frame2(&c.0) else {
            tally.skipped += 1;
            continue;
        };
        if !t.is_finite() {
            tally.skipped += 1;
            continue;
        }
        let x = Vec2::new(c.0.xh[0], c.0.xh[1]);
        let pu = pin_unit(x);
        let o = Point2::new(c.0.o[0], c.0.o[1]);
        let pin_frame = Frame2::new(o, pu).filter(|g| g.x().as_vec() == pu);
        let tu = true_unit(x);
        let ax = |w: Vec2| ulps(w.x, tu[0], 1.0).max(ulps(w.y, tu[1], 1.0));
        axes.add(format!("{c:?}"), ax(f.x().as_vec()), ax(pu), HALF_ULP);
        let (Some(pf), Some(got)) = (pin_frame, scx_jet(kind, f, c, t)) else {
            tally.skipped += 1;
            continue;
        };
        let Some(pin) = scx_jet(kind, pf, c, t) else {
            tally.skipped += 1;
            continue;
        };
        if got.iter().flatten().any(|v| !v.is_finite()) {
            tally.skipped += 1;
            continue;
        }
        let want = truth_jet(kind, c, t);
        tally.add(
            format!("{c:?} t {t}"),
            worst(&got, &want, rows),
            worst(&pin, &want, rows),
            bound,
        );
    }
    // The axis tally counts inputs, not moved ones only; nearer > 0 holds there too.
    axes.check(&format!("{seed} (unit axis)"));
    tally.check(seed);
}

/// The constructors' unit axis (`t_curve` `curve_circle2_new`, `curve_ellipse2_new`, which
/// record the frame): within half an ulp of the true unit and never farther than the pin's way.
fn new_axis_truth(seed: &str) {
    let cases: Vec<(ConicIn,)> = shard_cases(seed, (0, 1));
    let mut axes = Tally::new(true);
    for (c,) in &cases {
        let Some(f) = frame2(c) else {
            axes.skipped += 1;
            continue;
        };
        let x = Vec2::new(c.xh[0], c.xh[1]);
        let pu = pin_unit(x);
        let tu = true_unit(x);
        let ax = |w: Vec2| ulps(w.x, tu[0], 1.0).max(ulps(w.y, tu[1], 1.0));
        axes.add(format!("{c:?}"), ax(f.x().as_vec()), ax(pu), HALF_ULP);
    }
    axes.check(&format!("{seed} (unit axis)"));
}

#[test]
fn circle2_new() {
    new_axis_truth("diff::t_curve::curve_circle2_new");
}

#[test]
fn ellipse2_new() {
    new_axis_truth("diff::t_curve::curve_ellipse2_new");
}

#[test]
fn circle2_point() {
    conic_truth::<Angle>("diff::t_curve::curve_circle2_point", Kind::Circle, 1, |a| {
        a.0
    });
}

#[test]
fn circle2_jet() {
    conic_truth::<Angle>("diff::t_curve::curve_circle2_jet", Kind::Circle, 4, |a| a.0);
}

#[test]
fn ellipse2_point() {
    conic_truth::<Angle>(
        "diff::t_curve::curve_ellipse2_point",
        Kind::Ellipse,
        1,
        |a| a.0,
    );
}

#[test]
fn ellipse2_jet() {
    conic_truth::<Angle>("diff::t_curve::curve_ellipse2_jet", Kind::Ellipse, 4, |a| {
        a.0
    });
}

#[test]
fn parabola2_jet() {
    conic_truth::<OpenT>(
        "diff::t_open_conic::curve_parabola2_jet",
        Kind::Parabola,
        4,
        |t| t.0,
    );
}

#[test]
fn hyperbola2_jet() {
    conic_truth::<OpenT>(
        "diff::t_open_conic::curve_hyperbola2_jet",
        Kind::Hyperbola,
        4,
        |t| t.0,
    );
}

/// The mean distance of `pts` from `c` two ways: the pin's (`sqrt(dx*dx + dy*dy)` summed, not
/// finite where a square overflows) and the truth in double-double (each difference exact,
/// far points scaled by `2^-600` so the squares stay finite: exact, a power of two).
pub fn mean_radius_ways(pts: &[Point2], c: Point2) -> (f64, Dd) {
    let (mut pin_sum, mut truth) = (0.0, Dd::new(0.0));
    let far = pts
        .iter()
        .any(|p| (p.x - c.x).abs().max((p.y - c.y).abs()) > 1e150);
    let k = if far { 600 } else { 0 };
    for p in pts {
        let (dx, dy) = (p.x - c.x, p.y - c.y);
        pin_sum += (dx * dx + dy * dy).sqrt();
        let (ex, ey) = (Dd::diff(p.x, c.x).scale(-k), Dd::diff(p.y, c.y).scale(-k));
        truth = truth + (ex * ex + ey * ey).sqrt().scale(k);
    }
    let n = pts.len() as f64;
    (pin_sum / n, truth / n)
}

/// `t_math::centroid_and_mean_radius`: the mean distance from scx's centroid (the same as
/// the pin's: the same sums), in ulps of the result.
#[test]
fn centroid_and_mean_radius() {
    use crate::harness::List;
    let cases: Vec<(List<[f64; 2]>,)> =
        shard_cases("diff::t_math::centroid_and_mean_radius", (0, 1));
    let mut tally = Tally::new(true);
    for (l,) in &cases {
        let pts: Vec<Point2> = l.0.iter().map(|&p| Point2::new(p[0], p[1])).collect();
        let Ok(s) = scx_num::math::centroid_and_mean_radius(&pts) else {
            tally.skipped += 1;
            continue;
        };
        let (pin, truth) = mean_radius_ways(&pts, s.centroid);
        let e = |g: f64| dd::ulp_err(g, truth, 0);
        tally.add(format!("{l:?}"), e(s.mean_distance), e(pin), BOUND);
    }
    tally.check("diff::t_math::centroid_and_mean_radius");
}

/// `t_vector::v2_unitize`: each component of the unit vector in ulps of 1, where the pin's
/// way (`pin_unit`, the pin's `Unitize` on a vector whose square is finite) is defined; the
/// inputs where the two differ are listed one by one.
#[test]
fn v2_unitize() {
    let cases: Vec<([f64; 2],)> = shard_cases("diff::t_vector::v2_unitize", (0, 1));
    let mut tally = Tally::new(true);
    for (a,) in &cases {
        let v = Vec2::new(a[0], a[1]);
        let sq = v.x * v.x + v.y * v.y;
        // The pin defect's inputs (square not finite) and the vectors with no direction.
        let Some(u) = v.normalized().map(|u| u.as_vec()) else {
            tally.skipped += 1;
            continue;
        };
        if !sq.is_finite() {
            tally.skipped += 1;
            continue;
        }
        let p = pin_unit(v);
        let t = true_unit(v);
        let e = |w: Vec2| ulps(w.x, t[0], 1.0).max(ulps(w.y, t[1], 1.0));
        if u != p {
            println!(
                "hypot truth v2_unitize: {a:?}: scx {u:?} ({} ulps), pin's way {p:?} ({} ulps)",
                e(u),
                e(p)
            );
        }
        tally.add(format!("{a:?}"), e(u), e(p), HALF_ULP);
    }
    tally.check("diff::t_vector::v2_unitize");
}
