// Written for solidcorex. Apache-2.0.
//! The pin defects of the 2D arc helpers (`unit_2d` to `arc_third_point_2d` in `math.rs`;
//! `three_point_circle_2d` is in `pin_defects`).
//!
//! The pin decides each of them with a length or area floor (`1e-9`, `1e-12`) or a
//! tolerance on a rounded value, and computes in plain `f64`. scx decides with exact
//! predicates (a float filter's sign where its bound decides it, otherwise `orient2d` and
//! exact signs of expansions) and returns each result with a certified bound (the filter's,
//! at most `2^-42` relative, or once rounded from expansions). Every
//! defect here applies where the two disagree past `Tol::DEFAULT` (`Applies::Disagreeing`)
//! and holds scx to the true answer, computed in exact rationals ([`scx_testkit::Rat`];
//! square roots to `2^-120` relative): the same answer within `Tol::DEFAULT` (or, where scx
//! certifies a wider rounding, within that), or a refusal exactly where no answer exists.
//!
//! Of the inputs each defect covers, the ones labelled better (an exact decision settles a
//! case the pin's floor or tolerance got wrong; every one is listed in
//! `docs/research/79-data/sk2-better.tsv`): `unit_2d` 16, `unit_between_2d` 103,
//! `left_normal_between_2d` 78 (a length up to `1e-9`); `tangent_arc_centre_2d` 33 (`|w|` up
//! to `1e-9`) and 82 (`|k|` up to `1e-9 |w|`); `bisector_centre_2d` 71 (the chord floor);
//! `is_square_to_radius_2d` 5 (the radius floor); `circumcentre_2d` 113 (the area floor);
//! `arc_third_point_2d` 754 (a sweep up to `1e-9`), 21 (the chord floor) and 16 (the cursor's
//! side). The rest are not labelled better: a step of the pin's overflowing (range), its
//! plain-`f64` value off past the tolerance (conditioning, where scx is within its certified
//! bound), and the two contract changes (an input not finite, a zero `dir`).

use crate::harness::{Applies, PinDefect, Tol};
use scx_testkit::Rat;

type P = [f64; 2];

/// The direction both sides are handed for a `dir` argument: scx's `unit_2d` (the pin's
/// helpers take a unit direction), and the input as given where it has none (zero or not
/// finite), so both sides meet those too.
pub fn unit_dir(d: P) -> P {
    scx_num::math::unit_2d(d).unwrap_or(d)
}

fn finite(ps: &[P]) -> bool {
    ps.iter().flatten().all(|v| v.is_finite())
}

/// `x` exactly (finite `x` only; zero for the rest, which the callers refuse first).
fn q(x: f64) -> Rat {
    Rat::from_f64(x).unwrap_or_default()
}

fn qp(p: P) -> [Rat; 2] {
    p.map(q)
}

fn sub(a: &[Rat; 2], b: &[Rat; 2]) -> [Rat; 2] {
    [&a[0] - &b[0], &a[1] - &b[1]]
}

fn dot(a: &[Rat; 2], b: &[Rat; 2]) -> Rat {
    &(&a[0] * &b[0]) + &(&a[1] * &b[1])
}

/// `a x b`.
fn cross(a: &[Rat; 2], b: &[Rat; 2]) -> Rat {
    &(&a[0] * &b[1]) - &(&a[1] * &b[0])
}

/// `a` turned a quarter turn counter-clockwise.
fn left(a: &[Rat; 2]) -> [Rat; 2] {
    [-&a[1], a[0].clone()]
}

/// `sqrt(x)` to `2^-120` relative (`x >= 0`).
fn sqrt(x: &Rat) -> Rat {
    match x.log2_approx() {
        Some(l) => x.sqrt_floor_at(120 - l / 2).unwrap_or_default(),
        None => Rat::zero(),
    }
}

/// `a / b` (`b` not zero; zero otherwise, which the callers refuse first).
fn div(a: &Rat, b: &Rat) -> Rat {
    a.checked_div(b).unwrap_or_default()
}

/// The point rounded, `None` beyond the doubles.
fn rounded(p: &[Rat; 2]) -> Option<P> {
    let v = [p[0].to_f64(), p[1].to_f64()];
    finite(&[v]).then_some(v)
}

fn agree(a: f64, b: f64) -> bool {
    Tol::DEFAULT.floats_agree(a, b)
}

fn agree_point(a: P, b: P) -> bool {
    agree(a[0], b[0]) && agree(a[1], b[1])
}

/// `Ok` when `got` is `want` within `Tol::DEFAULT` (or both refuse).
fn same<T: std::fmt::Debug>(
    want: Option<T>,
    got: Option<T>,
    agree: impl Fn(&T, &T) -> bool,
) -> Result<(), String> {
    match (&want, &got) {
        (None, None) => Ok(()),
        (Some(w), Some(g)) if agree(w, g) => Ok(()),
        _ => Err(format!("the truth is {want:?}, scx {got:?}")),
    }
}

/// The true direction of `v`, `None` for zero.
fn direction(v: &[Rat; 2]) -> Option<P> {
    let length = sqrt(&dot(v, v));
    if length.is_zero() {
        return None;
    }
    rounded(&[div(&v[0], &length), div(&v[1], &length)])
}

/// `unit_2d(v)`: the pin answers `None` at a length up to `1e-9` (the vector has a
/// direction) and where its `hypot` overflows (from about `1.3e308`; the direction is
/// finite). scx scales by the larger component first and refuses only the zero vector and a
/// component not finite. Better (decided by the exact zero test where the pin's floor
/// refused) on every such input; none the other way.
pub fn unit_2d() -> PinDefect<(P,), Option<P>> {
    PinDefect {
        reason: "the pin refuses directions at its 1e-9 length floor and past hypot's range",
        applies: Applies::Disagreeing,
        check: |&(v,), got| {
            let want = finite(&[v]).then(|| direction(&qp(v))).flatten();
            same(want, *got, |w, g| agree_point(*w, *g))
        },
    }
}

/// The true direction from `from` to `to`, turned a quarter turn when `turn`.
fn direction_between(from: P, to: P, turn: bool) -> Option<P> {
    if !finite(&[from, to]) {
        return None;
    }
    let d = sub(&qp(to), &qp(from));
    direction(&if turn { left(&d) } else { d })
}

/// `unit_between_2d(from, to)`: the pin refuses points within `1e-9` of each other (they
/// have a direction unless equal) and a difference past `hypot`'s range. scx refuses only
/// `from == to` (the difference of distinct doubles is never zero) and halves an
/// overflowing difference. The check: the true direction of the exact difference.
pub fn unit_between_2d() -> PinDefect<(P, P), Option<P>> {
    PinDefect {
        reason: "the pin refuses points within its 1e-9 floor of each other",
        applies: Applies::Disagreeing,
        check: |&(a, b), got| {
            same(direction_between(a, b, false), *got, |w, g| {
                agree_point(*w, *g)
            })
        },
    }
}

/// `left_normal_between_2d(from, to)`: [`unit_between_2d`] turned a quarter turn.
pub fn left_normal_between_2d() -> PinDefect<(P, P), Option<P>> {
    PinDefect {
        reason: "the pin refuses points within its 1e-9 floor of each other",
        applies: Applies::Disagreeing,
        check: |&(a, b), got| {
            same(direction_between(a, b, true), *got, |w, g| {
                agree_point(*w, *g)
            })
        },
    }
}

type Centre = Option<(P, f64)>;

/// `arc_third_point_2d`'s arguments: the ends, the cursor, the radius and the sweep.
type ThirdPointArgs = (P, P, P, Option<f64>, Option<f64>);

/// The true circle through `from` and `other` touching `dir` at `from`: `None` for a zero
/// `dir`, `from == other` or `dir` along the chord exactly (`n . w` zero), or one beyond the
/// doubles.
fn true_tangent_circle(from: P, other: P, dir: P) -> Centre {
    if !finite(&[from, other, dir]) {
        return None;
    }
    let (f, n) = (qp(from), left(&qp(dir)));
    let w = sub(&f, &qp(other));
    let k = dot(&n, &w);
    if (n[0].is_zero() && n[1].is_zero()) || k.is_zero() {
        return None;
    }
    // t = -|w|^2 / (2 k): the centre is from + n t, the radius |n| |t|
    let t = div(&-dot(&w, &w), &k.scale(1));
    let centre = rounded(&[&f[0] + &(&n[0] * &t), &f[1] + &(&n[1] * &t)])?;
    let radius = sqrt(&(&(&t * &t) * &dot(&n, &n))).to_f64();
    radius.is_finite().then_some((centre, radius))
}

/// `tangent_arc_centre_2d(from, other, dir)` (both sides handed [`unit_dir`]): the pin
/// refuses points within `1e-9` and a direction within `1e-9 |w|` of the chord (`|n . w|`,
/// rounded), where a circle exists unless `n . w` is zero exactly; its centre
/// `from + n t` with `t = -|w|^2 / 2 k` from rounded `k` is ill-conditioned as `k` nears
/// zero. scx decides `k == 0` exactly and rounds each result once.
pub fn tangent_arc_centre_2d() -> PinDefect<(P, P, P), Centre> {
    PinDefect {
        reason: "the pin's 1e-9 floors refuse real tangent arcs and its f64 k cancels",
        applies: Applies::Disagreeing,
        check: |&(a, b, d), got| {
            same(true_tangent_circle(a, b, unit_dir(d)), *got, |w, g| {
                agree_point(w.0, g.0) && agree(w.1, g.1)
            })
        },
    }
}

/// `bisector_centre_2d(start, end, p)`: the pin refuses ends within `1e-9` (a bisector
/// exists unless they are equal) and computes along a rounded unit normal. The truth:
/// `m + c' (c' . (p - m)) / |c|^2` for the midpoint `m` and the chord `c` turned, `c'`.
pub fn bisector_centre_2d() -> PinDefect<(P, P, P), Option<P>> {
    PinDefect {
        reason: "the pin refuses chords within its 1e-9 floor",
        applies: Applies::Disagreeing,
        check: |&(s, e, p), got| {
            let want = (finite(&[s, e, p]) && s != e)
                .then(|| {
                    let (s, e) = (qp(s), qp(e));
                    let m = [(&s[0] + &e[0]).scale(-1), (&s[1] + &e[1]).scale(-1)];
                    let c = left(&sub(&e, &s));
                    let along = div(&dot(&c, &sub(&qp(p), &m)), &dot(&c, &c));
                    rounded(&[&m[0] + &(&c[0] * &along), &m[1] + &(&c[1] * &along)])
                })
                .flatten();
            same(want, *got, |w, g| agree_point(*w, *g))
        },
    }
}

/// The true `is_square_to_radius_2d(centre, p, dir)` in the pin's encoding: `None` where
/// scx refuses with no pin counterpart (not finite, a zero `dir`), `Some(false)` for
/// `p == centre` (no radius), else the exact decision `(dir . w)^2 <= 1e-12 |dir|^2 |w|^2`
/// (`1e-6` the double, squared exactly).
pub fn true_square(c: P, p: P, d: P) -> Option<bool> {
    if !finite(&[c, p, d]) || d == [0.0, 0.0] {
        return None;
    }
    if c == p {
        return Some(false);
    }
    let (w, d) = (sub(&qp(p), &qp(c)), qp(d));
    let tol = q(scx_num::math::SQUARE_TOL);
    let dw = dot(&d, &w);
    Some(&dw * &dw <= &(&(&tol * &tol) * &dot(&d, &d)) * &dot(&w, &w))
}

/// `is_square_to_radius_2d(centre, p, dir)` (both sides handed [`unit_dir`]): the pin tests
/// `|dir . radial| <= 1e-6` with the radial direction rounded and refuses (answers `false`)
/// a radius up to `1e-9`; scx decides the same sine exactly, for every radius not zero. Two
/// contract changes, not corrections: for a zero `dir` the pin answers `true` (every dot
/// product is zero) and scx refuses (`NoDirection`), and for points not finite the pin
/// answers `false` and scx refuses (`NotFinite`); the check holds scx to the refusal there.
pub fn is_square_to_radius_2d() -> PinDefect<(P, P, P), Option<bool>> {
    PinDefect {
        reason: "the pin's 1e-9 radius floor and rounded radial misjudge the square test",
        applies: Applies::Disagreeing,
        check: |&(c, p, d), got| same(true_square(c, p, unit_dir(d)), *got, |w, g| w == g),
    }
}

/// `circumcentre_2d(a, b, c)`: the pin refuses twice the area under `1e-12` (a circle
/// exists unless the points are exactly on one line) and computes the centre in plain
/// `f64`, ill-conditioned near a line. scx decides with `orient2d` and rounds the exact
/// centre once. The truth: `c + u` with `2 (a - c) . u = |a - c|^2`, `2 (b - c) . u =
/// |b - c|^2`, solved exactly.
pub fn circumcentre_2d() -> PinDefect<(P, P, P), Option<P>> {
    PinDefect {
        reason: "the pin's 1e-12 area floor refuses real circles and its f64 centre cancels",
        applies: Applies::Disagreeing,
        check: |&(a, b, c), got| same(true_circumcentre(a, b, c), *got, |w, g| agree_point(*w, *g)),
    }
}

fn true_circumcentre(a: P, b: P, c: P) -> Option<P> {
    if !finite(&[a, b, c]) {
        return None;
    }
    let c = qp(c);
    let (a, b) = (sub(&qp(a), &c), sub(&qp(b), &c));
    let det = cross(&a, &b).scale(1);
    if det.is_zero() {
        return None;
    }
    let (a2, b2) = (dot(&a, &a), dot(&b, &b));
    let ux = div(&(&(&a2 * &b[1]) - &(&b2 * &a[1])), &det);
    let uy = div(&(&(&b2 * &a[0]) - &(&a2 * &b[0])), &det);
    rounded(&[&c[0] + &ux, &c[1] + &uy])
}

/// `arc_third_point_2d(s, e, h, radius, sweep)`. With a sweep, the pin refuses sweeps within
/// `1e-9` of `0` and `2 pi` (the arc exists for every sweep in `(0, 2 pi]`'s doubles) and
/// takes the cursor's side from a rounded dot product (wrong for a cursor a hair off the
/// chord's line); scx takes the side from `orient2d`. With a radius, the pin accepts
/// `2 r >= |c| - 1e-9` and clamps `r^2 - |c|^2 / 4` at zero (a radius a hair under half the
/// chord answers as if it were half), and its `k - r` cancels; scx refuses exactly when
/// `4 r^2 < |c|^2` and computes the small offset as `(|c|^2 / 4) / (r + k)`.
///
/// The truth: with a sweep, `m + side c' tan(sweep / 4) / 2` from the correctly rounded
/// `tan` ([`scx_testkit::mp::tan`]) and the exact side; with a radius, the four middles
/// `m + n d` (`n` the unit normal, `d` in `k + r`, `k - r`, `r - k`, `-k - r`), the nearest
/// to `h` (scx may take any within a relative `1e-9` of the nearest), each coordinate
/// within `Tol::DEFAULT` or within `2^-50 (|m| + |d|)` (scx's certified bound: its offset is
/// rounded before it is added to the midpoint).
pub fn arc_third_point_2d() -> PinDefect<ThirdPointArgs, Option<P>> {
    PinDefect {
        reason: "the pin's 1e-9 sweep, side and radius tolerances pick wrong or no arcs",
        applies: Applies::Disagreeing,
        check: |&(s, e, h, r, sw), got| check_third_point(s, e, h, r, sw, *got),
    }
}

/// [`arc_third_point_2d`]'s check.
fn check_third_point(
    s: P,
    e: P,
    h: P,
    radius: Option<f64>,
    sweep: Option<f64>,
    got: Option<P>,
) -> Result<(), String> {
    let refused = |got: Option<P>| match got {
        None => Ok(()),
        Some(g) => Err(format!("no such arc, scx {g:?}")),
    };
    if !finite(&[s, e, h]) || s == e {
        return refused(got);
    }
    let (sq, eq) = (qp(s), qp(e));
    let m = [(&sq[0] + &eq[0]).scale(-1), (&sq[1] + &eq[1]).scale(-1)];
    let c = sub(&eq, &sq);
    let turned = left(&c);
    if let Some(sweep) = sweep {
        if sweep.is_nan() || sweep <= 0.0 || sweep > core::f64::consts::TAU {
            return refused(got);
        }
        // the quarter of the least subnormals rounds to zero, whose tan is zero
        let quarter = sweep * 0.25;
        let Some(tan) = (quarter == 0.0)
            .then_some(0.0)
            .or_else(|| scx_testkit::mp::tan(quarter))
        else {
            return Err(format!("no reference tan of {quarter:e}"));
        };
        let side = if cross(&c, &sub(&qp(h), &sq)).signum() < 0 {
            -1.0
        } else {
            1.0
        };
        let t = q(side * tan).scale(-1);
        let want = rounded(&[&m[0] + &(&turned[0] * &t), &m[1] + &(&turned[1] * &t)]);
        return same(want, got, |w, g| agree_point(*w, *g));
    }
    let Some(r) = radius else {
        return refused(got);
    };
    if !r.is_finite() || r < 0.0 {
        return refused(got);
    }
    let rq = q(r);
    let c2 = dot(&c, &c);
    let k4 = &(&rq * &rq).scale(2) - &c2;
    if k4.signum() < 0 {
        return refused(got);
    }
    let k = sqrt(&k4.scale(-2));
    let big = &rq + &k;
    let small = div(&c2.scale(-2), &big);
    let length = sqrt(&c2);
    let n = [div(&turned[0], &length), div(&turned[1], &length)];
    let hq = qp(h);
    let candidates: Vec<(P, Rat, Rat)> = [big.clone(), -&small, small, -&big]
        .into_iter()
        .filter_map(|d| {
            let p = [&m[0] + &(&n[0] * &d), &m[1] + &(&n[1] * &d)];
            let v = rounded(&p)?;
            let off = sub(&p, &hq);
            Some((v, dot(&off, &off), d.abs()))
        })
        .collect();
    let Some(nearest) = candidates.iter().map(|c| &c.1).min().cloned() else {
        return refused(got);
    };
    let Some(g) = got else {
        return Err(format!(
            "a middle exists ({:?}), scx refused",
            candidates.first()
        ));
    };
    // within a relative 1e-9 of the nearest: (1 + 1e-9)^2 ~ 1 + 2^-28
    let reach = &nearest + &nearest.scale(-28);
    let mabs = [m[0].abs().to_f64(), m[1].abs().to_f64()];
    let close = |(w, dist, d): &(P, Rat, Rat)| {
        let slack = 4.0 * f64::EPSILON * d.to_f64();
        *dist <= reach
            && (0..2).all(|i| {
                let (wi, gi, mi) = (w[i], g[i], mabs[i]);
                agree(wi, gi) || (wi - gi).abs() <= 4.0 * f64::EPSILON * mi + slack
            })
    };
    if candidates.iter().any(close) {
        Ok(())
    } else {
        Err(format!(
            "scx {g:?} is none of the nearest middles {:?}",
            candidates.iter().map(|c| c.0).collect::<Vec<_>>()
        ))
    }
}
