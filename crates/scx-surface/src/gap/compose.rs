// Written for solidcorex. Apache-2.0.
//! A pcurve's gap over one polynomial piece in closed form (PF109).
//!
//! Over `[a, b]` inside one span of the pcurve and one of the edge's curve, with the
//! pcurve's values over `[a, b]` inside one knot cell of a NURBS surface (their hull past a
//! knot line by a [`SLIVER`] of the cell at most), `S(p(t))` is a polynomial in `t` (a ratio of two on a
//! rational surface), and so is `S(p(t)) - C(t)`. Its Bernstein coefficients over `[a, b]`
//! are built in interval arithmetic, every rounding enclosed:
//!
//! - each curve's piece over `[a, b]` from its blossom, `f(a, .., a, b, .., b)` by de Boor's
//!   algorithm with those arguments (Ramshaw 1989), on the homogeneous points where rational;
//! - the surface's piece over its knot cell from its blossom in each direction, the pcurve
//!   mapped into the cell's `[0, 1]` (an end cell continued past the domain, the surface's
//!   own extension there, as the search reads it);
//! - `B_i^m(s(t))` as `C(m, i) s^i (1 - s)^(m-i)` by Bernstein products, and `S(p(t))` as
//!   `sum_i B_i^m(s) sum_j Q_ij B_j^n(r)` (Farin, *Curves and Surfaces for CAGD*, §5);
//! - the difference over the common denominator `W(p(t)) c(t)`, the two of one degree.
//!
//! A pcurve fitted along a knot line, or cut where it crosses one ([`crossings`]), is a
//! rounding on both sides of it. Where the hull is `x` past the cell, `S` is another cell's
//! polynomial, and the two agree on the line between: with `L` a bound of `|S_u|` (or
//! `|S_v|`) over the whole net ([`steepest`]), `S` there is within `L x` of its value on the
//! line, and this cell's polynomial, continued so little, within `2 L x`. So `3 L x` is added
//! for each direction.
//!
//! With every denominator coefficient `d_k` positive, `D(t) = sum_k (d_k B_k / sum d B)
//! (N_k / d_k)` is a convex combination, so `|D| <= max_k |N_k| / d_k` over `[a, b]`
//! (Farouki and Rajan 1987). No subdivision: where the pcurve is the curve's own (an iso
//! line, a curve made on the surface) the coefficients are the rounding, and a fitted
//! pcurve's are within a few times its error, closing on it as the piece shrinks. `None`
//! where any piece crosses a knot, the pcurve leaves a periodic direction's domain, a weight
//! is not proved positive, or the degree passes [`MOST`]: the search's own bound decides.

// `!(x > 0.0)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use scx_curve::{Curve, Curve2};
use scx_num::interval::{Ivl, round_up};
use scx_num::math::Point2;
use scx_nurbs::bezier::binomial;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// The largest degree of the composed difference.
const MOST: usize = 40;

/// How far past a knot cell a piece's parameters may reach, as a share of the cell: the
/// rounding of a fit along a knot line or of a cut at one, far below any real crossing. What
/// is past is added to the bound (module docs), so this only says when the closed form is
/// worth its work.
const SLIVER: f64 = 1e-11;

/// A polynomial over `[0, 1]` by its Bernstein coefficients, of degree one less than their
/// count.
type Poly = Vec<Ivl>;

fn one() -> Ivl {
    Ivl::from(1.0)
}

/// A polynomial over `[0, 1]` in the scaled Bernstein form: `sum_k c_k t^k (1 - t)^(n - k)`,
/// each `c_k` its Bernstein coefficient times `C(n, k)`. A product is the plain convolution
/// and a sum of one degree the plain sum, so no binomial or division is taken but at the
/// ends, and at the last only as a ratio of two coefficients of one degree, where it cancels.
#[derive(Clone, Copy)]
pub(super) struct Scaled {
    c: [Ivl; MOST + 1],
    len: usize,
}

impl Scaled {
    /// The zero of degree `len - 1`.
    fn zero(len: usize) -> Option<Self> {
        (1..=MOST + 1).contains(&len).then_some(Self {
            c: [Ivl::default(); MOST + 1],
            len,
        })
    }

    /// From Bernstein coefficients (each binomial an exact double).
    pub(super) fn of(bern: &[Ivl]) -> Option<Self> {
        let n = bern.len().checked_sub(1)?;
        let mut out = Self::zero(n + 1)?;
        for (k, (o, &x)) in out.c.iter_mut().zip(bern).enumerate() {
            *o = x.times_point(binomial(n, k)?);
        }
        Some(out)
    }

    pub(super) fn coeffs(&self) -> &[Ivl] {
        self.c.get(..self.len).unwrap_or_default()
    }

    /// The product.
    pub(super) fn times(&self, b: &Self) -> Option<Self> {
        let mut out = Self::zero(self.len + b.len - 1)?;
        for (i, &x) in self.coeffs().iter().enumerate() {
            for (o, &y) in out.c.get_mut(i..)?.iter_mut().zip(b.coeffs()) {
                *o = *o + x * y;
            }
        }
        Some(out)
    }

    /// `self + x b`, both of one degree.
    pub(super) fn add_times(&mut self, b: &Self, x: Ivl) -> Option<()> {
        if self.len != b.len {
            return None;
        }
        for (o, &y) in self.c.iter_mut().zip(b.coeffs()) {
            *o = *o + x * y;
        }
        Some(())
    }
}

/// The span of `knots` (degree `p`) holding `[lo, hi]` with no knot strictly inside it, an
/// end span continued past the domain: the index `s` with `knots[s] < knots[s + 1]`.
fn span(knots: &[f64], p: usize, lo: f64, hi: f64) -> Option<usize> {
    let last = knots.len().checked_sub(p + 2)?;
    if last < p || !(lo <= hi) {
        return None;
    }
    for s in p..=last {
        let (Some(&a), Some(&b)) = (knots.get(s), knots.get(s + 1)) else {
            return None;
        };
        // A span reaches past its ends only at the domain's ends.
        if a < b && (s == p || a <= lo) && (s == last || hi <= b) {
            return Some(s);
        }
    }
    None
}

/// The cell of `knots` (degree `p`) holding the middle of `[lo, hi]`, and how far the range
/// reaches past it into a neighbour; an end cell continues past the domain, unless `ends` says
/// the direction repeats there. `None` where it reaches past by more than a [`SLIVER`].
fn cell(knots: &[f64], p: usize, (lo, hi): (f64, f64), ends: bool) -> Option<(usize, f64)> {
    let last = knots.len().checked_sub(p + 2)?;
    if last < p || !(lo <= hi) {
        return None;
    }
    let mid = lo + 0.5 * (hi - lo);
    let s = (p..=last)
        .filter(|&s| matches!((knots.get(s), knots.get(s + 1)), (Some(a), Some(b)) if a < b))
        .reduce(|s, next| {
            if knots.get(next).is_some_and(|&a| a <= mid) {
                next
            } else {
                s
            }
        })?;
    let (a, b) = (*knots.get(s)?, *knots.get(s + 1)?);
    let (first, end) = (*knots.get(p)?, *knots.get(last + 1)?);
    let below = if a > first || ends { a - lo } else { 0.0 };
    let above = if b < end || ends { hi - b } else { 0.0 };
    let past = round_up(below.max(above).max(0.0));
    (past <= SLIVER * (b - a)).then_some((s, past))
}

/// A bound of `|S_u|` (or `|S_v|`) over the domain, from the differences of the control net:
/// `S = N / W` with `N` taken from the first control point, so
/// `|S_u| <= (max |N_u| + max |S| max |W_u|) / min W`. `None` where a weight is not positive
/// or the surface is not continuous (a knot of multiplicity past the degree).
pub(super) fn steepest(n: &NurbsSurface<3>, axis: ParamAxis) -> Option<f64> {
    let (p, knots) = (n.degree(axis), n.knots(axis));
    let (pts, ws, wp) = (n.points(), n.weights(), n.weighted_points());
    let o = pts.get(0, 0)?.map(Ivl::from);
    let at = |i: usize, j: usize| -> Option<([Ivl; 3], Ivl)> {
        let w = Ivl::from(ws.map_or(Some(1.0), |w| w.get(i, j).copied())?);
        let q = match wp {
            Some(h) => h.get(i, j)?,
            None => pts.get(i, j)?,
        };
        let mut q = q.map(Ivl::from);
        for (x, o) in q.iter_mut().zip(o) {
            *x = *x - o * w;
        }
        Some((q, w))
    };
    let size = |q: [Ivl; 3]| {
        let m = q.map(|x| Ivl::from(x.mag()));
        (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]).sqrt().hi
    };
    let (mut slope, mut turn, mut far, mut least) = (0.0_f64, 0.0_f64, 0.0_f64, f64::INFINITY);
    for i in 0..pts.nrows() {
        for j in 0..pts.ncols() {
            let (q, w) = at(i, j)?;
            if !(w.lo > 0.0) {
                return None;
            }
            least = least.min(w.lo);
            far = far.max((Ivl::from(size(q)) / w).hi);
            let (k, next) = match axis {
                ParamAxis::U => (i, at(i + 1, j)),
                ParamAxis::V => (j, at(i, j + 1)),
            };
            let Some((q1, w1)) = next else {
                continue;
            };
            let run = Ivl::from(*knots.get(k + p + 1)?) - Ivl::from(*knots.get(k + 1)?);
            if !(run.lo > 0.0) {
                return None;
            }
            let per = Ivl::from(p as f64) / run;
            let d = [q1[0] - q[0], q1[1] - q[1], q1[2] - q[2]];
            slope = slope.max((Ivl::from(size(d)) * per).hi);
            turn = turn.max((Ivl::from((w1 - w).mag()) * per).hi);
        }
    }
    let l = ((Ivl::from(slope) + Ivl::from(far) * Ivl::from(turn)) / Ivl::from(least)).hi;
    l.is_finite().then_some(l)
}

/// Which of a surface's knot lines [`crossings`] looks for.
#[derive(Clone, Copy, PartialEq)]
pub(super) enum Lines {
    /// Every one: each side of it is another polynomial.
    All,
    /// Those of a multiplicity of the degree or more, where the surface need not be C1.
    Creased,
}

/// The parameters in `[lo, hi]` at which `pcurve` crosses a knot line of `n`, for the search
/// to cut at: between two of `breaks` where its ends lie on either side of the line, by
/// bisection to the last double. One crossed and recrossed between two breaks is not found:
/// the search's halving closes on it.
pub(super) fn crossings(
    n: &NurbsSurface<3>,
    pcurve: &Curve2,
    breaks: &[f64],
    (lo, hi): (f64, f64),
    lines: Lines,
) -> Vec<f64> {
    let mut ts = vec![lo];
    ts.extend(breaks.iter().copied().filter(|&t| lo < t && t < hi));
    ts.push(hi);
    ts.sort_by(f64::total_cmp);
    ts.dedup();
    let uv: Vec<Point2> = ts.iter().map(|&t| pcurve.point(t)).collect();
    let mut out = Vec::new();
    for axis in [ParamAxis::U, ParamAxis::V] {
        let of = |q: &Point2| match axis {
            ParamAxis::U => q.x,
            ParamAxis::V => q.y,
        };
        let least = match lines {
            Lines::All => 1,
            Lines::Creased => n.degree(axis),
        };
        let knots: Vec<f64> = n
            .knot_vector(axis)
            .breakpoints()
            .filter(|&(_, m)| m >= least)
            .map(|(k, _)| k)
            .collect();
        for (t, q) in ts.windows(2).zip(uv.windows(2)) {
            let (&[a, b], [qa, qb]) = (t, q) else {
                continue;
            };
            let (x, y) = (of(qa), of(qb));
            let (least, most) = (x.min(y), x.max(y));
            let from = knots.partition_point(|&k| k <= least);
            for w in knots.get(from..).unwrap_or_default().windows(2) {
                let &[k, next] = w else {
                    continue;
                };
                // An end on the line to rounding is the cut already.
                let near = SLIVER * (next - k);
                if k >= most {
                    break;
                }
                if k - least <= near || most - k <= near {
                    continue;
                }
                let (mut a, mut b) = (a, b);
                loop {
                    let m = a + 0.5 * (b - a);
                    if !(a < m && m < b) {
                        break;
                    }
                    if (of(&pcurve.point(m)) < k) == (x < k) {
                        a = m;
                    } else {
                        b = m;
                    }
                }
                out.push(a);
            }
        }
    }
    out
}

/// The blossom of span `s` of a B-spline of degree `p` (control values `pts`) at `args`,
/// by de Boor's algorithm, one argument a level.
fn blossom<const K: usize>(
    knots: &[f64],
    p: usize,
    s: usize,
    pts: &[[Ivl; K]],
    args: &[Ivl],
) -> Option<[Ivl; K]> {
    let first = s.checked_sub(p)?;
    let mut d: Vec<[Ivl; K]> = pts.get(first..=s)?.to_vec();
    for (r, &x) in (1..=p).zip(args) {
        for i in (r..=p).rev() {
            let k = first + i;
            let (u0, u1) = (*knots.get(k)?, *knots.get(k + p + 1 - r)?);
            let w = Ivl::from(u1) - Ivl::from(u0);
            if !(w.lo > 0.0) {
                return None;
            }
            let al = (x - Ivl::from(u0)) / w;
            let be = one() - al;
            let prev = *d.get(i - 1)?;
            for (o, q) in d.get_mut(i)?.iter_mut().zip(prev) {
                *o = be * q + al * *o;
            }
        }
    }
    d.get(p).copied()
}

/// The Bernstein coefficients over `[a, b]` of span `s`: the blossom at `p - k` copies of
/// `a` and `k` of `b`, for each `k`.
fn piece<const K: usize>(
    knots: &[f64],
    p: usize,
    s: usize,
    pts: &[[Ivl; K]],
    (a, b): (Ivl, Ivl),
) -> Option<Vec<[Ivl; K]>> {
    (0..=p)
        .map(|k| {
            let args: Vec<Ivl> = (0..p).map(|i| if i < p - k { a } else { b }).collect();
            blossom(knots, p, s, pts, &args)
        })
        .collect()
}

/// Coordinate `c` of each of `v`.
fn column<const K: usize>(v: &[[Ivl; K]], c: usize) -> Option<Poly> {
    v.iter().map(|x| x.get(c).copied()).collect()
}

/// The hull of a polynomial's coefficients, which holds its values over `[0, 1]`.
fn hull(x: &[Ivl]) -> (f64, f64) {
    x.iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), c| {
            (l.min(c.lo), h.max(c.hi))
        })
}

/// A curve's piece over `[a, b]` as homogeneous Bernstein forms `(w x, w y, w z)` and `w`;
/// `None` where `[a, b]` crosses a knot or the curve is not a line or a NURBS curve.
fn curve_piece(curve: &Curve, (a, b): (Ivl, Ivl), lo: f64, hi: f64) -> Option<([Poly; 3], Poly)> {
    match curve {
        Curve::Line(l) => {
            let ends = [a, b].map(|t| l.point_over(t));
            let c = |k: usize| -> Option<Poly> {
                ends.iter()
                    .map(|p| [p.x, p.y, p.z].get(k).copied())
                    .collect()
            };
            Some(([c(0)?, c(1)?, c(2)?], vec![one(); 2]))
        }
        Curve::Nurbs(n) => {
            let p = n.degree();
            let knots = n.knots();
            let s = span(knots, p, lo, hi)?;
            let pts: Vec<[Ivl; 4]> = match (n.weighted_points(), n.weights()) {
                (Some(h), Some(w)) => h
                    .iter()
                    .zip(w)
                    .map(|(q, &w)| [q[0], q[1], q[2], w].map(Ivl::from))
                    .collect(),
                _ => n
                    .points()
                    .iter()
                    .map(|q| [q[0], q[1], q[2], 1.0].map(Ivl::from))
                    .collect(),
            };
            let bern = piece(knots, p, s, &pts, (a, b))?;
            Some((
                [column(&bern, 0)?, column(&bern, 1)?, column(&bern, 2)?],
                column(&bern, 3)?,
            ))
        }
        _ => None,
    }
}

/// The pcurve's piece over `[a, b]` as Bernstein forms of `u` and `v`; `None` for a
/// rational pcurve, one crossing a knot, or a kind other than a line or a NURBS curve.
fn pcurve_piece(pcurve: &Curve2, (a, b): (Ivl, Ivl), lo: f64, hi: f64) -> Option<[Poly; 2]> {
    match pcurve {
        Curve2::Line(_) => {
            let ends = [a, b].map(|t| pcurve.point_over(t));
            Some([
                ends.iter().map(|p| p.x).collect(),
                ends.iter().map(|p| p.y).collect(),
            ])
        }
        Curve2::Nurbs(n) if n.weights().is_none() => {
            let p = n.degree();
            let knots = n.knots();
            let s = span(knots, p, lo, hi)?;
            let pts: Vec<[Ivl; 2]> = n.points().iter().map(|q| q.map(Ivl::from)).collect();
            let bern = piece(knots, p, s, &pts, (a, b))?;
            Some([column(&bern, 0)?, column(&bern, 1)?])
        }
        _ => None,
    }
}

/// `B_i^m(x(t))` for `i` in `0..=m`, from `x`'s Bernstein coefficients.
fn basis_of(x: &[Ivl], m: usize) -> Option<Vec<Scaled>> {
    let rest: Vec<Ivl> = x.iter().map(|&c| one() - c).collect();
    let powers = |x: &[Ivl]| -> Option<Vec<Scaled>> {
        let x = Scaled::of(x)?;
        let mut out = vec![Scaled::of(&[one()])?];
        for _ in 0..m {
            let next = out.last()?.times(&x)?;
            out.push(next);
        }
        Some(out)
    };
    let (xs, ys) = (powers(x)?, powers(&rest)?);
    (0..=m)
        .map(|i| {
            let mut p = xs.get(i)?.times(ys.get(m - i)?)?;
            let c = binomial(m, i)?;
            for o in &mut p.c {
                *o = o.times_point(c);
            }
            Some(p)
        })
        .collect()
}

/// The surface's homogeneous Bernstein net over the knot cell `(su, sv)`, `[i][j]` with `i`
/// along `u`: each row's piece over the cell in `v`, then each column's in `u`.
fn cell_net(n: &NurbsSurface<3>, (su, sv): (usize, usize)) -> Option<Vec<Vec<[Ivl; 4]>>> {
    let (m, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    let (ku, kv) = (n.knots(ParamAxis::U), n.knots(ParamAxis::V));
    let ends = |k: &[f64], s: usize| Some((Ivl::from(*k.get(s)?), Ivl::from(*k.get(s + 1)?)));
    let (cu, cv) = (ends(ku, su)?, ends(kv, sv)?);
    let (pts, ws, wp) = (n.points(), n.weights(), n.weighted_points());
    let row = |i: usize| -> Option<Vec<[Ivl; 4]>> {
        (0..pts.ncols())
            .map(|j| {
                let w = ws.map_or(Some(1.0), |w| w.get(i, j).copied())?;
                let p = match wp {
                    Some(h) => *h.get(i, j)?,
                    None => *pts.get(i, j)?,
                };
                Some([p[0], p[1], p[2], w].map(Ivl::from))
            })
            .collect()
    };
    let first = su.checked_sub(m)?;
    let mut rows: Vec<[Ivl; 4]> = Vec::with_capacity(su + 1);
    let mut by_row: Vec<Vec<[Ivl; 4]>> = Vec::with_capacity(m + 1);
    for i in first..=su {
        by_row.push(piece(kv, q, sv, &row(i)?, cv)?);
    }
    let mut net: Vec<Vec<[Ivl; 4]>> = vec![Vec::with_capacity(q + 1); m + 1];
    for j in 0..=q {
        rows.clear();
        rows.resize(first, [Ivl::from(0.0); 4]);
        for r in &by_row {
            rows.push(*r.get(j)?);
        }
        for (i, x) in piece(ku, m, su, &rows, cu)?.into_iter().enumerate() {
            net.get_mut(i)?.push(x);
        }
    }
    Some(net)
}

/// Whether [`composed_bound`] can take an edge of these kinds at all: the curve a line or a
/// NURBS curve, the pcurve a line or a polynomial NURBS curve. Asked once an edge, so an
/// edge of any other kind (a circle) builds no piece only to drop it.
pub(super) fn composes(pcurve: &Curve2, curve: &Curve) -> bool {
    matches!(curve, Curve::Line(_) | Curve::Nurbs(_))
        && match pcurve {
            Curve2::Line(_) => true,
            Curve2::Nurbs(n) => n.weights().is_none(),
            _ => false,
        }
}

/// A bound of `|S(p(t)) - C(t)|` over `[a, b]` from the Bernstein coefficients of the
/// difference (module docs), rounded up; `None` where they cannot be built. `kept` says which
/// parameters the search holds to the domain, and `steep` is [`steepest`] in a direction.
pub(super) fn composed_bound(
    n: &NurbsSurface<3>,
    pcurve: &Curve2,
    curve: &Curve,
    (a, b): (f64, f64),
    kept: [bool; 2],
    steep: impl Fn(ParamAxis) -> Option<f64>,
) -> Option<f64> {
    if !(a < b) {
        return None;
    }
    let ab = (Ivl::from(a), Ivl::from(b));
    let [u, v] = pcurve_piece(pcurve, ab, a, b)?;
    let (m, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    let (ku, kv) = (n.knots(ParamAxis::U), n.knots(ParamAxis::V));
    let mut pad = 0.0_f64;
    let mut home = |axis, knots, p, x: &[Ivl], kept: bool| -> Option<usize> {
        let (lo, hi) = hull(x);
        // A periodic direction repeats past its domain, not continuing its end piece; one
        // held to its domain stands at the end there.
        let repeats = n.period(axis).is_some();
        let (dl, dh) = n.knot_vector(axis).ends();
        if repeats && !kept && !(dl <= lo && hi <= dh) {
            return None;
        }
        let (s, past) = cell(knots, p, (lo, hi), repeats)?;
        if past > 0.0 {
            pad = (Ivl::from(pad) + Ivl::from(3.0) * Ivl::from(steep(axis)?) * Ivl::from(past)).hi;
        }
        Some(s)
    };
    let (su, sv) = (
        home(ParamAxis::U, ku, m, &u, kept[0])?,
        home(ParamAxis::V, kv, q, &v, kept[1])?,
    );
    // The curve's piece last of the pieces: the cell's tests above are the cheaper.
    let (cxyz, cw) = curve_piece(curve, ab, a, b)?;
    if (u.len() - 1) * (m + q) + cw.len() > MOST {
        return None;
    }
    let local = |x: &[Ivl], k: &[f64], s: usize| -> Option<Poly> {
        let (lo, hi) = (Ivl::from(*k.get(s)?), Ivl::from(*k.get(s + 1)?));
        let w = hi - lo;
        Some(x.iter().map(|&c| (c - lo) / w).collect())
    };
    let (bu, bv) = (
        basis_of(&local(&u, ku, su)?, m)?,
        basis_of(&local(&v, kv, sv)?, q)?,
    );
    let net = cell_net(n, (su, sv))?;
    // N(t) = sum_i B_i(s) sum_j Q_ij B_j(r), per homogeneous coordinate; the `B_i` are of
    // one degree and the `B_j` of one, so every sum is of one degree.
    let (iu, jv) = (bu.first()?.len, bv.first()?.len);
    let mut sn = [Scaled::zero(iu + jv - 1)?; 4];
    for (bi, row) in bu.iter().zip(&net) {
        for (c, out) in sn.iter_mut().enumerate() {
            let mut inner = Scaled::zero(jv)?;
            for (bj, x) in bv.iter().zip(row) {
                inner.add_times(bj, *x.get(c)?)?;
            }
            out.add_times(&bi.times(&inner)?, one())?;
        }
    }
    let [sx, sy, sz, sw] = &sn;
    let cw = Scaled::of(&cw)?;
    // D = (S_w c - C_w W) / (W c), each coordinate: all of one degree.
    let num = [sx, sy, sz]
        .into_iter()
        .zip(&cxyz)
        .map(|(s, c)| {
            let mut d = s.times(&cw)?;
            d.add_times(&Scaled::of(c)?.times(sw)?, Ivl::from(-1.0))?;
            Some(d)
        })
        .collect::<Option<Vec<Scaled>>>()?;
    let den = sw.times(&cw)?;
    let mut out = 0.0_f64;
    // The scaled forms' ratio is the Bernstein forms': the binomial cancels.
    for (k, &w) in den.coeffs().iter().enumerate() {
        if !(w.lo > 0.0) {
            return None;
        }
        let sq = num.iter().try_fold(Ivl::from(0.0), |acc, p| {
            let x = Ivl::from(p.coeffs().get(k)?.mag());
            Some(acc + x * x)
        })?;
        let mag = (sq.sqrt() / w).hi;
        if !mag.is_finite() {
            return None;
        }
        out = out.max(mag);
    }
    Some(round_up(out + pad))
}
