// Written for solidcorex. Apache-2.0.
//! A pcurve's gap over one polynomial piece in closed form (PF109).
//!
//! Over `[a, b]` inside one span of the pcurve and one of the edge's curve, with the
//! pcurve's values over `[a, b]` inside one knot cell of a NURBS surface (no knot line
//! strictly inside their hull), `S(p(t))` is a polynomial in `t` (a ratio of two on a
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
use scx_nurbs::bezier::binomial;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// The largest degree of the composed difference.
const MOST: usize = 40;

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
struct Scaled {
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
    fn of(bern: &[Ivl]) -> Option<Self> {
        let n = bern.len().checked_sub(1)?;
        let mut out = Self::zero(n + 1)?;
        for (k, (o, &x)) in out.c.iter_mut().zip(bern).enumerate() {
            *o = x.times_point(binomial(n, k)?);
        }
        Some(out)
    }

    fn coeffs(&self) -> &[Ivl] {
        self.c.get(..self.len).unwrap_or_default()
    }

    /// The product.
    fn times(&self, b: &Self) -> Option<Self> {
        let mut out = Self::zero(self.len + b.len - 1)?;
        for (i, &x) in self.coeffs().iter().enumerate() {
            for (o, &y) in out.c.get_mut(i..)?.iter_mut().zip(b.coeffs()) {
                *o = *o + x * y;
            }
        }
        Some(out)
    }

    /// `self + x b`, both of one degree.
    fn add_times(&mut self, b: &Self, x: Ivl) -> Option<()> {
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
/// difference (module docs), rounded up; `None` where they cannot be built.
pub(super) fn composed_bound(
    n: &NurbsSurface<3>,
    pcurve: &Curve2,
    curve: &Curve,
    a: f64,
    b: f64,
) -> Option<f64> {
    if !(a < b) {
        return None;
    }
    let ab = (Ivl::from(a), Ivl::from(b));
    let [u, v] = pcurve_piece(pcurve, ab, a, b)?;
    let (m, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    let (ul, uh) = hull(&u);
    let (vl, vh) = hull(&v);
    for (axis, lo, hi) in [(ParamAxis::U, ul, uh), (ParamAxis::V, vl, vh)] {
        // A periodic direction repeats past its domain, not continuing its end piece.
        let (dl, dh) = n.knot_vector(axis).ends();
        if n.period(axis).is_some() && !(dl <= lo && hi <= dh) {
            return None;
        }
    }
    let (ku, kv) = (n.knots(ParamAxis::U), n.knots(ParamAxis::V));
    let (su, sv) = (span(ku, m, ul, uh)?, span(kv, q, vl, vh)?);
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
    Some(round_up(out))
}
