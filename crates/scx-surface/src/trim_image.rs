// Written for solidcorex. Apache-2.0.
//! A certified lower bound on the radius of curvature, or on the speed, of a uv trim's image
//! on its surface (row `R10K1`, the pin's `nurbs::b_spline_curve::trim_image`,
//! tangency-labs/solidcraft#23062): what lets a trim check pass over a turn that is sharp
//! in (u, v) but smooth on the surface, as the exact trim of a smooth curve passing near a
//! sphere's pole is, or over a trim slow in (u, v) whose image is not.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `radius_clears_on_surface`, `speed_clears_on_surface`, `image_clears` | [`certify_image`] with [`ImageBound::Radius`], [`ImageBound::Speed`] |
//! | `false` (not certified) | a typed [`ImageRefusal`] |
//! | `ImageBound::tol` | [`ImageBound::tol`] |
//! | `has_corner_knot`, `piece_clears`, `piece_range`, `spans_met`, `patch_clears`, the polynomial helpers | private, the same names |
//! | `as_b_spline` (every surface's net) | [`Surface::to_nurbs`] over the trim's control box (exact, the same uv); a NURBS surface itself |
//! | a procedural blend refused (its net approximates it) | accepted: a blend face here *is* its net ([`crate::Procedural`]'s point is the net's) |
//! | `sliver_within`, `jacobian_over` (the zero-speed stretches) | not ported (`PF550`) |
//!
//! **The bound.** Take a piece `[a, b]` of the trim inside one of its knot spans, with
//! `t = m + h s`, `s` in `[-1, 1]`, `m` the piece's middle and `h` half its length rounded
//! up. The trim is a polynomial there: its power coefficients in `s` come from its exact
//! derivatives at `m` (in rounded intervals, [`NurbsCurve::jet_over`]). On a polynomial
//! piece (spans `ku`, `kv`) of the surface, the homogeneous surface `(H, W)` is a polynomial
//! of degree `(p, q)`, so its Taylor expansion at a point `(u0, v0)` is exact
//! ([`Expansion::homogeneous`]); composed with the trim it gives the homogeneous image
//! `(Q(s), W(s))` as polynomials in `s`, every coefficient an interval holding the exact
//! one. `Q` is taken about a point `s0` near the image (`H - s0 W`), which moves the image
//! and changes none of its derivatives.
//!
//! The image is `g = Q / W + s0`, `g' = N / W^2` with `N = Q' W - Q W'`, and
//! `g' x g'' = (N x N') / W^4`. Over `s` in `[-1, 1]` a polynomial's value lies within the
//! sum of its coefficients' magnitudes, and its value along a direction `n` is at least its
//! constant term less the other terms' magnitudes. So
//! - `W >= W_lo = w_0 - sum |w_j|` (it must be positive) and `W <= W_hi`;
//! - `|g'| >= (N . n)_lo / (|n| W_hi^2)`, with `n` the middle of `N`'s constant term;
//! - `|g' x g''| <= |N x N'|_hi / W_lo^4`, with `N x N'` composed coefficient by
//!   coefficient, so the parameter's own acceleration along the curve cancels;
//! - the radius `|g'|^3 / |g' x g''|` (the same in every parameter) is at least the
//!   quotient of those bounds; the speed in `t` is `|g'|` over `h` (rounded up).
//!
//! The bounds are taken from the composed coefficients, never from enclosures of the
//! surface's partials over a box: near a pole the partials are large and cancel to a small
//! image speed, which an enclosure over a box loses and the composition keeps to rounding.
//!
//! **Pieces.** `[lo, hi]` is cut at the trim's knots. A piece whose points can lie on more
//! than [`MAX_PATCHES`] polynomial pieces of the surface, whose rounded (u, v) range runs off
//! the surface's knots, or that does not clear, is halved, breadth first. Every point of a
//! piece lies on one of the surface pieces its parameter range meets, so the piece clears
//! only where it clears on every one of them. A piece's (u, v) range is what two enclosures
//! of it share ([`piece_range`]): its power coefficients' range over `s` in `[-1, 1]`, and
//! its knot span's control points' (the strong convex hull property, exact: the points are
//! read, not computed), so a trim ending on the top of the surface's knot range is enclosed.
//!
//! **Rounding.** Every coefficient is computed in rounded interval arithmetic ([`Ivl`]): the
//! net and a polynomial trim's control points enter exactly, the basis derivatives are
//! rounded intervals, and so is every sum and product after them. A NaN or an infinite
//! bound clears nothing.
//!
//! **Cost.** No recursion: a queue of pieces, at most [`MAX_PIECES`] enclosed and each
//! halved at most [`MAX_HALVINGS`] times. A trim the bound fails to clear costs every piece
//! the budget allows before it is refused, as at the pin.

use std::collections::VecDeque;

use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, round_up};
use scx_nurbs::{Approach, MAX_ORDER, NurbsCurve};
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};

use crate::{Surface, SurfaceError};

/// How many pieces [`certify_image`] encloses at most before it refuses.
const MAX_PIECES: usize = 4096;

/// How many times one piece is halved at most before [`certify_image`] refuses.
const MAX_HALVINGS: u32 = 64;

/// How many polynomial pieces of the surface one piece of the trim may meet before it is
/// halved instead of enclosed on each.
const MAX_PATCHES: usize = 4;

/// How far, relative to the knots' largest end (or 1), a trim piece's parameter range may
/// pass the surface's knot range and still be enclosed on the end span: 64 units in the
/// last place, for control points that pass the knots by the rounding of whatever made
/// them. That the stretch past the knots holds no feature of the surface is ARGUED (it is
/// rounding of a point on the boundary), as at the pin. The same rounding bounds how far an
/// edge's parameter range may fall short of a boundary edge's on the same curve
/// (`scx-boolean` `own_edge`).
pub const KNOT_RANGE_SLACK: f64 = 64.0 * f64::EPSILON;

/// The turn, in units of `ε` (as a cross product over the lengths), below which a C0
/// knot's two tangents are parallel to rounding ([`has_corner_knot`]).
const PARALLEL_ULPS: f64 = 64.0;

/// A polynomial in `s` by its power coefficients, each an interval.
type Poly = Vec<Ivl>;

/// What a trim's image must clear on every piece.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ImageBound {
    /// A radius of curvature `|g'|^3 / |g' x g''|` of at least this (the pin's test 13).
    Radius(f64),
    /// A speed `|d/dt S(c(t))|` in the trim's parameter of at least this (test 11).
    Speed(f64),
}

impl ImageBound {
    /// The tolerance.
    #[must_use]
    pub const fn tol(self) -> f64 {
        match self {
            Self::Radius(t) | Self::Speed(t) => t,
        }
    }
}

/// Why [`certify_image`] did not certify the bound: the caller keeps whatever it found.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ImageRefusal {
    /// The range is not ordered, or the tolerance is not finite.
    BadInput {
        /// The range's start.
        lo: f64,
        /// The range's end.
        hi: f64,
        /// The tolerance.
        tol: f64,
    },
    /// The trim has a weight other than 1: its homogeneous coordinates are not its points.
    RationalTrim,
    /// A C0 knot inside the range whose two tangents are not certified parallel: a corner,
    /// whose radius is 0 (radius bound only).
    CornerKnot {
        /// The knot.
        at: f64,
    },
    /// The surface has no exact NURBS image over the trim's control box.
    NoExactNet(SurfaceError),
    /// A piece did not clear after 64 halvings, or could not be halved.
    NotCleared {
        /// The piece's start.
        lo: f64,
        /// The piece's end.
        hi: f64,
    },
    /// More than 4096 pieces were enclosed.
    TooManyPieces,
}

impl core::fmt::Display for ImageRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::BadInput { lo, hi, tol } => {
                write!(f, "no bound over [{lo}, {hi}] to tolerance {tol}")
            }
            Self::RationalTrim => f.write_str("the trim is rational"),
            Self::CornerKnot { at } => write!(f, "the trim may turn a corner at {at}"),
            Self::NoExactNet(e) => write!(f, "the surface has no exact net there: {e}"),
            Self::NotCleared { lo, hi } => write!(f, "the piece [{lo}, {hi}] does not clear"),
            Self::TooManyPieces => write!(f, "more than {MAX_PIECES} pieces"),
        }
    }
}

impl std::error::Error for ImageRefusal {}

/// Certifies that the image of the uv trim `trim` on `surface`, the 3-D curve `S(c(t))`,
/// meets `bound` at every parameter of `[lo, hi]` (from either side of a knot of the trim or
/// of the surface), as the module docs describe.
///
/// # Errors
///
/// An [`ImageRefusal`] where the bound is not certified: the input, a rational trim, a
/// corner knot (radius only: a corner changes no speed on either side), a surface with no
/// exact net over the trim's control box, or a piece that does not clear within the
/// budget.
pub fn certify_image(
    trim: &NurbsCurve<2>,
    surface: &Surface,
    lo: f64,
    hi: f64,
    bound: ImageBound,
) -> Result<(), ImageRefusal> {
    // (written to accept: a NaN fails)
    let ordered = lo <= hi;
    if !ordered || !bound.tol().is_finite() {
        return Err(ImageRefusal::BadInput {
            lo,
            hi,
            tol: bound.tol(),
        });
    }
    let polynomial = trim.weights().is_none_or(|w| w.iter().all(|&x| x == 1.0));
    if !polynomial {
        return Err(ImageRefusal::RationalTrim);
    }
    if matches!(bound, ImageBound::Radius(_))
        && let Some(at) = corner_knot(trim, lo, hi)
    {
        return Err(ImageRefusal::CornerKnot { at });
    }
    let owned;
    let net: &NurbsSurface<3> = if let Surface::Nurbs(n) = surface {
        n
    } else {
        owned = exact_net(trim, surface).map_err(ImageRefusal::NoExactNet)?;
        &owned
    };
    let mut cuts = vec![lo];
    for &x in trim.knots() {
        if x > lo && x < hi && cuts.last().is_some_and(|&l| x > l) {
            cuts.push(x);
        }
    }
    cuts.push(hi);
    let mut pieces: VecDeque<(f64, f64, u32)> = cuts
        .iter()
        .zip(cuts.iter().skip(1))
        .map(|(&a, &b)| (a, b, 0))
        .collect();
    let mut enclosed = 0_usize;
    while let Some((a, b, halvings)) = pieces.pop_front() {
        enclosed += 1;
        if enclosed > MAX_PIECES {
            return Err(ImageRefusal::TooManyPieces);
        }
        // A piece whose rounded (u, v) range runs off the surface's knots (easy near a pole
        // on the domain's boundary) is halved like one that does not clear.
        if piece_clears(trim, net, a, b, bound) == Some(true) {
            continue;
        }
        let m = 0.5 * (a + b);
        let splits = a < m && m < b;
        if halvings >= MAX_HALVINGS || !splits {
            return Err(ImageRefusal::NotCleared { lo: a, hi: b });
        }
        pieces.push_back((a, m, halvings + 1));
        pieces.push_back((m, b, halvings + 1));
    }
    Ok(())
}

/// The exact NURBS image of a surface that is not one, over the trim's control box (every
/// point of the trim lies in it), each direction one point wide widened to a box inside a
/// bounded domain.
fn exact_net(trim: &NurbsCurve<2>, surface: &Surface) -> Result<NurbsSurface<3>, SurfaceError> {
    // The control box, one (lo, hi) per direction.
    let mut range = [(f64::INFINITY, f64::NEG_INFINITY); 2];
    for p in trim.points() {
        for (r, &x) in range.iter_mut().zip(p) {
            *r = (r.0.min(x), r.1.max(x));
        }
    }
    let domain = surface.domain();
    for (r, d) in range.iter_mut().zip([domain.u, domain.v]) {
        if r.0 == r.1 {
            let w = 1e-6 * r.0.abs().max(1.0);
            let (mut a, mut b) = (r.0 - w, r.1 + w);
            if let scx_num::domain::ParamDomain::Bounded(x) = d {
                (a, b) = (a.max(x.min()), b.min(x.max()));
            }
            *r = (a, b);
        }
    }
    let [(u0, u1), (v0, v1)] = range;
    let over = Extent2d::from_bounds(u0, v0, u1, v1).ok_or(SurfaceError::EmptyExtent {
        axis: ParamAxis::U,
        at: u0,
    })?;
    surface.to_nurbs(&over)
}

/// The first knot of `trim` strictly inside its domain and within `[lo, hi]` (ends
/// included) where it may turn a corner: of multiplicity equal to its degree (C0; a
/// [`NurbsCurve`] has none above it) with left and right tangents not parallel to rounding.
/// The tangents on both sides are enclosed in rounded intervals. They are parallel to
/// rounding where the cross product's enclosure is at most [`PARALLEL_ULPS`] `ε` times the
/// product of their lengths plus twice each enclosure's half-width times the other's length
/// (the rounding of the derivatives' sums), and the dot product's is positive: a G1 join is
/// not a corner. That a turn below that is rounding, not a corner, is ARGUED, as at the
/// pin. A side whose tangent can vanish is a corner.
fn corner_knot(trim: &NurbsCurve<2>, lo: f64, hi: f64) -> Option<f64> {
    let p = trim.degree();
    let (first, last) = (trim.domain().min(), trim.domain().max());
    trim.knot_vector()
        .breakpoints()
        .filter(|&(x, mult)| x > first && x < last && x >= lo && x <= hi && mult >= p)
        .map(|(x, _)| x)
        .find(|&x| {
            let tangent = |side| trim.jet_over::<Ivl, 1>(Ivl::from(x), side).1[0];
            let (a, b) = (tangent(Approach::Below), tangent(Approach::Above));
            let cross = a[0] * b[1] - a[1] * b[0];
            let dot = a[0] * b[0] + a[1] * b[1];
            let len = |v: [Ivl; 2]| (v[0] * v[0] + v[1] * v[1]).sqrt();
            // The enclosures' own widths: the rounding of the derivatives' sums.
            let width = |v: [Ivl; 2]| {
                let half = |x: Ivl| Ivl::from(0.5) * (Ivl::from(x.hi) - Ivl::from(x.lo));
                (half(v[0]) * half(v[0]) + half(v[1]) * half(v[1])).sqrt()
            };
            let (la, lb) = (len(a), len(b));
            let rounding = (Ivl::from(PARALLEL_ULPS * f64::EPSILON) * la * lb
                + Ivl::from(2.0) * (width(a) * lb + la * width(b)))
            .hi;
            let parallel = cross.mag() <= rounding && dot.lo > 0.0;
            !parallel
        })
}

/// The derivatives `C^(j)(m)`, `j <= p`, on the span `Above` picks at `m`, in intervals.
fn trim_derivs(trim: &NurbsCurve<2>, m: f64) -> Vec<[Ivl; 2]> {
    fn take<const K: usize>(trim: &NurbsCurve<2>, m: f64) -> Vec<[Ivl; 2]> {
        let (c, d) = trim.jet_over::<Ivl, K>(Ivl::from(m), Approach::Above);
        let p = trim.degree();
        core::iter::once(c).chain(d).take(p + 1).collect()
    }
    match trim.degree() {
        0..=3 => take::<3>(trim, m),
        4..=7 => take::<7>(trim, m),
        _ => take::<MAX_ORDER>(trim, m),
    }
}

/// One piece `[a, b]` of the trim (inside one of its knot spans): `Some(true)` where the
/// bound clears its tolerance on every surface piece the trim's points can lie on,
/// `Some(false)` where it does not (or the piece meets too many surface pieces), `None`
/// where the piece's parameter range runs off the surface's knots.
fn piece_clears(
    trim: &NurbsCurve<2>,
    net: &NurbsSurface<3>,
    a: f64,
    b: f64,
    bound: ImageBound,
) -> Option<bool> {
    let m = 0.5 * (a + b);
    let gap = if b - m > m - a { b - m } else { m - a };
    let h = Ivl::from(round_up(gap));
    let Ok(span_t) = trim.knot_vector().span(m, Approach::Above) else {
        return Some(false);
    };
    let d = trim_derivs(trim, m);
    // The trim's power coefficients in s: D_j h^j / j!.
    let (mut cu, mut cv) = (Poly::new(), Poly::new());
    let mut scale = Ivl::from(1.0);
    for (j, dj) in d.iter().enumerate() {
        if j > 0 {
            scale = scale * h / Ivl::from(j as f64);
        }
        cu.push(dj[0] * scale);
        cv.push(dj[1] * scale);
    }
    let Some((ur, vr)) = piece_range(trim, span_t, (range(&cu), range(&cv))) else {
        return Some(false);
    };
    let us = spans_met(
        net.knots(ParamAxis::U),
        net.knot_vector(ParamAxis::U).degree(),
        ur,
    )?;
    let vs = spans_met(
        net.knots(ParamAxis::V),
        net.knot_vector(ParamAxis::V).degree(),
        vr,
    )?;
    if us.len() * vs.len() > MAX_PATCHES {
        return Some(false);
    }
    for &ku in &us {
        for &kv in &vs {
            if !patch_clears(net, [ku, kv], [&cu, &cv], [ur, vr], bound, h) {
                return Some(false);
            }
        }
    }
    Some(true)
}

/// The (u, v) range of a piece of the polynomial trim inside its knot span `k`: what
/// `taylor` (the ranges of the piece's power coefficients) and the range of the span's
/// control points `k - p ..= k` share. Both hold every point of the piece, so what they
/// share does; the control points' range is exact. `None` where the span has no control
/// points or the two share nothing.
fn piece_range(trim: &NurbsCurve<2>, k: usize, taylor: (Ivl, Ivl)) -> Option<(Ivl, Ivl)> {
    let points = trim.points().get(k.checked_sub(trim.degree())?..=k)?;
    let (first, rest) = points.split_first()?;
    let (hu, hv) = rest
        .iter()
        .fold((Ivl::from(first[0]), Ivl::from(first[1])), |(u, v), q| {
            (u.hull(Ivl::from(q[0])), v.hull(Ivl::from(q[1])))
        });
    // Both hold the piece, so they overlap (written to accept: a pair that does not is no
    // range).
    let shared = |a: Ivl, b: Ivl| {
        let lo = if b.lo > a.lo { b.lo } else { a.lo };
        let hi = if b.hi < a.hi { b.hi } else { a.hi };
        (lo <= hi).then_some(Ivl::new(lo, hi))
    };
    Some((shared(taylor.0, hu)?, shared(taylor.1, hv)?))
}

/// The non-empty knot spans `k` (`U[k] < U[k+1]`, `p <= k < n`) that `x` meets; `None`
/// where `x` passes the knots' range by more than [`KNOT_RANGE_SLACK`] or is not finite.
fn spans_met(knots: &[f64], p: usize, x: Ivl) -> Option<Vec<usize>> {
    let n = knots.len().checked_sub(p + 1)?;
    let (first, last) = (*knots.get(p)?, *knots.get(n)?);
    let big = first.abs().max(last.abs()).max(1.0);
    let slack = KNOT_RANGE_SLACK * big;
    // (written to accept: a NaN end fails)
    let inside = x.lo >= first - slack && x.hi <= last + slack && x.lo <= x.hi;
    if !inside {
        return None;
    }
    let mut out = Vec::new();
    for k in p..n {
        let (k0, k1) = (*knots.get(k)?, *knots.get(k + 1)?);
        if k0 >= k1 {
            continue;
        }
        // The end spans hold the slack past the knots.
        let lo_ok = x.hi >= k0 || (k == p && x.hi >= first - slack);
        let hi_ok = x.lo <= k1 || (k + 1 == n && x.lo <= last + slack);
        if lo_ok && hi_ok {
            out.push(k);
        }
    }
    (!out.is_empty()).then_some(out)
}

/// Whether the bound clears its tolerance with the surface's polynomial piece `span`
/// composed with the trim piece `[cu, cv]` (power coefficients in `s`; `[ur, vr]` their
/// ranges; `h` the piece's half-length rounded up, `t = m + h s`).
fn patch_clears(
    net: &NurbsSurface<3>,
    span: [usize; 2],
    [cu, cv]: [&Poly; 2],
    [ur, vr]: [Ivl; 2],
    bound: ImageBound,
    h: Ivl,
) -> bool {
    let clamp = |x: Ivl, axis: ParamAxis, k: usize| {
        let knots = net.knots(axis);
        match (knots.get(k), knots.get(k + 1)) {
            (Some(&a), Some(&b)) => Some(x.mid().clamp(a, b)),
            _ => None,
        }
    };
    let (Some(u0), Some(v0)) = (
        clamp(ur, ParamAxis::U, span[0]),
        clamp(vr, ParamAxis::V, span[1]),
    ) else {
        return false;
    };
    let (p, q) = (
        net.knot_vector(ParamAxis::U).degree(),
        net.knot_vector(ParamAxis::V).degree(),
    );
    // The homogeneous Taylor coefficients H^(a,b) / (a! b!) at (u0, v0), one point wide
    // each way, every order to the degree held.
    let Ok(ex) = net.expansion::<MAX_ORDER>(span, [Ivl::from(u0), Ivl::from(v0)], About::Origin)
    else {
        return false;
    };
    let mut taylor = vec![[Ivl::from(0.0); 4]; (p + 1) * (q + 1)];
    let mut fa = 1.0_f64;
    for a in 0..=p {
        if a > 0 {
            fa *= a as f64;
        }
        let mut fb = 1.0_f64;
        for b in 0..=q {
            if b > 0 {
                fb *= b as f64;
            }
            let Some(([x, y, z], w)) = ex.homogeneous(a, b) else {
                return false;
            };
            // a! and b! are exact for the degrees a surface has (below 2^53).
            let f = Ivl::from(fa) * Ivl::from(fb);
            if let Some(t) = taylor.get_mut(a * (q + 1) + b) {
                *t = [x, y, z, w].map(|c| c / f);
            }
        }
    }
    // A point near the image, to take the image about.
    let h00 = taylor.first().copied().unwrap_or([Ivl::whole(); 4]);
    let s0 = [h00[0], h00[1], h00[2]].map(|x| (x / h00[3]).mid());
    // u - u0 and v - v0 in s, and their powers.
    let powers = |c: &Poly, x0: f64, n: usize| {
        let mut base = c.clone();
        if let Some(c0) = base.first_mut() {
            *c0 = *c0 - Ivl::from(x0);
        }
        let mut out: Vec<Poly> = vec![vec![Ivl::from(1.0)]];
        for _ in 0..n {
            let next = out.last().map_or_else(Poly::new, |l| mul(l, &base));
            out.push(next);
        }
        out
    };
    let (du, dv) = (powers(cu, u0, p), powers(cv, v0, q));
    // The homogeneous image (Q about s0, W).
    let mut qs: [Poly; 3] = [Poly::new(), Poly::new(), Poly::new()];
    let mut w = Poly::new();
    for (a, pa) in du.iter().enumerate() {
        for (b, pb) in dv.iter().enumerate() {
            let Some(hab) = taylor.get(a * (q + 1) + b) else {
                return false;
            };
            let basis = mul(pa, pb);
            for ((qe, &he), &se) in qs.iter_mut().zip(hab.iter()).zip(s0.iter()) {
                add_into(qe, &basis, he - Ivl::from(se) * hab[3]);
            }
            add_into(&mut w, &basis, hab[3]);
        }
    }
    let wd = deriv(&w);
    let n: [Poly; 3] = qs.map(|qe| {
        let mut ne = mul(&deriv(&qe), &w);
        add_into(&mut ne, &mul(&qe, &wd), Ivl::from(-1.0));
        ne
    });

    // The bounds over s in [-1, 1].
    let w_lo = lower_bound(&w);
    let w_hi = upper_magnitude(&w);
    let dir = n
        .each_ref()
        .map(|c| c.first().map_or(f64::NAN, |x| x.mid()));
    let dir_len = dir
        .iter()
        .map(|&x| Ivl::from(x) * Ivl::from(x))
        .fold(Ivl::from(0.0), |s, x| s + x)
        .sqrt()
        .hi;
    let mut along = Poly::new();
    for (ne, &de) in n.iter().zip(&dir) {
        add_into(&mut along, ne, Ivl::from(de));
    }
    let n_lo = lower_bound(&along);
    let finite = [w_lo, w_hi, dir_len, n_lo].iter().all(|x| x.is_finite());
    let positive = w_lo > 0.0 && n_lo > 0.0 && dir_len > 0.0;
    if !finite || !positive {
        return false;
    }
    // |g'| (in s) = |N| / W^2 >= (N . n)_lo / (|n| W_hi^2).
    let (w_lo, w_hi) = (Ivl::from(w_lo), Ivl::from(w_hi));
    let speed = Ivl::from(n_lo) / (Ivl::from(dir_len) * w_hi * w_hi);
    let speed_lo = Ivl::from(speed.lo);
    let tol = match bound {
        ImageBound::Speed(tol) => {
            // In t = m + h s: d/dt = (d/ds) / h, with h rounded up.
            let in_t = (speed_lo / h).lo;
            return in_t.is_finite() && in_t >= tol;
        }
        ImageBound::Radius(tol) => tol,
    };
    let nd: [Poly; 3] = n.each_ref().map(|ne| deriv(ne));
    // N x N': g' x g'' = (N x N') / W^4, the tangential part cancelled in the coefficients.
    let cross_of = |i: usize, j: usize| {
        let (Some(ni), Some(nj), Some(ndi), Some(ndj)) = (n.get(i), n.get(j), nd.get(i), nd.get(j))
        else {
            return Ivl::whole();
        };
        let mut c = mul(ni, ndj);
        add_into(&mut c, &mul(nj, ndi), Ivl::from(-1.0));
        Ivl::from(upper_magnitude(&c))
    };
    let [x, y, z] = [cross_of(1, 2), cross_of(2, 0), cross_of(0, 1)];
    let cross_hi = (x * x + y * y + z * z).sqrt().hi;
    if !cross_hi.is_finite() {
        return false;
    }
    // radius = |g'|^3 / |g' x g''| >= (|N|_lo / W_hi^2)^3 / (|N x N'|_hi / W_lo^4).
    let turn = Ivl::from(cross_hi) / (w_lo * w_lo * w_lo * w_lo);
    let lhs = (speed_lo * speed_lo * speed_lo).lo;
    let rhs = (Ivl::from(tol) * Ivl::from(turn.hi)).hi;
    lhs.is_finite() && rhs.is_finite() && lhs >= rhs
}

/// The product of two polynomials.
fn mul(a: &[Ivl], b: &[Ivl]) -> Poly {
    if a.is_empty() || b.is_empty() {
        return Poly::new();
    }
    let mut out = vec![Ivl::from(0.0); a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (o, &y) in out.iter_mut().skip(i).zip(b) {
            *o = *o + x * y;
        }
    }
    out
}

/// `acc += c p`.
fn add_into(acc: &mut Poly, p: &[Ivl], c: Ivl) {
    if acc.len() < p.len() {
        acc.resize(p.len(), Ivl::from(0.0));
    }
    for (o, &x) in acc.iter_mut().zip(p) {
        *o = *o + c * x;
    }
}

/// The derivative in `s`.
fn deriv(p: &[Ivl]) -> Poly {
    p.iter()
        .enumerate()
        .skip(1)
        .map(|(j, &x)| x * Ivl::from(j as f64))
        .collect()
}

/// The values over `s` in `[-1, 1]`: the constant term widened by the other terms'
/// magnitudes.
fn range(p: &[Ivl]) -> Ivl {
    let rest = p
        .iter()
        .skip(1)
        .fold(Ivl::from(0.0), |s, x| s + Ivl::from(x.mag()));
    let c0 = p.first().copied().unwrap_or_else(|| Ivl::from(0.0));
    Ivl::checked((c0 - rest).lo, (c0 + rest).hi)
}

/// A lower bound of the values over `s` in `[-1, 1]` (NaN where not finite).
fn lower_bound(p: &[Ivl]) -> f64 {
    range(p).lo
}

/// An upper bound of the magnitudes over `s` in `[-1, 1]`.
fn upper_magnitude(p: &[Ivl]) -> f64 {
    p.iter()
        .fold(Ivl::from(0.0), |s, x| s + Ivl::from(x.mag()))
        .hi
}

#[cfg(test)]
mod tests;
