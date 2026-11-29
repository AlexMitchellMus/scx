// Written for solidcorex. Apache-2.0.
//! A freeform face's silhouette, traced and certified (research 74 HL4, on research 73's field path).
//!
//! **The field.** A NURBS surface over one Bézier cell is `S = H / W` on the unit square
//! `(s, t)`. Its normal is along `S_s × S_t = M / W³`, where
//!
//! ```text
//! M = W (H_s × H_t) + W_t (H × H_s) + W_s (H_t × H)       (M = H_s × H_t when W = 1)
//! ```
//!
//! so the silhouette under the sight `d`, `n · d = 0`, is the zero set of the polynomial
//! `g = M · d`, of degrees `(3p - 1, 3q - 1)` (`(2p - 1, 2q - 1)` when polynomial), built in
//! Bernstein form with a bound of every coefficient's rounding ([`Bounded`]). The control
//! data are themselves within `gamma(32 + 8 (p + q))` of the surface's exact ones relative
//! to their size (as `scx-ssi`'s nets: an insertion is a convex combination of two
//! roundings), and `g` is cubic in them, so its bound grows by three times that relative
//! change of the largest value `g`'s terms can take.
//!
//! **Poles.** Where a cell's net collapses a whole row or column to a point (a sphere's
//! pole), `S_s × S_t` vanishes along that edge and so does `g`, which would read as a curve
//! running along the edge. The collapsed points are made one (they are within the control
//! data's rounding of one) and `g` is divided by `t` or `1 - t` (`s`, `1 - s`) exactly in
//! Bernstein form: the quotient has the same zeros inside the cell and the edge is no
//! longer a zero.
//!
//! **Subdivision.** Each cell's square is classified as `scx-ssi`'s field path does:
//!
//! - every coefficient of `g` past its bound and of one sign: no silhouette there (the
//!   normal cone misses the plane normal to the sight), dropped;
//! - every coefficient within its bound: the square is seen edge-on, refused
//!   ([`Refusal::EdgeOn`]);
//! - an edge of the square on the face's parameter rim within the bound: the silhouette may
//!   run along the rim, refused ([`Refusal::AlongEdge`]);
//! - `g_t` (or `g_s`) of one sign: at most one root on each column (row), a graph square;
//! - otherwise split in four, down to a square smaller than a sixteenth of the accuracy,
//!   where it is refused ([`Refusal::Unresolved`]).
//!
//! **Assembly.** Each graph square's edges are cut at every graph square's corners, each
//! edge segment's crossings are its 1D restriction's certified roots (shared by the squares
//! on both sides), and a square whose crossings do not make a graph is split again. A graph
//! square's arcs pair its crossings in order along the graph's parameter.
//!
//! **Certificate.** On each arc, vertices are placed on the columns at equal steps of the
//! graph's parameter, each column's root found by bisection. A vertex's distance from the
//! silhouette is `(|g| + rounding) / min |g_t|` in the column's parameter, times the
//! column's length and the bound of `|S_t|`; the chord's sag is `k h² / 8`, where `k` bounds
//! the curve's second derivative from the bounds of `g`'s second partials and of the
//! surface's. The step makes the sag at most half the accuracy. A curve is the union of the
//! arcs, linked through their crossings within a cell and by place across cells; its
//! `deviation` is the largest vertex distance plus the sag, both ways (the silhouette
//! between two vertices is a graph over the chord).
//!
//! **Completeness.** Every square is dropped by its sign or traced, so no piece of the
//! silhouette is missed, however small; there is no sampling grid.

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_algo::bernstein::{Bernstein2, Bounded, Half, Poly3, RootLimits, bernstein_roots};
use scx_brep::{EdgeId, UvSide};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::error::HlrError;
use crate::silhouette::{Exactness, OnFace, Run, Silhouette, SilhouetteCurve, Undecided, Why};
use crate::tolerance::{ROUNDING, Tolerances};
use crate::view::{View, place_point};

/// The finest square: `2^-MAX_LEVEL` of the cell. Grid coordinates are integers at this
/// scale, so every square's corners are exact.
const MAX_LEVEL: u32 = 48;

/// The most vertices one arc of one square may need before the square is split instead.
const MAX_VERTICES: usize = 4096;

/// `2^MAX_LEVEL`, the grid's scale.
const SCALE: f64 = (1_u64 << MAX_LEVEL) as f64;

// ---------------------------------------------------------------------------------------
// The public face of the trace.

/// One traced silhouette curve: a polyline on the surface, certified within `deviation` of
/// the surface's silhouette both ways, with its image in the surface's uv.
///
/// The parameter is the chord length along the 3D polyline, from 0; the uv curve shares the
/// knots, so both give the same point's place at one parameter.
#[derive(Debug, Clone, PartialEq)]
pub struct TracedSilhouette {
    curve: Arc<NurbsCurve<3>>,
    uv: Arc<NurbsCurve<2>>,
    closed: bool,
    deviation: Length,
    range: Extent1d,
}

impl TracedSilhouette {
    /// The polyline in space, of degree 1.
    #[must_use]
    pub fn curve(&self) -> &Arc<NurbsCurve<3>> {
        &self.curve
    }

    /// The polyline in the surface's uv, over the same knots.
    #[must_use]
    pub fn uv(&self) -> &Arc<NurbsCurve<2>> {
        &self.uv
    }

    /// Whether the curve is a loop (its last point is its first).
    #[must_use]
    pub const fn closed(&self) -> bool {
        self.closed
    }

    /// How far any point of the curve may stand from the silhouette, and any point of the
    /// silhouette from the curve.
    #[must_use]
    pub const fn deviation(&self) -> Length {
        self.deviation
    }

    /// The parameter range, `[0, length]`.
    #[must_use]
    pub const fn range(&self) -> Extent1d {
        self.range
    }

    /// The curve's length: its parameter's end.
    #[must_use]
    pub fn length(&self) -> f64 {
        self.range().max()
    }

    /// The point at `t`, clamped to the range.
    #[must_use]
    pub fn point(&self, t: f64) -> Point3 {
        let [x, y, z] = lerp_at(self.curve.knots(), self.curve.points(), t);
        Point3::new(x, y, z)
    }

    /// The uv at `t`, clamped to the range.
    #[must_use]
    pub fn uv_at(&self, t: f64) -> Point2 {
        let [x, y] = lerp_at(self.uv.knots(), self.uv.points(), t);
        Point2::new(x, y)
    }

    /// The nearest parameter to `p` and its distance.
    pub(crate) fn locate(&self, p: Point3) -> (f64, f64) {
        let knots = self.curve.knots();
        let pts = self.curve.points();
        let mut best = (0.0, f64::INFINITY);
        for (k, w) in pts.windows(2).enumerate() {
            let (Some(a), Some(b), Some(&ta), Some(&tb)) =
                (w.first(), w.last(), knots.get(k + 1), knots.get(k + 2))
            else {
                continue;
            };
            let (a, b) = (to_point(*a), to_point(*b));
            let ab = b - a;
            let l2 = ab.length_squared();
            let lam = if l2 > 0.0 {
                ((p - a).dot(ab) / l2).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let q = a + ab * lam;
            let d = p.distance(q);
            if d < best.1 {
                best = (ta + (tb - ta) * lam, d);
            }
        }
        best
    }

    /// The same curve on the body placed by `frame`.
    pub(crate) fn placed(&self, frame: &Frame) -> Option<Self> {
        let pts: Vec<[f64; 3]> = self
            .curve
            .points()
            .iter()
            .map(|&p| {
                let q = place_point(frame, to_point(p));
                [q.x, q.y, q.z]
            })
            .collect();
        let kv = KnotVector::new(1, self.curve.knots().to_vec()).ok()?;
        let curve = NurbsCurve::new(kv, pts, None).ok()?;
        Some(Self {
            curve: Arc::new(curve),
            ..self.clone()
        })
    }
}

/// Why a surface's silhouette is not traced, and where.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Refused {
    /// The reason.
    pub why: Refusal,
    /// A point of the surface where it arose.
    pub at: Point3,
}

/// Why a surface's silhouette is not traced.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Refusal {
    /// A part of the surface is seen edge-on: its normal is normal to the sight over a whole
    /// region (a plane or a cylinder along the sight), which is all silhouette.
    EdgeOn,
    /// The silhouette may run along the rim of the traced parameters, where its pieces
    /// cannot be told from the rim.
    AlongEdge,
    /// The silhouette is not resolved within the accuracy: a singular point (a crossing or
    /// a cusp of the silhouette in uv) or two branches closer than the accuracy.
    Unresolved,
    /// The surface has no Bézier form over a cell (a weight not positive, a value not
    /// finite).
    NoForm,
}

/// The silhouette of `surface` over `over` (inside its domain) under the sight `sight`:
/// each curve certified within the accuracy (its deviation is at most `accuracy`, with
/// rounding), every piece of the silhouette in `over` found. A curve ending on the rim of
/// `over` is open there; one inside is closed.
///
/// Charges one unit of the budget per square classified.
///
/// # Errors
///
/// [`HlrError::Exhausted`] and [`HlrError::Stopped`]. A surface whose silhouette is not
/// resolved is `Ok(Err(_))`.
pub fn trace_silhouettes(
    surface: &Surface,
    over: &Extent2d,
    sight: UnitVec3,
    accuracy: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<Vec<TracedSilhouette>, Refused>, HlrError> {
    let tol = accuracy.length().mm();
    let refused = |why, at| Ok(Err(Refused { why, at }));
    let Ok(whole) = surface.to_nurbs(over) else {
        return refused(Refusal::NoForm, surface.point(over.mid()));
    };
    let us = breaks(&whole, ParamAxis::U, over.x_min(), over.x_max());
    let vs = breaks(&whole, ParamAxis::V, over.y_min(), over.y_max());
    let d = *sight;
    let mut arcs = Vec::new();
    let mut ports = BTreeMap::new();
    let mut id = 0;
    for (&u0, &u1) in us.iter().zip(us.iter().skip(1)) {
        for (&v0, &v1) in vs.iter().zip(vs.iter().skip(1)) {
            let Some(uv) = Extent2d::from_bounds(u0, v0, u1, v1) else {
                continue;
            };
            let at = surface.point(uv.mid());
            let Some(g) = field(surface, &uv, d) else {
                return refused(Refusal::NoForm, at);
            };
            let Some((j, d2)) = derivative_bounds(surface, &uv) else {
                return refused(Refusal::NoForm, at);
            };
            let cell = Cell {
                id,
                s: surface,
                uv,
                tol,
                floor: tol / 64.0,
                g,
                j,
                d2,
                rim: [
                    u0 <= over.x_min(),
                    u1 >= over.x_max(),
                    v0 <= over.y_min(),
                    v1 >= over.y_max(),
                ],
            };
            id += 1;
            match trace_cell(&cell, budget, stop)? {
                Ok((a, p)) => {
                    arcs.extend(a);
                    ports.extend(p);
                }
                Err(r) => return Ok(Err(r)),
            }
        }
    }
    let chains = match link(surface, over, &arcs, &ports) {
        Ok(c) => c,
        Err(r) => return Ok(Err(r)),
    };
    let mut out = Vec::with_capacity(chains.len());
    for chain in chains {
        if let Some(t) = output(surface, chain) {
            out.push(t);
        }
    }
    Ok(Ok(out))
}

/// The distinct knots of `n` along `axis` strictly inside `[lo, hi]`, with the ends.
fn breaks(n: &NurbsSurface<3>, axis: ParamAxis, lo: f64, hi: f64) -> Vec<f64> {
    let mut out = vec![lo];
    for (k, _) in n.knot_vector(axis).breakpoints() {
        if k > lo && k < hi && out.last().is_some_and(|&l| k > l) {
            out.push(k);
        }
    }
    out.push(hi);
    out
}

fn to_point(p: [f64; 3]) -> Point3 {
    let [x, y, z] = p;
    Point3::new(x, y, z)
}

/// The point at `t` of the degree-1 curve of `knots` (`[t0, t0, t1, .., tn, tn]`) and
/// `pts`, clamped.
fn lerp_at<const D: usize>(knots: &[f64], pts: &[[f64; D]], t: f64) -> [f64; D] {
    let inner = knots.get(1..knots.len().saturating_sub(1)).unwrap_or(&[]);
    let (Some(&lo), Some(&hi)) = (inner.first(), inner.last()) else {
        return pts.first().copied().unwrap_or([0.0; D]);
    };
    let t = t.clamp(lo, hi);
    // The segment `k` from `inner[k]` to `inner[k + 1]`.
    let k = inner
        .partition_point(|&x| x <= t)
        .saturating_sub(1)
        .min(inner.len().saturating_sub(2));
    let (Some(&a), Some(&b), Some(pa), Some(pb)) =
        (inner.get(k), inner.get(k + 1), pts.get(k), pts.get(k + 1))
    else {
        return pts.first().copied().unwrap_or([0.0; D]);
    };
    let lam = if b > a { (t - a) / (b - a) } else { 0.0 };
    let mut out = [0.0; D];
    for (o, (x, y)) in out.iter_mut().zip(pa.iter().zip(pb)) {
        *o = lerp(*x, *y, lam);
    }
    out
}

// ---------------------------------------------------------------------------------------
// The field of one cell.

/// `x` raised past the rounding of the few operations that computed it from nonnegative
/// terms, and past underflow (as `scx-ssi`'s nets).
fn up(x: f64) -> f64 {
    x * (1.0 + gamma(16)) + f64::MIN_POSITIVE
}

/// The field `g = M · d` of `s` over the cell `uv` (module docs), with every collapsed edge
/// divided out; `None` when the cell has no single-patch form with positive weights.
fn field(s: &Surface, uv: &Extent2d, d: Vec3) -> Option<Bounded> {
    let n = s.to_nurbs(uv).ok()?;
    if n.domain() != *uv {
        return None;
    }
    let (p, q) = (n.degree(ParamAxis::U), n.degree(ParamAxis::V));
    if p == 0 || q == 0 || !single_span(n.knots(ParamAxis::U), p) {
        return None;
    }
    if !single_span(n.knots(ParamAxis::V), q) {
        return None;
    }
    let net = n.points();
    if net.nrows() != p + 1 || net.ncols() != q + 1 {
        return None;
    }
    let mut pts: Vec<[f64; 3]> = net.points().to_vec();
    let ws: Vec<f64> = n
        .weights()
        .map_or_else(|| vec![1.0; pts.len()], |w| w.points().to_vec());
    if ws.len() != pts.len() || ws.iter().any(|&w| w.is_nan() || w <= 0.0 || !w.is_finite()) {
        return None;
    }
    let reach = pts.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
    if !reach.is_finite() {
        return None;
    }
    let eps = gamma(32 + 8 * (p + q));
    // The collapsed edges: `[s = 0, s = 1, t = 0, t = 1]`.
    let collapsed = snap_collapsed(&mut pts, p, q, up(eps * reach));
    let rational = ws.iter().any(|&w| w != 1.0);
    let coord = |k: usize| -> Option<Bounded> {
        let c: Vec<f64> = pts
            .iter()
            .zip(&ws)
            .map(|(x, &w)| x.get(k).map(|v| v * w))
            .collect::<Option<_>>()?;
        Some(Bounded::exact(Bernstein2::new(p, q, c).ok()?))
    };
    let h = Poly3::new(coord(0)?, coord(1)?, coord(2)?);
    let h_max = [&h.x, &h.y, &h.z]
        .iter()
        .fold(0.0_f64, |m, b| m.max(b.f.max_abs_coefficient()));
    let w_max = ws.iter().copied().fold(0.0_f64, f64::max);
    let (hs, ht) = (h.deriv_u(), h.deriv_v());
    let dot = |m: &Poly3<Bounded>| -> Option<Bounded> {
        m.x.scale(d.x)
            .add_scaled(&m.y, d.y)
            .ok()?
            .add_scaled(&m.z, d.z)
            .ok()
    };
    let pq = (p * q) as f64;
    let (mut g, shift) = if rational {
        let w = Bounded::exact(Bernstein2::new(p, q, ws.clone()).ok()?);
        let (w_s, w_t) = (w.deriv_u(), w.deriv_v());
        let a = dot(&hs.cross(&ht).ok()?.mul_each(&w).ok()?)?;
        let b = dot(&h.cross(&hs).ok()?.mul_each(&w_t).ok()?)?;
        let c = dot(&ht.cross(&h).ok()?.mul_each(&w_s).ok()?)?;
        // Each component of `M` is at most `24 p q max W max|H|²` (each derivative's
        // coefficient at most twice the degree times the largest), `g` at most `sqrt 3`
        // times that, and cubic in the control data.
        let size = 24.0 * 3.0_f64.sqrt() * pq * w_max * h_max * h_max;
        (a.add(&b).ok()?.add(&c).ok()?, up(3.1 * eps * size))
    } else {
        let size = 8.0 * 3.0_f64.sqrt() * pq * h_max * h_max;
        (dot(&hs.cross(&ht).ok()?)?, up(2.1 * eps * size))
    };
    g.err = up(g.err + shift);
    let [s0, s1, t0, t1] = collapsed;
    if t0 {
        g = divide(&g, false, false)?;
    }
    if t1 {
        g = divide(&g, false, true)?;
    }
    if s0 {
        g = divide(&g, true, false)?;
    }
    if s1 {
        g = divide(&g, true, true)?;
    }
    g.is_finite().then_some(g)
}

/// Which edges of the `(p + 1) x (q + 1)` net `pts` are collapsed to a point within `near`
/// (`[s = 0, s = 1, t = 0, t = 1]`), each made one point.
fn snap_collapsed(pts: &mut [[f64; 3]], p: usize, q: usize, near: f64) -> [bool; 4] {
    let cols = q + 1;
    let edges: [Vec<usize>; 4] = [
        (0..=q).collect(),
        (0..=q).map(|j| p * cols + j).collect(),
        (0..=p).map(|i| i * cols).collect(),
        (0..=p).map(|i| i * cols + q).collect(),
    ];
    let mut out = [false; 4];
    for (flag, idx) in out.iter_mut().zip(&edges) {
        let Some(first) = idx.first().and_then(|&k| pts.get(k)).copied() else {
            continue;
        };
        let one = idx.iter().all(|&k| {
            pts.get(k)
                .is_some_and(|x| x.iter().zip(&first).all(|(a, b)| (a - b).abs() <= near))
        });
        if one {
            *flag = true;
            for &k in idx {
                if let Some(x) = pts.get_mut(k) {
                    *x = first;
                }
            }
        }
    }
    out
}

/// `g` divided by `s` or `1 - s` (`along_s`) or `t` or `1 - t`, `far` for the `1 -`
/// factor: `g`'s coefficients on that edge are zero in exact arithmetic (the edge is
/// collapsed), and `c t = sum c_j B_j` gives `c'_(j-1) = c_j n / j` (for `1 - t`,
/// `c'_j = c_j n / (n - j)`): each coefficient times at most `n`, two roundings. `None` when
/// the degree is zero or an edge coefficient is past its bound (the edge is no zero).
fn divide(g: &Bounded, along_s: bool, far: bool) -> Option<Bounded> {
    let src = if along_s { transpose(g)? } else { g.clone() };
    let (du, dv) = src.f.degrees();
    if dv == 0 {
        return None;
    }
    let c = src.f.coefficients();
    let n = dv as f64;
    let mut out = Vec::with_capacity((du + 1) * dv);
    for i in 0..=du {
        let edge = *c.get(i * (dv + 1) + if far { dv } else { 0 })?;
        if edge.abs() > src.err {
            return None;
        }
        for j in 0..dv {
            let (k, m) = if far {
                (j, n - j as f64)
            } else {
                (j + 1, (j + 1) as f64)
            };
            out.push(*c.get(i * (dv + 1) + k)? * n / m);
        }
    }
    let f = Bernstein2::new(du, dv - 1, out).ok()?;
    let err = up(n * src.err + gamma(2) * f.max_abs_coefficient());
    let q = Bounded { f, err };
    if along_s { transpose(&q) } else { Some(q) }
}

/// A knot vector of one span over its domain.
fn single_span(knots: &[f64], p: usize) -> bool {
    let (lo, hi) = knots.split_at(knots.len().min(p + 1));
    knots.len() == 2 * (p + 1)
        && lo.windows(2).all(|w| w.first() == w.last())
        && hi.windows(2).all(|w| w.first() == w.last())
}

/// `|S_u|`, `|S_v|` and the largest second partial over `uv`, upper bounds.
fn derivative_bounds(s: &Surface, uv: &Extent2d) -> Option<([f64; 2], f64)> {
    let n = s.to_nurbs(uv).ok()?;
    let jet = n
        .partials_over::<2>(
            [
                Ivl::new(uv.x_min(), uv.x_max()),
                Ivl::new(uv.y_min(), uv.y_max()),
            ],
            0,
            About::Middle,
        )
        .ok()?;
    let norm = |v: Option<[Ivl; 3]>| v.map(|[x, y, z]| Vec3::new(x, y, z).norm().hi);
    let ju = norm(jet.get(1, 0))?;
    let jv = norm(jet.get(0, 1))?;
    let d2 = norm(jet.get(2, 0))?
        .max(norm(jet.get(1, 1))?)
        .max(norm(jet.get(0, 2))?);
    (ju.is_finite() && jv.is_finite() && d2.is_finite()).then_some(([up(ju), up(jv)], up(d2)))
}

// ---------------------------------------------------------------------------------------
// Small Bernstein tools (as `scx-ssi`'s field path).

/// `+1` or `-1` when every value of `b` over the square is strictly of that sign, past its
/// rounding bound; `None` otherwise.
fn strict_sign(b: &Bounded) -> Option<i8> {
    let lo = (Ivl::from(b.f.min_coefficient()) - Ivl::from(b.err)).lo;
    let hi = (Ivl::from(b.f.max_coefficient()) + Ivl::from(b.err)).hi;
    if lo > 0.0 {
        Some(1)
    } else if hi < 0.0 {
        Some(-1)
    } else {
        None
    }
}

/// Whether every coefficient of `b` is within its bound of zero.
fn within(b: &Bounded) -> bool {
    b.f.max_abs_coefficient() <= b.err
}

/// An interval holding every value of `b` over the square.
fn range(b: &Bounded) -> Ivl {
    Ivl::new(
        (Ivl::from(b.f.min_coefficient()) - Ivl::from(b.err)).lo,
        (Ivl::from(b.f.max_coefficient()) + Ivl::from(b.err)).hi,
    )
}

/// `b` with its parameters exchanged (no arithmetic).
fn transpose(b: &Bounded) -> Option<Bounded> {
    let (du, dv) = b.f.degrees();
    let c = b.f.coefficients();
    let mut out = Vec::with_capacity(c.len());
    for j in 0..=dv {
        for i in 0..=du {
            out.push(*c.get(i * (dv + 1) + j)?);
        }
    }
    Some(Bounded {
        f: Bernstein2::new(dv, du, out).ok()?,
        err: b.err,
    })
}

/// The value at `t` of the 1D Bernstein polynomial `c` (de Casteljau).
fn eval1(c: &[f64], t: f64) -> f64 {
    let mut w = c.to_vec();
    let n = w.len();
    for level in 1..n {
        for k in 0..n - level {
            if let (Some(&a), Some(&b)) = (w.get(k), w.get(k + 1))
                && let Some(x) = w.get_mut(k)
            {
                *x = (1.0 - t) * a + t * b;
            }
        }
    }
    w.first().copied().unwrap_or(0.0)
}

/// The two halves of the 1D polynomial `c` split at `t`, each on `[0, 1]`.
fn split1(c: &[f64], t: f64) -> (Vec<f64>, Vec<f64>) {
    let mut w = c.to_vec();
    let n = w.len();
    let mut left = Vec::with_capacity(n);
    let mut right = Vec::with_capacity(n);
    left.extend(w.first().copied());
    right.extend(w.last().copied());
    for level in 1..n {
        for k in 0..n - level {
            if let (Some(&a), Some(&b)) = (w.get(k), w.get(k + 1))
                && let Some(x) = w.get_mut(k)
            {
                *x = (1.0 - t) * a + t * b;
            }
        }
        left.extend(w.first().copied());
        right.extend(w.get(n - level - 1).copied());
    }
    right.reverse();
    (left, right)
}

/// The 1D polynomial `c` on `[a, b]` of `[0, 1]`, reparametrised to `[0, 1]`.
fn restrict1(c: &[f64], a: f64, b: f64) -> Vec<f64> {
    let mut p = c.to_vec();
    if a > 0.0 {
        p = split1(&p, a).1;
    }
    if b < 1.0 {
        p = split1(&p, (b - a) / (1.0 - a)).0;
    }
    p
}

/// The row `i` (fixed first parameter index) of a 2D coefficient array.
fn row(b: &Bernstein2, i: usize) -> Vec<f64> {
    let (_, dv) = b.degrees();
    b.coefficients()
        .iter()
        .skip(i * (dv + 1))
        .take(dv + 1)
        .copied()
        .collect()
}

/// The column `j` (fixed second parameter index).
fn column(b: &Bernstein2, j: usize) -> Vec<f64> {
    let (_, dv) = b.degrees();
    b.coefficients()
        .iter()
        .skip(j)
        .step_by(dv + 1)
        .copied()
        .collect()
}

/// The 1D polynomial in the second parameter at first parameter `s`.
fn at_first(b: &Bernstein2, s: f64) -> Vec<f64> {
    let (_, dv) = b.degrees();
    (0..=dv).map(|j| eval1(&column(b, j), s)).collect()
}

/// The 1D polynomial in the first parameter at second parameter `t`.
fn at_second(b: &Bernstein2, t: f64) -> Vec<f64> {
    let (du, _) = b.degrees();
    (0..=du).map(|i| eval1(&row(b, i), t)).collect()
}

/// A bound of the rounding of evaluating or restricting `b` by de Casteljau along `levels`
/// levels.
fn casteljau_err(b: &Bounded, levels: usize) -> f64 {
    up(b.err + gamma(3 * levels + 6) * b.f.max_abs_coefficient())
}

fn lerp(a: f64, b: f64, s: f64) -> f64 {
    if s == 0.0 {
        a
    } else if s == 1.0 {
        b
    } else {
        a + (b - a) * s
    }
}

// ---------------------------------------------------------------------------------------
// One cell.

/// A square of a cell: corner `(i, j)` and side `2^-level`, in grid units of the cell's
/// unit square (`s` along u).
#[derive(Clone, Debug)]
struct Square {
    i: u64,
    j: u64,
    level: u32,
    g: Bounded,
}

impl Square {
    const fn side(&self) -> u64 {
        1_u64 << (MAX_LEVEL - self.level)
    }

    /// The corners in grid units: `[s0, s1, t0, t1]`.
    const fn grid(&self) -> [u64; 4] {
        let h = self.side();
        [self.i, self.i + h, self.j, self.j + h]
    }
}

/// How a square is taken.
enum Class {
    Drop,
    /// A graph over `s` (`true`: `g_t` signed) or over `t`.
    Graph(bool),
    Split,
}

/// A port: one crossing of the zero set with an edge segment, shared by the squares on
/// both sides of the segment.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct PortKey {
    cell: usize,
    /// Along a line of constant `t` (`true`) or of constant `s`.
    horizontal: bool,
    line: u64,
    a: u64,
    b: u64,
    index: usize,
}

/// A crossing as an arc's end sees it.
#[derive(Clone, Copy, Debug)]
struct Crossing {
    key: PortKey,
    along: f64,
    st: [f64; 2],
}

/// A traced arc: its vertices in uv with each one's distance bound (3D), its ends' ports
/// and its chord sag bound.
#[derive(Clone, Debug)]
struct ArcOut {
    verts: Vec<(Point2, f64)>,
    ports: [PortKey; 2],
    sag: f64,
}

/// The fixed data of one cell's trace.
struct Cell<'a> {
    id: usize,
    s: &'a Surface,
    uv: Extent2d,
    tol: f64,
    floor: f64,
    g: Bounded,
    /// `|S_u|` and `|S_v|` over the cell, upper bounds.
    j: [f64; 2],
    /// The largest second partial's length over the cell.
    d2: f64,
    /// Which of the cell's edges (`s = 0`, `s = 1`, `t = 0`, `t = 1`) lie on the rim.
    rim: [bool; 4],
}

type Segment = Option<Vec<f64>>;

/// Segment crossings and grid-point signs, computed once each.
#[derive(Default)]
struct Memo {
    segments: BTreeMap<(bool, u64, u64, u64), Segment>,
    signs: BTreeMap<(u64, u64), bool>,
}

/// What a cell gives: its arcs and its ports' places and slacks.
type CellOut = (Vec<ArcOut>, BTreeMap<PortKey, (Point2, f64)>);

impl Cell<'_> {
    fn u_at(&self, s: f64) -> f64 {
        lerp(self.uv.x_min(), self.uv.x_max(), s)
    }

    fn v_at(&self, t: f64) -> f64 {
        lerp(self.uv.y_min(), self.uv.y_max(), t)
    }

    fn uv_at(&self, st: [f64; 2]) -> Point2 {
        let [s, t] = st;
        Point2::new(self.u_at(s), self.v_at(t))
    }

    fn square_mid(&self, q: &Square) -> Point3 {
        let [s0, s1, t0, t1] = q.grid().map(|x| x as f64 / SCALE);
        self.s.point(self.uv_at([0.5 * (s0 + s1), 0.5 * (t0 + t1)]))
    }

    /// The square's size in space, an estimate from the partials' bounds.
    fn size(&self, q: &Square) -> f64 {
        let side = q.side() as f64 / SCALE;
        let [ju, jv] = self.j;
        side * (ju * self.uv.x_length() + jv * self.uv.y_length())
    }

    fn refuse(&self, why: Refusal, q: &Square) -> Refused {
        Refused {
            why,
            at: self.square_mid(q),
        }
    }

    /// Classifies a square (module docs).
    fn classify(
        &self,
        q: &Square,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Result<Class, Refused>, HlrError> {
        budget.charge(1)?;
        stop.check()?;
        if strict_sign(&q.g).is_some() {
            return Ok(Ok(Class::Drop));
        }
        if within(&q.g) {
            return Ok(Err(self.refuse(Refusal::EdgeOn, q)));
        }
        if self.runs_along_the_rim(q) {
            return Ok(Err(self.refuse(Refusal::AlongEdge, q)));
        }
        Ok(Ok(if strict_sign(&q.g.deriv_v()).is_some() {
            Class::Graph(true)
        } else if strict_sign(&q.g.deriv_u()).is_some() {
            Class::Graph(false)
        } else {
            Class::Split
        }))
    }

    /// Whether `g` is within its bound all along an edge of `q` on the rim: the curve may
    /// then run along the rim, where the sign at the grid points (zero counted positive)
    /// cannot see it. The edge's coefficients are the square's own: no arithmetic.
    fn runs_along_the_rim(&self, q: &Square) -> bool {
        let [s0, s1, t0, t1] = q.grid();
        let end = 1_u64 << MAX_LEVEL;
        let (du, dv) = q.g.f.degrees();
        let edges = [
            row(&q.g.f, 0),
            row(&q.g.f, du),
            column(&q.g.f, 0),
            column(&q.g.f, dv),
        ];
        let on = [s0 == 0, s1 == end, t0 == 0, t1 == end];
        edges
            .iter()
            .zip(on)
            .zip(self.rim)
            .any(|((e, on), rim)| on && rim && e.iter().all(|c| c.abs() <= q.g.err))
    }

    /// The sign of `g` at grid point `(s, t)` (zero counted positive), one value per point.
    fn sign(&self, memo: &mut Memo, s: u64, t: u64) -> bool {
        *memo
            .signs
            .entry((s, t))
            .or_insert_with(|| self.g.f.eval(s as f64 / SCALE, t as f64 / SCALE) >= 0.0)
    }

    /// The crossings of the segment `[a, b]` of the line `line` (grid units), along it.
    fn segment(&self, memo: &mut Memo, horizontal: bool, line: u64, a: u64, b: u64) -> Segment {
        if let Some(s) = memo.segments.get(&(horizontal, line, a, b)) {
            return s.clone();
        }
        let ends = if horizontal {
            [self.sign(memo, a, line), self.sign(memo, b, line)]
        } else {
            [self.sign(memo, line, a), self.sign(memo, line, b)]
        };
        let out = self.crossings(horizontal, line, a, b, ends);
        memo.segments.insert((horizontal, line, a, b), out.clone());
        out
    }

    fn crossings(&self, horizontal: bool, line: u64, a: u64, b: u64, ends: [bool; 2]) -> Segment {
        let c = line as f64 / SCALE;
        let (fa, fb) = (a as f64 / SCALE, b as f64 / SCALE);
        let full = if horizontal {
            at_second(&self.g.f, c)
        } else {
            at_first(&self.g.f, c)
        };
        let e = restrict1(&full, fa, fb);
        let (du, dv) = self.g.f.degrees();
        let err = casteljau_err(&self.g, 2 * (du + dv));
        let parity = ends.first() != ends.last();
        let lo = e.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = e.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if lo > err || hi < -err {
            return (!parity).then(Vec::new);
        }
        // The window within which a root is taken at the segment's end: a quarter of the
        // accuracy along the edge.
        let (jac, len) = if horizontal {
            (self.j.first().copied()?, self.uv.x_length())
        } else {
            (self.j.get(1).copied()?, self.uv.y_length())
        };
        let span = (fb - fa) * len * jac;
        let w = if span > 0.0 {
            (0.25 * self.tol / span).min(0.125)
        } else {
            0.125
        };
        let roots = bernstein_roots(&e, 0.0, 1.0, RootLimits::DEFAULT);
        let mut near_end = [false; 2];
        let mut inner = Vec::new();
        for &x in &roots.places {
            if x < w {
                near_end[0] = true;
            } else if x > 1.0 - w {
                near_end[1] = true;
            } else {
                inner.push(x);
            }
        }
        let mut local = if roots.isolated {
            inner
        } else {
            match (inner.first(), inner.last()) {
                (Some(&p), Some(&q)) if q - p <= 2.0 * w => {
                    if parity {
                        vec![0.5 * (p + q)]
                    } else {
                        Vec::new()
                    }
                }
                (None, _) | (_, None) => Vec::new(),
                _ => return None,
            }
        };
        if local.len() % 2 != usize::from(parity) {
            let (c0, c1) = (e.first()?.abs(), e.last()?.abs());
            let at_start = match near_end {
                [true, false] => true,
                [false, true] => false,
                _ => c0 <= c1,
            };
            let small = if at_start { c0 } else { c1 };
            if !(near_end[0] || near_end[1] || small <= 4.0 * err) {
                return None;
            }
            if at_start {
                local.insert(0, 0.0);
            } else {
                local.push(1.0);
            }
        }
        Some(local.into_iter().map(|x| lerp(fa, fb, x)).collect())
    }

    /// The cut points of each grid line: every graph square's corners on it.
    fn cuts(graph: &[(Square, bool)]) -> BTreeMap<(bool, u64), Vec<u64>> {
        let mut cuts: BTreeMap<(bool, u64), Vec<u64>> = BTreeMap::new();
        for (q, _) in graph {
            let [s0, s1, t0, t1] = q.grid();
            for t in [t0, t1] {
                cuts.entry((true, t)).or_default().extend([s0, s1]);
            }
            for s in [s0, s1] {
                cuts.entry((false, s)).or_default().extend([t0, t1]);
            }
        }
        for v in cuts.values_mut() {
            v.sort_unstable();
            v.dedup();
        }
        cuts
    }

    /// The crossings of one square's edge `[a, b]` on `line`, in order along it.
    fn edge(
        &self,
        memo: &mut Memo,
        cuts: &BTreeMap<(bool, u64), Vec<u64>>,
        horizontal: bool,
        line: u64,
        a: u64,
        b: u64,
    ) -> Option<Vec<Crossing>> {
        let points = cuts.get(&(horizontal, line))?;
        let mut stops: Vec<u64> = points.iter().copied().filter(|&x| x > a && x < b).collect();
        stops.insert(0, a);
        stops.push(b);
        let mut out = Vec::new();
        for w in stops.windows(2) {
            let (&x, &y) = (w.first()?, w.last()?);
            let found = self.segment(memo, horizontal, line, x, y)?;
            let c = line as f64 / SCALE;
            for (index, along) in found.into_iter().enumerate() {
                out.push(Crossing {
                    key: PortKey {
                        cell: self.id,
                        horizontal,
                        line,
                        a: x,
                        b: y,
                        index,
                    },
                    along,
                    st: if horizontal { [along, c] } else { [c, along] },
                });
            }
        }
        Some(out)
    }

    /// Every graph square's arcs, or the squares that failed.
    fn assemble(&self, graph: &[(Square, bool)], memo: &mut Memo) -> Result<CellOut, Vec<usize>> {
        let cuts = Self::cuts(graph);
        let mut arcs = Vec::new();
        let mut failed = Vec::new();
        let mut ports = BTreeMap::new();
        for (k, (q, over_s)) in graph.iter().enumerate() {
            match self.square_arcs(q, *over_s, memo, &cuts) {
                Some(found) => {
                    for a in &found {
                        for (key, uv) in a
                            .ports
                            .iter()
                            .zip([a.verts.first().map(|v| v.0), a.verts.last().map(|v| v.0)])
                        {
                            if let Some(uv) = uv {
                                ports.insert(*key, (uv, self.slack(key, uv)));
                            }
                        }
                    }
                    arcs.extend(found);
                }
                None => failed.push(k),
            }
        }
        if failed.is_empty() {
            Ok((arcs, ports))
        } else {
            Err(failed)
        }
    }

    /// How far the same crossing seen from the next cell may lie: twice the end window, in
    /// uv, plus rounding.
    fn slack(&self, key: &PortKey, uv: Point2) -> f64 {
        let (jac, len) = if key.horizontal {
            (self.j.first().copied().unwrap_or(0.0), self.uv.x_length())
        } else {
            (self.j.get(1).copied().unwrap_or(0.0), self.uv.y_length())
        };
        let window = if jac > 0.0 {
            (0.5 * self.tol / jac).min(0.25 * len)
        } else {
            0.25 * len
        };
        window + 1e-12 * (1.0 + uv.x.abs() + uv.y.abs())
    }

    /// The arcs of one graph square, or `None` when its crossings do not make a graph.
    fn square_arcs(
        &self,
        q: &Square,
        over_s: bool,
        memo: &mut Memo,
        cuts: &BTreeMap<(bool, u64), Vec<u64>>,
    ) -> Option<Vec<ArcOut>> {
        let [s0, s1, t0, t1] = q.grid();
        // Bottom, top, left, right in the graph's orientation.
        let (bottom, top, left, right) = if over_s {
            (
                self.edge(memo, cuts, true, t0, s0, s1)?,
                self.edge(memo, cuts, true, t1, s0, s1)?,
                self.edge(memo, cuts, false, s0, t0, t1)?,
                self.edge(memo, cuts, false, s1, t0, t1)?,
            )
        } else {
            (
                self.edge(memo, cuts, false, s0, t0, t1)?,
                self.edge(memo, cuts, false, s1, t0, t1)?,
                self.edge(memo, cuts, true, t0, s0, s1)?,
                self.edge(memo, cuts, true, t1, s0, s1)?,
            )
        };
        if left.len() > 1 || right.len() > 1 {
            return None;
        }
        let mut events: Vec<Crossing> = bottom.into_iter().chain(top).collect();
        events.sort_by(|x, y| x.along.total_cmp(&y.along));
        if events.windows(2).any(|w| {
            matches!(w, [x, y] if y.along - x.along <= 0.0
                && x.key.horizontal == y.key.horizontal
                && x.key.line != y.key.line)
        }) {
            return None;
        }
        let mut pairs = Vec::new();
        let mut open = left.first().copied();
        for e in events {
            match open.take() {
                Some(start) => pairs.push((start, e)),
                None => open = Some(e),
            }
        }
        match (open, right.first().copied()) {
            (Some(start), Some(end)) => pairs.push((start, end)),
            (None, None) => {}
            _ => return None,
        }
        let p = if over_s {
            q.g.clone()
        } else {
            transpose(&q.g)?
        };
        let side = q.side() as f64 / SCALE;
        let origin = if over_s {
            [s0 as f64 / SCALE, t0 as f64 / SCALE]
        } else {
            [t0 as f64 / SCALE, s0 as f64 / SCALE]
        };
        let mut out = Vec::with_capacity(pairs.len());
        for (a, b) in pairs {
            out.push(self.arc(&p, over_s, side, origin, a, b)?);
        }
        Some(out)
    }

    /// The arc of a graph square from crossing `a` to crossing `b`: vertices at column
    /// roots of `p` (the square's `g` with the graph's parameter first).
    fn arc(
        &self,
        p: &Bounded,
        over_s: bool,
        side: f64,
        origin: [f64; 2],
        a: Crossing,
        b: Crossing,
    ) -> Option<ArcOut> {
        let [o_sig, o_tau] = origin;
        let local = |c: &Crossing| {
            let [s, t] = c.st;
            let (sig, tau) = if over_s { (s, t) } else { (t, s) };
            (
                ((sig - o_sig) / side).clamp(0.0, 1.0),
                ((tau - o_tau) / side).clamp(0.0, 1.0),
            )
        };
        let (la, lb) = (local(&a), local(&b));
        let (sa, sb) = (la.0, lb.0);
        let ps = p.deriv_u();
        let pt = p.deriv_v();
        let gt = range(&pt);
        if !(gt.lo > 0.0 || gt.hi < 0.0) {
            return None;
        }
        let gs = range(&ps);
        let gss = range(&ps.deriv_u());
        let gst = range(&ps.deriv_v());
        let gtt = range(&pt.deriv_v());
        let zero = Ivl::from(0.0);
        let phi1 = zero - gs / gt;
        let phi2 = zero - (gss + Ivl::from(2.0) * gst * phi1 + gtt * phi1 * phi1) / gt;
        let [ju, jv] = self.j;
        let (wu, wv) = (self.uv.x_length() * side, self.uv.y_length() * side);
        let (h_sig, h_tau, j_tau) = if over_s { (wu, wv, jv) } else { (wv, wu, ju) };
        let lead = h_sig + phi1.mag() * h_tau;
        let k = up(phi2.mag() * h_tau * j_tau + lead * lead * self.d2);
        let target = 0.5 * self.tol;
        let length = (sb - sa).abs();
        let n = if k > 0.0 && length > 0.0 {
            (length * (k / (8.0 * target)).sqrt()).ceil()
        } else {
            1.0
        };
        if !n.is_finite() || n > MAX_VERTICES as f64 {
            return None;
        }
        let n = (n as usize).max(1);
        let step = length / n as f64;
        let sag = up(k * step * step / 8.0);
        let (du, dv) = p.f.degrees();
        let eval_err = casteljau_err(p, du + dv);
        let m1 = gt.mig();
        let err_at = |sig: f64, tau: f64| {
            let g = p.f.eval(sig, tau).abs();
            up((g + eval_err) / m1 * h_tau * j_tau)
        };
        let to_st = |sig: f64, tau: f64| {
            let (x, y) = (o_sig + sig * side, o_tau + tau * side);
            if over_s { [x, y] } else { [y, x] }
        };
        let mut verts = Vec::with_capacity(n + 1);
        verts.push((self.uv_at(a.st), err_at(la.0, la.1)));
        for i in 1..n {
            let sig = sa + (sb - sa) * (i as f64 / n as f64);
            let col = at_first(&p.f, sig);
            let tau = root1(&col);
            verts.push((self.uv_at(to_st(sig, tau)), err_at(sig, tau)));
        }
        verts.push((self.uv_at(b.st), err_at(lb.0, lb.1)));
        Some(ArcOut {
            verts,
            ports: [a.key, b.key],
            sag,
        })
    }

    /// Pushes the four quarters of `q`, or refuses at the resolution.
    fn split_into(&self, q: &Square, todo: &mut Vec<Square>) -> Result<(), Refused> {
        if self.size(q) <= self.floor || q.level >= MAX_LEVEL {
            return Err(self.refuse(Refusal::Unresolved, q));
        }
        let h = q.side() / 2;
        // Pushed in reverse, so they are taken lower-left first.
        for (hu, hv, di, dj) in [
            (Half::Upper, Half::Upper, h, h),
            (Half::Lower, Half::Upper, 0, h),
            (Half::Upper, Half::Lower, h, 0),
            (Half::Lower, Half::Lower, 0, 0),
        ] {
            todo.push(Square {
                i: q.i + di,
                j: q.j + dj,
                level: q.level + 1,
                g: q.g.quarter(hu, hv),
            });
        }
        Ok(())
    }
}

/// The root in `[0, 1]` of a monotone 1D polynomial by bisection; the end of the smaller
/// value when its ends have one sign.
fn root1(c: &[f64]) -> f64 {
    let (f0, f1) = (
        c.first().copied().unwrap_or(0.0),
        c.last().copied().unwrap_or(0.0),
    );
    if f0 == 0.0 {
        return 0.0;
    }
    if f1 == 0.0 {
        return 1.0;
    }
    if (f0 > 0.0) == (f1 > 0.0) {
        return if f0.abs() <= f1.abs() { 0.0 } else { 1.0 };
    }
    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
    let low_positive = f0 > 0.0;
    for _ in 0..64 {
        let mid = 0.5 * (lo + hi);
        if !(mid > lo && mid < hi) {
            break;
        }
        let f = eval1(c, mid);
        if f == 0.0 {
            return mid;
        }
        if (f > 0.0) == low_positive {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Traces one cell: classifies squares, splitting as needed, and assembles the graph
/// squares' arcs.
fn trace_cell(
    cell: &Cell<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Result<CellOut, Refused>, HlrError> {
    let mut todo = vec![Square {
        i: 0,
        j: 0,
        level: 0,
        g: cell.g.clone(),
    }];
    let mut graph: Vec<(Square, bool)> = Vec::new();
    let mut memo = Memo::default();
    loop {
        while let Some(q) = todo.pop() {
            match cell.classify(&q, budget, stop)? {
                Err(r) => return Ok(Err(r)),
                Ok(Class::Drop) => {}
                Ok(Class::Graph(over_s)) => graph.push((q, over_s)),
                Ok(Class::Split) => {
                    if let Err(r) = cell.split_into(&q, &mut todo) {
                        return Ok(Err(r));
                    }
                }
            }
        }
        // Squares in grid order, so the assembly does not depend on the work order.
        graph.sort_by_key(|(q, _)| (q.i, q.j, q.level));
        match cell.assemble(&graph, &mut memo) {
            Ok(out) => return Ok(Ok(out)),
            Err(failed) => {
                let mut keep = Vec::with_capacity(graph.len());
                for (k, sq) in graph.drain(..).enumerate() {
                    if failed.contains(&k) {
                        if let Err(r) = cell.split_into(&sq.0, &mut todo) {
                            return Ok(Err(r));
                        }
                    } else {
                        keep.push(sq);
                    }
                }
                graph = keep;
                // The segments the split squares cut change: decide them again.
                memo.segments.clear();
            }
        }
    }
}

// ---------------------------------------------------------------------------------------
// Linking and output.

/// A chain of arcs: vertices in uv with their distance bounds, closed or open.
struct Chain {
    verts: Vec<(Point2, f64)>,
    closed: bool,
    sag: f64,
}

/// A union-find root.
fn root(parent: &mut [usize], mut x: usize) -> usize {
    while let Some(&p) = parent.get(x) {
        if p == x {
            break;
        }
        let gp = parent.get(p).copied().unwrap_or(p);
        if let Some(slot) = parent.get_mut(x) {
            *slot = gp;
        }
        x = p;
    }
    x
}

/// Links the arcs of every cell into chains through their ports: exactly within a cell, by
/// place (within both ports' slack, uniquely) across cells. A chain may end only on the rim
/// of `over`.
fn link(
    s: &Surface,
    over: &Extent2d,
    arcs: &[ArcOut],
    ports: &BTreeMap<PortKey, (Point2, f64)>,
) -> Result<Vec<Chain>, Refused> {
    let unresolved = |uv: Point2| Refused {
        why: Refusal::Unresolved,
        at: s.point(uv),
    };
    let keys: Vec<PortKey> = ports.keys().copied().collect();
    let index: BTreeMap<PortKey, usize> = keys.iter().enumerate().map(|(i, k)| (*k, i)).collect();
    let mut degree = vec![0_usize; keys.len()];
    for a in arcs {
        for k in &a.ports {
            if let Some(d) = index.get(k).and_then(|&i| degree.get_mut(i)) {
                *d += 1;
            }
        }
    }
    let info = |i: usize| keys.get(i).and_then(|k| ports.get(k).map(|v| (*k, *v)));
    let on_rim = |uv: Point2| {
        uv.x == over.x_min() || uv.x == over.x_max() || uv.y == over.y_min() || uv.y == over.y_max()
    };
    let outer = |k: &PortKey| k.line == 0 || k.line == 1_u64 << MAX_LEVEL;
    let mut parent: Vec<usize> = (0..keys.len()).collect();
    let mut bridged = vec![false; keys.len()];
    for i in 0..keys.len() {
        let Some((ki, (pi, si))) = info(i) else {
            continue;
        };
        if degree.get(i) != Some(&1) || !outer(&ki) || on_rim(pi) || bridged.get(i) == Some(&true) {
            continue;
        }
        let mut found = Vec::new();
        for j in 0..keys.len() {
            let Some((kj, (pj, sj))) = info(j) else {
                continue;
            };
            if kj.cell == ki.cell || degree.get(j) != Some(&1) || !outer(&kj) {
                continue;
            }
            let d = (pi.x - pj.x).abs() + (pi.y - pj.y).abs();
            if d <= si.max(sj) {
                found.push(j);
            }
        }
        match found.as_slice() {
            [j] if bridged.get(*j) != Some(&true) => {
                let (ri, rj) = (root(&mut parent, i), root(&mut parent, *j));
                if let Some(slot) = parent.get_mut(rj) {
                    *slot = ri;
                }
                for x in [i, *j] {
                    if let Some(b) = bridged.get_mut(x) {
                        *b = true;
                    }
                }
            }
            _ => return Err(unresolved(pi)),
        }
    }
    // Incidence by root.
    let mut incident: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
    for (ai, a) in arcs.iter().enumerate() {
        for (end, k) in a.ports.iter().enumerate() {
            let Some(&i) = index.get(k) else { continue };
            let r = root(&mut parent, i);
            incident.entry(r).or_default().push((ai, end));
        }
    }
    for (r, list) in &incident {
        let at = info(*r).map_or_else(|| over.mid(), |(_, (p, _))| p);
        // Three arcs at one port, or a chain's end inside the rim.
        if list.len() > 2 || (list.len() == 1 && !on_rim(at)) {
            return Err(unresolved(at));
        }
    }
    let port_root = |parent: &mut Vec<usize>, k: &PortKey| index.get(k).map(|&i| root(parent, i));
    let mut used = vec![false; arcs.len()];
    let mut chains = Vec::new();
    // The open chains first (from their ends, in port order), then the loops.
    let starts: Vec<(usize, usize)> = incident
        .values()
        .filter(|l| l.len() == 1)
        .filter_map(|l| l.first().copied())
        .collect();
    let mut walk = |a0: usize, e0: usize, used: &mut Vec<bool>| {
        let mut verts: Vec<(Point2, f64)> = Vec::new();
        let (mut a, mut from_end) = (a0, e0);
        let mut sag = 0.0_f64;
        while let Some(arc) = arcs.get(a) {
            if let Some(u) = used.get_mut(a) {
                *u = true;
            }
            sag = sag.max(arc.sag);
            let mut vs = arc.verts.clone();
            if from_end == 1 {
                vs.reverse();
            }
            let skip = usize::from(!verts.is_empty());
            verts.extend(vs.into_iter().skip(skip));
            let other = arc.ports.get(1 - from_end).copied();
            let Some(rn) = other.and_then(|k| port_root(&mut parent, &k)) else {
                break;
            };
            let next = incident.get(&rn).and_then(|l| {
                l.iter()
                    .find(|&&(x, e)| (x, e) != (a, 1 - from_end))
                    .copied()
            });
            match next {
                Some((na, ne)) if used.get(na) == Some(&false) => {
                    a = na;
                    from_end = ne;
                }
                _ => break,
            }
        }
        (verts, sag)
    };
    for (a0, e0) in starts {
        if used.get(a0) != Some(&false) {
            continue;
        }
        let (verts, sag) = walk(a0, e0, &mut used);
        chains.push(Chain {
            verts,
            closed: false,
            sag,
        });
    }
    for a0 in 0..arcs.len() {
        if used.get(a0) != Some(&false) {
            continue;
        }
        let (mut verts, sag) = walk(a0, 0, &mut used);
        // The loop's last vertex is its first.
        if verts.len() > 1 {
            verts.pop();
        }
        chains.push(Chain {
            verts,
            closed: true,
            sag,
        });
    }
    Ok(chains)
}

/// A chain as a curve: its points on the surface, zero-length chords dropped, the chord
/// length its parameter. `None` for a chain of no length.
fn output(s: &Surface, chain: Chain) -> Option<TracedSilhouette> {
    let mut pts: Vec<Point3> = Vec::with_capacity(chain.verts.len() + 1);
    let mut uvs: Vec<Point2> = Vec::with_capacity(chain.verts.len() + 1);
    let mut err = 0.0_f64;
    let mut reach = 0.0_f64;
    let first = chain.verts.first().copied();
    let tail = chain.closed.then_some(first).flatten();
    for (uv, e) in chain.verts.into_iter().chain(tail) {
        let p = s.point(uv);
        err = err.max(e);
        reach = reach.max(p.x.abs()).max(p.y.abs()).max(p.z.abs());
        if pts.last().is_some_and(|&l| l == p) {
            continue;
        }
        pts.push(p);
        uvs.push(uv);
    }
    if pts.len() < 2 {
        return None;
    }
    let mut knots = Vec::with_capacity(pts.len() + 2);
    let mut t = 0.0;
    knots.push(0.0);
    knots.push(0.0);
    for w in pts.windows(2) {
        if let (Some(a), Some(b)) = (w.first(), w.last()) {
            t += a.distance(*b);
            knots.push(t);
        }
    }
    knots.push(t);
    let kv = KnotVector::new(1, knots).ok()?;
    let curve = NurbsCurve::new(
        kv.clone(),
        pts.iter().map(|p| [p.x, p.y, p.z]).collect(),
        None,
    )
    .ok()?;
    let uv = NurbsCurve::new(kv, uvs.iter().map(|p| [p.x, p.y]).collect(), None).ok()?;
    let deviation = up(err + chain.sag + gamma(64) * reach);
    let range = Extent1d::new(0.0, t)?;
    Some(TracedSilhouette {
        range,
        curve: Arc::new(curve),
        uv: Arc::new(uv),
        closed: chain.closed,
        deviation: Length::from_mm(deviation),
    })
}

// ---------------------------------------------------------------------------------------
// A freeform face.

impl Run<'_, '_> {
    /// A freeform face's silhouettes: traced over the face's uv box within its surface's
    /// domain, at the recognition accuracy, and trimmed to the face.
    pub(crate) fn freeform(
        &mut self,
        view: &View,
    ) -> Result<Result<Vec<Silhouette>, Why>, HlrError> {
        let face = self.face;
        let id = face.id();
        let (Some(uv), Some(fbox)) = (face.uv_box(), face.bounding_box()) else {
            return Ok(Err(Why::Unbounded));
        };
        let tol = Tolerances::of(&fbox, self.res).ok_or(HlrError::Defect {
            reason: "a resolution's approximation accuracy is not an accuracy",
        })?;
        let Surface::Nurbs(n) = face.surface() else {
            return Ok(Err(Why::Freeform));
        };
        let Some(over) = uv.intersect(n.domain()) else {
            return Ok(Err(Why::Freeform));
        };
        let traced = match trace_silhouettes(
            face.surface(),
            &over,
            view.d(),
            tol.recognition(),
            self.budget,
            self.stop,
        )? {
            Ok(t) => t,
            Err(r) => return Ok(Err(Why::Refused(r.why))),
        };
        let bounds = boundary(face);
        let mut out = Vec::with_capacity(traced.len());
        for t in traced {
            let on_face = match &bounds {
                Ok(segs) => self.trim_traced(&t, segs)?,
                Err(why) => OnFace::Undecided {
                    over: t.range(),
                    why: *why,
                },
            };
            if matches!(&on_face, OnFace::Proved(p) if p.is_empty()) {
                continue;
            }
            out.push(Silhouette {
                face: id,
                accuracy: Exactness::Traced {
                    deviation: t.deviation(),
                },
                curve: SilhouetteCurve::Traced(t),
                on_face,
                meets: Vec::new(),
            });
        }
        Ok(Ok(out))
    }

    /// The part of `t` on the face: the curve is cut where it crosses a boundary segment
    /// in uv (inclusive: an extra cut changes nothing), and the middle of each span is
    /// classified.
    fn trim_traced(
        &mut self,
        t: &TracedSilhouette,
        segs: &[[Point2; 2]],
    ) -> Result<OnFace, HlrError> {
        let knots = t.uv().knots();
        let pts = t.uv().points();
        let mut splits = Vec::new();
        for (k, w) in pts.windows(2).enumerate() {
            let (Some(&[ax, ay]), Some(&[bx, by]), Some(&ta), Some(&tb)) =
                (w.first(), w.last(), knots.get(k + 1), knots.get(k + 2))
            else {
                continue;
            };
            let (a, b) = (Point2::new(ax, ay), Point2::new(bx, by));
            for [c, d] in segs {
                for lam in crossing(a, b, *c, *d) {
                    splits.push(lerp(ta, tb, lam));
                }
            }
        }
        let range = t.range();
        let face = self.face;
        let mut keep = |x: f64| -> Result<Option<bool>, HlrError> {
            self.budget.charge(1)?;
            Ok(match face.contains_uv(t.uv_at(x)) {
                Some(UvSide::Inside | UvSide::Near) => Some(true),
                Some(UvSide::Outside) => Some(false),
                None => None,
            })
        };
        let pieces = pieces(range, t.closed(), splits, &mut keep)?;
        Ok(match pieces {
            Some(p) => OnFace::Proved(p),
            None => OnFace::Undecided {
                over: range,
                why: Undecided::Classification,
            },
        })
    }
}

/// The face's boundary in uv as segments: each pcurve of an edge it uses once, a line or a
/// degree-1 NURBS curve (its control polygon, which holds it). Another pcurve's crossings
/// with a traced curve are not found here.
fn boundary(face: scx_brep::Face<'_>) -> Result<Vec<[Point2; 2]>, Undecided> {
    let mut count: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for u in face.uses() {
        *count.entry(u.edge().id()).or_insert(0) += 1;
    }
    let mut out = Vec::new();
    for u in face.uses() {
        let edge = u.edge().id();
        if count.get(&edge) != Some(&1) {
            continue;
        }
        match u.geom() {
            scx_brep::UseGeom::Point(_) => {}
            scx_brep::UseGeom::Pcurve { curve, interval } => match curve {
                Curve2::Line(l) => out.push([l.point(interval.min()), l.point(interval.max())]),
                Curve2::Nurbs(n) if n.knots().len() == n.points().len() + 2 => {
                    for w in n.points().windows(2) {
                        if let (Some(&[ax, ay]), Some(&[bx, by])) = (w.first(), w.last()) {
                            out.push([Point2::new(ax, ay), Point2::new(bx, by)]);
                        }
                    }
                }
                _ => return Err(Undecided::TrimCurve { edge }),
            },
        }
    }
    Ok(out)
}

/// Where the segment `a b` meets the segment `c d`, as fractions along `a b`, inclusive
/// of the ends and a little past them; both ends of a collinear overlap.
fn crossing(a: Point2, b: Point2, c: Point2, d: Point2) -> Vec<f64> {
    let r = b - a;
    let s = d - c;
    let den = r.x * s.y - r.y * s.x;
    let ac = c - a;
    let slack = 1e-9;
    let scale = (r.x.abs() + r.y.abs()) * (s.x.abs() + s.y.abs());
    if den.abs() <= ROUNDING * scale {
        // Parallel: a collinear overlap is cut at both ends of `a b`'s part.
        let off = ac.x * r.y - ac.y * r.x;
        let rr = r.x * r.x + r.y * r.y;
        if rr == 0.0 || off.abs() > slack * (rr.sqrt() * (s.x.abs() + s.y.abs()) + rr) {
            return Vec::new();
        }
        let at = |p: Point2| ((p - a).x * r.x + (p - a).y * r.y) / rr;
        let (u0, u1) = (at(c), at(d));
        let (lo, hi) = (u0.min(u1).max(0.0), u0.max(u1).min(1.0));
        return if lo <= hi { vec![lo, hi] } else { Vec::new() };
    }
    let lam = (ac.x * s.y - ac.y * s.x) / den;
    let mu = (ac.x * r.y - ac.y * r.x) / den;
    if (-slack..=1.0 + slack).contains(&lam) && (-slack..=1.0 + slack).contains(&mu) {
        vec![lam.clamp(0.0, 1.0)]
    } else {
        Vec::new()
    }
}

/// The kept spans of a curve over `range` (closed: of period its length), cut at `splits`;
/// `None` when one cannot be classified.
fn pieces(
    range: Extent1d,
    closed: bool,
    splits: Vec<f64>,
    keep: &mut impl FnMut(f64) -> Result<Option<bool>, HlrError>,
) -> Result<Option<Vec<Extent1d>>, HlrError> {
    let (lo, hi) = (range.min(), range.max());
    let period = hi - lo;
    let eps = ROUNDING * lo.abs().max(hi.abs()).max(1.0);
    let span = |a: f64, b: f64| {
        Extent1d::new(a, b).ok_or(HlrError::Defect {
            reason: "a silhouette's span is not ordered and finite",
        })
    };
    let mut cuts: Vec<f64> = splits.into_iter().map(|s| s.clamp(lo, hi)).collect();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup_by(|b, a| *b <= *a + eps);
    if closed {
        // The ends are one point: a cut at either is a cut at `lo`.
        if cuts.last().is_some_and(|&l| l >= hi - eps) {
            cuts.pop();
            if cuts.first().is_none_or(|&f| f > lo + eps) {
                cuts.insert(0, lo);
            }
        }
        let Some(&first) = cuts.first() else {
            return Ok(match keep(lo + 0.5 * period)? {
                None => None,
                Some(true) => Some(vec![range]),
                Some(false) => Some(Vec::new()),
            });
        };
        cuts.push(first + period);
    } else {
        cuts.retain(|&s| lo + eps < s && s < hi - eps);
        cuts.insert(0, lo);
        cuts.push(hi);
    }
    let wrap = |x: f64| if x > hi { x - period } else { x };
    let mut out: Vec<Extent1d> = Vec::new();
    for (&a, &b) in cuts.iter().zip(cuts.iter().skip(1)) {
        if b <= a {
            continue;
        }
        match keep(wrap(0.5 * (a + b)))? {
            None => return Ok(None),
            Some(false) => {}
            Some(true) => match out.last_mut() {
                Some(last) if last.max() == a => *last = span(last.min(), b)?,
                _ => out.push(span(a, b)?),
            },
        }
    }
    if closed {
        let first = cuts.first().copied().unwrap_or(lo);
        let end = first + period;
        if let [only] = out.as_slice()
            && only.min() == first
            && only.max() == end
        {
            return Ok(Some(vec![range]));
        }
        if out.len() > 1
            && out.first().is_some_and(|p| p.min() == first)
            && out.last().is_some_and(|p| p.max() == end)
        {
            let head = out.remove(0);
            if let Some(last) = out.last_mut() {
                *last = span(last.min(), head.max() + period)?;
            }
        }
    }
    Ok(Some(out))
}
