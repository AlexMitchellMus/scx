// Written for solidcorex. Apache-2.0.
//! A developed edge on a certified-flat B-spline surface as cubic Hermite spans, each proved
//! within its bound (ported from the pin's `develop/edge.rs`).
//!
//! The edge is the pcurve's neutral curve at depth along the surface normal. Its flat image has
//! speed `sigma` and turning rate `omega` (do Carmo §4-4): both come from Taylor series of the
//! neutral curve on each smooth span ([`scx_num::series`]). A span is one cubic Hermite piece of
//! the flat image; its bound is the Hermite remainder `h^4/384 max|f''''|` (Birkhoff and Priver)
//! plus the endpoint enclosures and the rounding floor. A knot corner or a crossing of a knot
//! line turns the flat frame by the angle between the two cells' tangent planes about their
//! common normal.
//!
//! | pin (`develop/edge.rs`) | here |
//! |---|---|
//! | `develop_edge(k, &Flat, depth, &Curve2, range, &Pose, target) -> Result<DevelopedEdge>` | [`develop_edge`]`(&SplineFlat, depth, &NurbsCurve<2>, range, &Pose, target) -> Result<DevelopedEdge, EdgeRefusal>` |
//! | `read_edge`, `EdgeOn::{frames, develop, develop_at}` | [`read_edge`], [`EdgeOn`] |
//! | `read_pcurve` (`Curve2` to the pin's homogeneous curve, `NotSpline`) | none: a [`NurbsCurve`] is valid by construction |
//! | `curve_derivs_over(.., Some(piece))` | [`NurbsCurve::jet_on_piece`] |
//! | `nurbs_partials_over_piece` | [`NurbsSurface::partials_over_piece`] about the origin |
//! | `sin_cos_certified` | the interval [`Trig::sin_cos`] (correctly rounded ends, widened) |
//! | `V3<Ivl>` | `[Ivl; 3]` |
//! | `FlatSpan::seg` (a `Seg2::Cubic`) | [`FlatSpan::bezier`] (a [`Segment::Cubic`]) |
//! | `Halt::Error` (any error behind a jet) | [`EdgeRefusal::Enclosure`], [`EdgeRefusal::Series`] |
//! | `k.check_cancelled` per span | none: this layer has no context to cancel; at most `2^10` spans a cell |
//!
//! References: M. P. do Carmo, *Differential Geometry of Curves and Surfaces* (1976), §1-5 and
//! §4-4; J. C. Clements and J. Leon (1987), the development of a curve as its speed and turning
//! rate; G. Birkhoff and A. Priver, the remainder of cubic Hermite interpolation; R. E. Moore,
//! *Interval Analysis* (1966); N. J. Higham, *Accuracy and Stability of Numerical Algorithms*
//! (2002), §3.5 (the standard model, `γ_n`).
//!
//! No recursion. Loops are bounded: the Taylor orders by [`MAX_S`], each knot cell is cut into
//! `2^level` spans with `level <= MAX_LEVEL`.

use core::fmt;
use std::collections::BTreeMap;

use scx_num::certified::gamma;
use scx_num::error::NumError;
use scx_num::interval::{Ivl, round_down, round_up};
use scx_num::series::{MAX_S, Ser, Trunc, VSer};
use scx_num::trig::Trig;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Vec3;
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{About, NurbsSurface, NurbsSurfaceError};
use scx_planar::Segment;

use crate::cells::{self, CellRefusal, Part};
use crate::segment::MAX_LEVEL;
use crate::spline_flat::{SplineFlat, as_f64};

/// The Taylor order the neutral curve is carried to: the series' limit (a normal loses one
/// order, the speed two more, the turning rate three).
const ORDER: usize = MAX_S;
/// The order the speed's coefficients are valid to.
const SIGMA_ORDER: usize = ORDER - 2;
/// The order the turning rate's coefficients are valid to.
const OMEGA_ORDER: usize = ORDER - 3;
/// The roundings of reading a span (the pin's `SPAN_ROUNDINGS`).
const SPAN_ROUNDINGS: usize = 43;

/// Why an edge is not developed.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum EdgeRefusal {
    /// A depth, range, pose or target is not finite (or the target not positive).
    NotFinite,
    /// The start direction's box holds no unit vector.
    NoUnitDirection,
    /// The pcurve leaves the surface's knots or its certified cells over `t`.
    OffSurface {
        /// The parameter range.
        t: [f64; 2],
    },
    /// The pcurve touches a knot line over `t`, or a range ends on a sliver or a corner.
    KnotLine {
        /// The parameter range.
        t: [f64; 2],
    },
    /// The speed or the normal is not proved non-zero over `t` (an apex or a stationary point).
    Singular {
        /// The parameter range.
        t: [f64; 2],
    },
    /// The depth takes the neutral surface past its centres of curvature over `t`.
    PastFocal {
        /// The parameter range.
        t: [f64; 2],
    },
    /// The finest level's largest span bound misses the target.
    NotCertified {
        /// The parameter range of the worst span.
        t: [f64; 2],
        /// Its bound.
        bound: f64,
        /// The target.
        target: f64,
    },
    /// The pcurve's pieces do not line up with its knot multiplicities (a piece past a knot of
    /// multiplicity above the degree).
    NotAPiece {
        /// The pcurve's span.
        piece: usize,
    },
    /// The surface's enclosure over a span is refused (its weights not proved positive there).
    Enclosure(NurbsSurfaceError),
    /// A series operation is refused.
    Series(NumError),
}

impl fmt::Display for EdgeRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite => f.write_str("an input of the edge's development is not finite"),
            Self::NoUnitDirection => f.write_str("the start direction holds no unit vector"),
            Self::OffSurface { t: [a, b] } => {
                write!(
                    f,
                    "the pcurve leaves the certified cells between {a} and {b}"
                )
            }
            Self::KnotLine { t: [a, b] } => {
                write!(f, "the pcurve touches a knot line between {a} and {b}")
            }
            Self::Singular { t: [a, b] } => write!(
                f,
                "the edge's speed or the surface normal vanishes between {a} and {b}"
            ),
            Self::PastFocal { t: [a, b] } => write!(
                f,
                "the depth passes the surface's centre of curvature between {a} and {b}"
            ),
            Self::NotCertified {
                t: [a, b],
                bound,
                target,
            } => write!(
                f,
                "the finest span between {a} and {b} is within {bound}, not the target {target}"
            ),
            Self::NotAPiece { piece } => {
                write!(
                    f,
                    "span {piece} of the pcurve is past a knot above its degree"
                )
            }
            Self::Enclosure(e) => write!(f, "the surface is not enclosed over a span: {e}"),
            Self::Series(e) => write!(f, "a series of the development is refused: {e}"),
        }
    }
}

impl core::error::Error for EdgeRefusal {}

/// The edge's refusal for the cut into cells refusing.
const fn from_cells(e: CellRefusal) -> EdgeRefusal {
    match e {
        CellRefusal::NotFinite => EdgeRefusal::NotFinite,
        CellRefusal::NotAPiece { piece } => EdgeRefusal::NotAPiece { piece },
        CellRefusal::OffSurface { t } => EdgeRefusal::OffSurface { t },
        CellRefusal::KnotLine { t } => EdgeRefusal::KnotLine { t },
    }
}

/// Why a jet is not enclosed: its speed or normal is not proved non-zero, or the depth takes
/// the neutral surface past its centres of curvature.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Fail {
    Singular,
    Focal,
}

/// A stop of the development: a refusal of the curve over a span, or an error that ends it.
#[derive(Debug)]
enum Halt {
    Fail(Fail),
    Error(EdgeRefusal),
}

type Stop<T> = Result<T, Halt>;

impl Halt {
    /// The refusal this stop reports over `t`.
    fn into_refusal(self, t: [f64; 2]) -> EdgeRefusal {
        match self {
            Self::Fail(Fail::Singular) => EdgeRefusal::Singular { t },
            Self::Fail(Fail::Focal) => EdgeRefusal::PastFocal { t },
            Self::Error(e) => e,
        }
    }
}

/// A truncation at order `s`, or the series' refusal.
fn trunc(s: usize) -> Stop<Trunc> {
    Trunc::new(s, 0).map_err(|e| Halt::Error(EdgeRefusal::Series(e)))
}

/// The inverse square root of a series: it fails only when the series' constant term is not
/// proved positive, a vanishing speed or normal.
fn inverse_root(s: &Ser<Ivl>, tr: Trunc) -> Stop<Ser<Ivl>> {
    s.inv_sqrt(tr).map_err(|_| Halt::Fail(Fail::Singular))
}

/// The sum of `terms`, each partial sum rounded upward, so it is not below the exact sum. A NaN
/// term gives NaN.
pub(crate) fn bound_sum(terms: &[f64]) -> f64 {
    terms.iter().fold(0.0, |s, &t| (s + t).next_up())
}

/// An upper bound of the distance between two points.
fn upper_distance(a: Point2, b: Point2) -> f64 {
    let dx = Ivl::from(b.x) - Ivl::from(a.x);
    let dy = Ivl::from(b.y) - Ivl::from(a.y);
    (dx * dx + dy * dy).sqrt().hi
}

/// An upper bound of `gamma(SPAN_ROUNDINGS) (size_a + h size_b)`.
pub(crate) fn rounding_floor(size_a: f64, h: f64, size_b: f64) -> f64 {
    let sum = bound_sum(&[size_a, (Ivl::from(h) * Ivl::from(size_b)).hi]);
    (Ivl::from(gamma(SPAN_ROUNDINGS)) * Ivl::from(sum)).hi
}

const fn zero() -> Ivl {
    Ivl::new(0.0, 0.0)
}

fn dot([ax, ay, az]: [Ivl; 3], [bx, by, bz]: [Ivl; 3]) -> Ivl {
    ax * bx + ay * by + az * bz
}

fn cross([ax, ay, az]: [Ivl; 3], [bx, by, bz]: [Ivl; 3]) -> [Ivl; 3] {
    [ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx]
}

fn finite3(v: [Ivl; 3]) -> bool {
    v.iter().all(|x| x.is_finite())
}

/// The product of two complex numbers given by their parts.
fn cmul([a0, a1]: [Ivl; 2], [b0, b1]: [Ivl; 2]) -> [Ivl; 2] {
    [a0 * b0 - a1 * b1, a0 * b1 + a1 * b0]
}

/// `base` turned by `angle`.
fn rot(base: [Ivl; 2], angle: Ivl) -> [Ivl; 2] {
    let (sin, cos) = Trig::sin_cos(angle);
    cmul(base, [cos, sin])
}

fn scale([x, y]: [Ivl; 2], s: Ivl) -> [Ivl; 2] {
    [x * s, y * s]
}

/// The midpoint of a box and the radius of a disc holding it.
pub(crate) fn mid_rad([x0, x1]: [Ivl; 2]) -> (Point2, f64) {
    let (m0, m1) = (x0.mid(), x1.mid());
    let half = |xi: Ivl, mi: f64| {
        (Ivl::from(mi) - Ivl::from(xi.lo))
            .hull(Ivl::from(xi.hi) - Ivl::from(mi))
            .mag()
    };
    let (e0, e1) = (half(x0, m0), half(x1, m1));
    let r = (Ivl::from(e0) * Ivl::from(e0) + Ivl::from(e1) * Ivl::from(e1))
        .sqrt()
        .hi;
    (Point2::new(m0, m1), r)
}

fn max_abs(points: &[Point2]) -> f64 {
    points
        .iter()
        .flat_map(|p| [p.x.abs(), p.y.abs()])
        .fold(0.0, f64::max)
}

/// The series of the coefficients `c[k]` (the `k`-th Taylor coefficient), zero past them.
fn ser_from(c: &[Ivl]) -> Ser<Ivl> {
    let mut s = Ser::constant(zero());
    for (k, &v) in c.iter().enumerate() {
        s.set(k, 0, v);
    }
    s
}

/// The derivative of a series: coefficient `k` is `(k+1)` times the `(k+1)`-th.
fn derivative(s: &Ser<Ivl>) -> Ser<Ivl> {
    let c: Vec<Ivl> = (0..ORDER)
        .map(|k| s.at(k + 1, 0) * Ivl::from(as_f64(k + 1)))
        .collect();
    ser_from(&c)
}

fn vcoef(v: &VSer<Ivl>, k: usize) -> [Ivl; 3] {
    let [ax, ay, az] = &v.a;
    [ax.at(k, 0), ay.at(k, 0), az.at(k, 0)]
}

fn vset(v: &mut VSer<Ivl>, k: usize, [x, y, z]: [Ivl; 3]) {
    let [ax, ay, az] = &mut v.a;
    ax.set(k, 0, x);
    ay.set(k, 0, y);
    az.set(k, 0, z);
}

fn vderivative(v: &VSer<Ivl>) -> VSer<Ivl> {
    let [ax, ay, az] = &v.a;
    VSer {
        a: [derivative(ax), derivative(ay), derivative(az)],
    }
}

fn factorial(k: usize) -> f64 {
    (1..=k).fold(1.0, |acc, i| acc * as_f64(i))
}

/// A knot cell `[ku, kv]` of the surface, on the pcurve's knot span `piece`.
#[derive(Clone, Copy, Debug, PartialEq)]
struct On {
    piece: usize,
    cell: [usize; 2],
}

/// What the development carries: the pcurve, the surface and the depth.
struct Curve<'a> {
    pc: &'a NurbsCurve<2>,
    surface: &'a NurbsSurface<3>,
    depth: f64,
}

/// The neutral curve's jets over a span: the speed, the turning rate, the tangent (a rate, not
/// unit) and the unit normal.
struct Jets {
    sigma: Ser<Ivl>,
    omega: Ser<Ivl>,
    tangent: [Ivl; 3],
    normal: [Ivl; 3],
}

/// The jets of the neutral curve over `t` on the cell of `on`: the derivatives of the pcurve
/// through the surface's partials, by the chain rule, to order `ORDER`.
fn jets(c: &Curve<'_>, on: On, t: Ivl) -> Stop<Jets> {
    let tr = trunc(ORDER)?;
    let (g0, gk) =
        c.pc.jet_on_piece::<Ivl, ORDER>(on.piece, t)
            .ok_or(Halt::Error(EdgeRefusal::NotAPiece { piece: on.piece }))?;
    let derivs: Vec<[Ivl; 2]> = core::iter::once(g0).chain(gk).collect();
    let coefficients = |d: usize| -> Vec<Ivl> {
        derivs
            .iter()
            .enumerate()
            .map(|(k, x)| x.get(d).copied().unwrap_or_else(Ivl::whole) / Ivl::from(factorial(k)))
            .collect()
    };
    let u = ser_from(&coefficients(0));
    let v = ser_from(&coefficients(1));
    let (u1, v1) = (derivative(&u), derivative(&v));
    let part = c
        .surface
        .partials_over_piece::<ORDER>(on.cell, [u.at(0, 0), v.at(0, 0)], About::Origin)
        .map_err(|e| Halt::Error(EdgeRefusal::Enclosure(e)))?;

    // G(a, b) = d^a_u d^b_v S along the curve, by d/dt G(a,b) = G(a+1,b) u' + G(a,b+1) v'.
    let mut gm: BTreeMap<(usize, usize), VSer<Ivl>> = BTreeMap::new();
    for n in (0..=ORDER).rev() {
        for a in 0..=n {
            let b = n - a;
            let [x, y, z] = part.get(a, b).ok_or(Halt::Fail(Fail::Singular))?;
            let mut gab = VSer::constant(Vec3 { x, y, z });
            if n < ORDER {
                let (Some(gu), Some(gv)) = (gm.get(&(a + 1, b)), gm.get(&(a, b + 1))) else {
                    return Err(Halt::Fail(Fail::Singular));
                };
                let prod = gu.times(&u1, tr).add(&gv.times(&v1, tr), tr);
                for k in 1..=(ORDER - n) {
                    let kf = Ivl::from(as_f64(k));
                    vset(&mut gab, k, vcoef(&prod, k - 1).map(|x| x / kf));
                }
            }
            gm.insert((a, b), gab);
        }
    }
    let at = |a: usize, b: usize| gm.get(&(a, b)).ok_or(Halt::Fail(Fail::Singular));

    // The unit normal N = S_u x S_v / |.|, the focal check, and the neutral curve S + depth N.
    let (gu, gv) = (at(1, 0)?, at(0, 1)?);
    let nvec = gu.cross(gv, tr);
    let inv = inverse_root(&nvec.dot(&nvec, tr), tr)?;
    let nhat = nvec.times(&inv, tr);
    let n0 = vcoef(&nhat, 0);
    let su = vcoef(gu, 0);
    let sv = vcoef(gv, 0);
    let suu = vcoef(at(2, 0)?, 0);
    let suv = vcoef(at(1, 1)?, 0);
    let svv = vcoef(at(0, 2)?, 0);
    let (e, f, gg) = (dot(su, su), dot(su, sv), dot(sv, sv));
    let (l, m, n2) = (dot(suu, n0), dot(suv, n0), dot(svv, n0));
    let kappa = (e * n2 - Ivl::from(2.0) * f * m + gg * l) / (e * gg - f * f);
    let focus = Ivl::from(1.0) - Ivl::from(c.depth) * kappa;
    if !focus.is_positive() {
        return Err(Halt::Fail(Fail::Focal));
    }

    let curve = at(0, 0)?.add(&nhat.times(&Ser::constant(Ivl::from(c.depth)), tr), tr);
    let c1 = vderivative(&curve);
    let c2 = vderivative(&c1);
    let s2 = c1.dot(&c1, tr);
    let isig = inverse_root(&s2, tr)?;
    let sigma = s2.mul(&isig, tr);
    let omega = nhat
        .dot(&c1.cross(&c2, tr), tr)
        .mul(&isig, tr)
        .mul(&isig, tr);
    let tangent = vcoef(&c1, 0);
    let finite = (0..=SIGMA_ORDER).all(|k| sigma.at(k, 0).is_finite())
        && (0..=OMEGA_ORDER).all(|k| omega.at(k, 0).is_finite())
        && finite3(tangent)
        && finite3(n0);
    if !finite {
        return Err(Halt::Fail(Fail::Singular));
    }
    Ok(Jets {
        sigma,
        omega,
        tangent,
        normal: n0,
    })
}

/// The local curve `sigma e^{i phi}` about its start, with `phi' = omega` and `phi(0) = phi0`,
/// as its two components' series.
fn local(j: &Jets, phi0: Ivl, tr: Trunc) -> [Ser<Ivl>; 2] {
    let mut phi = Ser::constant(zero());
    for k in 1..=SIGMA_ORDER {
        phi.set(k, 0, j.omega.at(k - 1, 0) / Ivl::from(as_f64(k)));
    }
    let (s0, c0) = Trig::sin_cos(phi0);
    let mut cos = Ser::constant(c0);
    let mut sin = Ser::constant(s0);
    for k in 1..=SIGMA_ORDER {
        let (mut ck, mut sk) = (zero(), zero());
        for jj in 1..=k {
            let w = Ivl::from(as_f64(jj)) * phi.at(jj, 0);
            ck = ck + w * sin.at(k - jj, 0);
            sk = sk + w * cos.at(k - jj, 0);
        }
        let kf = Ivl::from(as_f64(k));
        cos.set(k, 0, zero() - ck / kf);
        sin.set(k, 0, sk / kf);
    }
    [j.sigma.mul(&cos, tr), j.sigma.mul(&sin, tr)]
}

/// Where a developed curve is in the flat and which way it heads: enclosures of the point and
/// of the unit tangent.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pose {
    /// The point's enclosure in the flat.
    pub point: [Ivl; 2],
    /// The unit tangent's enclosure, `(cos, sin)` of the heading.
    pub direction: [Ivl; 2],
}

impl Pose {
    /// The pose at `point` heading at `angle` from the flat's x axis.
    #[must_use]
    pub fn at(point: Point2, angle: f64) -> Self {
        let (sin, cos) = Trig::sin_cos(Ivl::from(angle));
        Self {
            point: [Ivl::from(point.x), Ivl::from(point.y)],
            direction: [cos, sin],
        }
    }

    /// This pose turned by `turn` = (cos, sin).
    #[must_use]
    pub fn turned(&self, turn: [Ivl; 2]) -> Self {
        Self {
            point: self.point,
            direction: cmul(self.direction, turn),
        }
    }
}

/// The turn (cos, sin) of the flat tangent where the curve's space tangent goes from `a` to `b`
/// on the surface of normal direction `n`: the development keeps the angle between them about
/// `n`.
#[must_use]
pub fn turn(a: [Ivl; 3], b: [Ivl; 3], n: [Ivl; 3]) -> [Ivl; 2] {
    let la = dot(a, a).sqrt();
    let lb = dot(b, b).sqrt();
    let ln = dot(n, n).sqrt();
    let cos = dot(a, b) / (la * lb);
    let sin = dot(n, cross(a, b)) / (la * lb * ln);
    [cos, sin]
}

/// The developed frame so far: the flat point and the tangent `rot(base, th)`, both enclosed.
#[derive(Clone, Copy)]
struct Walker {
    f: [Ivl; 2],
    base: [Ivl; 2],
    th: Ivl,
}

/// The span `[a, b]` of one knot cell: its cubic Hermite piece and the frame after it.
fn cell_span(c: &Curve<'_>, st: Walker, a: f64, b: f64, on: On) -> Stop<(FlatSpan, Walker)> {
    let tr = trunc(SIGMA_ORDER)?;
    let m = 0.5 * (a + b);
    let ea = Ivl::from(m) - Ivl::from(a);
    let eb = Ivl::from(b) - Ivl::from(m);
    let h = Ivl::from(b) - Ivl::from(a);
    let jt = jets(c, on, Ivl::new(a, b))?;
    let jm = jets(c, on, Ivl::from(m))?;
    let ja = jets(c, on, Ivl::from(a))?;
    let jb = jets(c, on, Ivl::from(b))?;
    let w = |k: usize| jm.omega.at(k, 0);
    let (w0, w1, w2, w3) = (w(0), w(1), w(2), w(3));
    let w4 = jt.omega.at(4, 0);
    let q = local(&jm, zero(), tr);
    let big = local(&jt, jt.omega.at(0, 0) * Ivl::new(-ea.hi, eb.hi), tr);

    let two = Ivl::from(2.0);
    let three = Ivl::from(3.0);
    let four = Ivl::from(4.0);
    let five = Ivl::from(5.0);
    let (ea2, eb2) = (ea * ea, eb * eb);
    let (ea3, eb3) = (ea2 * ea, eb2 * eb);
    let (ea4, eb4) = (ea3 * ea, eb3 * eb);
    let (ea5, eb5) = (ea4 * ea, eb4 * eb);
    let th_m =
        st.th + w0 * ea - w1 * ea2 / two + w2 * ea3 / three - w3 * ea4 / four + w4 * ea5 / five;
    let th_b =
        th_m + w0 * eb + w1 * eb2 / two + w2 * eb3 / three + w3 * eb4 / four + w4 * eb5 / five;

    let component = |qc: &Ser<Ivl>, bc: &Ser<Ivl>| {
        qc.at(0, 0) * (ea + eb)
            + qc.at(1, 0) * (eb2 - ea2) / two
            + qc.at(2, 0) * (eb3 + ea3) / three
            + qc.at(3, 0) * (eb4 - ea4) / four
            + bc.at(4, 0) * (ea5 + eb5) / five
    };
    let [qx, qy] = &q;
    let [bx, by] = &big;
    let [dx, dy] = cmul(rot(st.base, th_m), [component(qx, bx), component(qy, by)]);
    let [f0, f1] = st.f;
    let fb = [f0 + dx, f1 + dy];

    // 6 |(x''', y''')| of the cubic coefficient, rounded up (the pin's f64 hypot, enclosed).
    let (m3x, m3y) = (Ivl::from(bx.at(3, 0).mag()), Ivl::from(by.at(3, 0).mag()));
    let m4 = Ivl::from(6.0) * (m3x * m3x + m3y * m3y).sqrt();
    let herm = (h * h * h * h * m4 / Ivl::from(384.0)).hi;
    let (pa, ra) = mid_rad(st.f);
    let (pb, rb) = mid_rad(fb);
    let (da, dra) = mid_rad(scale(rot(st.base, st.th), ja.sigma.at(0, 0)));
    let (db, drb) = mid_rad(scale(rot(st.base, th_b), jb.sigma.at(0, 0)));
    let floor = rounding_floor(max_abs(&[pa, pb]), h.hi, max_abs(&[da, db]));
    let bound = bound_sum(&[
        herm,
        ra.max(rb),
        (h * Ivl::from(0.25 * dra.max(drb))).hi,
        floor,
    ]);
    if !(bound.is_finite() && fb.iter().all(|x| x.is_finite()) && th_b.is_finite()) {
        return Err(Halt::Fail(Fail::Singular));
    }
    Ok((
        FlatSpan {
            t: [a, b],
            p: [pa, pb],
            d: [Vec2::new(da.x, da.y), Vec2::new(db.x, db.y)],
            bound,
        },
        Walker {
            f: fb,
            base: st.base,
            th: th_b,
        },
    ))
}

/// The sliver `[a, b]` between a part on cell `before` and one on `after`: the frame turns by
/// the normals' angle, and the sliver is a span when it has width. Its speed is hulled over
/// every cell of `reach` (the spans the sliver may lie on, in u and in v).
///
/// The span's bound needs no endpoint radius `r_b`: the net's point `L(t)` lies on the segment
/// from `P_a` to `P_b`, so `|L(t) - P_a| <= |P_b - P_a|`; `|P_a - f(a)| <= r_a`;
/// `|f(a) - f(t)| <= reach`. So `|L(t) - f(t)| <= |P_b - P_a| + r_a + reach` over the sliver.
fn sliver(
    c: &Curve<'_>,
    st: Walker,
    t: [f64; 2],
    (before, after): (On, On),
    reach: [[usize; 2]; 2],
) -> Result<(Option<FlatSpan>, Walker), EdgeRefusal> {
    let [a, b] = t;
    let refuse = |h: Halt| h.into_refusal(t);
    let ja = jets(c, before, Ivl::new(a, b)).map_err(refuse)?;
    let jb = jets(c, after, Ivl::new(a, b)).map_err(refuse)?;
    let h = Ivl::from(b) - Ivl::from(a);
    let dl = Ivl::new(0.0, h.hi);
    let base = cmul(
        rot(st.base, st.th + dl * ja.omega.at(0, 0)),
        turn(ja.tangent, jb.tangent, jb.normal),
    );
    let th = dl * jb.omega.at(0, 0);
    if b <= a {
        return Ok((None, Walker { f: st.f, base, th }));
    }
    let mut speed = ja.sigma.at(0, 0).hull(jb.sigma.at(0, 0));
    let [ru, rv] = reach;
    for ku in real_spans(c.surface, scx_nurbs_surface::ParamAxis::U, ru) {
        for kv in real_spans(c.surface, scx_nurbs_surface::ParamAxis::V, rv) {
            let on = On {
                piece: after.piece,
                cell: [ku, kv],
            };
            let jc = jets(c, on, Ivl::new(a, b)).map_err(refuse)?;
            speed = speed.hull(jc.sigma.at(0, 0));
        }
    }
    let reach = (speed * h).mag();
    let r = Ivl::new(-reach, reach);
    let [f0, f1] = st.f;
    let fb = [f0 + r, f1 + r];
    let (pa, ra) = mid_rad(st.f);
    let (pb, _) = mid_rad(fb);
    let chord = (pb - pa) / (b - a);
    let chord_point = Point2::new(chord.x, chord.y);
    let floor = rounding_floor(max_abs(&[pa, pb]), h.hi, max_abs(&[chord_point]));
    let bound = bound_sum(&[upper_distance(pa, pb), ra, reach, floor]);
    if !(bound.is_finite() && fb.iter().all(|x| x.is_finite()) && th.is_finite()) {
        return Err(EdgeRefusal::Singular { t });
    }
    Ok((
        Some(FlatSpan {
            t,
            p: [pa, pb],
            d: [chord, chord],
            bound,
        }),
        Walker { f: fb, base, th },
    ))
}

/// The spans `lo..=hi` of one direction of the surface's knots that are real (their knots
/// strictly increase).
fn real_spans(
    surface: &NurbsSurface<3>,
    axis: scx_nurbs_surface::ParamAxis,
    [lo, hi]: [usize; 2],
) -> Vec<usize> {
    let kv = surface.knot_vector(axis);
    let knots = kv.knots();
    (lo.max(kv.degree())..=hi.min(kv.point_count().saturating_sub(1)))
        .filter(|&k| matches!((knots.get(k), knots.get(k + 1)), (Some(a), Some(b)) if a < b))
        .collect()
}

/// The corner at knot `tau` between cells `before` and `after`: the frame turns by the normals'
/// angle and the turning rate restarts at zero.
fn corner(
    c: &Curve<'_>,
    st: Walker,
    tau: f64,
    before: On,
    after: On,
) -> Result<Walker, EdgeRefusal> {
    let refuse = |h: Halt| h.into_refusal([tau, tau]);
    let jl = jets(c, before, Ivl::from(tau)).map_err(refuse)?;
    let jr = jets(c, after, Ivl::from(tau)).map_err(refuse)?;
    let base = cmul(rot(st.base, st.th), turn(jl.tangent, jr.tangent, jr.normal));
    Ok(Walker {
        f: st.f,
        base,
        th: zero(),
    })
}

/// One step of the developed edge's parameter, in order: a span on a cell, a sliver between two
/// cells, or a corner where the cells on either side meet at a knot.
#[derive(Clone, Copy, Debug)]
enum Step {
    Cell {
        t: [f64; 2],
        on: On,
    },
    Sliver {
        t: [f64; 2],
        before: On,
        after: On,
        reach: [[usize; 2]; 2],
    },
    Corner {
        tau: f64,
        before: On,
        after: On,
    },
}

/// The steps of the pcurve over `range`: each piece's parts in order, a corner at each knot
/// whose multiplicity is the degree, and a sliver only between two parts on cells.
fn steps_of(
    flat: &SplineFlat<'_>,
    pc: &NurbsCurve<2>,
    [r0, r1]: [f64; 2],
) -> Result<Vec<Step>, EdgeRefusal> {
    let p = pc.degree();
    let knots = pc.knots();
    let mut parts: Vec<(usize, Part)> = Vec::new();
    for kp in p..pc.knot_vector().point_count() {
        let (Some(&a), Some(&b)) = (knots.get(kp), knots.get(kp + 1)) else {
            continue;
        };
        let (lo, hi) = (a.max(r0), b.min(r1));
        if a < b && lo < hi {
            for part in
                cells::parts(pc, kp, [lo, hi], flat.surface(), flat.cells()).map_err(from_cells)?
            {
                parts.push((kp, part));
            }
        }
    }
    let on_of = |kp: usize, part: Part| part.cell.map(|cell| On { piece: kp, cell });
    let mut steps = Vec::new();
    for (i, &(kp, part)) in parts.iter().enumerate() {
        let prev = i.checked_sub(1).and_then(|j| parts.get(j)).copied();
        if let Some((pkp, ppart)) = prev {
            let m = kp - pkp;
            if pkp != kp && m > p {
                return Err(EdgeRefusal::NotAPiece { piece: kp });
            }
            if pkp != kp && m == p {
                let [_, tau] = ppart.t;
                let (Some(before), Some(after)) = (on_of(pkp, ppart), on_of(kp, part)) else {
                    return Err(EdgeRefusal::KnotLine { t: [tau, tau] });
                };
                steps.push(Step::Corner { tau, before, after });
            }
        }
        if let Some(on) = on_of(kp, part) {
            if !flat.covers(on.cell) {
                return Err(EdgeRefusal::OffSurface { t: part.t });
            }
            steps.push(Step::Cell { t: part.t, on });
        } else {
            let before = prev.and_then(|(pk, pp)| on_of(pk, pp));
            let after = parts.get(i + 1).and_then(|&(nk, np)| on_of(nk, np));
            let (Some(before), Some(after)) = (before, after) else {
                return Err(EdgeRefusal::KnotLine { t: part.t });
            };
            steps.push(Step::Sliver {
                t: part.t,
                before,
                after,
                reach: part.reach,
            });
        }
    }
    Ok(steps)
}

/// The `i`-th of `cuts` equal parts of `[a, b]`; the last one ends at `b` itself.
fn cut(a: f64, b: f64, i: usize, cuts: usize) -> (f64, f64) {
    let at = |j: usize| {
        if j == cuts {
            b
        } else {
            a + (b - a) * as_f64(j) / as_f64(cuts)
        }
    };
    (at(i), at(i + 1))
}

fn keep(spans: &mut Vec<FlatSpan>, worst: &mut (f64, [f64; 2]), span: FlatSpan) {
    if span.bound > worst.0 {
        *worst = (span.bound, span.t);
    }
    spans.push(span);
}

/// How one level of cuts ended: every span proved, or the span that was not enclosed.
enum Walk {
    Stopped {
        fail: Fail,
        t: [f64; 2],
    },
    Complete {
        spans: Vec<FlatSpan>,
        bound: f64,
        at: [f64; 2],
        end: Pose,
    },
}

/// One level: every step in order, each cell cut into `2^level` spans.
fn walk(c: &Curve<'_>, steps: &[Step], start: &Pose, level: u32) -> Result<Walk, EdgeRefusal> {
    let mut st = Walker {
        f: start.point,
        base: start.direction,
        th: zero(),
    };
    let mut spans: Vec<FlatSpan> = Vec::new();
    let mut worst: (f64, [f64; 2]) = (0.0, [0.0, 0.0]);
    for step in steps {
        match *step {
            Step::Corner { tau, before, after } => {
                st = corner(c, st, tau, before, after)?;
            }
            Step::Sliver {
                t,
                before,
                after,
                reach,
            } => {
                let (span, next) = sliver(c, st, t, (before, after), reach)?;
                st = next;
                if let Some(span) = span {
                    keep(&mut spans, &mut worst, span);
                }
            }
            Step::Cell { t: [a, b], on } => {
                let cuts = 1_usize << level;
                for i in 0..cuts {
                    let (ai, bi) = cut(a, b, i, cuts);
                    match cell_span(c, st, ai, bi, on) {
                        Ok((span, next)) => {
                            st = next;
                            keep(&mut spans, &mut worst, span);
                        }
                        Err(Halt::Fail(fail)) => {
                            return Ok(Walk::Stopped { fail, t: [ai, bi] });
                        }
                        Err(Halt::Error(e)) => return Err(e),
                    }
                }
            }
        }
    }
    let end = Pose {
        point: st.f,
        direction: rot(st.base, st.th),
    };
    Ok(Walk::Complete {
        spans,
        bound: worst.0,
        at: worst.1,
        end,
    })
}

/// The neutral curve's rate (not unit) and the surface's unit normal at one end of an edge,
/// enclosed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EndFrame {
    /// The rate of the neutral curve at the end.
    pub tangent: [Ivl; 3],
    /// The unit normal of the surface at the end.
    pub normal: [Ivl; 3],
}

/// An edge's pcurve read on a certified-flat surface over a range, ready to develop from any
/// pose.
pub struct EdgeOn<'f, 's, 'c> {
    flat: &'f SplineFlat<'s>,
    pc: &'c NurbsCurve<2>,
    depth: f64,
    range: [f64; 2],
    steps: Vec<Step>,
}

/// Reads `pcurve` over `range` on `flat` at `depth`, its steps split at the knots and cells.
///
/// # Errors
/// [`EdgeRefusal::NotFinite`] for a non-finite depth or range; [`EdgeRefusal::OffSurface`] for
/// a range outside the pcurve's domain or a part off the certified cells;
/// [`EdgeRefusal::KnotLine`] and [`EdgeRefusal::NotAPiece`] from the cut into cells.
pub fn read_edge<'f, 's, 'c>(
    flat: &'f SplineFlat<'s>,
    depth: f64,
    pcurve: &'c NurbsCurve<2>,
    range: [f64; 2],
) -> Result<EdgeOn<'f, 's, 'c>, EdgeRefusal> {
    if !(depth.is_finite() && range.iter().all(|x| x.is_finite())) {
        return Err(EdgeRefusal::NotFinite);
    }
    let [r0, r1] = range;
    let domain = pcurve.domain();
    if !(domain.min() <= r0 && r1 <= domain.max() && r0 < r1) {
        return Err(EdgeRefusal::OffSurface { t: range });
    }
    let steps = steps_of(flat, pcurve, range)?;
    Ok(EdgeOn {
        flat,
        pc: pcurve,
        depth,
        range,
        steps,
    })
}

/// One level's development of an edge: the edge with its worst span's parameter, or the
/// refusal of a span at that level.
pub(crate) enum AtLevel {
    /// The level completed: the developed edge, and the parameter of its worst span.
    Proved {
        /// The developed edge; its `bound` is the largest span bound.
        edge: DevelopedEdge,
        /// The parameter range of the span of the largest bound.
        at: [f64; 2],
    },
    /// The level refused a span.
    Unproved(EdgeRefusal),
}

impl EdgeOn<'_, '_, '_> {
    const fn curve(&self) -> Curve<'_> {
        Curve {
            pc: self.pc,
            surface: self.flat.surface(),
            depth: self.depth,
        }
    }

    /// The frames at the range's start and end.
    ///
    /// # Errors
    /// [`EdgeRefusal::KnotLine`] where the first or last step is not a cell (a sliver or a
    /// corner at an end); [`EdgeRefusal::Singular`] and [`EdgeRefusal::PastFocal`] where the
    /// jets at an end fail.
    pub fn frames(&self) -> Result<[EndFrame; 2], EdgeRefusal> {
        let (
            Some(&Step::Cell {
                t: [a, _],
                on: first,
            }),
            Some(&Step::Cell {
                t: [_, b],
                on: last,
            }),
        ) = (self.steps.first(), self.steps.last())
        else {
            return Err(EdgeRefusal::KnotLine { t: self.range });
        };
        let c = self.curve();
        let at = |on: On, t: f64| -> Result<EndFrame, EdgeRefusal> {
            let j = jets(&c, on, Ivl::from(t)).map_err(|h| h.into_refusal([t, t]))?;
            Ok(EndFrame {
                tangent: j.tangent,
                normal: j.normal,
            })
        };
        Ok([at(first, a)?, at(last, b)?])
    }

    /// As [`develop_edge`] from `start`, the edge read once: the same value for the same input.
    ///
    /// # Errors
    /// As [`develop_edge`].
    pub fn develop(&self, start: &Pose, target: f64) -> Result<DevelopedEdge, EdgeRefusal> {
        self.develop_to(start, target, MAX_LEVEL)
    }

    /// The edge developed at exactly `level` (every cell cut into `2^level` spans) from
    /// `start`, whatever its bound is; the walk's refusal of a span is [`AtLevel::Unproved`].
    ///
    /// # Errors
    /// [`EdgeRefusal::NotFinite`] for a non-finite pose; [`EdgeRefusal::NoUnitDirection`] for a
    /// direction box holding no unit vector; the errors of the jets.
    pub(crate) fn develop_at(&self, start: &Pose, level: u32) -> Result<AtLevel, EdgeRefusal> {
        if !start
            .point
            .iter()
            .chain(start.direction.iter())
            .all(|x| x.is_finite())
        {
            return Err(EdgeRefusal::NotFinite);
        }
        if !holds_unit_vector(start.direction) {
            return Err(EdgeRefusal::NoUnitDirection);
        }
        Ok(match walk(&self.curve(), &self.steps, start, level)? {
            Walk::Complete {
                spans,
                bound,
                at,
                end,
            } => AtLevel::Proved {
                edge: DevelopedEdge { spans, bound, end },
                at,
            },
            Walk::Stopped { fail, t } => AtLevel::Unproved(Halt::Fail(fail).into_refusal(t)),
        })
    }

    /// The development of the read edge: the levels of cuts from coarse to `max_level`, the
    /// first whose largest span bound is within `target` is returned.
    fn develop_to(
        &self,
        start: &Pose,
        target: f64,
        max_level: u32,
    ) -> Result<DevelopedEdge, EdgeRefusal> {
        if target.is_nan() || target <= 0.0 {
            return Err(EdgeRefusal::NotFinite);
        }
        for level in 0..max_level {
            if let AtLevel::Proved { edge, .. } = self.develop_at(start, level)?
                && edge.bound <= target
            {
                return Ok(edge);
            }
        }
        match self.develop_at(start, max_level)? {
            AtLevel::Proved { edge, .. } if edge.bound <= target => Ok(edge),
            AtLevel::Proved { edge, at } => Err(EdgeRefusal::NotCertified {
                t: at,
                bound: edge.bound,
                target,
            }),
            AtLevel::Unproved(e) => Err(e),
        }
    }
}

/// The edge of `pcurve` over `range` on the certified-flat `flat`, at `depth` along its normal,
/// developed from `start` into Hermite spans each within `target` of the developed curve.
///
/// # Errors
/// [`EdgeRefusal::NotFinite`] for a non-finite input; [`EdgeRefusal::OffSurface`] where the
/// pcurve leaves the certified cells; [`EdgeRefusal::Singular`], [`EdgeRefusal::PastFocal`] and
/// [`EdgeRefusal::KnotLine`] for the refusals of the jets and the knot lines;
/// [`EdgeRefusal::NotCertified`] when the finest level does not reach `target`.
pub fn develop_edge(
    flat: &SplineFlat<'_>,
    depth: f64,
    pcurve: &NurbsCurve<2>,
    range: [f64; 2],
    start: &Pose,
    target: f64,
) -> Result<DevelopedEdge, EdgeRefusal> {
    read_edge(flat, depth, pcurve, range)?.develop(start, target)
}

/// Whether the direction box holds a unit vector: its least squared length is at most 1 and
/// its greatest at least 1, each rounded outward.
fn holds_unit_vector([dx, dy]: [Ivl; 2]) -> bool {
    round_down(dx.mig() * dx.mig() + dy.mig() * dy.mig()) <= 1.0
        && round_up(dx.mag() * dx.mag() + dy.mag() * dy.mag()) >= 1.0
}

/// One cubic Hermite piece of the net: over `t`, from `p[0]` with rate `d[0]` to `p[1]` with
/// rate `d[1]`; every point of it within `bound` of the developed curve at the same parameter.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FlatSpan {
    /// The parameter range `[start, end]` of the span.
    pub t: [f64; 2],
    /// The flat points at its ends.
    pub p: [Point2; 2],
    /// The flat rates at its ends.
    pub d: [Vec2; 2],
    /// The largest distance of the span from the developed curve over `t`.
    pub bound: f64,
}

/// A developed edge: its spans in order, the largest span bound, and the pose at its end.
#[derive(Clone, Debug, PartialEq)]
pub struct DevelopedEdge {
    /// The spans, end to end, in parameter order.
    pub spans: Vec<FlatSpan>,
    /// The largest of the spans' bounds.
    pub bound: f64,
    /// The pose at the edge's end.
    pub end: Pose,
}

impl FlatSpan {
    /// The net's point at `t`, the Hermite cubic of the span's ends and rates.
    #[must_use]
    pub fn point(&self, t: f64) -> Point2 {
        let [t0, t1] = self.t;
        let [p0, p1] = self.p;
        let [d0, d1] = self.d;
        let h = t1 - t0;
        let s = (t - t0) / h;
        let h00 = (1.0 + 2.0 * s) * (1.0 - s) * (1.0 - s);
        let h10 = s * (1.0 - s) * (1.0 - s) * h;
        let h01 = s * s * (3.0 - 2.0 * s);
        let h11 = -(s * s * (1.0 - s)) * h;
        Point2::new(
            p0.x * h00 + d0.x * h10 + p1.x * h01 + d1.x * h11,
            p0.y * h00 + d0.y * h10 + p1.y * h01 + d1.y * h11,
        )
    }

    /// The span as a cubic Bézier.
    #[must_use]
    pub fn bezier(&self) -> Segment {
        let [t0, t1] = self.t;
        let [p0, p3] = self.p;
        let [d0, d1] = self.d;
        let third = (t1 - t0) / 3.0;
        Segment::Cubic {
            start: p0,
            c1: p0 + d0 * third,
            c2: p3 - d1 * third,
            end: p3,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v3(x: f64, y: f64, z: f64) -> [Ivl; 3] {
        [Ivl::from(x), Ivl::from(y), Ivl::from(z)]
    }

    #[test]
    fn a_bound_is_summed_upward() {
        // 1 + 1e-17 rounds to 1 to nearest; a bound must not sit below its terms' exact sum.
        assert!(bound_sum(&[1.0, 1e-17]) > 1.0);
        assert!(bound_sum(&[0.25, 0.25]) >= 0.5);
        assert!(bound_sum(&[f64::NAN, 1.0]).is_nan());
    }

    #[test]
    fn a_call_that_fails_keeps_its_error() {
        // Only an enclosure that holds zero speed or normal is Singular; a refusal of another
        // kind behind a jet is returned as it is.
        let other = Halt::Error(EdgeRefusal::NotAPiece { piece: 3 });
        assert_eq!(
            other.into_refusal([0.0, 1.0]),
            EdgeRefusal::NotAPiece { piece: 3 }
        );
        assert_eq!(
            Halt::Fail(Fail::Focal).into_refusal([0.0, 1.0]),
            EdgeRefusal::PastFocal { t: [0.0, 1.0] }
        );
    }

    #[test]
    fn a_turn_is_the_angle_about_the_normal() {
        // An enclosure's relative width adds over every factor of a product or a quotient,
        // each rounded Ivl step adding at most 2 eps: 21 steps for sin = n . (a x b) / (la lb
        // ln) (the pin's count).
        const OPS: i32 = 21;
        let a = v3(1.0, 0.0, 0.0);
        let b = v3(0.0, 2.0, 0.0);
        let rel = scx_num::fmath::powi(1.0 + 2.0 * f64::EPSILON, OPS) - 1.0;
        let holds = |x: Ivl, exact: f64| {
            x.lo <= exact && exact <= x.hi && x.hi - x.lo <= 2.0 * rel * exact.abs().max(1.0)
        };
        let up = turn(a, b, v3(0.0, 0.0, 3.0));
        assert!(holds(up[0], 0.0) && holds(up[1], 1.0), "{up:?}");
        let down = turn(a, b, v3(0.0, 0.0, -3.0));
        assert!(holds(down[0], 0.0) && holds(down[1], -1.0), "{down:?}");
    }

    /// A finest level that misses the target names its worst span, its bound and the target
    /// (the pin's test, 1e-9 at level 5, on its right cone of half angle 0.4).
    #[test]
    fn a_target_the_finest_level_misses_is_not_certified() {
        use scx_nurbs::KnotVector;
        use scx_nurbs_surface::Net;
        let w = core::f64::consts::FRAC_1_SQRT_2;
        let (r0, r1) = (1.0, 1.0 + 2.0 * scx_num::fmath::tan(0.4));
        let row = |r: f64, z: f64| [[r, 0.0, z, 1.0], [r * w, r * w, z * w, w], [0.0, r, z, 1.0]];
        let (low, high) = (row(r0, 0.0), row(r1, 2.0));
        let net: Vec<[f64; 4]> = low.iter().zip(&high).flat_map(|(a, b)| [*a, *b]).collect();
        let quarter = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let linear = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let surface = NurbsSurface::from_homogeneous(
            quarter,
            linear.clone(),
            Net::new(3, 2, net.iter().map(|h| [h[0], h[1], h[2]]).collect()).unwrap(),
            Net::new(3, 2, net.iter().map(|h| h[3]).collect()).unwrap(),
        )
        .unwrap();
        let flat = crate::certify_flat(&surface, [[0.0, 1.0], [0.0, 1.0]]).unwrap();
        let pc = NurbsCurve::new(linear, vec![[0.0, 0.0], [1.0, 1.0]], None).unwrap();
        let read = read_edge(&flat, 0.0, &pc, [0.0, 1.0]).unwrap();
        let start = Pose::at(Point2::ORIGIN, 0.0);
        let target = 1e-9;
        match read.develop_to(&start, target, 5) {
            Err(EdgeRefusal::NotCertified {
                target: t, bound, ..
            }) => {
                assert_eq!(t, target);
                assert!(bound > target);
            }
            other => panic!("expected NotCertified, got {other:?}"),
        }
    }

    #[test]
    fn a_hermite_span_meets_its_ends_and_rates() {
        let span = FlatSpan {
            t: [1.0, 3.0],
            p: [Point2::new(0.0, 0.0), Point2::new(2.0, 1.0)],
            d: [Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0)],
            bound: 0.0,
        };
        assert_eq!(span.point(1.0), Point2::new(0.0, 0.0));
        assert_eq!(span.point(3.0), Point2::new(2.0, 1.0));
        let Segment::Cubic { start, c1, c2, end } = span.bezier() else {
            panic!("a cubic");
        };
        let third = 2.0 / 3.0;
        assert_eq!(
            (start, c1, c2, end),
            (
                Point2::new(0.0, 0.0),
                Point2::new(third, 0.0),
                Point2::new(2.0, 1.0 - third),
                Point2::new(2.0, 1.0)
            )
        );
    }
}
