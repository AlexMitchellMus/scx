// Written for solidcorex. Apache-2.0.
//! The bicubic Coons patch of four sides and the derivatives across them (the pin's
//! `create_coons_boundary_crvs`), the derivative across a side made from the normals at its
//! ends (`create_cross_boundary_deriv_crv`), and a derivative curve's end derivatives fitted
//! to given twists (`approx_cross_boundary_derivs`).
//!
//! **The patch.** The data are polynomial curves: positions of weight 1 and derivatives of
//! weight 0, so the patch is polynomial and exact; the pin refuses rational curves too. Each
//! is mapped onto `[0, 1]`, a derivative across scaled by the length of the domain it is taken
//! along, the twists by both, and the bicubically blended net is written by the n-sided
//! patch's own `hermite` (one implementation), its knots mapped back onto the sides' domains.
//! With [`Corners::Checked`] the corners must agree as the pin's `cpf` asks; with
//! [`Corners::Free`] the patch still takes every side, the corner data read from the
//! curve whose end it is.
//!
//! **The derivative across.** `B(t) = p(t) C'(t) + q(t) T(t)` along the side `C`, `T` linear
//! between the unit vectors `N x C'` at the ends and `p`, `q` linear, fixed by writing each
//! given end derivative in `(C', T)`. Written straight onto its knot vector: each control
//! point is the blossom of `B` at its knots, `C'`'s blossom being `C`'s difference in one
//! argument, so nothing is sampled or fitted. Where the pin takes the midpoint of the two lines'
//! closest points (off when an end derivative leaves the tangent plane), the coordinates here
//! are the projections onto the square pair `C'`, `T`; within the plane they are the same. The
//! curve runs on the side's own domain (the pin's product rescales the shorter of the side's
//! and `[0, 1]` onto the other).

use core::f64::consts::PI;
use std::borrow::Cow;

use scx_num::fmath::{cos, sin};
use scx_num::vector3d::Vec3;
use scx_nurbs::{Approach, KnotVector, NurbsCurve, NurbsError};
use scx_nurbs_surface::NurbsSurface;

use super::hermite::{Hermite, hermite_net_on};
use super::{H, PatchError, PatchRefusal, PatchUnsupported, defect};

/// How far apart, with [`Corners::Checked`], a derivative across may be at its ends from the
/// side's derivative there (the pin's `MODEL_TOL`).
pub const CORNER_TOLERANCE: f64 = 1e-7;

/// How far apart, with [`Corners::Checked`], the two twists at a corner may be (the pin's
/// `100 MODEL_TOL`).
pub const TWIST_TOLERANCE: f64 = 1e-5;

/// One curve of [`CoonsData`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum CoonsCurve {
    /// The `v = v0` side.
    Bottom,
    /// The `v = v1` side.
    Top,
    /// The `u = u0` side.
    Left,
    /// The `u = u1` side.
    Right,
    /// The `v` derivative along the bottom.
    AcrossBottom,
    /// The `v` derivative along the top.
    AcrossTop,
    /// The `u` derivative along the left.
    AcrossLeft,
    /// The `u` derivative along the right.
    AcrossRight,
}

/// The sides of a bicubic Coons patch and the derivatives across them: the bottom, the top
/// and the derivatives across them are curves in `u` on one domain `[u0, u1]`; the left, the
/// right and theirs in `v` on `[v0, v1]`. A derivative across is the patch's derivative in
/// the other parameter along the side (a vector, its control points vectors).
#[derive(Debug, Clone, Copy)]
pub struct CoonsData<'a> {
    /// The `v = v0` side.
    pub bottom: &'a NurbsCurve<3>,
    /// The `v = v1` side.
    pub top: &'a NurbsCurve<3>,
    /// The `u = u0` side.
    pub left: &'a NurbsCurve<3>,
    /// The `u = u1` side.
    pub right: &'a NurbsCurve<3>,
    /// The `v` derivative along the bottom.
    pub across_bottom: &'a NurbsCurve<3>,
    /// The `v` derivative along the top.
    pub across_top: &'a NurbsCurve<3>,
    /// The `u` derivative along the left.
    pub across_left: &'a NurbsCurve<3>,
    /// The `u` derivative along the right.
    pub across_right: &'a NurbsCurve<3>,
}

impl CoonsData<'_> {
    /// Every curve with its name.
    fn curves(&self) -> [(CoonsCurve, &NurbsCurve<3>); 8] {
        [
            (CoonsCurve::Bottom, self.bottom),
            (CoonsCurve::Top, self.top),
            (CoonsCurve::Left, self.left),
            (CoonsCurve::Right, self.right),
            (CoonsCurve::AcrossBottom, self.across_bottom),
            (CoonsCurve::AcrossTop, self.across_top),
            (CoonsCurve::AcrossLeft, self.across_left),
            (CoonsCurve::AcrossRight, self.across_right),
        ]
    }
}

/// Whether [`coons_bicubic`] checks the corners (the pin's `cpf`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Corners {
    /// Each derivative across meets the sides' derivatives at its ends within
    /// [`CORNER_TOLERANCE`], and the two twists at each corner (each derivative across's own
    /// derivative there) agree within [`TWIST_TOLERANCE`]: the patch then takes every side
    /// and every derivative across.
    Checked,
    /// No check: the patch takes every side, the derivatives across where the corners agree.
    Free,
}

/// Whether `c` is polynomial: no weights, or every weight 1.
fn polynomial(c: &NurbsCurve<3>) -> bool {
    c.weights().is_none_or(|w| w.iter().all(|&x| x == 1.0))
}

/// `c`'s value at `t`, from the side `side`.
fn value(c: &NurbsCurve<3>, t: f64, side: Approach) -> Result<Vec3, PatchError> {
    c.point(t, side)
        .map(Vec3::from_array)
        .map_err(PatchError::Compatible)
}

/// `c`'s first derivative at `t`, from the side `side`.
fn tangent(c: &NurbsCurve<3>, t: f64, side: Approach) -> Result<Vec3, PatchError> {
    let [_, d] = c.derivs::<2>(t, side).map_err(PatchError::Compatible)?;
    Ok(Vec3::from_array(d))
}

/// `c`'s control points lifted with weight `w`, scaled by `s`, mapped onto `[0, 1]`.
fn lifted(c: &NurbsCurve<3>, w: f64, s: f64) -> Result<NurbsCurve<4>, PatchError> {
    let points = c
        .points()
        .iter()
        .map(|p| [s * p[0], s * p[1], s * p[2], w])
        .collect();
    let h =
        NurbsCurve::new(c.knot_vector().clone(), points, None).map_err(PatchError::Compatible)?;
    super::unit(&h)
}

/// `c` raised to at least degree 3, for the cubic blends.
fn cubic(c: NurbsCurve<4>) -> Result<NurbsCurve<4>, PatchError> {
    match 3_usize.checked_sub(c.degree()) {
        Some(times) if times > 0 => c.elevate(times).map_err(PatchError::Compatible),
        _ => Ok(c),
    }
}

/// The bicubically blended Coons patch of four polynomial sides and the derivatives across
/// them (module docs; the pin's `create_coons_boundary_crvs`), on `[u0, u1] x [v0, v1]`.
///
/// # Errors
///
/// [`PatchUnsupported::Rational`] for a rational curve;
/// [`PatchRefusal::Domain`] when a curve's domain is not its family's (the bottom's, the
/// left's); with [`Corners::Checked`], [`PatchRefusal::CornerDerivative`] and
/// [`PatchRefusal::Twist`] where the corners disagree; [`PatchError::Compatible`] where the
/// curves cannot be made compatible.
pub fn coons_bicubic(
    data: &CoonsData<'_>,
    corners: Corners,
) -> Result<NurbsSurface<3>, PatchError> {
    use CoonsCurve as C;
    for (which, c) in data.curves() {
        if !polynomial(c) {
            return Err(PatchError::Unsupported(PatchUnsupported::Rational(which)));
        }
    }
    let (u, v) = (data.bottom.domain(), data.left.domain());
    let ([u0, u1], [v0, v1]) = ([u.min(), u.max()], [v.min(), v.max()]);
    for (which, c, [a, b]) in [
        (C::Top, data.top, [u0, u1]),
        (C::AcrossBottom, data.across_bottom, [u0, u1]),
        (C::AcrossTop, data.across_top, [u0, u1]),
        (C::Right, data.right, [v0, v1]),
        (C::AcrossLeft, data.across_left, [v0, v1]),
        (C::AcrossRight, data.across_right, [v0, v1]),
    ] {
        let d = c.domain();
        if d.min() != a || d.max() != b {
            return Err(PatchError::Refused(PatchRefusal::Domain(which)));
        }
    }
    let (below, above) = (Approach::Above, Approach::Below);
    if corners == Corners::Checked {
        // Each derivative across against the sides it meets at its ends, where it meets them.
        for (which, across, [a, b], [s0, s1], at, side) in [
            (
                C::AcrossLeft,
                data.across_left,
                [v0, v1],
                [data.bottom, data.top],
                u0,
                below,
            ),
            (
                C::AcrossRight,
                data.across_right,
                [v0, v1],
                [data.bottom, data.top],
                u1,
                above,
            ),
            (
                C::AcrossBottom,
                data.across_bottom,
                [u0, u1],
                [data.left, data.right],
                v0,
                below,
            ),
            (
                C::AcrossTop,
                data.across_top,
                [u0, u1],
                [data.left, data.right],
                v1,
                above,
            ),
        ] {
            for (end, (t, from, s)) in [(a, below, s0), (b, above, s1)].into_iter().enumerate() {
                let gap = (value(across, t, from)? - tangent(s, at, side)?).length();
                if gap.is_nan() || gap > CORNER_TOLERANCE {
                    return Err(PatchError::Refused(PatchRefusal::CornerDerivative {
                        curve: which,
                        end,
                        gap,
                    }));
                }
            }
        }
    }
    let (du, dv) = (u1 - u0, v1 - v0);
    // The twist at a corner: the mean of the two derivatives across's own derivatives there,
    // scaled onto `[0, 1]^2`.
    let twist = |corner: usize,
                 (c1, t1, s1): (&NurbsCurve<3>, f64, Approach),
                 (c2, t2, s2): (&NurbsCurve<3>, f64, Approach)|
     -> Result<H, PatchError> {
        let (a, b) = (tangent(c1, t1, s1)?, tangent(c2, t2, s2)?);
        let gap = (a - b).length();
        if corners == Corners::Checked && (gap.is_nan() || gap > TWIST_TOLERANCE) {
            return Err(PatchError::Refused(PatchRefusal::Twist { corner, gap }));
        }
        let m = (a + b) * 0.5 * (du * dv);
        Ok([m.x, m.y, m.z, 0.0])
    };
    let twists = [
        twist(
            0,
            (data.across_left, v0, below),
            (data.across_bottom, u0, below),
        )?,
        twist(
            1,
            (data.across_bottom, u1, above),
            (data.across_right, v0, below),
        )?,
        twist(
            2,
            (data.across_top, u0, below),
            (data.across_left, v1, above),
        )?,
        twist(
            3,
            (data.across_right, v1, above),
            (data.across_top, u1, above),
        )?,
    ];
    let bottom = cubic(lifted(data.bottom, 1.0, 1.0)?)?;
    let left = cubic(lifted(data.left, 1.0, 1.0)?)?;
    let top = lifted(data.top, 1.0, 1.0)?;
    let right = lifted(data.right, 1.0, 1.0)?;
    let across_bottom = lifted(data.across_bottom, 0.0, dv)?;
    let across_top = lifted(data.across_top, 0.0, dv)?;
    let across_left = lifted(data.across_left, 0.0, du)?;
    let across_right = lifted(data.across_right, 0.0, du)?;
    hermite_net_on(
        &Hermite {
            bottom: &bottom,
            top: &top,
            across_bottom: &across_bottom,
            across_top: &across_top,
            left: &left,
            right: &right,
            across_left: &across_left,
            across_right: &across_right,
            twists,
        },
        [u0, u1],
        [v0, v1],
    )
}

/// The blossom of `c` (polynomial, degree `p = args.len()`) on its span `j` at `args`: de
/// Boor's algorithm with level `k` at `args[k]`.
fn blossom(c: &NurbsCurve<3>, j: usize, args: &[f64]) -> Option<Vec3> {
    let (knots, p) = (c.knots(), c.degree());
    let mut d: Vec<Vec3> = c
        .points()
        .get(j.checked_sub(p)?..=j)?
        .iter()
        .map(|&q| Vec3::from_array(q))
        .collect();
    for (k, &x) in args.iter().enumerate() {
        let level = k + 1;
        for i in (level..=p).rev() {
            let idx = j - p + i;
            let (lo, hi) = (*knots.get(idx)?, *knots.get(idx + p + 1 - level)?);
            let a = (x - lo) / (hi - lo);
            let (prev, here) = (*d.get(i - 1)?, *d.get(i)?);
            *d.get_mut(i)? = prev * (1.0 - a) + here * a;
        }
    }
    d.get(p).copied()
}

/// The derivative across `side` (polynomial) from the unit normals `normals` of the surface
/// beside it at its ends and the derivatives across it `ends` there (module docs; the pin's
/// `create_cross_boundary_deriv_crv`): `B = p C' + q T` on the side's domain, of degree
/// `max(p, 2)`, its end control points `ends` exactly.
///
/// # Errors
///
/// [`PatchUnsupported::RationalAcross`] for a rational side; [`PatchUnsupported::Kinked`]
/// where the side is only continuous at a knot (its derivative jumps there);
/// [`PatchRefusal::NoTangent`] where the side's derivative is zero at an end or along the
/// normal there; [`PatchError::Compatible`] for an unclamped side.
pub fn cross_derivative(
    side: &NurbsCurve<3>,
    normals: [Vec3; 2],
    ends: [Vec3; 2],
) -> Result<NurbsCurve<3>, PatchError> {
    if !polynomial(side) {
        return Err(PatchError::Unsupported(PatchUnsupported::RationalAcross));
    }
    let kv = side.knot_vector();
    if !kv.is_clamped() {
        return Err(PatchError::Compatible(NurbsError::Unclamped));
    }
    let pc = side.degree();
    let d = side.domain();
    let (a, b) = (d.min(), d.max());
    let (ds, de) = (
        tangent(side, a, Approach::Above)?,
        tangent(side, b, Approach::Below)?,
    );
    let across = |end: usize, n: Vec3, d: Vec3| -> Result<Vec3, PatchError> {
        let no = PatchError::Refused(PatchRefusal::NoTangent { end });
        let l = d.length_squared();
        if pc == 0 || l.is_nan() || l <= 0.0 {
            return Err(no);
        }
        n.cross(d)
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec)
            .ok_or(no)
    };
    let [ns, ne] = normals;
    let (ts, te) = (across(0, ns, ds)?, across(1, ne, de)?);
    // `C'` and `T` are square: each end's coordinates are projections.
    let [bs, be] = ends;
    let (p0, q0) = (bs.dot(ds) / ds.length_squared(), bs.dot(ts));
    let (p1, q1) = (be.dot(de) / de.length_squared(), be.dot(te));
    // `q T = A + B l + C l^2` with `l = (t - a) / (b - a)`.
    let qa = ts * q0;
    let qb = (te - ts) * q0 + ts * (q1 - q0);
    let qc = (te - ts) * (q1 - q0);
    // The knots: degree `r`; a knot of multiplicity `m` in the side, where `C'` has
    // continuity `pc - 1 - m`, has multiplicity `r - (pc - 1 - m)`.
    let r = pc.max(2);
    let mut knots = Vec::with_capacity(kv.knots().len() + kv.span_count() + 2 * (r - pc));
    for (k, m) in kv.breakpoints() {
        let times = if k == a || k == b {
            r + 1
        } else if m >= pc {
            return Err(PatchError::Unsupported(PatchUnsupported::Kinked));
        } else {
            r + 1 + m - pc
        };
        knots.extend(core::iter::repeat_n(k, times));
    }
    let kb = KnotVector::new(r, knots).map_err(PatchError::Compatible)?;
    let kk = kb.knots();
    let n = kb.point_count();
    let p_at = |x: f64| {
        let l = (x - a) / (b - a);
        p0 + (p1 - p0) * l
    };
    let (b1, b2) = (r as f64, (r * (r - 1)) as f64 / 2.0);
    let mut points = Vec::with_capacity(n);
    for i in 0..n {
        let args = kk
            .get(i + 1..=i + r)
            .ok_or(defect("a control point's knots"))?;
        // A non-empty span the control point bears on, and the side's span there.
        let s = (i..=i + r)
            .find(|&s| matches!((kk.get(s), kk.get(s + 1)), (Some(x), Some(y)) if x < y))
            .ok_or(defect("a control point's span"))?;
        let (Some(&x), Some(&y)) = (kk.get(s), kk.get(s + 1)) else {
            return Err(defect("a span's knots"));
        };
        let j = kv
            .span(0.5 * (x + y), Approach::Above)
            .map_err(PatchError::Compatible)?;
        let (Some(&lo), Some(&hi)) = (kv.knots().get(j), kv.knots().get(j + 1)) else {
            return Err(defect("a side's span"));
        };
        // `p C'` of degree `pc`: `(1 / pc) sum_k p(y_k) c'(y without y_k)`, `c'` the
        // derivative's blossom `pc (c(.., hi) - c(.., lo)) / (hi - lo)`.
        let pd = |ys: &[f64]| -> Option<Vec3> {
            let mut sum = Vec3::new(0.0, 0.0, 0.0);
            let mut buf = Vec::with_capacity(ys.len());
            for k in 0..ys.len() {
                buf.clear();
                buf.extend(
                    ys.iter()
                        .enumerate()
                        .filter(|&(i, _)| i != k)
                        .map(|(_, &y)| y),
                );
                buf.push(hi);
                let up = blossom(side, j, &buf)?;
                *buf.last_mut()? = lo;
                let down = blossom(side, j, &buf)?;
                sum += (up - down) * (p_at(*ys.get(k)?) / (hi - lo));
            }
            Some(sum)
        };
        // As degree `r`: the mean over the `pc`-subsets of the arguments (`r = pc`, or
        // `pc = 1` and `r = 2`).
        let first = if r == pc {
            pd(args)
        } else {
            match args {
                [x, y] => pd(&[*x]).zip(pd(&[*y])).map(|(f, g)| (f + g) * 0.5),
                _ => None,
            }
        }
        .ok_or(defect("a derivative's blossom"))?;
        // `q T`: `l^k` has the blossom `e_k(l_1 .. l_r) / C(r, k)`.
        let (mut e1, mut e2) = (0.0, 0.0);
        for &x in args {
            let l = (x - a) / (b - a);
            e2 += e1 * l;
            e1 += l;
        }
        let second = qa + qb * (e1 / b1) + qc * (e2 / b2);
        points.push((first + second).to_array());
    }
    if let Some(q) = points.first_mut() {
        *q = bs.to_array();
    }
    if let Some(q) = points.last_mut() {
        *q = be.to_array();
    }
    NurbsCurve::new(kb, points, None).map_err(PatchError::Compatible)
}

/// The angle between `a` and `b`, refused where either is zero.
/// Whether `a` and `b` are more than the angle with sine `sine` and cosine `cosine` apart.
/// The angle between them, `t` in `[0, pi]`, exceeds `angle` in `(0, pi]` exactly when
/// `sin(t - angle) > 0`, that is `|a x b| cos(angle) > (a . b) sin(angle)`: no inverse
/// trigonometry, and an angle equal to `angle` is within it. `cos(angle) = -1` holds every pair.
fn apart(end: usize, a: Vec3, b: Vec3, [sine, cosine]: [f64; 2]) -> Result<bool, PatchError> {
    let (la, lb) = (a.length_squared(), b.length_squared());
    if !(la > 0.0 && lb > 0.0) {
        return Err(PatchError::Refused(PatchRefusal::ZeroAcross { end }));
    }
    Ok(cosine > -1.0 && a.cross(b).length() * cosine > a.dot(b) * sine)
}

/// The derivative across `across` (polynomial) with its end derivatives `twists`, its
/// direction kept within `angle` (radians, in `(0, pi]`) of the given one's (the pin's
/// `approx_cross_boundary_derivs`): its second and last-but-one control points are moved to
/// give the twists, after a knot is inserted near each end where the moved point would turn
/// more than `angle`, at the pin's distance `sin(angle) p |P| / (|d - D| + sin(angle) |D|)`
/// (`P` the end point, `D` its derivative, `d` the twist). On a single span whose two new
/// knots would come within a quarter of it, the span is first split at its middle. A curve
/// of fewer than four control points is first raised in degree, so the two moved points are
/// two (the pin moves one point twice).
///
/// # Errors
///
/// [`PatchUnsupported::RationalAcross`] for a rational curve; [`PatchRefusal::AcrossAngle`]
/// for an angle outside `(0, pi]`; [`PatchRefusal::ZeroAcross`] where an end's control
/// vector or its moved point is zero; [`PatchRefusal::EndKnot`] where a new knot falls
/// outside its end span.
pub fn fit_cross_ends(
    across: &NurbsCurve<3>,
    twists: [Vec3; 2],
    angle: f64,
) -> Result<NurbsCurve<3>, PatchError> {
    if !polynomial(across) {
        return Err(PatchError::Unsupported(PatchUnsupported::RationalAcross));
    }
    if !(angle > 0.0 && angle <= PI) {
        return Err(PatchError::Refused(PatchRefusal::AcrossAngle));
    }
    // Unit weights dropped; fewer than four points raised. Otherwise `across` as it is.
    let mut c = if across.weights().is_none() && across.points().len() >= 4 {
        Cow::Borrowed(across)
    } else {
        let mut c = NurbsCurve::new(across.knot_vector().clone(), across.points().to_vec(), None)
            .map_err(PatchError::Compatible)?;
        while c.points().len() < 4 {
            c = c.elevate(1).map_err(PatchError::Compatible)?;
        }
        Cow::Owned(c)
    };
    let [ds, de] = twists;
    let sine = sin(angle);
    let turn = [sine, cos(angle)];
    let mut split = false;
    loop {
        let (bs, be) = inner(&c, ds, de)?;
        let pts = c.points();
        let n = pts.len() - 1;
        let at = |i: usize| {
            pts.get(i)
                .map(|&q| Vec3::from_array(q))
                .ok_or(defect("a control point"))
        };
        let (s0, s1, e1, e0) = (at(0)?, at(1)?, at(n - 1)?, at(n)?);
        let over_s = apart(0, s1, bs, turn)?;
        let over_e = apart(1, e1, be, turn)?;
        if !over_s && !over_e {
            return with_inner(&c, bs, be);
        }
        let (k, p) = (c.knots(), c.degree());
        let knot = |i: usize| k.get(i).copied().ok_or(defect("a knot"));
        let (lo, hi) = (knot(p)?, knot(n + 1)?);
        let step = |end: usize, point: Vec3, twist: Vec3, t: f64, side| {
            let d = tangent(&c, t, side)?;
            let step =
                sine * p as f64 * point.length() / ((twist - d).length() + sine * d.length());
            if step > 0.0 && step.is_finite() {
                Ok(step)
            } else {
                Err(PatchError::Refused(PatchRefusal::EndKnot { end }))
            }
        };
        let ts = if over_s {
            let t = lo + step(0, s0, ds, lo, Approach::Above)?;
            if !(t <= knot(p + 1)? && t < hi) {
                return Err(PatchError::Refused(PatchRefusal::EndKnot { end: 0 }));
            }
            Some(t)
        } else {
            None
        };
        let te = if over_e {
            let t = hi - step(1, e0, de, hi, Approach::Below)?;
            if !(t >= knot(n)? && t > lo) {
                return Err(PatchError::Refused(PatchRefusal::EndKnot { end: 1 }));
            }
            Some(t)
        } else {
            None
        };
        if let (false, true, Some(s), Some(e)) = (split, n == p, ts, te)
            && e - s < 0.25 * (hi - lo)
        {
            c = c
                .insert_knot(0.5 * (lo + hi), 1)
                .map(Cow::Owned)
                .map_err(PatchError::Compatible)?;
            split = true;
            continue;
        }
        for t in [ts, te].into_iter().flatten() {
            c = Cow::Owned(c.insert_knot(t, 1).map_err(PatchError::Compatible)?);
        }
        let (bs, be) = inner(&c, ds, de)?;
        return with_inner(&c, bs, be);
    }
}

/// The second and last-but-one control points that give `c` the end derivatives `ds` and
/// `de`: `P_0 + (dt / p) ds` and `P_n - (dt / p) de`, `dt` the end span's length.
fn inner(c: &NurbsCurve<3>, ds: Vec3, de: Vec3) -> Result<(Vec3, Vec3), PatchError> {
    let (k, pts, p) = (c.knots(), c.points(), c.degree());
    let n = pts.len().checked_sub(1).ok_or(defect("a curve's points"))?;
    let (Some(&s0), Some(&e0)) = (pts.first(), pts.last()) else {
        return Err(defect("a curve's ends"));
    };
    let span = |i: usize| -> Result<f64, PatchError> {
        Ok(k.get(i + 1).ok_or(defect("a knot"))? - k.get(i).ok_or(defect("a knot"))?)
    };
    let f = p as f64;
    Ok((
        Vec3::from_array(s0) + ds * (span(p)? / f),
        Vec3::from_array(e0) - de * (span(n)? / f),
    ))
}

/// `c` with its second and last-but-one control points `bs` and `be`.
fn with_inner(c: &NurbsCurve<3>, bs: Vec3, be: Vec3) -> Result<NurbsCurve<3>, PatchError> {
    let mut pts = c.points().to_vec();
    let n = pts.len();
    *pts.get_mut(1).ok_or(defect("a second point"))? = bs.to_array();
    *pts.get_mut(n - 2).ok_or(defect("a last-but-one point"))? = be.to_array();
    NurbsCurve::new(c.knot_vector().clone(), pts, None).map_err(PatchError::Compatible)
}
