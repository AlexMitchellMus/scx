// Written for solidcorex. Apache-2.0.
//! The bicubically blended Coons patch: four sides and the derivative across each, so two
//! patches given one side and cross derivatives that sum along it to a multiple of its
//! tangent meet tangent there (module docs of `patch`).

use scx_nurbs::{CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;

use super::{H, PatchError, defect};

/// `a + b`.
pub(super) fn add(a: H, b: H) -> H {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]
}

/// `a - b`.
pub(super) fn sub(a: H, b: H) -> H {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3]]
}

/// `s a`.
pub(super) fn scale(s: f64, a: H) -> H {
    a.map(|x| s * x)
}

/// The Bezier curve of the control points on `[0, 1]`.
pub(super) fn bezier(points: Vec<H>) -> Result<NurbsCurve<4>, PatchError> {
    let p = points
        .len()
        .checked_sub(1)
        .ok_or(defect("a Bezier curve's points"))?;
    let mut knots = vec![0.0; p + 1];
    knots.resize(2 * p + 2, 1.0);
    let kv = KnotVector::new(p, knots).map_err(PatchError::Compatible)?;
    NurbsCurve::new(kv, points, None).map_err(PatchError::Compatible)
}

/// The cubic on `[0, 1]` from `p0` with derivative `m0` to `p1` with derivative `m1`.
pub(super) fn hermite(p0: H, m0: H, p1: H, m1: H) -> Result<NurbsCurve<4>, PatchError> {
    bezier(vec![
        p0,
        add(p0, scale(1.0 / 3.0, m0)),
        sub(p1, scale(1.0 / 3.0, m1)),
        p1,
    ])
}

/// A curve's first and last control points, and its derivatives at its ends, on `[0, 1]`.
pub(super) fn end_derivatives(c: &NurbsCurve<4>) -> Result<[H; 2], PatchError> {
    let [_, d0] = c
        .derivs::<2>(0.0, scx_nurbs::Approach::Above)
        .map_err(PatchError::Compatible)?;
    let [_, d1] = c
        .derivs::<2>(1.0, scx_nurbs::Approach::Below)
        .map_err(PatchError::Compatible)?;
    Ok([d0, d1])
}

/// The cubic Hermite basis on `[0, 1]` in powers of `s`: the value at 0, the derivative at
/// 0, the derivative at 1, the value at 1.
const HERMITE: [[f64; 4]; 4] = [
    [1.0, 0.0, -3.0, 2.0],
    [0.0, 1.0, -2.0, 1.0],
    [0.0, 0.0, -1.0, 1.0],
    [0.0, 0.0, 3.0, -2.0],
];

/// The B-spline coefficients on `kv` (degree at least 3) of the cubic `sum a_k s^k`: its
/// blossom at each control point's knots, `sum_k a_k e_k(knots) / C(p, k)` with `e_k` the
/// elementary symmetric polynomial (the polar form of `s^k` as a polynomial of degree `p`).
fn coefficients(kv: &KnotVector, a: [f64; 4]) -> Result<Vec<f64>, PatchError> {
    let p = kv.degree();
    if p < 3 {
        return Err(defect("a cubic blend on a knot vector below degree 3"));
    }
    let knots = kv.knots();
    let n = kv.point_count();
    let mut binomial = [1.0_f64; 4];
    for k in 1..4 {
        let prev = binomial.get(k - 1).copied().unwrap_or(1.0);
        if let Some(b) = binomial.get_mut(k) {
            *b = prev * (p + 1 - k) as f64 / k as f64;
        }
    }
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let window = knots
            .get(i + 1..=i + p)
            .ok_or(defect("a control point's knots"))?;
        let mut e = [1.0_f64, 0.0, 0.0, 0.0];
        for &x in window {
            for k in (1..4).rev() {
                let lower = e.get(k - 1).copied().unwrap_or(0.0);
                if let Some(ek) = e.get_mut(k) {
                    *ek += lower * x;
                }
            }
        }
        let mut c = 0.0;
        for ((&ak, &ek), &bk) in a.iter().zip(&e).zip(&binomial) {
            c += ak * ek / bk;
        }
        out.push(c);
    }
    Ok(out)
}

/// Compatible curves: the shared knot vector and each one's control points.
fn compatible<const N: usize>(
    curves: [&NurbsCurve<4>; N],
) -> Result<(KnotVector, [Vec<H>; N]), PatchError> {
    let owned: Vec<NurbsCurve<4>> = curves.iter().map(|&c| c.clone()).collect();
    let all = CompatibleCurves::from_curves(&owned).map_err(PatchError::Compatible)?;
    let (kv, mut points, _) = all.into_parts();
    let n = kv.point_count();
    if points.len() != N * n {
        return Err(defect("compatible curves' points"));
    }
    let mut out: [Vec<H>; N] = core::array::from_fn(|_| Vec::new());
    for slot in out.iter_mut().rev() {
        *slot = points.split_off(points.len() - n);
    }
    Ok((kv, out))
}

/// A patch's sides and cross derivatives, all homogeneous on `[0, 1]`: the `v = 0` side
/// `bottom`, `v = 1` side `top`, both in `u`, with the `v` derivatives across them
/// `across_bottom` and `across_top`; the `u = 0` side `left` and `u = 1` side `right`, both
/// in `v`, with the `u` derivatives across them `across_left` and `across_right`. `twists`
/// are the mixed partials at the corners `(0, 0)`, `(1, 0)`, `(0, 1)`, `(1, 1)`.
pub(super) struct Hermite<'a> {
    pub bottom: &'a NurbsCurve<4>,
    pub top: &'a NurbsCurve<4>,
    pub across_bottom: &'a NurbsCurve<4>,
    pub across_top: &'a NurbsCurve<4>,
    pub left: &'a NurbsCurve<4>,
    pub right: &'a NurbsCurve<4>,
    pub across_left: &'a NurbsCurve<4>,
    pub across_right: &'a NurbsCurve<4>,
    pub twists: [H; 4],
}

/// The bicubically blended Coons patch `S = P_u + P_v - P_uv` of the data: `P_u` the sides
/// and cross derivatives in `v` blended by the cubic Hermite basis in `u`, `P_v` the same the
/// other way, `P_uv` the corners' points, derivatives and twists blended in both. Where the
/// data agree at the corners (the sides' end derivatives are the cross derivatives' ends,
/// the cross derivatives' end derivatives the twists), `S` takes every side and every cross
/// derivative. Written straight onto the compatible knot vectors: a cubic's B-spline
/// coefficients are its blossom. The border rows and columns take the sides bit for bit,
/// the corner data being read from the sides' own control points.
pub(super) fn hermite_net(h: &Hermite<'_>) -> Result<NurbsSurface<3>, PatchError> {
    hermite_net_on(h, [0.0, 1.0], [0.0, 1.0])
}

/// [`hermite_net`] with its knots mapped affinely from `[0, 1]` onto `u` and `v` (the data
/// still given on `[0, 1]`, the derivatives scaled to it): the same net, the ends exact.
pub(super) fn hermite_net_on(
    h: &Hermite<'_>,
    u: [f64; 2],
    v: [f64; 2],
) -> Result<NurbsSurface<3>, PatchError> {
    let (ku, [bp, tp, ebp, etp]) = compatible([h.bottom, h.top, h.across_bottom, h.across_top])?;
    let (kv, [lp, rp, dlp, drp]) = compatible([h.left, h.right, h.across_left, h.across_right])?;
    let first = |v: &[H]| v.first().copied().ok_or(defect("a first control point"));
    let last = |v: &[H]| v.last().copied().ok_or(defect("a last control point"));
    let [t00, t10, t01, t11] = h.twists;
    // m[a][b]: the u function a (value at 0, derivative at 0, derivative at 1, value at 1)
    // by the v function b, each datum read from the curve whose end it is.
    let m: [[H; 4]; 4] = [
        [first(&bp)?, first(&ebp)?, first(&etp)?, first(&tp)?],
        [first(&dlp)?, t00, t01, last(&dlp)?],
        [first(&drp)?, t10, t11, last(&drp)?],
        [last(&bp)?, last(&ebp)?, last(&etp)?, last(&tp)?],
    ];
    let mut cu = Vec::with_capacity(4);
    let mut cv = Vec::with_capacity(4);
    for a in HERMITE {
        cu.push(coefficients(&ku, a)?);
        cv.push(coefficients(&kv, a)?);
    }
    let u_curves = [&bp, &ebp, &etp, &tp];
    let v_curves = [&lp, &dlp, &drp, &rp];
    let (nu, nv) = (ku.point_count(), kv.point_count());
    // Polynomial data (positions of weight 1, derivatives of weight 0) give weight 1: the
    // blends' values sum to 1.
    let polynomial = u_curves.iter().chain(&v_curves).enumerate().all(|(k, c)| {
        let want = if matches!(k, 0 | 3 | 4 | 7) { 1.0 } else { 0.0 };
        c.iter().all(|q| q[3] == want)
    }) && h.twists.iter().all(|t| t[3] == 0.0);
    let mut homogeneous = Vec::with_capacity(nu * nv);
    for i in 0..nu {
        for j in 0..nv {
            let mut pu = [0.0; 4];
            let mut pv = [0.0; 4];
            let mut puv = [0.0; 4];
            for a in 0..4 {
                let ca = cu
                    .get(a)
                    .and_then(|c| c.get(i))
                    .copied()
                    .ok_or(defect("a u blend"))?;
                let cb = cv
                    .get(a)
                    .and_then(|c| c.get(j))
                    .copied()
                    .ok_or(defect("a v blend"))?;
                let qv = v_curves
                    .get(a)
                    .and_then(|c| c.get(j))
                    .copied()
                    .ok_or(defect("a v curve"))?;
                let qu = u_curves
                    .get(a)
                    .and_then(|c| c.get(i))
                    .copied()
                    .ok_or(defect("a u curve"))?;
                pu = add(pu, scale(ca, qv));
                pv = add(pv, scale(cb, qu));
                let row = m.get(a).ok_or(defect("a corner row"))?;
                let mut inner = [0.0; 4];
                for (b, &mab) in row.iter().enumerate() {
                    let cb = cv
                        .get(b)
                        .and_then(|c| c.get(j))
                        .copied()
                        .ok_or(defect("a v blend"))?;
                    inner = add(inner, scale(cb, mab));
                }
                puv = add(puv, scale(ca, inner));
            }
            let mut s = if j == 0 || j + 1 == nv {
                add(pv, sub(pu, puv))
            } else {
                add(pu, sub(pv, puv))
            };
            if polynomial {
                s[3] = 1.0;
            }
            homogeneous.push(s);
        }
    }
    let (ku, kv) = (mapped(&ku, u)?, mapped(&kv, v)?);
    super::from_net(ku, kv, nu, nv, &homogeneous)
}

/// `kv` on `[0, 1]` mapped affinely onto `[a, b]`, its ends exactly `a` and `b`.
fn mapped(kv: &KnotVector, [a, b]: [f64; 2]) -> Result<KnotVector, PatchError> {
    if a == 0.0 && b == 1.0 {
        return Ok(kv.clone());
    }
    let knots = kv
        .knots()
        .iter()
        .map(|&k| {
            if k <= 0.0 {
                a
            } else if k >= 1.0 {
                b
            } else {
                a + (b - a) * k
            }
        })
        .collect();
    KnotVector::new(kv.degree(), knots).map_err(PatchError::Compatible)
}
