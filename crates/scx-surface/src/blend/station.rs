// Written for solidcorex. Apache-2.0.
//! The station's system and its certified solve (the parent module's docs).

use core::convert::Infallible;

use scx_algo::krawczyk::{Invert, krawczyk_region, newton};
use scx_num::interval::Ivl;
use scx_num::trig::{Ranged, Trig};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::{Blend, Size, Station, StationError};
use crate::Surface;
use crate::patch::{Jet, Patch};

/// Both directions' pieces from above: a foot on a knot line takes the piece above it, as
/// [`Patch::at`] picks its home.
const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// One support's foot: its point, its partials, the unit normal towards the ball and that
/// normal's partials.
struct Foot<T> {
    p: Vec3<T>,
    su: Vec3<T>,
    sv: Vec3<T>,
    m: Vec3<T>,
    mu: Vec3<T>,
    mv: Vec3<T>,
}

/// The foot of the jet `j`, the ball on the side `sign` of it: `m = sign n / |n|` with
/// `n = S_u x S_v`, and `m_u = sign (n_u - n (n . n_u) / (n . n)) / |n|`, likewise in `v`.
fn foot<T: Trig>(j: &Jet<T>, sign: f64) -> Foot<T> {
    let n = j.su.cross(j.sv);
    let nu = j.suu.cross(j.sv) + j.su.cross(j.suv);
    let nv = j.suv.cross(j.sv) + j.su.cross(j.svv);
    let nn = n.dot(n);
    let k = T::lift(sign) / nn.sqrt();
    Foot {
        p: j.p,
        su: j.su,
        sv: j.sv,
        m: n * k,
        mu: (nu - n * (n.dot(nu) / nn)) * k,
        mv: (nv - n * (n.dot(nv) / nn)) * k,
    }
}

/// The system's value, its Jacobian by columns (in `u1, v1, u2, v2`), and the two offset
/// points (each the centre at a root) with the radius.
struct Value<T> {
    f: [T; 4],
    columns: [[T; 4]; 4],
    centres: [Vec3<T>; 2],
    radius: T,
}

/// The station's system (the parent module's docs) at the feet `a` and `b`, the spine's
/// point `c` and derivative `d`.
fn system<T: Trig>(a: &Foot<T>, b: &Foot<T>, size: Size, c: Vec3<T>, d: Vec3<T>) -> Value<T> {
    let zero = T::lift(0.0);
    let o = Vec3::new(zero, zero, zero);
    // the change of m_1 - m_2 along each unknown
    let dm = [a.mu, a.mv, -b.mu, -b.mv];
    let (r, dr) = match size {
        Size::Constant(l) => (T::lift(l.mm()), [zero; 4]),
        Size::ChordWidth(w) => {
            // r = w / |m_1 - m_2|, r_k = -r (dm . dm_k) / (dm . dm)
            let gap = a.m - b.m;
            let q = gap.dot(gap);
            let r = T::lift(w.mm()) / q.sqrt();
            (r, dm.map(|k| -(r * gap.dot(k)) / q))
        }
    };
    let v1 = a.p + a.m * r;
    let v2 = b.p + b.m * r;
    let own1 = [a.su + a.mu * r, a.sv + a.mv * r, o, o];
    let own2 = [o, o, b.su + b.mu * r, b.sv + b.mv * r];
    let columns = core::array::from_fn(|k| {
        let (o1, o2, rk) = (pick(&own1, k, o), pick(&own2, k, o), pick(&dr, k, zero));
        let d1 = o1 + a.m * rk;
        let d2 = o2 + b.m * rk;
        let g = d1 - d2;
        [g.x, g.y, g.z, d1.dot(d)]
    });
    let g = v1 - v2;
    Value {
        f: [g.x, g.y, g.z, (v1 - c).dot(d)],
        columns,
        centres: [v1, v2],
        radius: r,
    }
}

/// `xs[k]`, or `or` past the end (never, for the four unknowns).
fn pick<T: Copy>(xs: &[T; 4], k: usize, or: T) -> T {
    xs.get(k).copied().unwrap_or(or)
}

fn finite<T: Ranged>(x: T) -> bool {
    let (lo, hi) = x.ends();
    lo.is_finite() && hi.is_finite()
}

fn vec_finite<T: Ranged>(v: Vec3<T>) -> bool {
    finite(v.x) && finite(v.y) && finite(v.z)
}

fn value_finite<T: Ranged>(v: &Value<T>) -> bool {
    v.f.iter().all(|&x| finite(x)) && v.columns.iter().flatten().all(|&x| finite(x))
}

/// A surface's jet at `uv` in `f64`, `None` where a partial is missing.
fn jet_at(s: &Surface, uv: Point2) -> Option<Jet<f64>> {
    let j = s.jet::<2>(uv, ABOVE);
    Some(Jet {
        p: j.get(0, 0)?,
        su: j.get(1, 0)?,
        sv: j.get(0, 1)?,
        suu: j.get(2, 0)?,
        suv: j.get(1, 1)?,
        svv: j.get(0, 2)?,
    })
}

/// The pair of points of `x = [u1, v1, u2, v2]`.
fn uvs(x: [f64; 4]) -> [Point2; 2] {
    let [u1, v1, u2, v2] = x;
    [Point2::new(u1, v1), Point2::new(u2, v2)]
}

/// The station of `blend` at `t` (the parent module's docs).
pub(super) fn solve(blend: &Blend, t: f64) -> Result<Station, StationError> {
    if !t.is_finite() {
        return Err(StationError::ParamNotFinite { t });
    }
    let [s1, s2] = blend.supports();
    let surfaces = [s1.surface(), s2.surface()];
    let signs = [s1.side().sign(), s2.side().sign()];
    let size = blend.size();
    let [r1, r2] = [s1.rail().point(t), s2.rail().point(t)];
    let start = [r1.x, r1.y, r2.x, r2.y];

    // the spine at t: in f64 for Newton, enclosed for the proof
    let sj = blend.spine().jet::<1>(t, Approach::Above);
    let (c, d) = (sj.point - Point3::ORIGIN, pick1(&sj.d));
    let si = blend
        .spine()
        .jet_over::<Ivl, 1>(Ivl::from(t), Approach::Above);
    let ci = Vec3::new(si.point.x, si.point.y, si.point.z);
    let di = pick1(&si.d);

    let mut no_foot = None;
    let Ok(root) = newton(start, |x| {
        let mut feet = [None, None];
        let each = surfaces.iter().zip(signs).zip(uvs(x));
        for (k, (out, ((s, sign), uv))) in feet.iter_mut().zip(each).enumerate() {
            let f = jet_at(s, uv).map(|j| foot(&j, sign));
            match f {
                Some(f) if vec_finite(f.m) && vec_finite(f.mu) && vec_finite(f.mv) => {
                    *out = Some(f);
                }
                _ => {
                    no_foot = Some(k);
                    return Ok::<_, Infallible>(None);
                }
            }
        }
        let [Some(a), Some(b)] = feet else {
            return Ok(None);
        };
        let v = system(&a, &b, size, c, d);
        Ok(value_finite(&v).then_some((v.f, v.columns)))
    });
    if let Some(support) = no_foot {
        return Err(StationError::NoFoot { t, support });
    }
    let Some(x) = root else {
        return Err(StationError::Undecided { t, residual: None });
    };

    // the proof: each support's patch homed at Newton's foot, enclosed over boxes
    let [h1, h2] = uvs(x);
    let (Some(p1), Some(p2)) = (Patch::at(surfaces[0], h1), Patch::at(surfaces[1], h2)) else {
        return Err(StationError::Undecided { t, residual: None });
    };
    let over = |y: [Ivl; 4]| -> Option<Value<Ivl>> {
        let [u1, v1, u2, v2] = y;
        let a = foot(&p1.jet(u1, v1)?, signs[0]);
        let b = foot(&p2.jet(u2, v2)?, signs[1]);
        let v = system(&a, &b, size, ci, di);
        value_finite(&v).then_some(v)
    };
    let at_x = over(x.map(Ivl::from));
    let residual = at_x
        .as_ref()
        .map(|v| v.f.iter().fold(0.0_f64, |m, f| m.max(f.mag())));
    let undecided = StationError::Undecided { t, residual };
    let Some(c_inv) = point_columns(at_x.as_ref()).and_then(|j| j.inverse_of_columns()) else {
        return Err(undecided);
    };
    let Ok(proof) = krawczyk_region(
        x,
        c_inv,
        |y| Ok::<_, Infallible>(over(y).map(|v| v.f)),
        |y| Ok(over(y).map(|v| v.columns)),
    );
    let Some(proof) = proof else {
        return Err(undecided);
    };

    // the value at Newton's root, and the bound over the proved box
    let (Some(ja), Some(jb)) = (jet_at(surfaces[0], h1), jet_at(surfaces[1], h2)) else {
        return Err(undecided);
    };
    let (a, b) = (foot(&ja, signs[0]), foot(&jb, signs[1]));
    let v = system(&a, &b, size, c, d);
    let [v1, v2] = v.centres;
    let centre = Point3::ORIGIN + (v1 + v2) * 0.5;
    let feet = [Point3::ORIGIN + a.p, Point3::ORIGIN + b.p];
    let Some(boxed) = proved_points(&p1, &p2, signs, size, ci, di, proof.root) else {
        return Err(undecided);
    };
    let bound = [
        reach(boxed[0], centre),
        reach(boxed[1], centre),
        reach(boxed[2], feet[0]),
        reach(boxed[3], feet[1]),
    ]
    .into_iter()
    .fold(0.0_f64, f64::max);
    if !(bound.is_finite() && v.radius.is_finite()) {
        return Err(undecided);
    }
    Ok(Station {
        t,
        uv: [h1, h2],
        feet,
        centre,
        radius: v.radius,
        proved: proof.root,
        bound,
    })
}

/// The derivative of a first-order jet.
fn pick1<T: Copy>(d: &[Vec3<T>; 1]) -> Vec3<T> {
    let [d] = *d;
    d
}

/// The middles of the Jacobian enclosed at a point, the preconditioner's matrix.
fn point_columns(v: Option<&Value<Ivl>>) -> Option<[[f64; 4]; 4]> {
    v.map(|v| v.columns.map(|c| c.map(Ivl::mid)))
}

/// The two offset points and the two feet over the proved box `root`, each an enclosure
/// holding the exact one.
fn proved_points(
    p1: &Patch<'_>,
    p2: &Patch<'_>,
    signs: [f64; 2],
    size: Size,
    c: Vec3<Ivl>,
    d: Vec3<Ivl>,
    root: [Ivl; 4],
) -> Option<[Vec3<Ivl>; 4]> {
    let [u1, v1, u2, v2] = root;
    let a = foot(&p1.jet(u1, v1)?, signs[0]);
    let b = foot(&p2.jet(u2, v2)?, signs[1]);
    let v = system(&a, &b, size, c, d);
    let [c1, c2] = v.centres;
    let out = [c1, c2, a.p, b.p];
    out.iter().all(|&x| vec_finite(x)).then_some(out)
}

/// The farthest any point of the enclosure `b` lies from `p`, rounded up.
fn reach(b: Vec3<Ivl>, p: Point3) -> f64 {
    let e = |i: Ivl, x: f64| {
        let d = i - Ivl::from(x);
        Ivl::from(d.mag())
    };
    Vec3::new(e(b.x, p.x), e(b.y, p.y), e(b.z, p.z)).norm().hi
}
