// Written for solidcorex. Apache-2.0.
//! The pin's boundary plane test, proved (row PF693): two NURBS patches on opposite sides of
//! the plane of a rim each has in it meet only along those rims.
//!
//! The pin's `do_boundary_plane_test` (`intersect/surface_intersector/p2.rs`) asks, for every
//! pair of planar sides of two B-spline patches whose planes face each other, whether five
//! samples of each side lie on the far side of the other's plane. If they lie within the
//! planes' tolerance it intersects the two side curves (`global_curve_intersect`) and answers
//! with what they share: a point is a touch, a stretch a curve along the side. Two bands of a
//! loft joined at a section are such a pair (`sweeps/1140`, `booleans/1140`): the survey
//! cannot settle them, as the two surfaces agree to first order all along the rim.
//!
//! Here the same answer is proved, up to the rims' meetings, which are kept sampled where
//! the curve search does not prove them, as the pin keeps them (below).
//!
//! # The proof
//!
//! A candidate plane `Π` (unit normal `n`, through `p0`) is that of a side of either patch
//! whose control row lies in a plane, the row's points within `e` of it ([`Side`]). Write
//! `h(x) = n . (x - p0)`. The other patch qualifies when one of its sides has its row within
//! `e'` of `Π` too. Of each patch only the control points whose B-splines reach its clip are
//! read: the clip's points are convex combinations of those.
//!
//! - Every such point of the first patch off its rim row has `h >= m > 0`, and every one of
//!   the second off its rim row `h <= -m' < 0` (or the other way about). So the first patch
//!   lies in `h >= -e`, the second in `h <= e'`, and a point within the coincidence `c` of both
//!   has `h` in `[-e - c, e' + c]`: the slab.
//! - At a point of the first patch over `(u, v)`, with `v` across its rim, `h = Σ R_ij h_ij >=
//!   -e + m W`, where `W` is the sum of the rational B-splines off the rim row. With the
//!   weights' least ratio `r`, `W >= r (1 - N(v))`, `N` the rim row's B-spline across, which
//!   on the clamped end span of length `s` is `(1 - x)^p` at `x` of the span from the rim, and
//!   `0` past it. `1 - (1 - x)^p >= x`, so inside the slab `x <= w / r` with `w = (e + e' + 2c)
//!   / m`: the point is within `ρ = s w / r` of the rim in the parameter, within
//!   `δ = ρ max |S_v|` in space. The second patch alike.
//! - Each `δ` at most a quarter of the coincidence (as [`shared_rims`](super::shared) asks),
//!   every place where the patches come within `c` of each other lies within `c + δ` of each
//!   rim curve, so where the two rim curves meet within `c` ([`Curve::meetings`], proved): a
//!   point is a touch, a stretch along both rims a curve.
//!
//! Where any step before the rims' meetings does not close, the pair goes on to the survey,
//! as before.
//!
//! # The rims' meetings, sampled where the search does not prove them
//!
//! The pin takes whatever `global_curve_intersect` answers. So here, parity first: where
//! [`Curve::meetings`] does not prove its meetings to be all of them (and its stretches do
//! not cover both rims whole), the meetings it found are the answer all the same, and the
//! result owes [`Owed::BoundaryPlaneMeetings`]; where a stretch is not proved along, it owes
//! the overlap's [`Owed::MeetingOverlapSampled`] as the search gives it. [`Traced`] carries
//! one kind: where both apply, the unproved meetings' kind is recorded and the overlap's is
//! shadowed, so whoever certifies `BoundaryPlaneMeetings` re-checks the overlaps too. No
//! fit and no second try: one search, its answer kept as the pin keeps it.
//!
//! # The net cut to the clip
//!
//! The pin asks the test of the patch the face's clip cuts from the surface (its
//! `extract_patch`). So here: where the clip stops inside the domain along a clamped direction,
//! the net is first cut there ([`NurbsSurface::split`], as [`NurbsSurface::restrict`]), and
//! the clip's sides are the cut net's rims (row PF693, the `booleans/1140` pairs whose clips
//! stop at the halving cut). The cut keeps the parameters, so the rim curves, the uvs and the
//! partials across the strip are read from the surface itself; only the cut net's points and
//! weights, which the plane, the stand and the end span are read from, carry the cut's
//! rounding, and [`Cut`] bounds it: every distance from the plane is widened by it and every
//! weight ratio narrowed by it, so the proof is that of the exact cut net.

use std::sync::Arc;

use scx_curve::{Curve, Curve2, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{About, NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::net::up;
use super::shared::{line_on, slope};
use super::traced::{Branch, Certificate, CurveBound, End, Ends, OnSurface, Rim, Touch, Traced};
use crate::error::SsiError;

/// A side of a patch's domain: where parameter `axis` is at its least (`high` false) or its
/// greatest.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Side {
    axis: ParamAxis,
    high: bool,
}

const SIDES: [Side; 4] = [
    Side {
        axis: ParamAxis::U,
        high: false,
    },
    Side {
        axis: ParamAxis::V,
        high: false,
    },
    Side {
        axis: ParamAxis::U,
        high: true,
    },
    Side {
        axis: ParamAxis::V,
        high: true,
    },
];

const fn other(axis: ParamAxis) -> ParamAxis {
    match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }
}

/// `x`'s range along `axis`.
fn range(x: &Extent2d, axis: ParamAxis) -> (f64, f64) {
    match axis {
        ParamAxis::U => (x.x_min(), x.x_max()),
        ParamAxis::V => (x.y_min(), x.y_max()),
    }
}

/// A surface's net cut to a clip ([module docs](self#the-net-cut-to-the-clip)), with bounds
/// on how far the computed net is from the exact one.
struct Cut {
    /// The net over the clip along every clamped direction it stops inside; the domain
    /// elsewhere.
    net: NurbsSurface<3>,
    /// A bound on each control point's distance from the exact cut's (per coordinate,
    /// so also on any unit direction's dot product); 0 where nothing is cut.
    point: f64,
    /// A bound on each weight's distance from the exact cut's.
    weight: f64,
}

/// `n` cut to `clip` along each direction whose knots are clamped and which the clip stops
/// inside, with the rounding bounds of [`Cut`]; `None` where a split is refused or the
/// bounds give no positive weight.
///
/// Each split inserts its knot up to the degree (Boehm's insertion, the complement factors):
/// every new homogeneous coordinate is `a A + b B` with `a = alpha` (one division of two
/// differences, relative error at most `gamma(3)`), `b = 1 - fl(alpha)` (absolute error at
/// most `gamma(4)`) and `|a| + |b| <= 1 + gamma(4)`, so each level of insertion adds at most
/// `gamma(12) M` (`M` the net's greatest homogeneous coordinate or weight, which convex
/// combinations do not grow) and carries the error before it times `1 + gamma(4)`: after `L`
/// levels at most `gamma(16 L + 4) M`. A rational net's points are its homogeneous points over
/// its weights, which moves each by at most `(e_h (1 + |P|)) / (w - e_h)` and the division's
/// own `gamma(2) |P|`.
fn cut(n: &NurbsSurface<3>, clip: &Extent2d) -> Option<Cut> {
    let mut net = n.clone();
    let mut levels = 0_usize;
    for axis in [ParamAxis::U, ParamAxis::V] {
        let kv = n.knot_vector(axis);
        if !kv.is_clamped() {
            continue;
        }
        let (a, b) = range(&n.domain(), axis);
        let (lo, hi) = range(clip, axis);
        if a < lo && lo < b {
            net = net.split(axis, lo).ok()?.1;
            levels += kv.degree();
        }
        if a < hi && hi < b {
            net = net.split(axis, hi).ok()?.0;
            levels += kv.degree();
        }
    }
    if levels == 0 {
        return Some(Cut {
            net,
            point: 0.0,
            weight: 0.0,
        });
    }
    let biggest = |xs: &mut dyn Iterator<Item = f64>| xs.fold(0.0_f64, |m, x| m.max(x.abs()));
    let m_h = match (n.weighted_points(), n.weights()) {
        (Some(wp), Some(w)) => biggest(&mut wp.points().iter().flatten().copied())
            .max(biggest(&mut w.points().iter().copied())),
        _ => biggest(&mut n.points().points().iter().flatten().copied()),
    };
    let e_h = up(gamma(16 * levels + 4) * m_h);
    let p_max = biggest(&mut net.points().points().iter().flatten().copied());
    let (point, weight) = match net.weights() {
        None => (e_h, 0.0),
        Some(w) => {
            let w_min = w.points().iter().copied().fold(f64::INFINITY, f64::min);
            let room = (Ivl::from(w_min) - Ivl::from(e_h)).lo;
            if room.is_nan() || room <= 0.0 {
                return None;
            }
            let moved = (Ivl::from(e_h) * (Ivl::from(1.0) + Ivl::from(p_max)) / Ivl::from(room)
                + Ivl::from(gamma(2)) * Ivl::from(p_max))
            .hi;
            (moved, e_h)
        }
    };
    (point.is_finite() && weight.is_finite()).then_some(Cut { net, point, weight })
}

/// One patch over its clip, with a side whose rim the clip reaches.
struct Patch<'s> {
    /// The surface: its rim curves, uvs and partials.
    n: &'s NurbsSurface<3>,
    /// Its net cut to the clip: its points, weights and knots across.
    cut: &'s Cut,
    clip: Extent2d,
    side: Side,
    /// The fixed parameter of the side.
    at: f64,
    /// The indices along the side whose B-splines reach the clip.
    along: Vec<usize>,
    /// The indices across the side whose B-splines reach the clip; the rim row's is one of
    /// them.
    across: Vec<usize>,
    /// The rim row's index across.
    rim: usize,
}

/// The indices of `kv`'s B-splines whose supports reach `[lo, hi]`.
fn reach(kv: &KnotVector, lo: f64, hi: f64) -> Vec<usize> {
    let (deg, k) = (kv.degree(), kv.knots());
    (0..kv.point_count())
        .filter(|&i| {
            let (Some(&s0), Some(&s1)) = (k.get(i), k.get(i + deg + 1)) else {
                return false;
            };
            s0 <= hi && s1 >= lo
        })
        .collect()
}

impl<'s> Patch<'s> {
    /// `n` over `clip` at `side`, when the clip reaches that side of the cut net's domain and
    /// the knots across it are clamped.
    fn of(n: &'s NurbsSurface<3>, cut: &'s Cut, clip: &Extent2d, side: Side) -> Option<Self> {
        let net = &cut.net;
        let d = net.domain();
        let (lo, hi) = range(&d, side.axis);
        let (clo, chi) = range(clip, side.axis);
        let at = if side.high { hi } else { lo };
        if (side.high && chi != hi) || (!side.high && clo != lo) {
            return None;
        }
        let kx = net.knot_vector(side.axis);
        if !kx.is_clamped() || kx.degree() == 0 {
            return None;
        }
        let ka = net.knot_vector(other(side.axis));
        let (alo, ahi) = range(clip, other(side.axis));
        let along = reach(ka, alo, ahi);
        let across = reach(kx, clo, chi);
        let rim = if side.high { kx.point_count() - 1 } else { 0 };
        if along.len() < 2 || across.len() < 2 || !across.contains(&rim) {
            return None;
        }
        Some(Self {
            n,
            cut,
            clip: *clip,
            side,
            at,
            along,
            across,
            rim,
        })
    }

    /// The control point at index `a` along the side and `c` across.
    fn point(&self, a: usize, c: usize) -> Option<[f64; 3]> {
        let net = &self.cut.net;
        let nv = net.knot_vector(ParamAxis::V).point_count();
        let (i, j) = match self.side.axis {
            ParamAxis::U => (c, a),
            ParamAxis::V => (a, c),
        };
        net.points().points().get(i * nv + j).copied()
    }

    /// The weight at index `a` along and `c` across.
    fn weight(&self, a: usize, c: usize) -> Option<f64> {
        let net = &self.cut.net;
        let nv = net.knot_vector(ParamAxis::V).point_count();
        let (i, j) = match self.side.axis {
            ParamAxis::U => (c, a),
            ParamAxis::V => (a, c),
        };
        match net.weights() {
            None => Some(1.0),
            Some(w) => w.points().get(i * nv + j).copied(),
        }
    }

    /// The plane of the rim row read over the clip, by Newell's normal through its first
    /// point: `None` where the row has no area to give one a normal (a straight or point
    /// rim).
    fn plane(&self) -> Option<Plane> {
        let pts: Vec<[f64; 3]> = self
            .along
            .iter()
            .map(|&a| self.point(a, self.rim))
            .collect::<Option<_>>()?;
        let mut nrm = [0.0_f64; 3];
        for (k, p) in pts.iter().enumerate() {
            let q = pts.get((k + 1) % pts.len())?;
            nrm[0] += (p[1] - q[1]) * (p[2] + q[2]);
            nrm[1] += (p[2] - q[2]) * (p[0] + q[0]);
            nrm[2] += (p[0] - q[0]) * (p[1] + q[1]);
        }
        let len = (nrm[0] * nrm[0] + nrm[1] * nrm[1] + nrm[2] * nrm[2]).sqrt();
        if !(len.is_finite() && len > 0.0) {
            return None;
        }
        Some(Plane {
            n: [nrm[0] / len, nrm[1] / len, nrm[2] / len],
            p0: *pts.first()?,
        })
    }

    /// How the patch stands on `plane`: its rim row's distance from it and the least distance
    /// of the rest, with the side they lie on; `None` where the rest is not strictly on one
    /// side. Each distance is widened by the cut's rounding, each weight by its own.
    fn stand(&self, plane: &Plane) -> Option<Stand> {
        let (ep, ew) = (self.cut.point, self.cut.weight);
        let mut e = 0.0_f64;
        let mut sign = 0.0_f64;
        let mut m = f64::INFINITY;
        let (mut wlo, mut whi) = (f64::INFINITY, 0.0_f64);
        for &c in &self.across {
            for &a in &self.along {
                let h = plane.h(self.point(a, c)?) + Ivl::new(-ep, ep);
                let w = self.weight(a, c)?;
                wlo = wlo.min((Ivl::from(w) - Ivl::from(ew)).lo);
                whi = whi.max((Ivl::from(w) + Ivl::from(ew)).hi);
                if c == self.rim {
                    e = e.max(h.mag());
                    continue;
                }
                let (s, mag) = if h.lo > 0.0 {
                    (1.0, h.lo)
                } else if h.hi < 0.0 {
                    (-1.0, -h.hi)
                } else {
                    return None;
                };
                if sign != 0.0 && s != sign {
                    return None;
                }
                sign = s;
                m = m.min(mag);
            }
        }
        if sign == 0.0 || !(m > 0.0 && m.is_finite() && e.is_finite() && wlo > 0.0) {
            return None;
        }
        Some(Stand {
            e,
            m,
            sign,
            ratio: (Ivl::from(wlo) / Ivl::from(whi)).lo,
        })
    }

    /// The bound `δ` in space on how far a point of the clip with `W <= w` lies from the rim
    /// (module docs), or `None` where it gives none.
    fn reach_in_space(&self, w: f64, ratio: f64) -> Option<f64> {
        let kx = self.cut.net.knot_vector(self.side.axis);
        let k = kx.knots();
        let p = kx.degree();
        let s = if self.side.high {
            k.get(k.len().checked_sub(p + 1)?)? - k.get(k.len().checked_sub(p + 2)?)?
        } else {
            k.get(p + 1)? - k.get(p)?
        };
        let x = (Ivl::from(w) / Ivl::from(ratio)).hi;
        if !(s > 0.0 && x.is_finite() && x < 1.0) {
            return None;
        }
        let rho = (Ivl::from(x) * Ivl::from(s)).hi;
        let (clo, chi) = range(&self.clip, self.side.axis);
        let strip = if self.side.high {
            Ivl::new((chi - rho).max(clo), chi)
        } else {
            Ivl::new(clo, (clo + rho).min(chi))
        };
        let (alo, ahi) = range(&self.clip, other(self.side.axis));
        let along = Ivl::new(alo, ahi);
        let b = match self.side.axis {
            ParamAxis::U => [strip, along],
            ParamAxis::V => [along, strip],
        };
        let jet = self.n.partials_over::<1>(b, 0, About::Middle).ok()?;
        let d = match self.side.axis {
            ParamAxis::U => jet.get(1, 0)?,
            ParamAxis::V => jet.get(0, 1)?,
        };
        let speed = Vec3::new(d[0], d[1], d[2]).norm().hi;
        let delta = (Ivl::from(rho) * Ivl::from(speed)).hi;
        delta.is_finite().then_some(delta)
    }

    /// The rim curve over the clip, and its parameter range.
    fn rim_curve(&self) -> Option<(NurbsCurve<3>, Extent1d)> {
        let c = self.n.iso(self.side.axis, self.at).ok()?;
        let (lo, hi) = range(&self.clip, other(self.side.axis));
        Some((c, Extent1d::new(lo, hi)?))
    }

    /// The uv of the rim at parameter `t` along it.
    fn uv(&self, t: f64) -> Point2 {
        match self.side.axis {
            ParamAxis::U => Point2::new(self.at, t),
            ParamAxis::V => Point2::new(t, self.at),
        }
    }
}

/// A plane, `h(x) = n . (x - p0)`.
struct Plane {
    n: [f64; 3],
    p0: [f64; 3],
}

impl Plane {
    /// `h` of `x`, enclosed.
    fn h(&self, x: [f64; 3]) -> Ivl {
        self.n
            .iter()
            .zip(x)
            .zip(self.p0)
            .fold(Ivl::from(0.0), |acc, ((&n, x), p)| {
                acc + Ivl::from(n) * (Ivl::from(x) - Ivl::from(p))
            })
    }
}

/// How a patch stands on a plane ([`Patch::stand`]).
#[derive(Clone, Copy, Debug)]
struct Stand {
    /// The rim row's greatest distance from the plane.
    e: f64,
    /// The rest's least distance from it.
    m: f64,
    /// The side the rest lies on.
    sign: f64,
    /// The least weight over the greatest, a lower bound.
    ratio: f64,
}

/// The two patches' meetings when they lie on opposite sides of the plane of a rim each has
/// in it (module docs), in the caller's order when `swap`; `None` where no such plane is
/// found or the proof does not close.
///
/// # Errors
///
/// [`SsiError::Budget`] when `budget` runs out, [`SsiError::Stopped`] when `stop` is set.
pub(super) fn boundary_plane(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    tol: f64,
    swap: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, SsiError> {
    let [Surface::Nurbs(a), Surface::Nurbs(b)] = s else {
        return Ok(None);
    };
    let (Some(ca), Some(cb)) = (cut(a, e[0]), cut(b, e[1])) else {
        return Ok(None);
    };
    let (pa, pb) = (sides(a, &ca, e[0]), sides(b, &cb, e[1]));
    if pa.is_empty() || pb.is_empty() {
        return Ok(None);
    }
    // The candidate planes: the first patch's sides, then the second's (the pin's order).
    let planes: Vec<(bool, &Patch<'_>)> = pa
        .iter()
        .map(|p| (false, p))
        .chain(pb.iter().map(|p| (true, p)))
        .collect();
    for (of_b, by) in planes {
        stop.check()?;
        // The plane of the side and how each patch stands on it are passes over the nets
        // read; a step is charged only where a pair stands on opposite sides and the proof
        // runs, so that the cut, which makes every clipped face's sides candidates (planar
        // faces' twins whose rims have no area or whose rows lie in the plane), adds no
        // budgeted work where no plane qualifies.
        let Some(plane) = by.plane() else {
            continue;
        };
        let Some(sa) = by.stand(&plane) else {
            continue;
        };
        let others = if of_b { &pa } else { &pb };
        for other in others {
            let Some(sb) = other.stand(&plane) else {
                continue;
            };
            if sb.sign == sa.sign {
                continue;
            }
            budget.charge(1)?;
            let (x, y) = if of_b { (other, by) } else { (by, other) };
            let (ax, ay) = if of_b { (sb, sa) } else { (sa, sb) };
            if let Some(t) = answer([x, y], [ax, ay], s, tol, swap, budget, stop)? {
                return Ok(Some(t));
            }
        }
    }
    Ok(None)
}

/// The sides of `n`, cut to `clip` as `cut`, that its clip reaches.
fn sides<'s>(n: &'s NurbsSurface<3>, cut: &'s Cut, clip: &Extent2d) -> Vec<Patch<'s>> {
    SIDES
        .iter()
        .filter_map(|&side| Patch::of(n, cut, clip, side))
        .collect()
}

/// The answer for the first patch's side `p[0]` and the second's `p[1]` standing on opposite
/// sides of one plane, or `None` where the strips are wider than a quarter of `tol`. Meetings
/// the search does not prove are kept, owing (module docs).
fn answer(
    p: [&Patch<'_>; 2],
    st: [Stand; 2],
    s: [&Surface; 2],
    tol: f64,
    swap: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Traced>, SsiError> {
    let slab = Ivl::from(st[0].e) + Ivl::from(st[1].e);
    // Each patch within a quarter of the coincidence of its rim wherever the two meet.
    for (pk, sk) in p.iter().zip(st) {
        let w = (slab / Ivl::from(sk.m)).hi;
        let Some(d) = pk.reach_in_space(w, sk.ratio) else {
            return Ok(None);
        };
        if d.is_nan() || d > 0.25 * tol {
            return Ok(None);
        }
    }
    let (Some((ca, ra)), Some((cb, rb))) = (p[0].rim_curve(), p[1].rim_curve()) else {
        return Ok(None);
    };
    let (ka, kb) = (
        Curve::Nurbs(Arc::new(ca.clone())),
        Curve::Nurbs(Arc::new(cb.clone())),
    );
    let met = match ka.meetings(ra, &kb, rb, tol, budget, stop) {
        Ok(m) => m,
        Err(scx_curve::CurveError::Exhausted(x)) => return Err(x.into()),
        Err(scx_curve::CurveError::Stopped) => return Err(SsiError::Stopped),
        Err(_) => return Ok(None),
    };
    // Every meeting is proved, or the stretches cover both rims whole: nothing is left
    // where another could be. Otherwise the meetings found are the pin's answer, sampled
    // (module docs): the unproved search's kind shadows an overlap's where both apply.
    let whole = met.meets.iter().all(|m| {
        matches!(m, Meeting::Overlap { over, reversed: false, .. } if over[0] == ra && over[1] == rb)
    });
    let owed = if met.proved || whole {
        met.owed
    } else {
        Some(Owed::BoundaryPlaneMeetings)
    };
    let mut out = Traced {
        owed,
        ..Traced::default()
    };
    for m in &met.meets {
        match *m {
            Meeting::Point { t, .. } => {
                let uv = [p[0].uv(t[0]), p[1].uv(t[1])];
                out.touches.push(Touch {
                    point: s[0].point(uv[0]),
                    uv: if swap { [uv[1], uv[0]] } else { uv },
                });
            }
            Meeting::Overlap { over, reversed, .. } => {
                if reversed || over[0] != over[1] {
                    return Ok(None);
                }
                let Some(b) = branch(p, [&ca, &cb], over[0], tol, swap) else {
                    return Ok(None);
                };
                out.branches.push(b);
            }
        }
    }
    Ok(Some(out))
}

/// The stretch `over` that the rims `c` of `p` share as a branch along the first, in the
/// caller's order when `swap`; `None` where the rims are not on one basis (the same knots,
/// both rational or both not), so that the second's pcurve is not that parameter. Weights a
/// rounding apart (a circle's `sqrt(2) / 2` rounded on each side, `booleans/1140`) are one
/// basis to within [`reweighed`], when that is within a quarter of `tol`.
fn branch(
    p: [&Patch<'_>; 2],
    c: [&NurbsCurve<3>; 2],
    over: Extent1d,
    tol: f64,
    swap: bool,
) -> Option<Branch> {
    let [ca, cb] = c;
    if ca.knot_vector() != cb.knot_vector() {
        return None;
    }
    // The weights' share held to the strips' bar (a quarter of the coincidence), so that the
    // rims are one curve on one parameter to within it.
    let reweighed = reweighed(ca, cb).filter(|&r| r <= 0.25 * tol)?;
    // The rims' distance, by the partition of unity of their common basis: the points'
    // differences, and the weights' (`reweighed`).
    let diff = ca
        .points()
        .iter()
        .zip(cb.points())
        .fold(Ivl::from(0.0), |d, (x, y)| {
            let v = Vec3::new(
                Ivl::from(x[0]) - Ivl::from(y[0]),
                Ivl::from(x[1]) - Ivl::from(y[1]),
                Ivl::from(x[2]) - Ivl::from(y[2]),
            );
            Ivl::from(d.hi.max(v.norm().hi))
        })
        .hi;
    let diff = (Ivl::from(diff) + Ivl::from(reweighed)).hi;
    let round = |q: &Patch<'_>| {
        let size =
            q.n.points()
                .points()
                .iter()
                .flatten()
                .fold(0.0_f64, |m, x| m.max(x.abs()));
        Some(up(
            gamma(64) * (size + slope(q.n, &q.clip)? * q.clip.max_dimension())
        ))
    };
    let (ra, rb) = (round(p[0])?, round(p[1])?);
    let curve = ca.trimmed(over).ok()?;
    let kv = curve.knot_vector().clone();
    let pa = line_on(&kv, |t| p[0].uv(t))?;
    let pb = line_on(&kv, |t| p[1].uv(t))?;
    let on = [up(ra), up(diff + ra + rb)];
    let far = Length::from_mm(on[0].max(on[1]));
    let on = on.map(|d| OnSurface::Within(Length::from_mm(d)));
    let pcurves = [Curve2::Nurbs(Arc::new(pa)), Curve2::Nurbs(Arc::new(pb))];
    let [pc0, pc1] = pcurves;
    let [on0, on1] = on;
    Some(Branch {
        curve: Arc::new(curve),
        pcurves: if swap { [pc1, pc0] } else { [pc0, pc1] },
        ends: Ends::Open {
            start: End::Rim(Rim::Both),
            end: End::Rim(Rim::Both),
        },
        certificate: Certificate {
            curve: CurveBound::ToSurfaces(far),
            on_surface: if swap { [on1, on0] } else { [on0, on1] },
        },
    })
}

/// A bound on how far the second rim `b` moves from the first `a` at each parameter for its
/// weights alone, when both are on one knot vector: `0` where the weights are the same (or
/// neither is rational), `None` where only one is rational or the weights are far apart.
///
/// With `b`'s weights `v_i = w_i (1 + e_i)`, `|e_i| <= e < 1`, its rational basis is
/// `R'_i = R_i (1 + e_i) / (1 + sum_j R_j e_j)`, so `sum_i |R'_i - R_i| <= 2 e / (1 - e)`.
/// Both bases sum to one, so `sum_i (R'_i - R_i) P_i = sum_i (R'_i - R_i) (P_i - X)` for any
/// `X`: with `X` the middle of `a`'s control points' box, at most `2 e / (1 - e)` times that
/// box's half diagonal. The points' own differences are the caller's (`sum_i R'_i (Q_i - P_i)`).
fn reweighed(a: &NurbsCurve<3>, b: &NurbsCurve<3>) -> Option<f64> {
    let (wa, wb) = match (a.weights(), b.weights()) {
        (None, None) => return Some(0.0),
        (Some(x), Some(y)) if x == y => return Some(0.0),
        (Some(x), Some(y)) if x.len() == y.len() => (x, y),
        _ => return None,
    };
    let e = wa.iter().zip(wb).try_fold(0.0_f64, |m, (&w, &v)| {
        (w > 0.0 && v > 0.0).then(|| m.max(((Ivl::from(v) - Ivl::from(w)) / Ivl::from(w)).mag()))
    })?;
    if e.is_nan() || e >= 1.0 {
        return None;
    }
    let pts = a.points();
    let (lo, hi) = pts.iter().fold(
        ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]),
        |(lo, hi), p| {
            (
                [lo[0].min(p[0]), lo[1].min(p[1]), lo[2].min(p[2])],
                [hi[0].max(p[0]), hi[1].max(p[1]), hi[2].max(p[2])],
            )
        },
    );
    let half = Vec3::new(
        (Ivl::from(hi[0]) - Ivl::from(lo[0])) / Ivl::from(2.0),
        (Ivl::from(hi[1]) - Ivl::from(lo[1])) / Ivl::from(2.0),
        (Ivl::from(hi[2]) - Ivl::from(lo[2])) / Ivl::from(2.0),
    )
    .norm();
    let share = Ivl::from(2.0) * Ivl::from(e) / (Ivl::from(1.0) - Ivl::from(e));
    let r = (share * half).hi;
    r.is_finite().then_some(r)
}
