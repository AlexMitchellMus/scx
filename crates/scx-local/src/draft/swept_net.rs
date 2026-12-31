// Written for solidcorex. Apache-2.0.
//! Whether a net is a wall swept along the pull (row `PF12574`), read from the net as it is.
//!
//! What the draft needs of a wall is that the pull lies in it everywhere: seen along the pull, the
//! whole surface is one curve, its section. Neither the degrees nor where the control points stand
//! say that, and a flat net is not asked for as such: the section may bend. Seen along the pull,
//! with `T(u, v)` the surface so flattened, it is read in one of two ways, by the net alone:
//!
//! - **Rows that stand along the pull** ([`by_rows`]). Every control point of a row flattens onto the
//!   row's first and the weights are a product, so `T` is the curve of those points with the
//!   row's weights: any degree along the pull, any spacing, any weights along it. `T` is a mean of
//!   the control points, so it is off that curve by no more than they are, and by what the weights
//!   are off a product.
//! - **Rows that do not** ([`by_side`]): a trapezoid's or parallelogram's net, or one with points moved
//!   within the wall. The section is the net's longest side, `s` along it and `t` away from it. A
//!   point goes back to that side along the path that keeps it in place on the section: there `T`
//!   moves only by the part of `T_t` square to `T_s`, `|T_s x T_t| / |T_s|`. The Bernstein
//!   coefficients of the two, piece by piece, bound it, and the bounds add up over `t`. A path may
//!   leave through one of the two ends instead; those then have to lie on the side's end tangent,
//!   and the section goes on along it as far as they do.
//!
//! The bound is held to the zone. A wall that curves along the pull fails both.

use scx_algo::bernstein::Bernstein2;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::extend_by::{Continuation, Reach};
use scx_nurbs::proportion::CurveEnd;
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use crate::crossing::pay;
use crate::error::LocalError;

/// A net read as swept along the pull.
pub(super) struct Swept {
    /// Its section, each point at some height of the wall.
    pub section: NurbsCurve<3>,
    /// `+1` where the net's normal is along `p x G'`, `G` the section and `p` the pull; `-1` where
    /// it is against it.
    pub turn: f64,
}

/// `net` as swept along the unit pull `p`, to `zone` (module docs); `None` where that is not shown.
///
/// # Errors
///
/// [`LocalError::Stopped`], and a spent budget.
// perf: a net whose rows stand along the pull costs one look at each control point. Any other costs
// the products of its pieces' coefficients, once.
pub(super) fn swept(
    net: &NurbsSurface<3>,
    p: Vec3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Swept>, LocalError> {
    let count = net.points().points().len();
    pay(budget, stop, units(count))?;
    if let Some(s) = [ParamAxis::V, ParamAxis::U]
        .into_iter()
        .find_map(|along| by_rows(net, along, p, zone))
    {
        return Ok(Some(s));
    }
    // Each piece takes a few products of forms of up to four times its degrees.
    let [m, n] = [ParamAxis::U, ParamAxis::V].map(|a| net.degree(a) + 1);
    pay(
        budget,
        stop,
        units(count.saturating_mul(m * n).saturating_mul(4)),
    )?;
    Ok(by_side(net, p, zone))
}

const fn other(axis: ParamAxis) -> ParamAxis {
    match axis {
        ParamAxis::U => ParamAxis::V,
        ParamAxis::V => ParamAxis::U,
    }
}

fn units(n: usize) -> u64 {
    u64::try_from(n).unwrap_or(u64::MAX)
}

/// `x` without its part along the unit `p`.
fn flat(x: Vec3, p: Vec3) -> Vec3 {
    x - p * x.dot(p)
}

/// The net read by its rows along `along` (module docs).
fn by_rows(net: &NurbsSurface<3>, along: ParamAxis, p: Vec3, zone: f64) -> Option<Swept> {
    let across = other(along);
    let pts = net.points();
    let (rows, cols) = match along {
        ParamAxis::V => (pts.nrows(), pts.ncols()),
        ParamAxis::U => (pts.ncols(), pts.nrows()),
    };
    let at = |i: usize, j: usize| {
        let (r, c) = match along {
            ParamAxis::V => (i, j),
            ParamAxis::U => (j, i),
        };
        let w = net
            .weights()
            .map_or(Some(1.0), |w| w.get(r, c).copied())
            .filter(|w| *w > 0.0)?;
        Some((Point3::from(*pts.get(r, c)?), w))
    };
    let (origin, first) = at(0, 0)?;
    // How far the points stand off their rows' first, how far from one another they are at most, and
    // how far the weights are off a product.
    let (mut off, mut reach, mut uneven) = (0.0_f64, 0.0_f64, 0.0_f64);
    // The rows' rises: whether one goes up and whether one goes down.
    let (mut up, mut down) = (false, false);
    let ends = net.knot_vector(along).is_clamped();
    let mut section = Vec::with_capacity(rows);
    let mut weights = Vec::with_capacity(rows);
    for i in 0..rows {
        let (a, wa) = at(i, 0)?;
        reach = reach.max(flat(a - origin, p).length());
        let mut before = a;
        for j in 1..cols {
            let (b, w) = at(i, j)?;
            off = off.max(flat(b - a, p).length());
            uneven = uneven.max((w * first / (wa * at(0, j)?.1) - 1.0).abs());
            // A clamped row starts and ends at its end points; any other rises as they do one by one.
            if !ends || j + 1 == cols {
                let rise = (b - if ends { a } else { before }).dot(p);
                up |= rise > zone;
                down |= rise < -zone;
            }
            before = b;
        }
        section.push(a.to_array());
        weights.push(wa);
    }
    if uneven >= 0.5 || off + uneven / (1.0 - uneven) * 2.0 * reach > zone || up == down {
        return None;
    }
    let weights = net.weights().map(|_| weights);
    let section = NurbsCurve::new(net.knot_vector(across).clone(), section, weights).ok()?;
    // The net's normal is `G' x e` with the rows along v, `e x G'` with them along u.
    let rise = if up { 1.0 } else { -1.0 };
    let turn = match along {
        ParamAxis::V => -rise,
        ParamAxis::U => rise,
    };
    Some(Swept { section, turn })
}

/// One piece of the net seen along the pull, `s` along the section's side: the partials of its two
/// flattened coordinates and its height, each times the weight's square, and the weight's least value.
struct Piece {
    s: [Bernstein2; 3],
    t: [Bernstein2; 3],
    weight: f64,
}

impl Piece {
    fn new(xyz: &[Bernstein2], w: Option<&Bernstein2>, frame: [Vec3; 3], o: Vec3) -> Option<Self> {
        let [x, y, z] = xyz else { return None };
        let coordinate = |e: Vec3| {
            let c = x
                .scale(e.x)
                .add_scaled(y, e.y)
                .ok()?
                .add_scaled(z, e.z)
                .ok()?;
            match w {
                Some(w) => c.add_scaled(w, -e.dot(o)).ok(),
                None => Some(c),
            }
        };
        let partial = |c: &Bernstein2, d: fn(&Bernstein2) -> Bernstein2| match w {
            Some(w) => d(c).mul(w).ok()?.sub(&c.mul(&d(w)).ok()?).ok(),
            None => Some(d(c)),
        };
        let [a, b, h] = frame.map(coordinate);
        let (a, b, h) = (a?, b?, h?);
        let all = |d| Some([partial(&a, d)?, partial(&b, d)?, partial(&h, d)?]);
        Some(Self {
            s: all(Bernstein2::deriv_u)?,
            t: all(Bernstein2::deriv_v)?,
            weight: w.map_or(1.0, Bernstein2::min_coefficient),
        })
    }

    /// The least and greatest speed-weighted slide `T_s . T_t` over the piece's side `s = 0`, or `s = 1`
    /// where `far`.
    fn slide(&self, far: bool) -> Option<(f64, f64)> {
        let [s0, s1, _] = &self.s;
        let [t0, t1, _] = &self.t;
        let dot = s0.mul(t0).ok()?.add(&s1.mul(t1).ok()?).ok()?;
        let (du, dv) = dot.degrees();
        let from = if far { du * (dv + 1) } else { 0 };
        Some(
            dot.coefficients()
                .iter()
                .skip(from)
                .take(dv + 1)
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &x| {
                    (lo.min(x), hi.max(x))
                }),
        )
    }
}

/// The net read from its longest side (module docs).
fn by_side(net: &NurbsSurface<3>, p: Vec3, zone: f64) -> Option<Swept> {
    let axes = [ParamAxis::U, ParamAxis::V];
    if !axes.iter().all(|&a| net.knot_vector(a).is_clamped())
        || net
            .weights()
            .is_some_and(|w| w.points().iter().any(|w| *w <= 0.0))
    {
        return None;
    }
    // The four sides, each by the direction held and its value, and the longest seen along the pull.
    let sides = axes.map(|held| {
        let (lo, hi) = net.knot_vector(held).ends();
        [lo, hi].map(|at| Some((held, net.iso(held, at).ok()?, at == hi)))
    });
    let mut longest: Option<(f64, (ParamAxis, NurbsCurve<3>, bool))> = None;
    for side in sides.into_iter().flatten() {
        let side = side?;
        let len: f64 = (side.1.points().windows(2))
            .map(|w| match w {
                [a, b] => flat(Point3::from(*b) - Point3::from(*a), p).length(),
                _ => 0.0,
            })
            .sum();
        if longest.as_ref().is_none_or(|(l, _)| len > *l) {
            longest = Some((len, side));
        }
    }
    let (len, (held, side, high)) = longest?;
    if len <= zone {
        return None;
    }
    let o = Point3::from(*side.points().first()?);
    let e = [Vec3::X, Vec3::Y, Vec3::Z]
        .into_iter()
        .min_by(|a, b| a.dot(p).abs().total_cmp(&b.dot(p).abs()))?;
    let e1 = flat(e, p).normalized()?.as_vec();
    let frame = [e1, p.cross(e1), p];

    // By span away from the side: how far a path may drift off the section, and how far it may
    // slide out past either end.
    let mut spans: Vec<(f64, [f64; 3])> = Vec::new();
    let mut turn = 0.0_f64;
    let (first, last) = net.knot_vector(other(held)).ends();
    for (uv, form) in net.bernstein_patches().ok()? {
        let turned = |f: &Bernstein2| match held {
            ParamAxis::V => f.clone(),
            ParamAxis::U => f.transpose_uv(),
        };
        let (lo, hi, from) = match held {
            ParamAxis::V => (uv.x_min(), uv.x_max(), uv.y_min()),
            ParamAxis::U => (uv.y_min(), uv.y_max(), uv.x_min()),
        };
        let xyz: Vec<Bernstein2> = form.coordinates().iter().map(turned).collect();
        let w = form.weight().map(turned);
        let origin = if w.is_some() {
            Vec3::from(o.to_array())
        } else {
            Vec3::ZERO
        };
        let piece = Piece::new(&xyz, w.as_ref(), frame, origin)?;
        let [s0, s1, sh] = &piece.s;
        let [t0, t1, th] = &piece.t;
        // The piece's own way along the section: every `T_s` in it is to go that way.
        let sum = |f: &Bernstein2| f.coefficients().iter().sum::<f64>();
        let (x, y) = (sum(s0), sum(s1));
        let size = fmath::hypot(x, y);
        if size.is_nan() || size <= 0.0 {
            return None;
        }
        let (x, y) = (x / size, y / size);
        let on = |[a, b]: [&Bernstein2; 2]| a.scale(x).add_scaled(b, y).ok();
        let (along_s, along_t) = (on([s0, s1])?, on([t0, t1])?);
        let speed = along_s.min_coefficient();
        if speed.is_nan() || speed <= 0.0 {
            return None;
        }
        let least = piece.weight * piece.weight * speed;
        let cross = s0.mul(t1).ok()?.sub(&s1.mul(t0).ok()?).ok()?;
        let drift = cross.max_abs_coefficient() / least;
        // Away from the side `t` rises, or falls where the side is the high one.
        let away = if high { -1.0 } else { 1.0 };
        let slides = |far: bool, out: f64| -> Option<f64> {
            let (lo, hi) = piece.slide(far)?;
            Some((lo * away * out).max(hi * away * out).max(0.0) / least)
        };
        let past = [
            if lo == first {
                slides(false, -1.0)?
            } else {
                0.0
            },
            if hi == last { slides(true, 1.0)? } else { 0.0 },
        ];
        // The normal `S_s x S_t` against `p x T_s`: one sign in all of the net.
        let k = (th.mul(&along_s).ok()?).sub(&sh.mul(&along_t).ok()?).ok()?;
        let sign = if k.min_coefficient() > 0.0 {
            -1.0
        } else if k.max_coefficient() < 0.0 {
            1.0
        } else {
            return None;
        };
        if turn != 0.0 && turn != sign {
            return None;
        }
        turn = sign;
        let found = [drift, past[0], past[1]];
        match spans.iter_mut().find(|(t, _)| *t == from) {
            Some((_, most)) => {
                for (m, x) in most.iter_mut().zip(found) {
                    *m = m.max(x);
                }
            }
            None => spans.push((from, found)),
        }
    }
    let [drift, below, above] = spans.iter().fold([0.0; 3], |a: [f64; 3], (_, b)| {
        [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
    });
    if drift.is_nan() || drift > zone {
        return None;
    }
    let mut section = side;
    for (slid, end, at) in [
        (below, CurveEnd::Start, first),
        (above, CurveEnd::End, last),
    ] {
        if drift + slid <= zone {
            continue;
        }
        let beside = net.iso(other(held), at).ok()?;
        section = onward(&section, &beside, end, p, zone - drift)?;
    }
    // With the side along v the pieces were read with their directions exchanged.
    let turn = match held {
        ParamAxis::V => turn,
        ParamAxis::U => -turn,
    };
    Some(Swept { section, turn })
}

/// `section` continued past `end` along its end tangent as far as the net's side `beside` there goes,
/// every control point of which has to lie on that tangent within `room` seen along the pull. Points
/// back over the section are taken only where the section is straight.
fn onward(
    section: &NurbsCurve<3>,
    beside: &NurbsCurve<3>,
    end: CurveEnd,
    p: Vec3,
    room: f64,
) -> Option<NurbsCurve<3>> {
    let (lo, hi) = section.knot_vector().ends();
    let (at, side, out) = match end {
        CurveEnd::Start => (lo, Approach::Above, -1.0),
        CurveEnd::End => (hi, Approach::Below, 1.0),
    };
    let tip = Point3::from(section.point(at, side).ok()?);
    let d = section_tangent(section, at, side)? * out;
    // The continuation runs along the section's own tangent, which may climb.
    let level = flat(d, p);
    let way = level.normalized()?.as_vec();
    let seen = |q: &[f64; 3]| {
        let r = flat(Point3::from(*q) - tip, p);
        let along = r.dot(way);
        (along, (r - way * along).length())
    };
    let straight = section.points().iter().all(|q| seen(q).1 <= room);
    let mut far = 0.0_f64;
    for q in beside.points() {
        let (along, off) = seen(q);
        if off > room || (along < -room && !straight) {
            return None;
        }
        far = far.max(along);
    }
    // A length asked is met to a small part of it.
    let by = 1.01 * far / level.length();
    section
        .extended_by_length(Reach::Absolute(by), end, Continuation::Tangent)
        .ok()
}

/// The unit tangent of `section` at `at`.
fn section_tangent(section: &NurbsCurve<3>, at: f64, side: Approach) -> Option<Vec3> {
    let c = scx_curve::Curve::Nurbs(std::sync::Arc::new(section.clone()));
    let d = *c.jet::<1>(at, side).d.first()?;
    Some(d.normalized()?.as_vec())
}
