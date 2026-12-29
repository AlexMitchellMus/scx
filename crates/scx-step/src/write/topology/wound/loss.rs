// Written for solidcorex. Apache-2.0.
//! How far what the file gets of a spline surface is from it: the line a face is cut along, and the
//! net with its seam moved.
//!
//! Both come from inserting a knot, in floating point. Far from the origin a pole of theirs may be
//! rounded off its place by more than the file's uncertainty, and a line whose ends, knots and middles are
//! exact can miss the surface between them. So nothing is looked at at points here: the poles that
//! the insertion would give without rounding are enclosed from the stored ones, and the difference from
//! those written is a spline of its own, which its control points bound.
//!
//! What is written of a rational spline is its points and weights, not the products it is evaluated
//! from ([`geometry::curve_written`]): the bound is of that.

use scx_curve::Curve;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::super::super::geometry;
use super::line::sides;
use super::{Look, UNDECIDED, Work, enclosed, other};

/// A pole times its weight, taken from a place near it, and the weight.
type Pole = [Ivl; 4];

const NOUGHT: Ivl = Ivl::new(0.0, 0.0);

/// `h`, a point times the weight `w`, from `o`.
fn weighed(h: [f64; 3], w: f64, o: [f64; 3]) -> Pole {
    let w = Ivl::from(w);
    let at = |h: f64, o: f64| Ivl::from(h).sub_ulp(w.mul_ulp(Ivl::from(o)));
    [at(h[0], o[0]), at(h[1], o[1]), at(h[2], o[2]), w]
}

/// The point `p` of weight `w`, as a reader has it, from `o`.
fn read(p: [f64; 3], w: f64, o: [f64; 3]) -> Pole {
    let w = Ivl::from(w);
    let at = |p: f64, o: f64| Ivl::difference(p, o).mul_ulp(w);
    [at(p[0], o[0]), at(p[1], o[1]), at(p[2], o[2]), w]
}

/// The poles of a net by their place along `axis` and across it.
struct Poles<'n> {
    net: &'n NurbsSurface<3>,
    axis: ParamAxis,
    /// Whether the net is one a reader has: its points and weights, not the products.
    read: bool,
    from: [f64; 3],
}

impl Poles<'_> {
    fn across(&self) -> usize {
        self.net.knot_vector(other(self.axis)).point_count()
    }

    fn at(&self, along: usize, across: usize) -> Option<Pole> {
        let (i, j) = match self.axis {
            ParamAxis::U => (along, across),
            ParamAxis::V => (across, along),
        };
        let own = self.net.weighted_points().filter(|_| !self.read);
        let w = match self.net.weights() {
            Some(w) => *w.get(i, j)?,
            None => 1.0,
        };
        Some(match own {
            Some(h) => weighed(*h.get(i, j)?, w, self.from),
            None => read(*self.net.points().get(i, j)?, w, self.from),
        })
    }

    /// The point at `args` of the blossom over the knot span `span`, of the line `across`.
    fn blossom(&self, blossom: &Blossom, across: usize) -> Option<Pole> {
        blossom.of(|i| self.at(i, across))
    }
}

/// `a` and `b` in the parts `1 - share` and `share`; one of them itself at 0 and 1.
fn between(a: &Pole, b: &Pole, share: Ivl) -> Pole {
    if share == Ivl::from(1.0) {
        return *b;
    }
    core::array::from_fn(|k| match (a.get(k), b.get(k)) {
        (Some(a), Some(b)) => a.add_ulp(b.sub_ulp(*a).mul_ulp(share)),
        _ => Ivl::whole(),
    })
}

/// The factors of de Boor's scheme over one knot span.
struct Blossom {
    /// The first of the poles over the span.
    first: usize,
    degree: usize,
    shares: Vec<Ivl>,
}

impl Blossom {
    /// Over the span that starts at the knot `span`, with `arg(k)` as the `k`th argument: all in the
    /// span, so that every step is between two points.
    fn new(knots: &[f64], degree: usize, span: usize, arg: impl Fn(usize) -> f64) -> Option<Self> {
        let first = span.checked_sub(degree)?;
        let mut shares = Vec::with_capacity(degree * (degree + 1) / 2);
        for round in 1..=degree {
            let t = arg(round - 1);
            for k in 0..=degree - round {
                let (lo, hi) = (*knots.get(first + round + k)?, *knots.get(span + 1 + k)?);
                shares.push(if t == lo {
                    NOUGHT
                } else if t == hi {
                    Ivl::from(1.0)
                } else {
                    Ivl::difference(t, lo).div_ulp(Ivl::difference(hi, lo))
                });
            }
        }
        Some(Self {
            first,
            degree,
            shares,
        })
    }

    /// The point the scheme ends at, from the poles by their place.
    fn of(&self, pole: impl Fn(usize) -> Option<Pole>) -> Option<Pole> {
        let poles = self.first..=self.first + self.degree;
        let mut left: Vec<Pole> = poles.map(pole).collect::<Option<_>>()?;
        let mut shares = self.shares.iter();
        for round in 1..=self.degree {
            for k in 0..=self.degree - round {
                let share = *shares.next()?;
                let [a, b] = left.get_mut(k..k + 2)? else {
                    return None;
                };
                *a = between(a, b, share);
            }
        }
        left.first().copied()
    }
}

/// The knot at which the span of the domain with `t` in it starts; the last span has its end too.
fn span_at(knots: &[f64], degree: usize, t: f64) -> Option<usize> {
    let end = *knots.get(knots.len().checked_sub(degree + 1)?)?;
    let after = if t < end {
        knots.partition_point(|k| *k <= t)
    } else {
        knots.partition_point(|k| *k < end)
    };
    after.checked_sub(1).filter(|i| *i >= degree)
}

/// Encloses how far `p` is from the point of `curve`, which is as it is written, at `t`, mm. `None`
/// where nothing is proved.
///
/// The poles are taken from `p` before they are weighed and mixed, so the rounding is that of the
/// curve near `p`, wherever the two are.
pub(super) fn of_vertex(curve: &NurbsCurve<3>, p: Point3, t: f64) -> Option<Ivl> {
    let kv = curve.knot_vector();
    let (knots, degree) = (kv.knots(), kv.degree());
    let (lo, hi) = kv.ends();
    // a reader has nothing of it past its ends
    let t = t.clamp(lo, hi);
    let blossom = Blossom::new(knots, degree, span_at(knots, degree, t)?, |_| t)?;
    let [x, y, z, w] = blossom.of(|i| {
        let w = match curve.weights() {
            Some(w) => *w.get(i)?,
            None => 1.0,
        };
        Some(read(*curve.points().get(i)?, w, geometry::pt(p)))
    })?;
    let off = Vec3::new(x, y, z).norm() / w;
    (w.lo > 0.0 && off.is_finite()).then_some(off)
}

/// The knots at which a span of the domain starts.
fn spans_of(knots: &[f64], degree: usize) -> impl Iterator<Item = (usize, [f64; 2])> {
    let last = knots.len().saturating_sub(degree + 1);
    let next = knots.iter().zip(knots.iter().skip(1)).enumerate();
    next.map(|(i, (&a, &b))| (i, [a, b]))
        .filter(move |(i, [a, b])| (degree..last).contains(i) && a < b)
}

/// What the difference of the exact pole `is` and the `written` one adds to that of the points,
/// before it is divided by the weight: with the points `E / w` and `G / g`, `G / g` in `within`,
/// `E / w - G / g = (E - G - (w - g) G / g) / w`.
fn apart(is: &Pole, written: &Pole, within: &[Ivl; 3]) -> [Ivl; 3] {
    let [x, y, z, w] = *is;
    let [gx, gy, gz, g] = *written;
    let heavier = w.sub_ulp(g);
    let of = |e: Ivl, g: Ivl, q: Ivl| e.sub_ulp(g).sub_ulp(heavier.mul_ulp(q));
    let [qx, qy, qz] = *within;
    [of(x, gx, qx), of(y, gy, qy), of(z, gz, qz)]
}

/// The box of `points` from `o`. They are paid for.
fn around(points: &[[f64; 3]], o: [f64; 3], work: &Work<'_>) -> Look<[Ivl; 3]> {
    let mut all: Option<[Ivl; 3]> = None;
    for (k, p) in points.iter().enumerate() {
        work.poll(k)?;
        let [x, y, z, _] = read(*p, 1.0, o);
        all = Some(all.map_or([x, y, z], |a| [a[0].hull(x), a[1].hull(y), a[2].hull(z)]));
    }
    Ok(all.unwrap_or([Ivl::whole(); 3]))
}

fn first_of(net: &NurbsSurface<3>) -> Look<[f64; 3]> {
    net.points().get(0, 0).copied().ok_or(UNDECIDED)
}

/// A bound, mm, of how far `line`, written as the line of `net` at `at` of `axis`, is from it at
/// one parameter. One over `gap` says only that it is over.
pub(super) fn of_line(
    net: &NurbsSurface<3>,
    axis: ParamAxis,
    at: f64,
    line: &NurbsCurve<3>,
    gap: f64,
    work: &mut Work<'_>,
) -> Look<f64> {
    // the points are gone through for what is written of them, and for their box
    work.pay(2 * line.points().len() as u64)?;
    let line = geometry::curve_written(line).map_err(|_| UNDECIDED)?;
    let kv = net.knot_vector(axis);
    let (knots, degree) = (kv.knots(), kv.degree());
    let span = span_at(knots, degree, at).ok_or(UNDECIDED)?;
    let from = first_of(net)?;
    let poles = Poles {
        net,
        axis,
        read: false,
        from,
    };
    let blossom = Blossom::new(knots, degree, span, |_| at).ok_or(UNDECIDED)?;
    let within = around(line.points(), from, work)?;
    let mut middles = Vec::with_capacity(poles.across());
    let (mut spread, mut lightest) = (0.0_f64, f64::INFINITY);
    let mut hull = 0.0_f64;
    for (j, p) in line.points().iter().enumerate() {
        work.pay(1 + degree as u64)?;
        let w = match line.weights() {
            Some(w) => *w.get(j).ok_or(UNDECIDED)?,
            None => 1.0,
        };
        let is = poles.blossom(&blossom, j).ok_or(UNDECIDED)?;
        let by = apart(&is, &read(*p, w, from), &within);
        if !by.iter().all(|x| x.is_finite()) {
            return Err(UNDECIDED);
        }
        let mid = by.map(|x| 0.5 * (x.lo + x.hi));
        // the half of each side, with the rounding of its middle
        let half = |x: Ivl| {
            let m = 0.5 * (x.lo + x.hi);
            Ivl::difference(x.hi, m).hi.max(Ivl::difference(m, x.lo).hi)
        };
        spread = spread.max(norm3_upper(by.map(half)));
        hull = hull.max(norm3_upper(by.map(Ivl::mag)));
        lightest = lightest.min(is[3].lo);
        middles.push(mid);
    }
    let over = |numerator: f64| {
        let over = Ivl::from(numerator).div_ulp(Ivl::from(lightest)).hi;
        if lightest > 0.0 && over.is_finite() {
            Ok(over)
        } else {
            Err(UNDECIDED)
        }
    };
    // Mostly a few roundings, and the poles say enough.
    if over(hull)? <= 0.25 * gap {
        return over(hull);
    }
    let of = NurbsCurve::new(line.knot_vector().clone(), middles, None).map_err(|_| UNDECIDED)?;
    let ends = of.knot_vector().ends();
    let most = longest(&Curve::from(of), ends, gap * lightest, work)?;
    over(Ivl::from(most).add_ulp(Ivl::from(spread)).hi)
}

/// A bound of the length of `c` as a vector over `[a, b]`, near the most it is. One over `gap`
/// says only that it is over.
fn longest(c: &Curve, (a, b): (f64, f64), gap: f64, work: &mut Work<'_>) -> Look<f64> {
    let (mut seen, mut most) = (0.0_f64, 0.0_f64);
    let mut left = vec![[a, b]];
    while let Some([a, b]) = left.pop() {
        let on = enclosed(c, a, b, work)?;
        let here = norm3_upper(sides(&on).map(Ivl::mag));
        let mid = 0.5 * (a + b);
        let p = c.point(mid).distance(Point3::ORIGIN);
        if !(here.is_finite() && p.is_finite()) {
            return Err(UNDECIDED);
        }
        if p > gap {
            return Ok(here.max(p));
        }
        seen = seen.max(p);
        if here <= (1.01 * seen).max(gap / 64.0) || mid <= a || mid >= b {
            most = most.max(here);
        } else {
            left.extend([[a, mid], [mid, b]]);
        }
    }
    Ok(most)
}

/// A bound, mm, of how far `moved`, written for `net` with its seam at another place of `axis`, is
/// from it, each knot span of the one laid on the other's in proportion: the moved knots are rounded
/// too.
pub(super) fn of_net(
    net: &NurbsSurface<3>,
    axis: ParamAxis,
    moved: &NurbsSurface<3>,
    work: &mut Work<'_>,
) -> Look<f64> {
    // the points are gone through for what is written of them, and for their box
    let all = moved
        .points()
        .nrows()
        .saturating_mul(moved.points().ncols()) as u64;
    work.pay(all.saturating_mul(2))?;
    let moved = geometry::surface_written(moved).map_err(|_| UNDECIDED)?;
    let (was, now) = (net.knot_vector(axis), moved.knot_vector(axis));
    let degree = was.degree();
    let from = first_of(net)?;
    let poles = |net, read| Poles {
        net,
        axis,
        read,
        from,
    };
    let (is, written) = (poles(net, false), poles(&moved, true));
    if degree != now.degree() || is.across() != written.across() {
        return Err(UNDECIDED);
    }
    work.pay((was.knots().len() + now.knots().len()) as u64)?;
    // the spans of the old net from the new seam on round to it, which cuts one in two unless it is on
    // a knot, up to the rounding the move allows itself
    let (seam, end) = now.ends();
    let near = 2.0 * f64::EPSILON * seam.abs().max(end.abs());
    let (mut above, mut below) = (Vec::new(), Vec::new());
    for (k, (span, [a, b])) in spans_of(was.knots(), degree).enumerate() {
        work.poll(k)?;
        if b <= seam + near {
            below.push((span, [a, b]));
        } else if a >= seam - near {
            above.push((span, [a, b]));
        } else {
            below.push((span, [a, seam]));
            above.push((span, [seam, b]));
        }
    }
    above.extend(below);
    let mut new = Vec::with_capacity(above.len());
    for (k, span) in spans_of(now.knots(), degree).enumerate() {
        work.poll(k)?;
        new.push(span);
    }
    if above.len() != new.len() {
        return Err(UNDECIDED);
    }
    let within = around(moved.points().points(), from, work)?;
    let mut most = 0.0_f64;
    for ((span, [a, b]), (at, [c, d])) in above.into_iter().zip(new) {
        for r in 0..=degree {
            let arg = |a: f64, b: f64| move |k: usize| if k < r { b } else { a };
            let old = Blossom::new(was.knots(), degree, span, arg(a, b)).ok_or(UNDECIDED)?;
            let new = Blossom::new(now.knots(), degree, at, arg(c, d)).ok_or(UNDECIDED)?;
            for j in 0..is.across() {
                work.pay(1 + degree as u64)?;
                let is = is.blossom(&old, j).ok_or(UNDECIDED)?;
                let written = written.blossom(&new, j).ok_or(UNDECIDED)?;
                let by = norm3_upper(apart(&is, &written, &within).map(Ivl::mag));
                let by = Ivl::from(by).div_ulp(Ivl::from(is[3].lo)).hi;
                if !(is[3].lo > 0.0 && by.is_finite()) {
                    return Err(UNDECIDED);
                }
                most = most.max(by);
            }
        }
    }
    Ok(most)
}
