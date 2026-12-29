// Written for solidcorex. Apache-2.0.
//! Whether a curve that turns in its own plane keeps apart from its turned copy: its distance
//! from the axis runs one way along it, up to the resolution.
//!
//! **The rule.** Go along the curve towards the end farther from the axis. With `r` the
//! distance from the axis, `T` the curve's unit tangent and `g = p . T` the part of the radius
//! along it (`p` from the axis; on a straight edge the distance still to go to the foot of the
//! axis on it):
//!
//! - `r` never comes back by more than the zone from the greatest it had before, **summed over
//!   however many pieces that takes**;
//! - `g` is nowhere below minus the zone, so no stretch turns back for longer than the
//!   resolution (as [`super::line_turns_back`] has it for a line);
//! - the curve gets on: `g` passes the zone somewhere, or its ends' distances differ by it.
//!
//! **The proof.** The curve is read over a stretch `[a, b]` of one knot span by its Bezier
//! coefficients there, each the polar form of the stored control points at `a` and `b`, in
//! intervals: nothing is carried from one halving to the next. The points are taken less the
//! curve's first one, so a short curve far from the axis keeps its chord, and crossed with the
//! axis, which takes off their height. With `X / W` the curve so, `C` the axis,
//! `Y = X - W C` and `V = X' W - X W'`:
//!
//! - `r^2 - |C|^2 = (X . X - 2 W X . C) / W^2`, within the ratios of its coefficients (positive
//!   weights). Taken less `|C|^2` it keeps its digits however far the axis is.
//! - `g = Y . V / (W |V|)`, and `(r^2)' = 2 Y . V / W^3`: the least coefficient of `Y . V`
//!   bounds how far `r` comes back over the stretch.
//!
//! Where the curve stands still (neighbouring control points are one) it has no `T` to read `g`
//! by. A stretch about such a point is let be once it is shorter than [`STILL`] of the zone, all
//! of them together shorter than 1/64 of it; anywhere else `g` has to be told.
//!
//! A stretch that does not tell is halved. A curve within [`SLACK`] of the zone, or whose
//! rounding does not tell, is not proved.

use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs::bezier::binomial;

use crate::MakeError;
use crate::sweep_solid::SweepSolidError;

/// How closely a stretch's distances are read, as a part of the zone.
const SLACK: f64 = 1.0 / 1024.0;

/// The longest stretch about a point without speed that `g` is not asked of, as a part of the
/// zone.
const STILL: f64 = 1.0 / 65536.0;

/// The work of the proofs about one flat curve ([`one_way`], [`super::clear_of_centre`]), on
/// the budget all walls of the operation share.
pub(super) struct Work<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
    /// The halvings this curve may still take.
    splits: u32,
}

impl<'a> Work<'a> {
    /// The halvings one curve may take: some twenty for each place it turns at, so room for a
    /// spline of hundreds of them. Past it the curve is not proved.
    pub(super) const MOST: u32 = 1 << 14;

    pub(super) const fn new(budget: &'a mut Budget, stop: &'a Stop) -> Self {
        Self {
            budget,
            stop,
            splits: Self::MOST,
        }
    }

    /// Pays for reading `units` control points, before they are read; the stop is asked first.
    pub(super) fn read(&mut self, units: usize) -> Result<(), SweepSolidError> {
        self.stop.check().map_err(MakeError::from)?;
        self.budget
            .charge(units as u64)
            .map_err(|e| MakeError::from(scx_curve::CurveError::Exhausted(e)))?;
        Ok(())
    }

    /// Takes one halving, `false` where none is left. Its two pieces pay when they are read.
    pub(super) const fn split(&mut self) -> bool {
        if self.splits == 0 {
            return false;
        }
        self.splits -= 1;
        true
    }
}

type Triple = [Ivl; 3];

fn dot(a: &Triple, b: &Triple) -> Ivl {
    a.iter()
        .zip(b)
        .fold(Ivl::from(0.0), |sum, (x, y)| sum + *x * *y)
}

/// The square, none of its numbers below 0.
fn square(a: &Triple) -> Ivl {
    a.iter().fold(Ivl::from(0.0), |sum, x| sum + x.square())
}

/// `(p - q) x a`, `a` as it is given.
fn across(p: [f64; 3], q: [f64; 3], a: Vec3) -> Triple {
    let ([px, py, pz], [qx, qy, qz]) = (p, q);
    let d = [
        Ivl::difference(px, qx),
        Ivl::difference(py, qy),
        Ivl::difference(pz, qz),
    ];
    crossed(&d, a)
}

fn crossed(&[x, y, z]: &Triple, a: Vec3) -> Triple {
    [
        y.times_point(a.z) - z.times_point(a.y),
        z.times_point(a.x) - x.times_point(a.z),
        x.times_point(a.y) - y.times_point(a.x),
    ]
}

/// The curve about its first control point, crossed with the axis, the farther end last.
struct Spline {
    degree: usize,
    knots: Vec<f64>,
    /// Each control point times its weight, and the weight.
    points: Vec<(Triple, Ivl)>,
    /// Whether each control point is the same as the next.
    twins: Vec<bool>,
    /// The axis, and the square of its distance from the first control point.
    centre: Triple,
    centre_sq: Ivl,
    /// The zone times the length of the axis's direction (which is a unit but for rounding).
    zone: Ivl,
    /// The factors of the Bernstein products of the degrees `(p, p)`, `(p, p - 1)` and
    /// `(p, 2 p - 1)`.
    even: Vec<Vec<Ivl>>,
    odd: Vec<Vec<Ivl>>,
    high: Vec<Vec<Ivl>>,
}

/// What the coefficients over a stretch tell.
struct Stretch {
    /// `r^2 - |C|^2` at its two ends, and over it.
    ends: [Ivl; 2],
    hull: Ivl,
    /// How far `r^2` comes back over it at most.
    back: f64,
    /// `g` is proved nowhere below minus the zone.
    level: bool,
    /// `g` is proved nowhere above the zone.
    never_on: bool,
    /// The curve is proved to move all along it, so that `g` is to be told.
    moves: bool,
    at_ends: AtEnds,
    /// No two of its points are farther apart.
    long: f64,
}

/// What `g` is proved to be at an end of a stretch.
struct AtEnds {
    /// Above the zone.
    on: bool,
    /// Below minus the zone.
    fold: bool,
}

/// The factors `C(p, i) C(q, j) / C(p + q, i + j)`.
fn factors(p: usize, q: usize) -> Option<Vec<Vec<Ivl>>> {
    (0..=p)
        .map(|i| {
            (0..=q)
                .map(|j| {
                    let up = Ivl::from(binomial(p, i)?) * Ivl::from(binomial(q, j)?);
                    Some(up / Ivl::from(binomial(p + q, i + j)?))
                })
                .collect()
        })
        .collect()
}

/// The Bernstein coefficients of the sum of products `a_i . b_j` that `by` weighs, taken by
/// `of`.
fn product<A, B>(a: &[A], b: &[B], by: &[Vec<Ivl>], of: impl Fn(&A, &B) -> Ivl) -> Vec<Ivl> {
    let mut out = vec![Ivl::from(0.0); (a.len() + b.len()).saturating_sub(1)];
    for (i, (x, row)) in a.iter().zip(by).enumerate() {
        for ((y, c), slot) in b.iter().zip(row).zip(out.iter_mut().skip(i)) {
            *slot = *slot + of(x, y) * *c;
        }
    }
    out
}

impl Spline {
    /// `None` for a curve not clamped, of degree 0, with a weight not positive, of so high a
    /// degree that a binomial coefficient is not exact, or whose ends' distances from the
    /// axis are not told apart (a closed one's are the same). `from` is added to the control
    /// points: they are given about it.
    fn new(
        form: &NurbsCurve<3>,
        from: Point3,
        origin: Point3,
        axis: Vec3,
        zone: f64,
    ) -> Option<Self> {
        let p = form.degree();
        if p == 0 || !form.knot_vector().is_clamped() {
            return None;
        }
        let base = *form.points().first()?;
        let mut points: Vec<(Triple, Ivl)> = form
            .points()
            .iter()
            .enumerate()
            .map(|(i, &q)| {
                let w = form
                    .weights()
                    .and_then(|w| w.get(i).copied())
                    .unwrap_or(1.0);
                (
                    across(q, base, axis).map(|x| x.times_point(w)),
                    Ivl::from(w),
                )
            })
            .collect();
        if !points.iter().all(|(_, w)| w.lo > 0.0) {
            return None;
        }
        let stored = form.points();
        let mut twins: Vec<bool> = stored
            .iter()
            .zip(stored.iter().skip(1))
            .map(|(p, q)| p == q)
            .collect();
        // `(origin - from) - base`
        let away = |o: f64, f: f64, b: f64| Ivl::difference(o, f) - Ivl::from(b);
        let [bx, by, bz] = base;
        let centre = crossed(
            &[
                away(origin.x, from.x, bx),
                away(origin.y, from.y, by),
                away(origin.z, from.z, bz),
            ],
            axis,
        );
        let mut knots = form.knots().to_vec();
        let (x, w) = points.last()?;
        let last = x.map(|c| c / *w);
        // the curve starts at 0: `r^2` of its last point less that of its first
        let gain = square(&last) - Ivl::from(2.0) * dot(&last, &centre);
        if gain.hi < 0.0 {
            points.reverse();
            twins.reverse();
            knots.reverse();
            for k in &mut knots {
                *k = -*k;
            }
        } else if gain.lo <= 0.0 || !gain.is_finite() {
            return None;
        }
        let length = square(&[axis.x, axis.y, axis.z].map(Ivl::from)).sqrt();
        Some(Self {
            degree: p,
            knots,
            points,
            twins,
            centre,
            centre_sq: square(&centre),
            zone: length.times_point(zone),
            even: factors(p, p)?,
            odd: factors(p, p - 1)?,
            high: factors(p, 2 * p - 1)?,
        })
    }

    /// The polar form over the span from knot `k`: at `b` for `high` of its arguments, at `a`
    /// for the others (de Boor's scheme).
    fn polar(&self, k: usize, a: f64, b: f64, high: usize) -> Option<(Triple, Ivl)> {
        let p = self.degree;
        let mut d = self.points.get(k.checked_sub(p)?..=k)?.to_vec();
        for r in 1..=p {
            let t = if r <= high { b } else { a };
            for j in (r..=p).rev() {
                let (lo, hi) = (*self.knots.get(j + k - p)?, *self.knots.get(j + 1 + k - r)?);
                let wide = Ivl::difference(hi, lo);
                let part = |x: Ivl| (x / wide).meet(Ivl::new(0.0, 1.0));
                let up = part(Ivl::difference(t, lo))?;
                let down = part(Ivl::difference(hi, t))?;
                let ((x0, w0), (x1, w1)) = (*d.get(j - 1)?, *d.get(j)?);
                let mix = |u: Ivl, v: Ivl| u * down + v * up;
                let ([x, y, z], [l, m, n]) = (x0, x1);
                *d.get_mut(j)? = ([mix(x, l), mix(y, m), mix(z, n)], mix(w0, w1));
            }
        }
        d.last().copied()
    }

    /// The distance from the axis where its square is `f` more than `|C|^2`.
    fn distance(&self, f: f64) -> Ivl {
        (Ivl::from(f) + self.centre_sq).sqrt()
    }

    /// The least `r^2 - |C|^2` that is back by no more than the zone from the greatest, `f`.
    fn allowed(&self, f: f64) -> Ivl {
        Ivl::from(f) - self.zone * (Ivl::from(2.0) * self.distance(f) - self.zone)
    }

    /// The stretch `[a, b]` of the span from knot `k`; `None` where its rounding tells
    /// nothing.
    fn stretch(&self, k: usize, a: f64, b: f64) -> Option<Stretch> {
        let p = self.degree;
        let c: Vec<(Triple, Ivl)> = (0..=p)
            .map(|high| self.polar(k, a, b, high))
            .collect::<Option<_>>()?;
        let x: Vec<Triple> = c.iter().map(|(x, _)| *x).collect();
        let w: Vec<Ivl> = c.iter().map(|(_, w)| *w).collect();
        let minus = |[a, b, c]: Triple, [d, e, f]: Triple| [a - d, b - e, c - f];
        let times = |a: &Triple, b: Ivl| a.map(|x| x * b);
        let y: Vec<Triple> = c
            .iter()
            .map(|(x, w)| minus(*x, times(&self.centre, *w)))
            .collect();
        let dx: Vec<Triple> = x
            .iter()
            .zip(x.iter().skip(1))
            .map(|(p, q)| minus(*q, *p))
            .collect();
        let dw: Vec<Ivl> = w
            .iter()
            .zip(w.iter().skip(1))
            .map(|(p, q)| *q - *p)
            .collect();

        // r^2 - |C|^2, by the ratios of its coefficients
        let xx = product(&x, &x, &self.even, dot);
        let xc: Vec<Ivl> = x.iter().map(|x| dot(x, &self.centre)).collect();
        let wxc = product(&w, &xc, &self.even, |w, x| *w * *x);
        let ww = product(&w, &w, &self.even, |v, w| *v * *w);
        if !ww.iter().all(|w| w.lo > 0.0) {
            return None;
        }
        let f: Vec<Ivl> = xx
            .iter()
            .zip(&wxc)
            .zip(&ww)
            .map(|((x, c), w)| (*x - Ivl::from(2.0) * *c) / *w)
            .collect();
        let hull = f.iter().copied().reduce(Ivl::hull)?;

        // V, its component along each axis a product of its own
        let mut v = vec![[Ivl::from(0.0); 3]; 2 * p];
        for axis in 0..3 {
            let of = |t: &Triple| t.get(axis).copied().unwrap_or(Ivl::whole());
            let up = product(&w, &dx, &self.odd, |w, d| *w * of(d));
            let down = product(&x, &dw, &self.odd, |x, d| of(x) * *d);
            for ((slot, u), d) in v.iter_mut().zip(up).zip(down) {
                *slot.get_mut(axis)? = u - d;
            }
        }
        let n = product(&y, &v, &self.high, dot);
        // a direction the tangent keeps near, a little shorter than a unit: `|V|` is at
        // least `V` along it
        let mean = v.iter().fold(Vec3::ZERO, |m, v| {
            let [x, y, z] = v.map(Ivl::mid);
            m + Vec3::new(x, y, z)
        });
        let along = mean
            .normalized()
            .map_or(Vec3::ZERO, |m| m.as_vec() * (1.0 - 1e-12));
        let along = [along.x, along.y, along.z].map(Ivl::from);
        let speed: Vec<Ivl> = v.iter().map(|v| dot(v, &along) * self.zone).collect();
        let reach = product(&w, &speed, &self.high, |w, s| *w * *s);
        let level = n.iter().zip(&reach).all(|(n, s)| (*n + *s).lo >= 0.0);
        let never_on = n.iter().zip(&reach).all(|(n, s)| (*n - *s).hi <= 0.0);

        // g at the ends
        let at = |n: Option<&Ivl>, w: Option<&Ivl>, v: Option<&Triple>| {
            Some((*n?, *w? * square(v?).sqrt() * self.zone))
        };
        let g = [
            at(n.first(), w.first(), v.first())?,
            at(n.last(), w.last(), v.last())?,
        ];
        let least_w = w.iter().fold(f64::INFINITY, |m, w| m.min(w.lo));
        let least_n = n.iter().fold(0.0_f64, |m, n| m.min(n.lo));
        #[allow(clippy::cast_precision_loss)]
        let back = Ivl::from(-least_n) * Ivl::from(2.0 * p as f64)
            / (Ivl::from(least_w) * Ivl::from(least_w) * Ivl::from(least_w));
        let at = |(x, w): &(Triple, Ivl)| x.map(|x| x / *w);
        let start = at(c.first()?);
        // twice the farthest control point from the first
        let long = c
            .iter()
            .map(|q| 2.0 * square(&minus(at(q), start)).sqrt().hi)
            .fold(0.0_f64, f64::max);
        let told = hull.is_finite()
            && back.is_finite()
            && long.is_finite()
            && n.iter().chain(&reach).all(|x| x.is_finite());
        told.then_some(Stretch {
            ends: [*f.first()?, *f.last()?],
            hull,
            back: back.hi,
            level,
            never_on,
            moves: speed.iter().all(|s| s.lo > 0.0),
            at_ends: AtEnds {
                on: g.iter().any(|(n, z)| n.lo > z.hi),
                fold: g.iter().any(|(n, z)| n.hi < -z.hi),
            },
            long,
        })
    }
}

/// Whether the curve `form` (its control points about `from`, in a plane square to the unit
/// `axis` through `origin`) is proved to run one way from the axis (module docs). `false`
/// says that it turns back or that it is not told.
pub(super) fn one_way(
    form: &NurbsCurve<3>,
    from: Point3,
    origin: Point3,
    axis: Vec3,
    zone: f64,
    work: &mut Work<'_>,
) -> Result<bool, SweepSolidError> {
    work.read(form.points().len())?;
    let Some(spline) = Spline::new(form, from, origin, axis, zone) else {
        return Ok(false);
    };
    let p = spline.degree;
    let zone = spline.zone;
    // the first and the last control point are the curve's ends
    let end = |c: Option<&(Triple, Ivl)>| {
        let (x, w) = c?;
        let x = x.map(|x| x / *w);
        let f = square(&x) - Ivl::from(2.0) * dot(&x, &spline.centre);
        f.is_finite().then_some(f)
    };
    let (Some(first), Some(last)) = (end(spline.points.first()), end(spline.points.last())) else {
        return Ok(false);
    };
    // the ends' distances differ by the zone, or `g` passes it at some place met below
    let wide = zone * (Ivl::from(2.0) * spline.distance(first.hi) + zone);
    let mut on = (last - first).lo >= wide.hi;
    // the greatest `r^2 - |C|^2` so far, below and above
    let mut top = Ivl::from(first.lo);
    // the length left for the stretches about points without speed
    let mut spare = zone.lo / 64.0;
    for k in p..spline.points.len() {
        let (Some(&lo), Some(&hi)) = (spline.knots.get(k), spline.knots.get(k + 1)) else {
            return Ok(false);
        };
        if lo >= hi {
            continue;
        }
        let twins = spline.twins.get(k - p..k);
        let twins = twins.is_some_and(|t| t.contains(&true));
        // with whether a longer stretch around it is proved to move
        let mut stretches = vec![(lo, hi, false)];
        while let Some((a, b, moves)) = stretches.pop() {
            work.read(p + 1)?;
            let Some(s) = spline.stretch(k, a, b) else {
                return Ok(false);
            };
            let [f0, f1] = s.ends;
            top.lo = top.lo.max(f0.lo);
            if s.at_ends.fold || f1.hi < spline.allowed(top.lo).lo {
                return Ok(false);
            }
            on |= s.at_ends.on;
            let most = s.hull.hi.min(f1.hi + s.back).next_up();
            let least = s.hull.lo.max(f0.lo - s.back).next_down();
            let near = 2.0 * spline.distance(top.lo).lo * zone.lo;
            // the greatest distance is read closely, the way back to it and the way back
            // inside the stretch are within the zone
            let known = top.lo.max(f1.lo);
            let within = most <= known + SLACK * near
                && least >= spline.allowed(top.hi.max(f0.hi)).hi
                && s.back.min(s.hull.hi - s.hull.lo).next_up()
                    <= (Ivl::from(f0.lo) - spline.allowed(f0.lo)).lo;
            let moves = moves || s.moves;
            let still = !s.level && twins && !moves && s.long <= spare.min(STILL * zone.lo);
            if within && (s.level || still) && (on || s.never_on) {
                if still {
                    spare -= s.long;
                }
                top = Ivl::new(known, top.hi.max(most));
                continue;
            }
            let middle = a + 0.5 * (b - a);
            if middle <= a || b <= middle || !work.split() {
                return Ok(false);
            }
            stretches.push((middle, b, moves));
            stretches.push((a, middle, moves));
        }
    }
    Ok(on)
}
