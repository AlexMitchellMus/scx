// Written for solidcorex. Apache-2.0.
//! The foot of a point on the part of a surface that a trim lies on (row `PF9496`).
//!
//! A net continued past its face may turn back over itself: it passes a point twice, the second
//! time facing the other way. The nearest point is either place, and Newton's step from the right
//! one may leap to the other and end there with nothing left over. So the walk from the trim's
//! place goes by steps whose whole box has its normal proved within a quarter turn of the normal at
//! that place: the path is connected, crosses no line the surface turns back at and does not roll
//! round a curl to face the other way. A step not proved so is halved; a walk that comes to no foot
//! that way says so.

use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::{Boundary, NurbsSurface, ParamAxis, PoleFactor};

use crate::{Surface, SurfaceError};

/// The most steps of a walk, and the most halvings of one step.
const STEPS: usize = 64;

const SIDES: [Approach; 2] = [Approach::Above; 2];

/// The most halvings of a piece of a way or a curve that is proved to turn back nowhere
/// ([`Parts::clear`]).
const HALVINGS: usize = 24;

/// Where one coordinate may go: its ends, and whether the surface goes on from one at the other.
#[derive(Clone, Copy)]
struct Span {
    lo: f64,
    hi: f64,
    turns: bool,
}

impl Span {
    fn of(d: ParamDomain) -> Self {
        let (lo, hi, turns) = match d {
            ParamDomain::Bounded(e) => (e.min(), e.max(), false),
            ParamDomain::Periodic { period, base, .. } => (base, base + period, true),
            ParamDomain::AtLeast { from, .. } => (from, f64::INFINITY, false),
            ParamDomain::AtMost { to, .. } => (f64::NEG_INFINITY, to, false),
            ParamDomain::Unbounded => (f64::NEG_INFINITY, f64::INFINITY, false),
        };
        Self { lo, hi, turns }
    }

    /// `x` by whole turns. Past an end the surface does not go on across, as it is: another place
    /// than that end, on the surface continued ([`Parts::inside`]).
    fn home(self, x: f64) -> f64 {
        if self.turns && !(self.lo..=self.hi).contains(&x) {
            return (self.lo + (x - self.lo).rem_euclid(self.hi - self.lo)).min(self.hi);
        }
        x
    }

    /// Whether a step by `d` from `x` leaves at an end.
    fn leaves(self, x: f64, d: f64) -> bool {
        (x <= self.lo && d < 0.0) || (x >= self.hi && d > 0.0)
    }

    /// The other end, where the surface goes on there.
    fn across(self, x: f64) -> f64 {
        if x <= self.lo { self.hi } else { self.lo }
    }
}

/// The side of a place that a step by `d` goes to.
fn side(d: f64) -> Approach {
    if d < 0.0 {
        Approach::Below
    } else {
        Approach::Above
    }
}

/// The normal at `uv` where its four sides have one each, all within a quarter turn of the first:
/// a place on a line the surface turns back at has none.
fn facing_at(s: &Surface, uv: Point2) -> Option<Vec3> {
    let n = s.normal(uv, SIDES)?.as_vec();
    let alike = |u, v| {
        s.normal(uv, [u, v])
            .is_some_and(|m| m.as_vec().dot(n) > 0.0)
    };
    let (lo, hi) = (Approach::Below, Approach::Above);
    (alike(lo, lo) && alike(lo, hi) && alike(hi, lo)).then_some(n)
}

/// Newton's step (the residual's curvature left out) at `at` toward `p` in the pieces `sides` picks,
/// and its two steps along one coordinate alone.
fn newton(s: &Surface, at: Point2, p: Point3, sides: [Approach; 2]) -> Option<(Point2, Point2)> {
    let j = s.jet::<1>(at, sides);
    let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
    let r = p - s.point(at);
    let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let (gu, gv) = (su.dot(r), sv.dot(r));
    let det = a * c - b * b;
    (det > f64::EPSILON * a * c).then(|| {
        (
            Point2::new((c * gu - b * gv) / det, (a * gv - b * gu) / det),
            Point2::new(gu / a, gv / c),
        )
    })
}

/// A surface and what is read of it to tell its parts: its real poles, each with the factor its normals
/// are read by beside it.
pub(crate) struct Parts<'a> {
    s: &'a Surface,
    poles: Vec<PoleFactor>,
}

impl<'a> Parts<'a> {
    /// `s` with no pole read: a way that ends at one is not proved.
    pub(crate) const fn new(s: &'a Surface) -> Self {
        let poles = Vec::new();
        Self { s, poles }
    }

    /// `s`, whose points are its net `n`'s, with its smooth poles: the sides that are one point by
    /// their own numbers, or known to be one ([`NurbsSurface::pole_factors`]). A side that is short
    /// and no more is no pole: its places keep their own normals.
    pub(crate) fn with_poles(s: &'a Surface, n: &NurbsSurface<3>) -> Self {
        let (lo, hi) = (n.domain().min(), n.domain().max());
        let point = Boundary::ALL
            .into_iter()
            .zip(n.side_origins())
            .any(|(side, known)| {
                let at = match side {
                    Boundary::UMin => lo.x,
                    Boundary::UMax => hi.x,
                    Boundary::VMin => lo.y,
                    Boundary::VMax => hi.y,
                };
                known.point().is_some() || n.one_point_exactly(side.along(), at)
            });
        // perf: the factors are worked out only for a net with a side that is a point
        let poles = if point { n.pole_factors() } else { Vec::new() };
        Self { s, poles }
    }

    fn spans(&self) -> [Span; 2] {
        let d = self.s.domain();
        [Span::of(d.u), Span::of(d.v)]
    }

    /// The pole `uv` is on.
    fn pole(&self, uv: Point2) -> Option<&PoleFactor> {
        self.poles.iter().find(|p| {
            p.end()
                == match p.across() {
                    ParamAxis::U => uv.x,
                    ParamAxis::V => uv.y,
                }
        })
    }

    /// The direction the surface faces at `uv` ([`facing_at`]); on a pole the limit of the normals
    /// along the line across it there, where its two sides along the pole are alike.
    fn facing(&self, uv: Point2) -> Option<Vec3> {
        let [u, v] = self.spans();
        let uv = Point2::new(u.home(uv.x), v.home(uv.y));
        let Some(p) = self.pole(uv) else {
            return facing_at(self.s, uv);
        };
        let limit = |along| {
            let inward = if p.end() == p.band().0 {
                Approach::Above
            } else {
                Approach::Below
            };
            let side = match p.across() {
                ParamAxis::U => [inward, along],
                ParamAxis::V => [along, inward],
            };
            let [x, y, z] = p.normal_at(uv.to_array(), side)?;
            Vec3::new(x, y, z).normalized().map(UnitVec3::as_vec)
        };
        let (below, above) = (limit(Approach::Below)?, limit(Approach::Above)?);
        (below.dot(above) > 0.0).then_some(above)
    }

    /// The place `at` ([`Span::home`]'s) itself where it is in the domain. Past an open end the
    /// nearest place in it, where the surface continued there is proved to turn back nowhere between
    /// the two; `None` where that is not proved. The continuation may turn over just past the end and
    /// pass the end's own points again, facing the other way.
    fn inside(
        &self,
        at: Point2,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Point2>, SurfaceError> {
        let [u, v] = self.spans();
        let end = Point2::new(at.x.clamp(u.lo, u.hi), at.y.clamp(v.lo, v.hi));
        if end == at {
            return Ok(Some(at));
        }
        let Some(facing) = self.facing(at) else {
            return Ok(None);
        };
        let clear = self.way_clear((at, end), facing, (budget, stop))?;
        Ok(clear.then_some(end))
    }

    /// Whether the surface faces within a quarter turn of itself at `a` and `b`.
    pub(crate) fn alike(&self, a: Point2, b: Point2) -> bool {
        self.facing(a)
            .zip(self.facing(b))
            .is_some_and(|(a, b)| a.dot(b) > 0.0)
    }

    /// Whether the surface's normal is proved within a quarter turn of `n` over the box `over`,
    /// an end of it on a knot line taken a rounding past it: a box with no width there is read on one
    /// side alone, and the other may face back. In the band beside a pole, up to the pole.
    fn one_way(&self, over: Extent2d, n: Vec3) -> bool {
        let [u, v] = self.spans();
        let wide = |span: Span, lo: f64, hi: f64| {
            let inner = |x: f64| {
                let x = span.home(x);
                span.lo < x && x < span.hi
            };
            (
                if inner(lo) { lo.next_down() } else { lo },
                if inner(hi) { hi.next_up() } else { hi },
            )
        };
        let (u0, u1) = wide(u, over.min().x, over.max().x);
        let (v0, v1) = wide(v, over.min().y, over.max().y);
        let along = |m: Vec3<Ivl>| {
            let along = m.x * Ivl::from(n.x) + m.y * Ivl::from(n.y) + m.z * Ivl::from(n.z);
            along.lo > 0.0
        };
        if Extent2d::from_bounds(u0, v0, u1, v1)
            .and_then(|r| self.s.normal_direction_over(r))
            .is_some_and(along)
        {
            return true;
        }
        self.poles.iter().any(|p| {
            p.reduced_over([Ivl::new(u0, u1), Ivl::new(v0, v1)], SIDES)
                .is_some_and(|m| {
                    let [x, y, z] = p.world(m);
                    along(Vec3::new(x, y, z))
                })
        })
    }

    /// Whether the surface is proved to turn back nowhere on a path over `[t0, t1]`, `at` its
    /// places and `over` a box that holds a piece of it: cut into pieces, the normal over each within a
    /// quarter turn of `facing`, or with none given of the one at the piece's own middle, and at
    /// each joint and both ends one way on all its sides. What is not proved in [`HALVINGS`] is not
    /// taken, however short.
    fn clear(
        &self,
        ends: (f64, f64),
        at: &dyn Fn(f64) -> Point2,
        over: &dyn Fn(f64, f64) -> Option<Extent2d>,
        facing: Option<Vec3>,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<bool, SurfaceError> {
        if self.facing(at(ends.0)).is_none() || self.facing(at(ends.1)).is_none() {
            return Ok(false);
        }
        let mut pieces = vec![(ends.0, ends.1, 0)];
        while let Some((t0, t1, depth)) = pieces.pop() {
            stop.check().map_err(|_| SurfaceError::Stopped)?;
            budget.charge(1).map_err(SurfaceError::Exhausted)?;
            let mid = 0.5 * (t0 + t1);
            let held = facing.or_else(|| self.facing(at(mid)));
            if let (Some(n), Some(r)) = (held, over(t0, t1))
                && self.one_way(r, n)
            {
                if t1 < ends.1 && self.facing(at(t1)).is_none() {
                    return Ok(false);
                }
                continue;
            }
            if depth >= HALVINGS || !(t0 < mid && mid < t1) {
                return Ok(false);
            }
            pieces.push((mid, t1, depth + 1));
            pieces.push((t0, mid, depth + 1));
        }
        Ok(true)
    }

    /// Whether the straight way in uv from `a` to `b` is proved to face within a quarter turn of
    /// `facing` throughout ([`Self::clear`]).
    fn way_clear(
        &self,
        (a, b): (Point2, Point2),
        facing: Vec3,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<bool, SurfaceError> {
        if a == b {
            return Ok(self.facing(b).is_some_and(|m| m.dot(facing) > 0.0));
        }
        let at = |t: f64| match t {
            0.0 => a,
            1.0 => b,
            t => a + (b - a) * t,
        };
        let over = |t0: f64, t1: f64| {
            let (a, b) = (at(t0), at(t1));
            Extent2d::from_bounds(a.x.min(b.x), a.y.min(b.y), a.x.max(b.x), a.y.max(b.y))
        };
        self.clear((0.0, 1.0), &at, &over, Some(facing), (budget, stop))
    }

    /// Whether the surface is proved to turn back nowhere along the whole of `curve` over
    /// `[t0, t1]`: a long turn is followed piece by piece, each by its own middle's normal
    /// ([`Self::clear`]).
    ///
    /// # Errors
    ///
    /// As [`part_foot`].
    pub(crate) fn unturned(
        &self,
        curve: &Curve2,
        ends: (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, SurfaceError> {
        let at = |t: f64| curve.point(t);
        let over = |t0: f64, t1: f64| {
            let p = curve.enclose_over(t0, t1);
            Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)
        };
        self.clear(ends, &at, &over, None, (budget, stop))
    }

    /// The place `b` where it is proved to lie on `a`'s part of the surface, which faces one way
    /// between them, within a quarter turn of `a`'s; `None` where that is not proved. `n` is the net
    /// whose points are the surface's. The way is straight between the places as they are, by the
    /// shorter way round a direction with a period, or across the seam of one that closes on itself within
    /// `tol` without one: there the two sides are seen to meet and to face alike at the place crossed,
    /// which does not say that the two boundaries close.
    ///
    /// Every place along a pole ([`Self::with_poles`]) is one point. `b` there comes back on the line
    /// `a` is on, by which it is reached; `a` there is left on `b`'s line, held to the way it faces on
    /// its own. No other place is moved: a row narrower than `tol` has a normal at each of its places, and may
    /// have two of them for one point, on parts that face opposite ways. A place past an open end is one of
    /// its own too, and joined to the domain only by a proved way ([`Self::inside`]).
    ///
    /// # Errors
    ///
    /// As [`part_foot`].
    pub(crate) fn same_part(
        &self,
        (a, b): (Point2, Point2),
        tol: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Point2>, SurfaceError> {
        let spans = self.spans();
        let [u, v] = spans;
        let a = Point2::new(u.home(a.x), v.home(a.y));
        let own = Point2::new(u.home(b.x), v.home(b.y));
        if a == own {
            return Ok(Some(b));
        }
        let Some(facing) = self.facing(a) else {
            return Ok(None);
        };
        let Some(a) = self.inside(a, budget, stop)? else {
            return Ok(None);
        };
        let Some(own) = self.inside(own, budget, stop)? else {
            return Ok(None);
        };
        if a == own {
            return Ok(Some(b));
        }
        let near = |span: Span, x: f64, to: f64| {
            let period = span.hi - span.lo;
            if span.turns {
                x + period * ((to - x) / period).round()
            } else {
                x
            }
        };
        let to = Point2::new(near(u, own.x, a.x), near(v, own.y, a.y));
        if self.way_clear((a, to), facing, (budget, stop))? {
            return Ok(Some(b));
        }
        // `at` with its coordinate along the pole `p` taken from `line`
        let on_line = |p: &PoleFactor, at: Point2, line: Point2| match p.across() {
            ParamAxis::U => Point2::new(at.x, line.y),
            ParamAxis::V => Point2::new(line.x, at.y),
        };
        if let Some(p) = self.pole(own) {
            let end = on_line(p, own, a);
            if self.way_clear((a, end), facing, (budget, stop))? {
                return Ok(Some(end));
            }
        }
        if let Some(p) = self.pole(a) {
            let from = on_line(p, a, to);
            if self.way_clear((from, to), facing, (budget, stop))? {
                return Ok(Some(b));
            }
        }
        for (k, span) in spans.into_iter().enumerate() {
            if span.turns || !(span.lo.is_finite() && span.hi.is_finite()) {
                continue;
            }
            let (from, other) = if k == 0 {
                ([a.x, a.y], [own.x, own.y])
            } else {
                ([a.y, a.x], [own.y, own.x])
            };
            let (end, far) = if from[0] - span.lo < span.hi - from[0] {
                (span.lo, span.hi)
            } else {
                (span.hi, span.lo)
            };
            let (da, db) = ((from[0] - end).abs(), (other[0] - far).abs());
            let part = if da + db > 0.0 { da / (da + db) } else { 0.0 };
            let across = from[1] + part * (other[1] - from[1]);
            let place = |x: f64| {
                if k == 0 {
                    Point2::new(x, across)
                } else {
                    Point2::new(across, x)
                }
            };
            let (p, q) = (place(end), place(far));
            if self.s.point(p).distance(self.s.point(q)) > tol {
                continue;
            }
            let (Some(np), Some(nq)) = (self.facing(p), self.facing(q)) else {
                continue;
            };
            if np.dot(nq) > 0.0
                && self.way_clear((a, p), facing, (budget, stop))?
                && self.way_clear((q, own), facing, (budget, stop))?
            {
                return Ok(Some(b));
            }
        }
        Ok(None)
    }
}

/// The foot of `p` in the domain on the part of `s` that holds `uv`, and its distance (module docs).
/// `None` where the walk is not proved to stay on that part, or `s` has no normal at `uv`; from a
/// `uv` past an open end, also where the way into the domain is not ([`Parts::inside`]).
///
/// # Errors
///
/// [`SurfaceError::Exhausted`] when `budget` (one unit per step tried) runs out,
/// [`SurfaceError::Stopped`] when `stop` is set.
pub(crate) fn part_foot(
    s: &Surface,
    p: Point3,
    uv: Point2,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Point2, f64)>, SurfaceError> {
    let parts = Parts::new(s);
    let [u, v] = parts.spans();
    let known = Point2::new(u.home(uv.x), v.home(uv.y));
    let Some(facing) = facing_at(s, known) else {
        return Ok(None);
    };
    let Some(mut at) = parts.inside(known, budget, stop)? else {
        return Ok(None);
    };
    let mut off = s.point(at).distance(p);
    for _ in 0..STEPS {
        let Some((mut step, mut alone)) = newton(s, at, p, SIDES) else {
            return Ok(None);
        };
        // On a knot line the step is the piece's it goes into.
        let sides = [side(step.x), side(step.y)];
        if sides != SIDES {
            let Some(there) = newton(s, at, p, sides) else {
                return Ok(None);
            };
            (step, alone) = there;
        }
        // At an end the surface goes on across; else the coordinate is held there, as it is on a
        // crease each side of which leads back to it, and the other goes alone.
        let mut held = [side(step.x) != sides[0], side(step.y) != sides[1]];
        // `at` and `off` stay the pair measured together: the step alone goes from the far copy.
        let mut from = at;
        if u.leaves(at.x, step.x) {
            let to = Point2::new(u.across(from.x), from.y);
            if u.turns && facing_at(s, to).is_some_and(|n| n.dot(facing) > 0.0) {
                from = to;
            } else {
                held[0] = true;
            }
        }
        if v.leaves(at.y, step.y) {
            let to = Point2::new(from.x, v.across(from.y));
            if v.turns && facing_at(s, to).is_some_and(|n| n.dot(facing) > 0.0) {
                from = to;
            } else {
                held[1] = true;
            }
        }
        step = match held {
            [false, false] => step,
            [true, false] => Point2::new(0.0, alone.y),
            [false, true] => Point2::new(alone.x, 0.0),
            [true, true] => Point2::new(0.0, 0.0),
        };
        let (mut next, mut proved) = (None, true);
        for _ in 0..STEPS {
            stop.check().map_err(|_| SurfaceError::Stopped)?;
            budget.charge(1).map_err(SurfaceError::Exhausted)?;
            let to = Point2::new(
                (from.x + step.x).clamp(u.lo, u.hi),
                (from.y + step.y).clamp(v.lo, v.hi),
            );
            if to == from {
                break;
            }
            let there = s.point(to).distance(p);
            if there < off {
                proved = Extent2d::from_bounds(
                    from.x.min(to.x),
                    from.y.min(to.y),
                    from.x.max(to.x),
                    from.y.max(to.y),
                )
                .is_some_and(|r| parts.one_way(r, facing));
                if proved {
                    next = Some((to, there));
                    break;
                }
            }
            step = Point2::new(0.5 * step.x, 0.5 * step.y);
        }
        let Some((to, there)) = next else {
            // no place beside this one is nearer, or none is proved on this part
            return Ok(proved.then_some((at, off)));
        };
        if facing_at(s, to).is_none() {
            return Ok(None);
        }
        (at, off) = (to, there);
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::{Curve, Curve2, Line};
    use scx_num::cert::Proofs;
    use scx_num::extent1d::Extent1d;
    use scx_num::units::{Length, Resolution};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;
    use crate::{PcurveAim, PcurveStart, pcurve_standing_from, spline_pcurve};

    /// A flat strip whose x runs forward to u = 0.5 and back again.
    fn turned(d: f64) -> Surface {
        let x = [-1.0, 0.25 * d, 0.4375 * d, d, 0.75 * d, 0.0];
        let points = x.iter().flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]]);
        let u = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.4375, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(6, 2, points.collect()).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// Row PF9496, t2's net: Newton's first step from the start leaps the turn at u = 0.5 and ends
    /// at u = 0.75 with nothing left over, where the strip faces down. The foot on the start's own
    /// part is a span on, and faces up. From past the turn it is the other one.
    #[test]
    fn a_foot_stays_on_its_side_of_a_turn() {
        let d = 1.0 / 2_097_152.0;
        let s = turned(d);
        let p = Point3::new(0.75 * d, 0.5, 0.0);
        let foot = |u: f64| {
            let tol = Length::from_mm(1e-5);
            let near = (Point2::new(u, 0.5), tol);
            s.foot_by(p, near, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
        };
        let up = |at: Point2| s.normal(at, SIDES).unwrap().as_vec().z;
        for from in [0.3, 0.375, 0.4375, 0.49] {
            let at = foot(from).unwrap();
            assert!(
                (at.x - (0.4375 + 0.3125 / 9.0)).abs() < 1e-9,
                "{from}: {at:?}"
            );
            assert!(
                up(at) > 0.0 && s.point(at).distance(p) < 1e-15,
                "{from}: {at:?}"
            );
        }
        let past = foot(0.6).unwrap();
        assert!((past.x - 0.75).abs() < 1e-9 && up(past) < 0.0, "{past:?}");
        // on the turn itself neither part is told
        assert_eq!(foot(0.5), None);
    }

    /// A point only the other part passes has no foot on the start's.
    #[test]
    fn a_point_of_the_other_part_alone_has_no_foot() {
        let s = turned(1.0);
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        let p = Point3::new(1.0 + 1e-3, 0.5, 0.0);
        let near = (Point2::new(0.45, 0.5), Length::from_mm(1e-5));
        assert_eq!(s.foot_by(p, near, budget, &stop).unwrap(), None);
        assert!(s.invert(p, None, None, budget, &stop).is_ok());
    }

    /// A line on t2's strip (review 1319W): a spike a hair wide at u = 0.453 stands between the
    /// known place and the line's image at u = 0.479, and past the turn at u = 0.5 the strip
    /// passes the line again, facing down. The pcurve is up or there is none, never down: in
    /// the fit in either mode and in the exact forms.
    #[test]
    fn a_pcurve_from_a_known_place_is_not_on_the_part_that_turned_back() {
        let d = 1.0 / 2_097_152.0;
        let x = [-1.0, 0.25, 0.4375, 0.4375, 0.625, 1.0, 0.75, 0.5];
        let points = x.iter().enumerate().flat_map(|(i, &x)| {
            let x = if i == 0 { x } else { x * d };
            let z = if i == 3 { d } else { 0.0 };
            [[x, 0.0, z], [x, 1.0, z]]
        });
        let u = vec![
            0.0, 0.0, 0.25, 0.4375, 0.453_125, 0.468_75, 0.5, 0.75, 1.0, 1.0,
        ];
        let u = KnotVector::new(1, u).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let net = Net::new(8, 2, points.collect()).unwrap();
        let s = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
        let from = Point3::new(0.75 * d, 0.25, 0.0);
        let line = Curve::Line(Line::new(from, Vec3::new(0.0, 1.0, 0.0)).unwrap());
        let ways = |u: f64| {
            let start = (0.0, Point2::new(u, 0.25));
            ways_up(followed(&line, &s, (0.0, 0.5), start).to_vec(), &s)
        };
        // over the spike: no part is told
        assert_eq!(ways(0.375), [None; 3]);
        // past it, before the turn: up; past the turn: down
        assert_eq!(ways(0.48), [Some(true); 3]);
        assert_eq!(ways(0.7), [Some(false); 3]);
    }

    /// Whether each curve runs where the strip faces up.
    fn ways_up(curves: Vec<Option<Curve2>>, s: &Surface) -> Vec<Option<bool>> {
        let up = |c: Curve2| {
            let ts = [0.0, 0.25, 0.5];
            let ways = ts.map(|t| s.normal(c.point(t), SIDES).unwrap().as_vec().z > 0.0);
            assert!(ways.iter().all(|w| *w == ways[0]));
            ways[0]
        };
        curves.into_iter().map(|c| c.map(up)).collect()
    }

    /// The fits of `line` over `over` from the place `start`, in Prove and in Sample, and its exact form.
    fn followed(
        line: &Curve,
        s: &Surface,
        over: (f64, f64),
        (at, uv): (f64, Point2),
    ) -> [Option<Curve2>; 3] {
        let over = Extent1d::new(over.0, over.1).unwrap();
        let res = Resolution::default();
        let start = Some(PcurveStart { at, uv });
        let fit = |proofs| {
            let aim = PcurveAim {
                start,
                ..PcurveAim::within(5e-6).with_proofs(proofs)
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let fit = spline_pcurve(line, s, over, aim, res, &mut budget, &stop);
            fit.ok().map(|f| f.curve())
        };
        let exact = pcurve_standing_from(line, s, over, start, res);
        [
            fit(Proofs::Prove),
            fit(Proofs::Sample),
            exact.ok().map(|f| f.0),
        ]
    }

    /// Only the row the line starts on is narrow (review 1324K): each of its places is one point to the
    /// tolerance, and it has two feet with a normal of their own, at u = 0.4722 facing up and
    /// past the turn at u = 0.5 facing down. The way to the coordinate the start has says nothing of
    /// either. From a start on each side of the narrow row, and on each side of the turn, the pcurve is
    /// on the start's own part.
    #[test]
    fn a_narrow_row_does_not_lend_its_place_to_the_other_part() {
        let d = 1.0 / 2_097_152.0;
        for wide in [d, 2.0 * d] {
            let y = 0.25 + wide;
            let v = [0.0, 0.25, y, 1.0];
            let x = [-1.0, 0.25 * d, 0.4375 * d, d, 0.75 * d, 0.5 * d];
            let points = x.iter().enumerate().flat_map(|(i, &x)| {
                v.iter()
                    .enumerate()
                    .map(move |(j, &v)| [if i == 0 && j > 1 { 0.0 } else { x }, v, 0.0])
            });
            let u = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.4375, 0.5, 0.75, 1.0, 1.0]).unwrap();
            let kv = KnotVector::new(1, vec![0.0, 0.0, 0.25, y, 1.0, 1.0]).unwrap();
            let net = Net::new(6, 4, points.collect()).unwrap();
            let s = Surface::Nurbs(Arc::new(NurbsSurface::new(u, kv, net, None).unwrap()));
            let from = Point3::new(0.75 * d, y, 0.0);
            let line = Curve::Line(Line::new(from, Vec3::new(0.0, 1.0, 0.0)).unwrap());
            for (u, up) in [(0.375, true), (0.48, true), (0.7, false)] {
                for v in [0.25, y] {
                    let start = (0.0, Point2::new(u, v));
                    let ways = followed(&line, &s, (0.0, 0.5), start);
                    assert_eq!(ways_up(ways.to_vec(), &s), [Some(up); 3], "{u} {v}");
                }
            }
        }
    }

    /// A line of the net itself may run over a turn of the net and back (review 1324K): the row
    /// v = 0 is the straight line at its own pace, facing up at both ends and down between. No form or
    /// fit runs over that, wherever it starts. The same net with no turn has all three.
    #[test]
    fn a_line_of_the_net_that_turns_over_and_back_is_no_pcurve() {
        let strip = |h: f64| {
            let u = [0.0, 0.4375, 0.5, 0.5625, 1.0];
            let points = u.iter().flat_map(|&u| {
                let y = if u == 0.5 { h } else { 0.25 };
                [[u, 0.0, 0.0], [u, y, 0.0], [u, 1.0, 0.0]]
            });
            let net = Net::new(5, 3, points.collect()).unwrap();
            let u = KnotVector::new(1, vec![0.0, 0.0, 0.4375, 0.5, 0.5625, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 0.25, 1.0, 1.0]).unwrap();
            Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
        };
        let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let line = Curve::Line(line);
        for at in [0.0, 0.25, 0.5, 1.0] {
            let start = (at, Point2::new(at, 0.0));
            for h in [-0.25, -1e-6] {
                let ways = followed(&line, &strip(h), (0.0, 1.0), start);
                assert_eq!(ways, [None, None, None], "{h} from {at}");
            }
            for way in followed(&line, &strip(0.25), (0.0, 1.0), start) {
                let way = way.unwrap();
                for t in [0.0, 0.3, 0.5, 1.0] {
                    assert!((way.point(t) - Point2::new(t, 0.0)).length() < 1e-9);
                }
            }
        }
    }

    /// The same along a knot line inside the net, whichever of its two sides turns over: the net's
    /// own piece there is one side's alone.
    #[test]
    fn a_line_inside_the_net_is_held_on_both_its_sides() {
        let strip = |low: f64, high: f64| {
            let u = [0.0, 0.4375, 0.5, 0.5625, 1.0];
            let points = u.iter().flat_map(|&u| {
                let (a, b) = if u == 0.5 { (low, high) } else { (-0.25, 0.25) };
                [[u, a, 0.0], [u, 0.0, 0.0], [u, b, 0.0]]
            });
            let net = Net::new(5, 3, points.collect()).unwrap();
            let u = KnotVector::new(1, vec![0.0, 0.0, 0.4375, 0.5, 0.5625, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
            Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
        };
        let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let line = Curve::Line(line);
        for at in [0.0, 0.25, 1.0] {
            let start = (at, Point2::new(at, 0.5));
            for (low, high) in [(0.25, 0.25), (-0.25, -0.25)] {
                let ways = followed(&line, &strip(low, high), (0.0, 1.0), start);
                assert_eq!(ways, [None, None, None], "{low} {high} from {at}");
            }
            let ways = followed(&line, &strip(-0.25, 0.25), (0.0, 1.0), start);
            assert!(ways.iter().all(Option::is_some), "from {at}");
        }
    }

    /// Three quarters of a ring of eight flat walls: its rim is a line of the net that turns
    /// further than a quarter from where it starts and never back. It keeps its exact form.
    #[test]
    fn a_line_of_the_net_that_turns_far_and_never_back_keeps_its_form() {
        let q = std::f64::consts::FRAC_1_SQRT_2;
        let ring = [
            [1.0, 0.0],
            [q, q],
            [0.0, 1.0],
            [-q, q],
            [-1.0, 0.0],
            [-q, -q],
            [0.0, -1.0],
        ];
        let points = ring
            .iter()
            .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], 1.0]]);
        let inner = (1..6).map(f64::from);
        let u = [0.0, 0.0].into_iter().chain(inner).chain([6.0, 6.0]);
        let u = KnotVector::new(1, u.collect()).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let n = NurbsSurface::new(u, v, Net::new(7, 2, points.collect()).unwrap(), None).unwrap();
        let rim = Curve::Nurbs(Arc::new(n.iso(ParamAxis::V, 1.0).unwrap()));
        let s = Surface::Nurbs(Arc::new(n));
        for at in [0.0, 3.5, 6.0] {
            let [.., exact] = followed(&rim, &s, (0.0, 6.0), (at, Point2::new(at, 1.0)));
            let exact = exact.unwrap();
            for t in [0.0, 2.5, 6.0] {
                assert!((exact.point(t) - Point2::new(t, 1.0)).length() < 1e-12);
            }
        }
    }

    /// Past an open end the net goes on as its last piece does, and may turn over there and pass the end's
    /// points again (review 1337L): `S(u, v) = (u, v (v + d), 0)` turns back at `v = -d/2`, and its side
    /// `v = 0` is passed again at `v = -d`, facing down. A known place there is not the side's: no form
    /// and no fit is told by it, and no foot. From the side itself, and from a place past the end
    /// before the turn, all are. At either end, along either direction.
    #[test]
    fn a_place_past_an_open_end_is_not_the_end_s_own() {
        let strip = |d: f64, far: bool, across: bool| {
            let mut y = [0.0, 0.5 * d, 1.0 + d];
            if far {
                y.reverse();
            }
            let line = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let bend = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let net = if across {
                let points = y.iter().flat_map(|&y| [[0.0, y, 0.0], [1.0, y, 0.0]]);
                let net = Net::new(3, 2, points.collect()).unwrap();
                NurbsSurface::new(bend, line, net, None)
            } else {
                let points = [0.0, 1.0]
                    .iter()
                    .flat_map(|&x| y.map(|y| [x, y, 0.0]))
                    .collect();
                NurbsSurface::new(line, bend, Net::new(2, 3, points).unwrap(), None)
            };
            Surface::Nurbs(Arc::new(net.unwrap()))
        };
        let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let line = Curve::Line(line);
        let p = line.point(0.5);
        for d in [0.125, 1.0 / 4096.0, 1.0 / 262_144.0] {
            for (far, across) in [(false, false), (true, false), (false, true), (true, true)] {
                let s = strip(d, far, across);
                let place = |past: f64| {
                    let v = if far { 1.0 + past } else { -past };
                    if across {
                        Point2::new(v, 0.5)
                    } else {
                        Point2::new(0.5, v)
                    }
                };
                let up = |at: Point2| s.normal(at, SIDES).unwrap().as_vec().z > 0.0;
                let foot = |at: Point2| {
                    let near = (at, Length::from_mm(1e-5));
                    s.foot_by(p, near, &mut Budget::unlimited(), &Stop::new())
                        .unwrap()
                };
                let end = up(place(0.0));
                let on = place(d);
                assert!(s.point(on).distance(p) < 1e-15 && up(on) != end);
                let ways = followed(&line, &s, (0.0, 1.0), (0.5, on));
                assert_eq!(ways, [None, None, None], "{d} {far} {across}");
                assert_eq!(foot(on), None, "{d} {far} {across}");
                for past in [0.0, 1e-3 * d] {
                    let ways = followed(&line, &s, (0.0, 1.0), (0.5, place(past)));
                    for way in ways {
                        let way = way.unwrap();
                        for t in [0.0, 0.5, 1.0] {
                            let at = way.point(t);
                            assert!(s.point(at).distance(line.point(t)) < 1e-5);
                            assert_eq!(up(at), end, "{d} {far} {across} {past}");
                        }
                    }
                    let at = foot(place(past)).unwrap();
                    assert!((at - place(0.0)).length() < 1e-9, "{at:?}");
                }
            }
        }
    }

    /// Every place along a real pole is one point: a place on it is reached on the line across it,
    /// and left on another, where the net faces alike all round it. A side 1e-7 long is no pole: its
    /// places are held to their own coordinates.
    #[test]
    fn a_pole_is_reached_on_its_own_line_and_a_short_side_is_none() {
        let fan = |wide: f64| {
            let rim = [[1.0, 0.0], [0.8, 0.6], [0.0, 1.0]];
            let points = rim
                .iter()
                .enumerate()
                .flat_map(|(i, p)| [[wide * [0.0, 1.0, 0.2][i], 0.0, 0.0], [p[0], p[1], 0.0]]);
            let u = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            NurbsSurface::new(u, v, Net::new(3, 2, points.collect()).unwrap(), None).unwrap()
        };
        let way = |n: &NurbsSurface<3>, a: [f64; 2], b: [f64; 2]| {
            let s = Surface::Nurbs(Arc::new(n.clone()));
            let way = (Point2::new(a[0], a[1]), Point2::new(b[0], b[1]));
            Parts::with_poles(&s, n)
                .same_part(way, 1e-5, &mut Budget::unlimited(), &Stop::new())
                .unwrap()
        };
        let pole = fan(0.0);
        assert!(way(&pole, [0.1, 0.5], [0.9, 0.0]).is_some());
        assert!(way(&pole, [0.9, 0.5], [0.1, 0.0]).is_some());
        assert_eq!(
            way(&pole, [0.9, 0.0], [0.1, 0.5]),
            Some(Point2::new(0.1, 0.5))
        );
        // along the side x runs on to u = 0.5 and then back, and across it y grows: there
        // `S_u x S_v` points up before u = 0.5, and down after it as the rest of the net does
        let short = fan(1e-7);
        assert_eq!(way(&short, [0.9, 0.5], [0.1, 0.0]), None);
        assert_eq!(way(&short, [0.1, 0.0], [0.9, 0.5]), None);
        let kept = Some(Point2::new(0.9, 0.0));
        assert_eq!(way(&short, [0.1, 0.5], [0.9, 0.0]), kept);
    }

    /// On a strip narrower than the resolution, every row across it one point to that, the part that
    /// turned back is still not the known place's.
    #[test]
    fn a_strip_narrower_than_the_resolution_keeps_its_part() {
        let x = [0.0, 0.25, 0.4375, 1.0, 0.75, 0.0].map(|x| x * 1e-6);
        let points = x.iter().flat_map(|&x| [[x, 0.0, 0.0], [x, 1.0, 0.0]]);
        let u = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.4375, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let n = NurbsSurface::new(u, v, Net::new(6, 2, points.collect()).unwrap(), None).unwrap();
        let s = Surface::Nurbs(Arc::new(n.clone()));
        let same = |a: f64, b: f64| {
            let way = (Point2::new(a, 0.5), Point2::new(b, 0.5));
            let mut budget = Budget::unlimited();
            let parts = Parts::with_poles(&s, &n);
            parts
                .same_part(way, 5e-6, &mut budget, &Stop::new())
                .unwrap()
                .is_some()
        };
        assert!(same(0.3, 0.45) && same(0.6, 0.8));
        assert!(!same(0.45, 0.6) && !same(0.8, 0.3));
    }

    /// Across the cut of a closed net the foot and its distance stay the pair read together, and
    /// both copies of the cut are one part.
    #[test]
    fn a_walk_over_the_cut_keeps_its_distance() {
        let q = std::f64::consts::FRAC_1_SQRT_2;
        let ring = [
            [1.0, 0.0],
            [q, q],
            [0.0, 1.0],
            [-q, q],
            [-1.0, 0.0],
            [-q, -q],
            [0.0, -1.0],
            [q, -q],
            [1.0, 0.0],
        ];
        let points = ring
            .iter()
            .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], 1.0]]);
        let inner = (1..8).map(|k| f64::from(k) / 8.0);
        let u = [0.0, 0.0]
            .into_iter()
            .chain(inner)
            .chain([1.0, 1.0])
            .collect();
        let u = KnotVector::new(1, u).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let open =
            NurbsSurface::new(u, v, Net::new(9, 2, points.collect()).unwrap(), None).unwrap();
        let round = Surface::Nurbs(Arc::new(open.clone().with_periods()));
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        for (from, to) in [(0.02, 0.97), (0.98, 0.03), (0.0, 0.97), (1.0, 0.03)] {
            let p = round.point(Point2::new(to, 0.5));
            let start = Point2::new(from, 0.5);
            let (at, off) = part_foot(&round, p, start, &mut budget, &stop)
                .unwrap()
                .unwrap();
            assert!((at.x - to).abs() < 1e-9, "{from}: {at:?}");
            assert_eq!(off, round.point(at).distance(p));
            for s in [&round, &Surface::Nurbs(Arc::new(open.clone()))] {
                let way = (start, Point2::new(to, 0.5));
                let parts = Parts::with_poles(s, &open);
                assert!(
                    parts
                        .same_part(way, 1e-5, &mut budget, &stop)
                        .unwrap()
                        .is_some()
                );
            }
        }
        // a point off the ring beside the cut: whichever copy is given, its own distance
        for p in [Point3::new(1.1, 0.0, 0.5), Point3::new(0.9, 1e-3, 0.5)] {
            for from in [0.0, 1.0] {
                let start = Point2::new(from, 0.5);
                if let Some((at, off)) = part_foot(&round, p, start, &mut budget, &stop).unwrap() {
                    assert_eq!(off, round.point(at).distance(p));
                }
            }
        }
    }
}
