// Written for solidcorex. Apache-2.0.
//! Whether a pcurve is a line of its net, over the whole of its run (row PF9549).

use scx_curve::{AngleAxis, Curve2};
use scx_num::eft::{two_prod, two_sum};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_nurbs::deviation::distance;
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

/// The least a weight, a homogeneous coordinate and a weight's share of the largest weight may be
/// for a rational point to be read to a relative rounding ([`reads`]).
///
/// The evaluators sum products of shares (at most 1) and homogeneous numbers, then divide by the
/// summed weight, at least the least weight. Each product, and each share before it, may also lose
/// up to half the smallest subnormal number, `EPSILON * MIN_POSITIVE / 2`, whatever its own size.
/// Over a divisor of at least this much that is at most `EPSILON^2 / 2` of the point: nothing
/// beside the `EPSILON` a degree that the relative rounding counts.
const LEAST_READ: f64 = f64::MIN_POSITIVE / f64::EPSILON;

/// The most a weight, a coordinate, a homogeneous coordinate and the length of the knots may be for a
/// point to be read at all ([`reads`]).
///
/// The shares are not negative and sum to 1 but for their rounding, a few `EPSILON` a degree, so
/// every sum on the way is at most the largest number in it and that much more; and a share is a
/// quotient by the sum of two knot differences, together no longer than the knots but for a
/// rounding. Half the range holds both. A sum past the range is infinite, and a finite number over
/// it is 0: a finite point, anywhere off the curve. The last quotient, of the two sums, is a mean of the
/// points' own coordinates, so those are held to the same: under small weights the homogeneous ones
/// fit where a point near the end of the range does not.
const MOST_READ: f64 = f64::MAX / 2.0;

/// A line of a net that a pcurve runs on ([`on`]).
pub(super) struct Held {
    /// The axis whose parameter the line holds.
    axis: ParamAxis,
    pub(super) line: NurbsCurve<3>,
    /// How far the pcurve's points may stand from the line's, at most.
    off: f64,
}

impl Held {
    /// Whether the pcurve of `other`, on the same net, is within `tol` of this line too: what it
    /// may stand off its own line, and that line off this one at every parameter, every rounding
    /// counted ([`distance`]).
    pub(super) fn holds(&self, other: &Self, tol: f64) -> bool {
        self.axis == other.axis
            && distance(&self.line, &other.line)
                .is_ok_and(|d| (Ivl::from(d) + Ivl::from(other.off)).hi <= tol)
    }
}

/// The line of `n` that the pcurve `c` runs on over `run`:
/// one coordinate held to within `tol` in space over the whole of it. A line's two ends hold all
/// of it between them, as do the ends of a line in angle and height for its height; a net curve's
/// control points do (its weights are positive). The net's speed across, bounded over the strip
/// they take, is what a parameter is worth.
///
/// The pcurve is read from the numbers it is stored as, each an enclosure before anything is made of
/// it: beside a line's origin or rate a small parameter is lost in the rounding of their sum, and
/// where the net is fast it is not small in space. Read on `n`'s own parameters, where the pcurve
/// may stand whole periods off them, the strip is moved as an enclosure too: a seam of no width stands on the cut
/// or a rounding to either side of it, and the net reads the two sides on two rows. Where the
/// strip reaches the cut, the piece on each side of it and the step between the two rows count
/// together, and the line is the row at the domain's start.
///
/// **As far as the net goes.** The line ends where the net does. A pcurve that runs on past its own
/// knots is not taken ([`places`]), nor one whose running coordinate is past an end of the net in a
/// direction that does not repeat. Where only the rounding leaves that open, the end itself counts:
/// what the net, gone on, may move in so much of the running coordinate is added, and the point is
/// measured to the line's end.
///
/// `None` where any of it is not known.
pub(super) fn on(n: &NurbsSurface<3>, c: &Curve2, run: &Extent1d, tol: f64) -> Option<Held> {
    let places = places(c, run)?;
    let range = |k: usize| {
        (places.iter())
            .filter_map(|(_, held)| held.get(k).copied())
            .reduce(Ivl::hull)
    };
    let (u, v) = (range(0)?, range(1)?);
    let whole = n.domain();
    let (axis, held, own) = if u.hi - u.lo <= v.hi - v.lo {
        (ParamAxis::U, u, whole.x_interval())
    } else {
        (ParamAxis::V, v, whole.y_interval())
    };
    let (runs, free, all) = match axis {
        ParamAxis::U => (ParamAxis::V, 1, whole.y_interval()),
        ParamAxis::V => (ParamAxis::U, 0, whole.x_interval()),
    };
    // the running coordinate: how far it may be past an end of the net, and the net that far on
    let (past, all) = if n.period(runs).is_some() {
        (Ivl::from(0.0), all)
    } else {
        let mut places = places.iter().filter_map(|(_, held)| held.get(free));
        if places.any(|x| x.lo > all.max() || x.hi < all.min()) {
            return None;
        }
        let run = if free == 0 { u } else { v };
        let on = Extent1d::new(all.min().min(run.lo), all.max().max(run.hi))?;
        let below = Ivl::from(all.min()) - Ivl::from(on.min());
        let above = Ivl::from(on.max()) - Ivl::from(all.max());
        (Ivl::from(below.hi.max(above.hi)), on)
    };
    // only the height of a line in angle and height is held by its ends
    if let Curve2::AngleLine(l) = c
        && (l.axis() == AngleAxis::U) == (axis == ParamAxis::U)
    {
        return None;
    }
    // the farthest a parameter from `from` to `to` moves a point, and the end of the run past the net
    let across = |from: f64, to: f64| -> Option<Ivl> {
        let strip = Extent1d::new(from, to)?;
        let over = match axis {
            ParamAxis::U => Extent2d::from_intervals(strip, all),
            ParamAxis::V => Extent2d::from_intervals(all, strip),
        };
        let ([su, sv], _) = scx_surface::no_width::partial_bounds_continued(n, &over)?;
        let (speed, along) = match axis {
            ParamAxis::U => (su, sv),
            ParamAxis::V => (sv, su),
        };
        let width = Ivl::from(to) - Ivl::from(from);
        Some(Ivl::from(speed) * width + Ivl::from(along) * past)
    };
    let (start, end) = (own.min(), own.max());
    let period = n.period(axis);
    // what bringing a parameter home rounds by where the net is read
    let size = [held.lo, held.hi, start, end, period.unwrap_or(0.0)];
    let slack = 4.0 * f64::EPSILON * size.into_iter().fold(0.0, |m, x| x.abs().max(m));
    let held = held + Ivl::new(-slack, slack);
    let held = match period {
        Some(p) => held - Ivl::from(((held.mid() - start) / p).floor()) * Ivl::from(p),
        None => held,
    };
    // past each end of a net that repeats: the piece before the cut, and the one after it
    let cut = match period {
        Some(p) if held.lo <= start && held.hi < end => {
            Some(((held + Ivl::from(p)).lo.min(end), held.hi.max(start)))
        }
        Some(p) if held.lo > start && held.hi >= end => {
            Some((held.lo.min(end), (held - Ivl::from(p)).hi.max(start)))
        }
        // all the way round
        Some(_) if held.lo <= start => return None,
        _ => None,
    };
    if let Some((before, after)) = cut {
        // no strip, but a turn of the net or more
        if before <= after {
            return None;
        }
        let rows = [start, end].map(|t| n.iso(axis, t).ok());
        let [Some(first), Some(last)] = rows else {
            return None;
        };
        let step = Ivl::from(distance(&first, &last).ok()?);
        let off = step + across(before, end)? + across(start, after)?;
        return (off.hi <= tol).then_some(Held {
            axis,
            line: first,
            off: off.hi,
        });
    }
    // from the line that is taken, where the pcurve reads it, to the farthest the pcurve goes from it
    let seen = (places.iter())
        .map(|([u, v], _)| if axis == ParamAxis::U { *u } else { *v })
        .fold(f64::INFINITY, f64::min);
    let at = n.home(axis, seen, Approach::Above).0.clamp(start, end);
    let line = n.iso(axis, at).ok()?;
    let off = across(at.min(held.lo), at.max(held.hi))? + inserted(n, axis, &line)?;
    (off.hi <= tol).then_some(Held {
        axis,
        line,
        off: off.hi,
    })
}

/// Places of `c` that hold all of `run` between them, each as it is read and as an enclosure of
/// both that and what is stored:
/// - a line's ends, from its origin, rate and parameter ([`along`]);
/// - the ends of a line in angle and height: the height the same way, the angle's coordinate from
///   the angle, with which it rises (on part of a turn no more than 3 radians either way of its
///   middle);
/// - a net curve's control points from the homogeneous ones, whose quotients its own points are,
///   rounded, each by as much more as evaluating the curve may round. They hold the curve between
///   its first and last knot. `None` where `run` goes on past those, or where the numbers are so
///   small, or so large, that its evaluation loses more than a relative rounding ([`reads`]).
fn places(c: &Curve2, run: &Extent1d) -> Option<Vec<([f64; 2], [Ivl; 2])>> {
    let ends = [run.min(), run.max()];
    let read = |t: f64| {
        let p = c.point(t);
        [p.x, p.y]
    };
    Some(match c {
        Curve2::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            ends.map(|t| {
                let p = read(t);
                let held = [along(o.x, d.x, t, p[0]), along(o.y, d.y, t, p[1])];
                (p, held)
            })
            .to_vec()
        }
        Curve2::AngleLine(l) => {
            if !l.arcs().is_turn() && ends.iter().any(|&t| l.angle(t).abs() > 3.0) {
                return None;
            }
            ends.map(|t| {
                let (p, q) = (read(t), l.point_over(Ivl::from(t)));
                let held = match l.axis() {
                    AngleAxis::U => [
                        q.x.hull(Ivl::from(p[0])),
                        along(l.other(), l.rate(), t, p[1]),
                    ],
                    AngleAxis::V => [
                        along(l.other(), l.rate(), t, p[0]),
                        q.y.hull(Ivl::from(p[1])),
                    ],
                };
                (p, held)
            })
            .to_vec()
        }
        Curve2::Nurbs(c) => {
            let knots = c.domain();
            if run.min() < knots.min() || knots.max() < run.max() {
                return None;
            }
            if !reads(c) {
                return None;
            }
            let largest = largest(c.points());
            // a mean of the points, its shares each off by a few units for each degree
            let read = 16.0 * f64::EPSILON * (c.degree() + 1) as f64 * largest;
            let read = Ivl::new(-read, read);
            match (c.weighted_points(), c.weights()) {
                (Some(weighted), Some(weights)) => (c.points().iter().zip(weighted).zip(weights))
                    .map(|((p, h), w)| {
                        let held = h.map(|x| Ivl::from(x).div_ulp(Ivl::from(*w)) + read);
                        (*p, held)
                    })
                    .collect(),
                _ => (c.points().iter())
                    .map(|p| (*p, p.map(|x| Ivl::from(x) + read)))
                    .collect(),
            }
        }
        _ => return None,
    })
}

/// Whether a curve is read to a rounding relative to its largest coordinate: nothing its
/// evaluation loses below the floating range counts beside that ([`LEAST_READ`]), and no sum in it
/// passes the range, nor the quotient it ends with ([`MOST_READ`]).
fn reads(c: &NurbsCurve<2>) -> bool {
    let weights = c.weights().unwrap_or(&[1.0]);
    let least = weights.iter().copied().fold(f64::INFINITY, f64::min);
    let most = weights.iter().copied().fold(0.0, f64::max);
    let stored = largest(c.weighted_points().unwrap_or_else(|| c.points()));
    let own = largest(c.points());
    let knots = c.knots();
    let long = (knots.last().zip(knots.first())).map_or(f64::INFINITY, |(b, a)| b - a);
    [least, least * own, least / most]
        .iter()
        .all(|&x| x >= LEAST_READ)
        && [most, stored, own, long].iter().all(|&x| x <= MOST_READ)
}

/// The largest coordinate, without its sign.
fn largest<const D: usize>(points: &[[f64; D]]) -> f64 {
    (points.iter().flatten()).fold(0.0, |m, x| x.abs().max(m))
}

/// `at + rate t`, with what rounding its product and its sum leaves out put back, and `read`, the
/// value an evaluation gave for it.
fn along(at: f64, rate: f64, t: f64, read: f64) -> Ivl {
    let (way, left) = two_prod(rate, t);
    let (sum, more) = two_sum(at, way);
    (Ivl::from(sum) + (Ivl::from(more) + Ivl::from(left))).hull(Ivl::from(read))
}

/// How far `line`, a line of `n` across `axis`, may stand off the net for the rounding of the knots
/// inserted for it. Each homogeneous coordinate goes through at most the degree's number of
/// combinations with shares that sum to 1, each of which rounds by less than 12 units of the
/// largest coordinate in the net (its second share is 1 less the first, so by that much however
/// small it is). A point is the quotient, and the weights' part of it goes with how far out the
/// net lies.
fn inserted(n: &NurbsSurface<3>, axis: ParamAxis, line: &NurbsCurve<3>) -> Option<Ivl> {
    let points = n.points().points();
    let share = Ivl::from(12.0 * f64::EPSILON) * Ivl::from(n.degree(axis) as f64);
    // what a product may lose below the floating range
    let lost = |most: f64| share * Ivl::from(most) + Ivl::from(f64::MIN_POSITIVE);
    let root = Ivl::from(3.0).sqrt();
    let (Some(weights), Some(own)) = (n.weights(), line.weights()) else {
        return Some(root * lost(largest(points)));
    };
    let least = own.iter().copied().fold(f64::INFINITY, f64::min);
    let most = weights.points().iter().copied().fold(0.0, f64::max);
    let weighted = lost(largest(n.weighted_points()?.points()));
    let moved = root * (weighted + Ivl::from(largest(points)) * lost(most));
    let off = moved / Ivl::from(least);
    off.is_finite().then_some(off)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    use scx_curve::arcs::Arcs;
    use scx_curve::{AngleLine2, Line2};
    use scx_num::frame::Sense;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::Point3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;

    /// The flat `(size u, v, 0)` over the unit square.
    fn flat(size: f64) -> NurbsSurface<3> {
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [size, 0.0, 0.0],
            [size, 1.0, 0.0],
        ];
        NurbsSurface::new(line(), line(), Net::new(2, 2, points).unwrap(), None).unwrap()
    }

    /// Whether a pcurve standing `off` its line `b` is within `tol` of the line `a`.
    fn within(a: &NurbsCurve<3>, b: &NurbsCurve<3>, off: f64, tol: f64) -> bool {
        let held = |line: &NurbsCurve<3>, off| Held {
            axis: ParamAxis::U,
            line: line.clone(),
            off,
        };
        held(a, 0.0).holds(&held(b, off), tol)
    }

    fn are_one(a: &NurbsCurve<3>, b: &NurbsCurve<3>, tol: f64) -> bool {
        within(a, b, 0.0, tol)
    }

    /// The cubic with the given `u` and `v = t`.
    fn cubic(u: [f64; 4]) -> Curve2 {
        let v = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
        let points = u.into_iter().zip(v).map(|(u, v)| [u, v]).collect();
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    fn at(n: &NurbsSurface<3>, c: &Curve2) -> Option<f64> {
        let held = on(n, c, &Extent1d::new(0.0, 1.0).unwrap(), 1.0e-5)?;
        Some(held.line.point(0.5, Approach::Above).unwrap()[0])
    }

    /// Its ends and its middle are at 0.5 and it is at 0.640625 a quarter of the way.
    #[test]
    fn a_curve_on_a_line_at_its_ends_and_middle_only_is_not_that_line() {
        let c = cubic([0.5, 1.0, 0.0, 0.5]);
        for (t, u) in [(0.0, 0.5), (0.25, 0.640625), (0.5, 0.5), (1.0, 0.5)] {
            assert!((c.point(t).x - u).abs() < 1.0e-15);
        }
        assert_eq!(at(&flat(1.0), &c), None);
        assert_eq!(at(&flat(1.0), &cubic([0.5; 4])), Some(0.5));
    }

    /// The same parameters, a millionth apart, are 1e-6 on a face of 1 and 1e-2 on one of 10 000.
    #[test]
    fn how_far_a_curve_may_stand_off_a_line_is_a_length() {
        let c = cubic([0.5, 0.5 + 1.0e-6, 0.5, 0.5]);
        assert_eq!(at(&flat(1.0), &c), Some(0.5));
        assert_eq!(at(&flat(1.0e4), &c), None);
        let slanted = Line2::new(Point2::new(0.5, 0.0), Vec2::new(1.0e-6, 1.0)).unwrap();
        assert!(at(&flat(1.0), &Curve2::Line(slanted)).is_some());
        assert_eq!(at(&flat(1.0e4), &Curve2::Line(slanted)), None);
    }
    /// A meridian's pcurve: its angle runs, its place round the axis stands.
    #[test]
    fn a_line_in_angle_and_height_is_held_by_its_height() {
        let along = |rate| {
            let line = AngleLine2::new(
                Arcs::turn(4.0),
                AngleAxis::V,
                0.0,
                Sense::Forward,
                0.5,
                rate,
            );
            at(&flat(1.0), &Curve2::AngleLine(line.unwrap()))
        };
        assert_eq!(along(0.0), Some(0.5));
        assert_eq!(along(1.0e-3), None);
    }

    /// Two arcs that differ by rounding in their weights are one; a weight a thousandth off is not.
    #[test]
    fn lines_are_one_by_how_far_their_points_part() {
        let arc = |w: f64| {
            let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let points = vec![[5.0, 0.0, 0.0], [5.0, 5.0, 0.0], [0.0, 5.0, 0.0]];
            NurbsCurve::new(knots, points, Some(vec![1.0, w, 1.0])).unwrap()
        };
        let w = core::f64::consts::FRAC_1_SQRT_2;
        assert!(are_one(
            &arc(w),
            &arc(w * (1.0 + 4.0 * f64::EPSILON)),
            1.0e-5
        ));
        let off = arc(w * 1.001);
        let [p, q] = [&arc(w), &off].map(|c| Point3::from(c.point(0.5, Approach::Above).unwrap()));
        assert!(p.distance(q) > 1.0e-4);
        assert!(!are_one(&arc(w), &off, 1.0e-4));
    }

    /// A net round in `u`, of degree one with the knots `[0, 0, k, 0.5, 0.75, 1, 1]`, whose last
    /// row stands `step` along x off its first, and quadratic in `v`, 1e5 up.
    fn round_with_a_step(k: f64, step: f64) -> NurbsSurface<3> {
        let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (step, 0.0)];
        let points = (corners.into_iter())
            .flat_map(|(x, y)| {
                [
                    [x, y, 1.0e5],
                    [x + 0.125, y, 1.0e5 + 0.5],
                    [x, y, 1.0e5 + 1.0],
                ]
            })
            .collect();
        let u = KnotVector::new(1, vec![0.0, 0.0, k, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let net = Net::new(5, 3, points).unwrap();
        let n = NurbsSurface::new(u, v, net, None).unwrap();
        let n = n.with_period(ParamAxis::U).unwrap();
        assert!(n.period(ParamAxis::U).is_some());
        n
    }

    /// The straight pcurve from `(from, 0)` to `(to, 1)`.
    fn straight(from: f64, to: f64) -> Curve2 {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![[from, 0.0], [to, 1.0]];
        Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
    }

    /// A pcurve from a rounding before the cut to less than one after it: the width rounds away
    /// against the period, and the net may still go far in it, or step across the cut.
    #[test]
    fn a_run_over_the_cut_counts_both_its_sides_and_the_step() {
        let (from, to) = (-f64::EPSILON, f64::EPSILON / 8.0);
        for turn in [0.0, 1.0] {
            let c = straight(from + turn, to + turn);
            // 1e12 a unit after the cut: 2.8e-5 at the pcurve's end
            assert_eq!(at(&round_with_a_step(1.0e-12, 0.0), &c), None);
            assert_eq!(at(&round_with_a_step(0.25, 5.0e-5), &c), None);
            let whole = at(&round_with_a_step(0.25, 0.0), &c);
            assert_eq!(whole, Some(0.0625));
        }
    }

    /// The end of the domain itself reads the row at its start.
    #[test]
    fn a_run_that_ends_on_the_cut_counts_the_step() {
        for c in [
            straight(0.9999999, 1.0),
            straight(1.0, 0.9999999),
            straight(1.0, 1.0),
        ] {
            assert_eq!(at(&round_with_a_step(0.25, 5.0e-5), &c), None);
            assert_eq!(at(&round_with_a_step(0.25, 0.0), &c), Some(0.0625));
        }
        // short of the cut there is no step
        let c = straight(0.9999998, 0.9999999);
        assert!(at(&round_with_a_step(0.25, 5.0e-5), &c).is_some());
    }

    /// As many points on other knots are another curve.
    #[test]
    fn lines_on_other_knots_are_not_one() {
        let on = |k: f64| {
            let knots = KnotVector::new(1, vec![0.0, 0.0, k, 1.0, 1.0]).unwrap();
            let points = vec![[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]];
            NurbsCurve::new(knots, points, None).unwrap()
        };
        assert!(are_one(&on(0.5), &on(0.5), 1.0e-12));
        assert!(!are_one(&on(0.5), &on(0.25), 1.0e-5));
    }

    /// A line stored from far off, at a parameter near 1e6: its `u` at the end is 5.55e-12, which
    /// the sum of its origin and its way there rounds to 0. Just past the cut a net as fast as 1e7
    /// is 5.55e-5 on by then.
    #[test]
    fn a_line_from_far_off_is_held_by_the_numbers_it_is_stored_as() {
        let run = Extent1d::new(1.0e6 - 1.0 / 524_288.0, 1.0e6).unwrap();
        let slope = Vec2::new(0.1, 524_288.0);
        let line = Line2::new(Point2::new(-1.0e5, -524_287_999_999.0), slope).unwrap();
        let height = AngleLine2::new(
            Arcs::turn(4.0),
            AngleAxis::V,
            1.0 - 1.0e6,
            Sense::Forward,
            -1.0e5,
            0.1,
        );
        for c in [Curve2::Line(line), Curve2::AngleLine(height.unwrap())] {
            let taken = |k: f64| on(&round_with_a_step(k, 0.0), &c, &run, 1.0e-5).is_some();
            assert!(!taken(1.0e-7), "{c:?}");
            assert!(taken(0.25), "{c:?}");
        }
    }

    /// The control points of a rational pcurve are quotients: the enclosure holds the stored one.
    #[test]
    fn a_rational_pcurve_is_held_by_its_homogeneous_points() {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let c = NurbsCurve::from_homogeneous(knots, vec![[1.0, 0.0], [1.0, 3.0]], vec![3.0; 2]);
        let all = places(
            &Curve2::Nurbs(Arc::new(c.unwrap())),
            &Extent1d::new(0.0, 1.0).unwrap(),
        );
        for (p, [u, _]) in all.unwrap() {
            assert_eq!(p[0], 1.0 / 3.0);
            assert!(u.lo < p[0] && p[0] < u.hi);
        }
    }

    /// Weights 1 to 1.1 beside equal ones: 0.5238 against 0.5 halfway, whichever is asked first and
    /// however small one curve's weights are beside the other's. A common factor is no difference.
    #[test]
    fn weights_far_apart_in_size_are_compared_by_their_shares() {
        let line = |w: [f64; 2]| {
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = vec![[0.0; 3], [1.0, 0.0, 0.0]];
            NurbsCurve::new(knots, points, Some(w.to_vec())).unwrap()
        };
        let (small, large) = (line([1.0e-300, 1.1e-300]), line([1.0e23, 1.0e23]));
        let halfway = |c: &NurbsCurve<3>| c.point(0.5, Approach::Above).unwrap()[0];
        assert!(halfway(&small) - halfway(&large) > 0.0238);
        assert!(!are_one(&small, &large, 1.0e-5));
        assert!(!are_one(&large, &small, 1.0e-5));
        let even = line([1.0e-300, 1.0e-300]);
        assert!(are_one(&even, &large, 1.0e-5));
        assert!(are_one(&large, &even, 1.0e-5));
    }

    /// Beside a weight of 1e15 the second share of an inserted row, 1 less the first, is a rounding
    /// and moves the row by a part of the net. With even weights it moves it by a rounding.
    #[test]
    fn a_row_between_knots_counts_what_its_insertion_rounds() {
        let net = |w: f64| {
            let u = KnotVector::new(1, vec![0.0, 0.0, 3.0, 3.0]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let points = vec![[0.0; 3], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]];
            let weights = Net::new(2, 2, vec![w, w, 1.0, 1.0]).unwrap();
            NurbsSurface::new(u, v, Net::new(2, 2, points).unwrap(), Some(weights)).unwrap()
        };
        let at = 3.0 - 8.0 * f64::EPSILON;
        // the exact shares are at / 3 and (3 - at) / 3
        let exact = |w: f64| at / (at + w * (3.0 - at));
        let read = |w: f64| {
            let n = net(w);
            let line = n.iso(ParamAxis::U, at).unwrap();
            let off = (line.points()[0][0] - exact(w)).abs();
            (off, inserted(&n, ParamAxis::U, &line).unwrap().hi)
        };
        let (off, bound) = read(1.0e15);
        assert!(1.0e-3 < off && off <= bound, "{off} {bound}");
        let (off, bound) = read(1.0);
        assert!(off <= bound && bound < 1.0e-13, "{off} {bound}");
    }

    /// A net of degree one both ways, round in the first direction with the knots of
    /// [`round_with_a_step`] at 0.25, whose first and last rows part by 8e-6 at the end of the
    /// second alone, on a last piece 1e-6 long (at its start where `flipped`). The two directions
    /// change places where `swapped`.
    fn parting_at_an_end(flipped: bool, swapped: bool) -> NurbsSurface<3> {
        let corners = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)];
        let mut rows: Vec<[[f64; 3]; 3]> = (corners.into_iter().zip([0.0, 0.0, 0.0, 0.0, 8.0e-6]))
            .map(|((x, y), d)| {
                [
                    [x + 0.125, y, 1.0e5],
                    [x, y, 1.0e5 + 0.999_999],
                    [x + d, y, 1.0e5 + 1.0],
                ]
            })
            .collect();
        let near = if flipped { 0.000_001 } else { 0.999_999 };
        if flipped {
            for r in &mut rows {
                r.reverse();
            }
        }
        let round = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap();
        let along = KnotVector::new(1, vec![0.0, 0.0, near, 1.0, 1.0]).unwrap();
        let (axis, n) = if swapped {
            let points = (0..3)
                .flat_map(|j| rows.iter().map(move |r| r[j]))
                .collect();
            let net = Net::new(3, 5, points).unwrap();
            (ParamAxis::V, NurbsSurface::new(along, round, net, None))
        } else {
            let net = Net::new(5, 3, rows.concat()).unwrap();
            (ParamAxis::U, NurbsSurface::new(round, along, net, None))
        };
        n.unwrap().with_period(axis).unwrap()
    }

    /// Whether the line is taken over `run`, at 1e-5.
    fn taken(n: &NurbsSurface<3>, c: &Curve2, run: [f64; 2]) -> bool {
        on(n, c, &Extent1d::new(run[0], run[1]).unwrap(), 1.0e-5).is_some()
    }

    /// A pcurve goes on past its last knot as its last piece does, here off the line at twice the
    /// parameter: its control points say nothing of it there.
    #[test]
    fn a_pcurve_run_on_past_its_knots_is_not_held_by_its_points() {
        let n = round_with_a_step(0.25, 0.0);
        for flipped in [false, true] {
            let (knots, points, on, past) = if flipped {
                let points = vec![[2.0e-6, 0.000_001], [0.0, 0.000_002], [0.0, 1.0]];
                (
                    vec![0.0, 0.0, 0.000_001, 1.0, 1.0],
                    points,
                    [0.0, 1.0],
                    [-5.0e-7, 1.0],
                )
            } else {
                let points = vec![[0.0, 0.0], [0.0, 0.999_998], [2.0e-6, 0.999_999]];
                (
                    vec![0.0, 0.0, 0.999_999, 1.0, 1.0],
                    points,
                    [0.0, 1.0],
                    [0.0, 1.000_000_5],
                )
            };
            for weights in [None, Some(vec![3.0; 3])] {
                let knots = KnotVector::new(1, knots.clone()).unwrap();
                let c = NurbsCurve::new(knots, points.clone(), weights).unwrap();
                let c = Curve2::Nurbs(Arc::new(c));
                assert!(taken(&n, &c, on), "{c:?}");
                assert!(!taken(&n, &c, past), "{c:?}");
            }
        }
    }

    /// Past the net's end the two rows part farther than they do on it, and the line has no more
    /// of itself to give. On it they are 8e-6 apart.
    #[test]
    fn a_run_past_the_end_of_the_net_takes_no_line() {
        for (flipped, swapped) in [(false, false), (true, false), (false, true), (true, true)] {
            let n = parting_at_an_end(flipped, swapped);
            let past = if flipped {
                [-5.0e-7, 1.0]
            } else {
                [0.0, 1.000_000_5]
            };
            for start in [1.0, 1.0 + 1.0e-10] {
                let (o, d) = (Point2::new(start, 0.0), Vec2::new(-2.0e-10, 1.0));
                let line = if swapped {
                    Line2::new(Point2::new(o.y, o.x), Vec2::new(d.y, d.x))
                } else {
                    Line2::new(o, d)
                };
                let c = Curve2::Line(line.unwrap());
                assert!(taken(&n, &c, [0.0, 1.0]), "{flipped} {swapped} {start}");
                assert!(!taken(&n, &c, past), "{flipped} {swapped} {start}");
            }
        }
    }

    /// A run that ends on the net's end is known to be there only to a rounding: that much counts,
    /// and the line is taken.
    #[test]
    fn a_run_to_the_end_of_the_net_itself_takes_its_line() {
        let quarter = core::f64::consts::FRAC_PI_2;
        let meridian =
            AngleLine2::new(Arcs::turn(4.0), AngleAxis::V, 0.0, Sense::Forward, 0.5, 0.0).unwrap();
        let c = Curve2::AngleLine(meridian);
        // the angle's coordinate is 1, the net's end, at a quarter turn
        assert!((c.point(quarter).y - 1.0).abs() < 1.0e-15);
        assert!(taken(&flat(1.0), &c, [0.0, quarter]));
        assert!(!taken(&flat(1.0), &c, [0.0, quarter + 1.0e-6]));
        // from 0.1 a tenth at a time: 1 only to a rounding
        let line = Line2::new(Point2::new(0.5, 0.1), Vec2::new(0.0, 0.1)).unwrap();
        assert!(taken(&flat(1.0), &Curve2::Line(line), [0.0, 9.0]));
    }

    /// The other side of a seam is held to the line that is taken, not to its own: 6e-6 off its
    /// own, and that 6e-6 off this one, may be 1.2e-5.
    #[test]
    fn the_other_side_counts_from_the_line_that_is_taken() {
        let line = |x: f64| {
            let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            NurbsCurve::new(knots, vec![[x, 0.0, 0.0], [x, 1.0, 0.0]], None).unwrap()
        };
        let (a, b) = (line(0.0), line(6.0e-6));
        assert!(within(&a, &b, 0.0, 1.0e-5));
        assert!(within(&a, &b, 3.0e-6, 1.0e-5));
        assert!(!within(&a, &b, 6.0e-6, 1.0e-5));
        // and what a pcurve stands off is what `on` found: 5e-6 of a flat 1 wide
        let slanted = Line2::new(Point2::new(0.5, 0.0), Vec2::new(5.0e-6, 1.0)).unwrap();
        let run = Extent1d::new(0.0, 1.0).unwrap();
        let held = on(&flat(1.0), &Curve2::Line(slanted), &run, 1.0e-5).unwrap();
        assert!((held.off - 5.0e-6).abs() < 1.0e-12);
    }

    /// `(0.5, 0)` to `(0.5, 1)` with one weight, or its two coordinates exchanged.
    fn weighted(w: f64, swapped: bool) -> Curve2 {
        let points = [[0.5, 0.0], [0.5, 1.0]].map(|[u, v]| if swapped { [v, u] } else { [u, v] });
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let c = NurbsCurve::new(knots, points.to_vec(), Some(vec![w; 2])).unwrap();
        Curve2::Nurbs(Arc::new(c))
    }

    /// Half of an odd number of the smallest subnormal rounds to an even one: such a pcurve is
    /// read 2.5e-5 off the line that its control points are on, to either side of it.
    #[test]
    fn a_pcurve_whose_weights_are_lost_in_its_reading_takes_no_line() {
        for swapped in [false, true] {
            for (weight, off) in [
                (40_002.0, 0.0),
                (f64::from_bits(40_002), -2.499_875e-5),
                (f64::from_bits(40_006), 2.499_625e-5),
            ] {
                let c = weighted(weight, swapped);
                let p = c.point(0.5);
                let read = if swapped { p.y } else { p.x };
                assert!((read - 0.5 - off).abs() < 1.0e-10, "{read}");
                assert_eq!(taken(&flat(1.0), &c, [0.0, 1.0]), off == 0.0, "{weight}");
            }
        }
    }

    /// Whether the curve of the lowest degree on these points, over `[from, to]`, is read.
    fn is_read(points: &[[f64; 2]], weights: Option<&[f64]>, [from, to]: [f64; 2]) -> bool {
        let p = points.len() - 1;
        let knots = [vec![from; p + 1], vec![to; p + 1]].concat();
        let knots = KnotVector::new(p, knots).unwrap();
        let weights = weights.map(<[f64]>::to_vec);
        reads(&NurbsCurve::new(knots, points.to_vec(), weights).unwrap())
    }

    /// The least weight, the numbers it multiplies and its share of the largest weight each count.
    #[test]
    fn numbers_read_to_a_rounding_are_far_above_the_least() {
        let (points, least) = ([[1.0, 0.0], [1.0, 1.0]], LEAST_READ);
        let read =
            |points: &[[f64; 2]], weights: [f64; 2]| is_read(points, Some(&weights), [0.0, 1.0]);
        assert!(read(&points, [least; 2]));
        assert!(!read(&points, [least / 2.0; 2]));
        assert!(!read(&[[0.25, 0.0], [0.5, 0.0]], [least; 2]));
        assert!(read(&points, [1.0, 1.0 / least]));
        assert!(!read(&points, [1.0, 4.0 / least]));
    }

    /// The weights, the numbers stored for the points, with weights and without, and the length of
    /// the knots each count.
    #[test]
    fn numbers_read_at_all_leave_room_for_their_sum() {
        let (points, unit) = ([[1.0, 0.0], [1.0, 1.0]], [0.0, 1.0]);
        for (most, good) in [(MOST_READ, true), (MOST_READ * 1.5, false)] {
            assert_eq!(is_read(&points, Some(&[most; 2]), unit), good);
            let far = [[most, 0.0], [most, 1.0]];
            assert_eq!(is_read(&far, None, unit), good);
            assert_eq!(is_read(&far, Some(&[1.0; 2]), unit), good);
            assert_eq!(is_read(&points, None, [0.0, most]), good);
        }
        assert!(!is_read(&points, None, [-f64::MAX, f64::MAX]));
    }

    /// The line u = 0.5 of degree two with one weight, or its coordinates exchanged: near the end
    /// of the range the weights' sum is infinite, and the curve is read as (0, 0), half off its line.
    #[test]
    fn a_pcurve_whose_weights_sum_past_the_range_takes_no_line() {
        for swapped in [false, true] {
            for (weight, good) in [(1.0, true), (f64::MAX / 4.0, true), (f64::MAX, false)] {
                let points = [[0.5, 0.0], [0.5, 0.5], [0.5, 1.0]]
                    .map(|[u, v]| if swapped { [v, u] } else { [u, v] });
                let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
                let c = NurbsCurve::new(knots, points.to_vec(), Some(vec![weight; 3])).unwrap();
                let c = Curve2::Nurbs(Arc::new(c));
                let p = c.point(0.003);
                let read = if swapped { p.y } else { p.x };
                assert!(
                    (read - if good { 0.5 } else { 0.0 }).abs() < 1.0e-15,
                    "{read}"
                );
                assert_eq!(taken(&flat(1.0), &c, [0.0, 1.0]), good, "{weight}");
            }
        }
    }

    /// Weights of a quarter leave the numbers stored for a point at the end of the range within half of
    /// it, and every sum with them. The last quotient, by the weights' sum, passes the range (PF10389).
    #[test]
    fn a_point_whose_last_quotient_passes_the_range_is_not_read() {
        let unit = [0.0, 1.0];
        for (far, good) in [(MOST_READ, true), (f64::MAX, false)] {
            let points = [[far, 0.0], [far, 0.5], [far, 1.0]];
            assert_eq!(is_read(&points, Some(&[0.25; 3]), unit), good, "{far}");
        }
        let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let points = vec![[f64::MAX, 0.0], [f64::MAX, 0.5], [f64::MAX, 1.0]];
        let c = NurbsCurve::new(knots, points, Some(vec![0.25; 3])).unwrap();
        let c = Curve2::Nurbs(Arc::new(c));
        assert!(!c.point(0.003).x.is_finite());
        assert!(!taken(&flat(1.0), &c, unit));
    }

    /// Knots as long as the range: every share is 0, and so is the point.
    #[test]
    fn a_pcurve_whose_knots_are_longer_than_the_range_takes_no_line() {
        for (end, good) in [(f64::MAX / 4.0, true), (f64::MAX, false)] {
            let knots = KnotVector::new(1, vec![-end, -end, end, end]).unwrap();
            let c = NurbsCurve::new(knots, vec![[0.5, 0.0], [0.5, 1.0]], None).unwrap();
            let c = Curve2::Nurbs(Arc::new(c));
            assert!((c.point(0.0).x - if good { 0.5 } else { 0.0 }).abs() < 1.0e-15);
            assert_eq!(taken(&flat(1.0), &c, [-end, end]), good, "{end}");
        }
    }

    /// The rows of a net are not asked by [`reads`]: with weights as small no step between two is
    /// known, no period is proved, and what a row between knots or the strip may lose is too much.
    #[test]
    fn a_net_whose_weights_are_lost_in_its_reading_gives_no_line() {
        let corners = [(0.5, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.5, 0.0)];
        let points: Vec<[f64; 3]> = (corners.into_iter())
            .flat_map(|(x, y)| [[x, y, 0.0], [x, y, 1.0]])
            .collect();
        for (weight, good) in [(40_002.0, true), (f64::from_bits(40_002), false)] {
            let u = KnotVector::new(1, vec![0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let net = Net::new(5, 2, points.clone()).unwrap();
            let weights = Net::new(5, 2, vec![weight; 10]).unwrap();
            let n = NurbsSurface::new(u, v, net, Some(weights)).unwrap();
            let [first, last] = [0.0, 1.0].map(|u| n.iso(ParamAxis::U, u).unwrap());
            assert_eq!(distance(&first, &last).is_ok(), good);
            assert_eq!(n.clone().with_period(ParamAxis::U).is_ok(), good);
            for u in [0.0, 0.125, 1.0] {
                assert_eq!(taken(&n, &straight(u, u), [0.0, 1.0]), good, "{u}");
            }
        }
    }

    /// Nor with numbers as large as the range: the net's speeds are then out of all bounds. Read, it
    /// would be the origin.
    #[test]
    fn a_net_whose_sums_pass_the_range_gives_no_line() {
        for (weight, end, good) in [
            (1.0, 1.0, true),
            (f64::MAX, 1.0, false),
            (1.0, f64::MAX, false),
        ] {
            let points = [0.0, 1.0].map(|x| [0.0, 0.5, 1.0].map(|z| [x, 0.0, z]));
            let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(2, vec![-end, -end, -end, end, end, end]).unwrap();
            let net = Net::new(2, 3, points.concat()).unwrap();
            let weights = Net::new(2, 3, vec![weight; 6]).unwrap();
            let n = NurbsSurface::new(u, v, net, Some(weights)).unwrap();
            let line = Line2::new(Point2::new(0.0, 0.0), Vec2::new(0.0, 1.0)).unwrap();
            assert_eq!(taken(&n, &Curve2::Line(line), [-0.5, 0.5]), good);
        }
    }
}
