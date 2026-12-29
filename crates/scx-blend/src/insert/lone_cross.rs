// Written for solidcorex. Apache-2.0.
//! Whether a rail crosses a straight edge's line at the edge's end, on either side of it but for the
//! resolution, and the edge nowhere else ([`only_past`], reviews 1382A, 1383A and 1386H of row
//! `PF11549`). A search that samples the rail says neither: two crossings between two samples leave
//! no sign, and a root it closed on is a parameter beside the crossing, up to a step between two
//! doubles away, which on knots far from 0 or on a fast rail is longer than the resolution.

use scx_curve::{Curve, Line, enclosure_units};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use super::InsertError;
use super::ring::look;

/// The most pieces of a rail looked at: a rail not settled by then is not settled.
const PIECES: u32 = 512;

/// The halvings of the run about a known crossing.
const HALVINGS: u32 = 12;

/// The most knot spans one piece is read over: a hull walks each, with no poll between them. A
/// piece of more is halved unread.
const SPANS: usize = 64;

/// The frame of an edge, exact for the direction and the normal as they are stored.
struct Beside<'a> {
    rail: &'a Curve,
    from: Point3,
    /// Along the edge, across it on the support, and along the support's normal.
    axes: [Vec3<Ivl>; 3],
}

/// A rail's points or derivatives along the three axes of [`Beside`].
type Read = [Ivl; 3];

/// What is read of a rail over a piece.
struct Piece {
    /// Its derivative, as a vector and along the axes.
    velocity: Vec3<Ivl>,
    slope: Read,
    /// Its points from the edge's origin, along the axes.
    points: Read,
}

impl Beside<'_> {
    fn split(&self, v: Vec3<Ivl>) -> Read {
        self.axes.map(|a| v.dot(a))
    }

    /// The rail over `[a, b]`, `a < b`; `None`, unread, where that is more than [`SPANS`] knot spans.
    fn read(
        &self,
        [a, b]: [f64; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Piece>, InsertError> {
        look(stop)?;
        budget.charge(1)?;
        let spans = match self.rail {
            Curve::Nurbs(n) => {
                let span = |t: f64| n.knot_vector().span(t, Approach::Above);
                match (span(a), span(b)) {
                    (Ok(s), Ok(e)) => e.saturating_sub(s) + 1,
                    _ => return Ok(None),
                }
            }
            _ => 1,
        };
        if spans > SPANS {
            return Ok(None);
        }
        // the spans and the middle's point
        budget.charge(enclosure_units(self.rail) * (spans as u64 + 1))?;
        let jet = self.rail.enclose_jet_over(a, b);
        let [velocity] = jet.d;
        let slope = self.split(velocity);
        let whole = self.split(jet.point - self.from.map(Ivl::from));
        let m = 0.5 * (a + b);
        let half = Ivl::new(a, b) - Ivl::from(m);
        let mid = self.point(m);
        let mut points = whole;
        for ((p, m), d) in points.iter_mut().zip(mid).zip(slope) {
            *p = p.narrowed(m + d * half);
        }
        Ok(Some(Piece {
            velocity,
            slope,
            points,
        }))
    }

    /// The rail's point at `t`, enclosed.
    fn point(&self, t: f64) -> Read {
        self.split(self.rail.point_about(Ivl::from(t), self.from))
    }
}

/// Whether `rail` over `run` is proved to cross the line of `edge` at `cut`, a parameter beside that
/// crossing, by the end `end` of `interval`, and the edge nowhere else. `known` are the parameters
/// found beside such crossings, `cut` among them, `end` the edge's parameter at the foot of the
/// rail's point at `cut`, and `normal` the support's normal along the edge.
///
/// The edge is a line of its support, a plane, a cylinder or a cone, whose normal is one all along
/// it. The rail's signed offset across the edge is then zero, near the edge, just where the rail
/// meets the plane through the edge and that normal: its height over that plane is the rail's points
/// along one direction, so the rail's own enclosures bound it.
///
/// About each known crossing the height is proved to rise or fall all the way, so at most one is
/// there. It lies at `t - h / h'`, `h` the height at the known parameter `t` and `h'` any slope of
/// the stretch: an interval about `t`, kept as a difference from `t` since the doubles there may
/// lie farther apart. Over all of the interval of a crossing other than `cut` the rail must be past
/// the edge's ends. That of `cut` must lie inside the stretch, so that the crossing is there, and
/// over all of it the rail must be within `reach` of `end`, on either side, and within `reach` of its
/// point at `cut` as evaluated, which is where it is cut. An edge that was ended on the rail has its
/// end there but for a rounding, which no enclosure puts on one side. Each piece of the rest is
/// proved off the plane, or farther than `reach` from the edge along the normal, or past the edge's
/// ends, else halved.
///
/// `false` says only that it was not proved.
///
/// # Errors
///
/// [`InsertError::Exhausted`] and [`InsertError::Stopped`].
#[allow(clippy::too_many_arguments)]
pub(super) fn only_past(
    (edge, interval): (&Line, &Extent1d),
    (rail, run): (&Curve, Extent1d),
    normal: Vec3,
    reach: f64,
    (cut, end, known): (f64, f64, &[f64]),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let (along, normal) = (edge.direction().map(Ivl::from), normal.map(Ivl::from));
    let beside = Beside {
        rail,
        from: edge.origin(),
        axes: [along, along.cross(normal), normal],
    };
    let [first, last, end] =
        [interval.min(), interval.max(), end].map(|t| Ivl::from(t) * along.norm_squared());
    let past = |at: Ivl| at.hi < first.lo || at.lo > last.hi;
    let far = Ivl::from(reach) * normal.norm();
    let mut known = known.to_vec();
    known.sort_unstable_by(f64::total_cmp);
    // the runs between the known crossings' own
    let mut rest: Vec<[f64; 2]> = Vec::with_capacity(known.len() + 1);
    let mut done = run.min();
    for t in known {
        let mut half = run.length();
        let mut own = None;
        for _ in 0..HALVINGS {
            half *= 0.5;
            let [a, b] = [(t - half).max(run.min()), (t + half).min(run.max())];
            if a < b
                && let Some(piece) = beside.read([a, b], budget, stop)?
                && piece.slope[1].mig() > 0.0
            {
                own = Some(([a, b], piece));
                break;
            }
        }
        let Some((
            [a, b],
            Piece {
                velocity, slope: d, ..
            },
        )) = own
        else {
            return Ok(false);
        };
        budget.charge(2 * enclosure_units(rail))?;
        let p = beside.point(t);
        let step = (Ivl::from(0.0) - p[1]) / d[1];
        let [low, high] = [a, b].map(|end| Ivl::difference(end, t));
        // no crossing of the stretch lies outside it
        let Some(within) = step.meet(Ivl::new(low.lo, high.hi)) else {
            return Ok(false);
        };
        let at = p[0] + d[0] * within;
        if t.total_cmp(&cut).is_eq() {
            let there = low.hi <= step.lo && step.hi <= high.lo;
            let off = (p[2] + d[2] * within) / normal.norm();
            let gap = (at - end) / along.norm();
            let near = (gap.square() + off.square()).sqrt().hi <= reach;
            // the crossing from the point the rail is cut at, that point's own rounding included
            let rounding = rail.point_about(Ivl::from(t), rail.point(t));
            let moved = (rounding + velocity.map(|v| v * within)).norm();
            if !(there && near && moved.hi <= reach) {
                return Ok(false);
            }
        } else if !past(at) {
            return Ok(false);
        }
        if done < a {
            rest.push([done, a]);
        }
        done = done.max(b);
    }
    if done < run.max() {
        rest.push([done, run.max()]);
    }
    let mut pieces = 0;
    while let Some([a, b]) = rest.pop() {
        pieces += 1;
        let mid = 0.5 * (a + b);
        if pieces > PIECES || !(a < mid && mid < b) {
            return Ok(false);
        }
        if let Some(piece) = beside.read([a, b], budget, stop)?
            && let [at, height, off] = piece.points
            && (height.mig() > 0.0 || off.mig() > far.hi || past(at))
        {
            continue;
        }
        rest.extend([[mid, b], [a, mid]]);
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::super::ring::tests::stopped_after;
    use super::*;
    use scx_nurbs::{KnotVector, NurbsCurve};

    /// A straight rail of `n` rational spans, square over the x axis `2^-18` before its start:
    /// whether that is its one crossing with the edge over `[0, 1]`.
    fn dense(n: u16, budget: &mut Budget, stop: &Stop) -> Result<bool, InsertError> {
        let unit = Extent1d::new(0.0, 1.0).unwrap();
        let step = 1.0 / f64::from(n);
        let ends = [0.0, 1.0];
        let inner = (0..=n).map(|i| f64::from(i) * step);
        let knots = [ends[0]].into_iter().chain(inner).chain([ends[1]]);
        let poles = (0..=n).map(|i| [-1.0 / 262_144.0, f64::from(i) * step - 0.5, 0.0]);
        let weights = (0..=n).map(|i| if i % 2 == 0 { 1.0 } else { 65.0 / 64.0 });
        let knots = KnotVector::new(1, knots.collect()).unwrap();
        let rail = NurbsCurve::new(knots, poles.collect(), Some(weights.collect())).unwrap();
        let edge = Line::new(Point3::ORIGIN, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        only_past(
            (&edge, &unit),
            (&Curve::Nurbs(rail.into()), unit),
            Vec3::new(0.0, 0.0, 1.0),
            1e-5,
            (0.5, 0.0, &[0.5]),
            budget,
            stop,
        )
    }

    /// Review 1383A: a rail of 4,096 spans went through on a grant of one. Every span is paid for
    /// before it is read; a grant one short is refused, and a stop is seen during the run.
    #[test]
    fn a_dense_rail_is_paid_for_by_its_spans() {
        for n in [8, 4096] {
            let spent = |grant: u64| dense(n, &mut Budget::new(grant), &Stop::new());
            let (mut short, mut enough) = (0, 1 << 20);
            assert!(spent(enough).unwrap(), "{n} spans");
            while enough - short > 1 {
                let grant = u64::midpoint(short, enough);
                match spent(grant) {
                    Ok(true) => enough = grant,
                    Err(InsertError::Exhausted(_)) => short = grant,
                    other => panic!("{n} spans on {grant}: {other:?}"),
                }
            }
            assert!(enough >= u64::from(n), "{n} spans on a grant of {enough}");
            assert!(enough <= 8 * u64::from(n), "{n} spans cost {enough}");
        }
        for looks in [1, 5, 60, 120] {
            let stop = Stop::new();
            let got = stopped_after(&stop, looks, || {
                dense(4096, &mut Budget::unlimited(), &stop)
            });
            assert!(matches!(got, Err(InsertError::Stopped)), "after {looks}");
        }
    }
}
