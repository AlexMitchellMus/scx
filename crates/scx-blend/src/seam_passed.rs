// Written for solidcorex. Apache-2.0.
//! Where a blend's rail can cross the line of a tangent seam (scx #3699).
//!
//! A chamfer that ends on the round at a slope's foot has a rail on the flat beside that round. The two
//! faces are tangent along the seam between them, so the round never cuts the flat: the blend ends where
//! the rail crosses the seam's line, carried on past the vertex. The rail's trace knows nothing of that and
//! runs on over the flat to its far side. Whether that far leave may be dropped rests on where the rail
//! crosses the line: on the stretch past the vertex the blend has ended there, on the seam itself or past
//! its other end it has not.
//!
//! One crossing found by a search doesn't answer it. A rail that turns can cross three times, or touch the
//! line and cross it further on, and which place a search comes to hangs on the rail's weights and on the
//! seam's sense. So no place is searched for: [`crossings`] bounds every place where the rail can cross, and
//! the caller drops the leave only where all of them lie past the vertex.
//!
//! - The support is flat in its parameters ([`Flat`]): a plane, or a net that is an affine map of them.
//! - Each span of the rail lies in the hull of its control points (weights above 0). What the hull has in
//!   common with the seam's line lies between the places where the segments between the control points
//!   cross it.
//! - The rail and the net are known within `off`: the strip that wide either side of the line is read in
//!   the line's place, and the range grown by it.
//!
//! A straight rail has its control points on one line, whatever its weights: the range is one place.

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use crate::PlanError;

/// A surface that is an affine map of its parameters: `at + u by[0] + v by[1]`, within `off`.
#[derive(Clone, Copy, Debug)]
struct Flat {
    at: Point3,
    by: [Vec3; 2],
    off: f64,
}

impl Flat {
    /// `surface` as such a map over all of it; `None` where it is no plane and no net of one weight.
    /// How far a net is off the map is the largest distance of a control point from the map at the point's
    /// own abscissae, as the basis averages them.
    // perf: scx #3699: a unit a control point of a net, once a leave asked of
    fn of(surface: &Surface, budget: &mut Budget, stop: &Stop) -> Result<Option<Self>, PlanError> {
        let net = match surface {
            Surface::Plane(p) => {
                let z = p.point(Point2::ORIGIN);
                let by = [Point2::new(1.0, 0.0), Point2::new(0.0, 1.0)].map(|q| p.point(q) - z);
                return Ok(Some(Self {
                    at: z,
                    by,
                    off: 0.0,
                }));
            }
            Surface::Nurbs(n) => n,
            _ => return Ok(None),
        };
        stop.check()?;
        budget.charge(net.points().points().len() as u64)?;
        let Some((net, gap)) = net.as_polynomial() else {
            return Ok(None);
        };
        let [us, vs] = [ParamAxis::U, ParamAxis::V].map(|a| {
            let (p, knots) = (net.degree(a), net.knots(a));
            let inner = knots.get(1..knots.len().saturating_sub(1));
            inner.map_or_else(Vec::new, |k| {
                k.windows(p.max(1))
                    .map(|w| w.iter().sum::<f64>() / w.len() as f64)
                    .collect()
            })
        });
        let at = |i: usize, j: usize| {
            net.points()
                .get(i, j)
                .map(|&[x, y, z]| Point3::new(x, y, z))
        };
        let (Some(&u0), Some(&u1), Some(&v0), Some(&v1)) =
            (us.first(), us.last(), vs.first(), vs.last())
        else {
            return Ok(None);
        };
        let (Some(first), Some(along), Some(up)) = (
            at(0, 0),
            at(us.len().saturating_sub(1), 0),
            at(0, vs.len().saturating_sub(1)),
        ) else {
            return Ok(None);
        };
        if !(u1 > u0 && v1 > v0) {
            return Ok(None);
        }
        let by = [(along - first) / (u1 - u0), (up - first) / (v1 - v0)];
        let map = Self {
            at: first - by[0] * u0 - by[1] * v0,
            by,
            off: 0.0,
        };
        let mut off = 0.0_f64;
        for (i, &u) in us.iter().enumerate() {
            for (j, &v) in vs.iter().enumerate() {
                let Some(p) = at(i, j) else {
                    return Ok(None);
                };
                off = off.max((p - map.point(Point2::new(u, v))).length());
            }
        }
        Ok(Some(Self {
            off: off + gap,
            ..map
        }))
    }

    fn point(&self, p: Point2) -> Point3 {
        self.at + self.by[0] * p.x + self.by[1] * p.y
    }
}

/// A straight seam at one of its ends.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Seam {
    /// The end.
    from: Point3,
    /// The unit direction in which its line runs on past the end.
    on: Vec3,
    /// The line's parameter at the end, and by how much it changes for a millimetre past it.
    param: [f64; 2],
}

impl Seam {
    /// The seam along `curve` over `interval` at its end `near`, one of the interval's two; `None` for a curve
    /// that is no line.
    pub(crate) fn of(curve: &Curve, interval: Extent1d, near: f64) -> Option<Self> {
        let Curve::Line(line) = curve else {
            return None;
        };
        let far = if near <= interval.min() {
            interval.max()
        } else {
            interval.min()
        };
        let from = line.point(near);
        let (length, on) = (from - line.point(far)).length_and_unit()?;
        Some(Self {
            from,
            on: on.into(),
            param: [near, (near - far) / length],
        })
    }

    /// The line's parameter `past` millimetres past the end.
    pub(crate) fn at(&self, past: f64) -> f64 {
        let [near, pace] = self.param;
        near + past * pace
    }
}

/// The least and the greatest distance past the end of `seam` at which `rail` on `support` can cross the
/// seam's line between the parameters `span`, the rail known within `bound`. Below 0 is on the seam's side of
/// its end. `None` where the rail can't cross it there, or where that isn't read: the support is not flat, or
/// the rail is no line and no spline with weights above 0.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: scx #3699: a unit a pair of control points of each span of the rail between the two
pub(crate) fn crossings(
    (support, rail): (&Surface, &Curve2),
    span: [f64; 2],
    seam: &Seam,
    bound: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, PlanError> {
    let Some(flat) = Flat::of(support, budget, stop)? else {
        return Ok(None);
    };
    let normal = flat.by[0].cross(flat.by[1]);
    let Some((_, side)) = normal.cross(seam.on).length_and_unit() else {
        return Ok(None);
    };
    let side = Vec3::from(side);
    // how far past the seam's end and how far to its side
    let seen = |p: Point2| {
        let d = flat.point(p) - seam.from;
        [d.dot(seam.on), d.dot(side)]
    };
    let mut found = None;
    match rail {
        Curve2::Line(_) => {
            stop.check()?;
            budget.charge(1)?;
            over(
                &span.map(|t| seen(rail.point(t))),
                flat.off + bound,
                &mut found,
            );
        }
        Curve2::Nurbs(n) => {
            let (lo, hi) = (span[0].min(span[1]), span[0].max(span[1]));
            let (p, knots) = (n.degree(), n.knots());
            if n.weights().is_some_and(|w| !w.iter().all(|&w| w > 0.0)) {
                return Ok(None);
            }
            // the spans that hold some of it, found without a walk along the others
            let first = knots.partition_point(|&k| k <= lo).saturating_sub(1).max(p);
            for s in first..n.points().len() {
                let Some(&[a, b]) = knots.get(s..s + 2) else {
                    break;
                };
                if a >= hi {
                    break;
                }
                stop.check()?;
                budget.charge(((p + 1) * (p + 1)) as u64)?;
                if a < b
                    && let Some(points) = n.points().get(s - p..=s)
                {
                    let points: Vec<[f64; 2]> = points
                        .iter()
                        .map(|&[x, y]| seen(Point2::new(x, y)))
                        .collect();
                    over(&points, flat.off + bound, &mut found);
                }
            }
        }
        _ => return Ok(None),
    }
    Ok(found.map(|[lo, hi]| [lo - flat.off - bound, hi + flat.off + bound]))
}

/// Grows `found` by the range along the line that the hull of `points` (along it, to its side) has in the
/// strip `off` to either side of it.
fn over(points: &[[f64; 2]], off: f64, found: &mut Option<[f64; 2]>) {
    let far = points.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
    // the rounding of the points and of the crossings
    let off = off + 16.0 * f64::EPSILON * far;
    let mut take = |x: f64| {
        *found = Some(found.map_or([x, x], |[lo, hi]| [lo.min(x), hi.max(x)]));
    };
    for (i, &[x, y]) in points.iter().enumerate() {
        if y.abs() <= off {
            take(x);
        }
        for &[x1, y1] in points.iter().skip(i + 1) {
            for level in [-off, off] {
                if (y < level) != (y1 < level) {
                    take(x + (x1 - x) * ((level - y) / (y1 - y)));
                }
            }
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::sync::Arc;

    use super::{Seam, crossings};
    use crate::PlanError;
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Plane, Surface};

    fn spline(degree: usize, points: &[[f64; 2]], weights: Option<&[f64]>) -> Curve2 {
        let inner = points.len() - degree;
        let mut knots = vec![0.0; degree + 1];
        knots.extend((1..inner).map(|k| k as f64 / inner as f64));
        knots.extend(vec![1.0; degree + 1]);
        let knots = KnotVector::new(degree, knots).unwrap();
        let curve = NurbsCurve::new(knots, points.to_vec(), weights.map(<[f64]>::to_vec));
        Curve2::Nurbs(Arc::new(curve.unwrap()))
    }

    /// The plane z = 0 as a net of 3 x 2 points on [-8, 8] x [-8, 8], its middle row moved along x by `off`.
    fn net(off: f64) -> Surface {
        let rows = [-8.0, off, 8.0];
        let points = rows.iter().flat_map(|&x| [-8.0, 8.0].map(|y| [x, y, 0.0]));
        let of = |p: usize| {
            let ends = [vec![-8.0; p + 1], vec![8.0; p + 1]].concat();
            KnotVector::new(p, ends).unwrap()
        };
        let net = Net::new(3, 2, points.collect()).unwrap();
        let net = NurbsSurface::new(of(2), of(1), net, None).unwrap();
        Surface::Nurbs(Arc::new(net))
    }

    /// The seam from the origin to `len` along x, its line written along +x or -x, at the origin.
    fn seam(len: f64, sense: f64) -> Seam {
        let line = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X * sense).unwrap());
        let over = Extent1d::new((len * sense).min(0.0), (len * sense).max(0.0)).unwrap();
        Seam::of(&line, over, 0.0).unwrap()
    }

    /// The range for `rail`, the same for the plane and for its net, for the seam's line written either way,
    /// and for the rail read from either end.
    fn range(rail: &Curve2, len: f64) -> Option<[f64; 2]> {
        let plane = Surface::Plane(Plane::new(Frame::WORLD));
        let mut all = Vec::new();
        for on in [&plane, &net(0.0)] {
            for sense in [1.0, -1.0] {
                for span in [[0.0, 1.0], [1.0, 0.0]] {
                    let seam = seam(len, sense);
                    let mut budget = Budget::unlimited();
                    let at = crossings((on, rail), span, &seam, 0.0, &mut budget, &Stop::new());
                    let at = at.unwrap();
                    if let Some([_, hi]) = at {
                        // the parameter goes with the distance
                        assert!((seam.at(hi) * sense + hi * len.signum()).abs() < 1e-12);
                    }
                    all.push(at);
                }
            }
        }
        let first = all[0];
        for x in &all {
            match (first, x) {
                (Some(a), Some(b)) => {
                    assert!(
                        (a[0] - b[0]).abs().max((a[1] - b[1]).abs()) < 1e-12,
                        "{all:?}"
                    );
                }
                (None, None) => {}
                _ => panic!("{all:?}"),
            }
        }
        first
    }

    /// The rail touches the line past the vertex and crosses it past the seam's other end: no place is
    /// taken for the crossing, so a caller keeps the leave. So too with the touch moved to either side.
    #[test]
    fn a_rail_that_touches_and_then_crosses_is_not_past_the_vertex() {
        for by in [0.0, 0.001, -0.001] {
            let y = [5.25, -3.75, 2.25, -0.75].map(|y| y + by);
            let rail = spline(
                3,
                &[[-2.25, y[0]], [-1.25, y[1]], [-0.25, y[2]], [0.75, y[3]]],
                None,
            );
            let [lo, hi] = range(&rail, 0.1875).unwrap();
            assert!(lo < -0.375 && hi > 0.78, "{by}: {lo} {hi}");
        }
    }

    /// A rail that crosses three times, and the same arc at another pace.
    #[test]
    fn three_crossings_are_all_in_the_range_whatever_the_weights() {
        let points = [
            [-1.5, 0.5625],
            [-0.5, -1.9375],
            [0.5, 4.5625],
            [1.5, -3.9375],
        ];
        for weights in [None, Some(&[64.0, 16.0, 4.0, 1.0][..])] {
            let [lo, hi] = range(&spline(3, &points, weights), 0.1875).unwrap();
            // at x = -1.125, -0.75 and 0.75, the distance past the origin being -x
            assert!(lo < -0.75 && hi > 1.125, "{lo} {hi}");
        }
    }

    /// A straight rail crosses at one place whatever its weights: here 0.1 past the seam's end, or 0.1 onto it.
    #[test]
    fn a_straight_rail_crosses_at_one_place() {
        let ends = [[-0.1, 0.2], [1.0, -0.9]];
        let line = Line2::new(Point2::new(-0.1, 0.2), Vec2::new(1.0, -1.0)).unwrap();
        let rails = [
            spline(1, &ends, None),
            spline(1, &ends, Some(&[1.0, 1.0])),
            spline(1, &ends, Some(&[1e-18, 1.0])),
            spline(1, &ends, Some(&[1.0, 1e-18])),
            Curve2::Line(line),
        ];
        for rail in &rails {
            for (len, want) in [(-2.0, 0.1), (2.0, -0.1)] {
                let [lo, hi] = range(rail, len).unwrap();
                assert!(
                    (lo - want).abs() < 1e-12 && (hi - want).abs() < 1e-12,
                    "{lo} {hi}"
                );
            }
        }
    }

    /// A rail that turns, and is still decided: each place its hull leaves is past the vertex, the crossing
    /// itself (at the middle, x = 1.5) among them. Past the seam's other end the same rail is on the seam.
    #[test]
    fn a_turning_rail_is_past_the_vertex_where_all_of_its_hull_is() {
        let rail = spline(2, &[[1.0, 1.0], [1.5, 0.5], [2.0, -2.0]], None);
        let [lo, hi] = range(&rail, -2.0).unwrap();
        assert!(lo > 1.3 && hi < 1.7, "{lo} {hi}");
        let Curve2::Nurbs(n) = &rail else {
            unreachable!()
        };
        // y = 1 - t - 2 t^2 is 0 at t = 1/2, where x = 1.5
        let at = n.point(0.5, scx_nurbs::Approach::Above).unwrap();
        assert!(at[1].abs() < 1e-15 && lo <= at[0] && at[0] <= hi);
        assert!(range(&rail, 2.0).unwrap()[1] < 0.0);
    }

    /// A rail that stays to one side has no crossing, and a net whose parameters are no even map isn't read.
    #[test]
    fn nothing_is_said_where_nothing_is_read() {
        let aside = spline(2, &[[1.0, 1.0], [1.5, 0.5], [2.0, 2.0]], None);
        assert_eq!(range(&aside, -2.0), None);
        let across = spline(1, &[[-0.1, 0.2], [1.0, -0.9]], None);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut on = |s: &Surface| {
            crossings(
                (s, &across),
                [0.0, 1.0],
                &seam(-2.0, 1.0),
                0.0,
                &mut budget,
                &stop,
            )
            .unwrap()
        };
        assert!(on(&net(0.0)).is_some());
        // a middle row 1 off is a net within 1 of an even map: the range is as wide as that says
        let [lo, hi] = on(&net(1.0)).unwrap();
        assert!(lo < 0.1 - 0.99 && hi > 0.1 + 0.99, "{lo} {hi}");
        // the end known within a bound
        let bound = crossings(
            (&net(0.0), &across),
            [0.0, 1.0],
            &seam(-2.0, 1.0),
            0.01,
            &mut Budget::unlimited(),
            &stop,
        );
        let [lo, hi] = bound.unwrap().unwrap();
        assert!(
            (lo - 0.08).abs() < 1e-9 && (hi - 0.12).abs() < 1e-9,
            "{lo} {hi}"
        );
    }

    /// Only the spans the leave lies along are paid for; the least grant does, one short of it is said, and a
    /// stop is a stop.
    #[test]
    fn the_spans_read_are_paid_for_first() {
        let long = |n: usize| {
            let points: Vec<[f64; 2]> = (0..n)
                .map(|k| {
                    let t = k as f64 / (n - 1) as f64;
                    [t, 0.5 - t]
                })
                .collect();
            spline(3, &points, None)
        };
        let plane = net(0.0);
        let ask = |rail: &Curve2, span: [f64; 2], mut budget: Budget, stop: &Stop| {
            let at = crossings(
                (&plane, rail),
                span,
                &seam(-2.0, 1.0),
                0.0,
                &mut budget,
                stop,
            );
            (at, budget.used())
        };
        let go = Stop::new();
        let work = |n: usize, span: [f64; 2]| {
            let (at, used) = ask(&long(n), span, Budget::unlimited(), &go);
            assert!(at.unwrap().is_some());
            used
        };
        // 6 for the net, 16 for each span
        assert_eq!(work(103, [0.0, 1.0]), 6 + 100 * 16);
        assert_eq!(work(403, [0.0, 1.0]), 6 + 400 * 16);
        assert!(work(403, [0.499, 0.501]) <= 6 + 4 * 16);
        let rail = long(103);
        let all = work(103, [0.0, 1.0]);
        assert!(ask(&rail, [0.0, 1.0], Budget::new(all), &go).0.is_ok());
        for short in [all - 1, all / 2, 6, 5, 0] {
            let (at, _) = ask(&rail, [0.0, 1.0], Budget::new(short), &go);
            assert!(
                matches!(at, Err(PlanError::Exhausted(_))),
                "{short}: {at:?}"
            );
        }
        let stopped = Stop::new();
        stopped.set();
        let (at, used) = ask(&rail, [0.0, 1.0], Budget::unlimited(), &stopped);
        assert!(matches!(at, Err(PlanError::Stopped)) && used == 0);
    }
}
