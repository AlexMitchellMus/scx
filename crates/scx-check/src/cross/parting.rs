// Written for solidcorex. Apache-2.0.
//! Two faces that part slowly from an edge they share (row `PF13385`).
//!
//! A wall that leaves the plane of a flat face at their common edge by a part of the allowance `a` a
//! millimetre stays within `a` of it for a while, and the tracer rightly says so: a shared piece. The
//! coincident rule (module doc, "Coincident surfaces") then scores the plane's own rims, which run in
//! that piece far from the wall's rims, and reads two faces laid on each other. They are the two
//! sides of a shallow wedge that opens from its edge: no crossing.
//!
//! **What is proved.** The face `F` lies on a plane, and the wall `W` is a polynomial net swept
//! along the shared edge, a line of direction `t`: all its points along `t` have one place `(s, h)`, `h`
//! their height off the plane and `s` their place in it across `t`. So `W` is one spline `(s, h)(u)`,
//! and `F` lies over `[s0, s1]`, the reach of its rims. A place of `W` within `a` of `F` is in a span of
//! `u` whose control points' hull meets both `[s0, s1]` and `|h| <= a`. For each run of such spans, one
//! after the other (through a closed net's cut):
//! 1. `s` only grows or only falls over the run's control points, so over the run (a spline changes
//!    direction no more often than its control polygon);
//! 2. `f`, one of `h` and `-h`, first grows and then falls over them, so over the run: where `f <= a`
//!    is at most a stretch at each end of the part over `[s0, s1]`, and `f` is nowhere less than at the
//!    nearer end;
//! 3. each end of that part has `f > a`, or it is the shared edge, which runs along all of `F` there, and has
//!    `f >= -a`;
//! 4. `f > a` somewhere in between.
//!
//! So a place of the two within `a` of each other lies between a shared edge and the place where the
//! faces have parted by `a`, and `W` is nowhere more than `a` on the far side of the plane. Faces that
//! stay within `a` of each other to the end (a fin of no thickness) fail 4, and a wall that crosses the
//! plane beside the edge and goes on past `a` fails 2 or 3: both are scored as before. A crossing the
//! tracer gives as a curve is scored either way.
//!
//! The answer reads the whole net and the rims, not the boxes the tracer was asked over: those follow
//! a closed net's cut.
//!
//! perf: asked only for a pair that shares an edge and a piece the coincident rule would score: for each
//! straight shared edge a pass over the net, one over the plane's rims and a spline rim's points, and up to 64 points of the
//! spline an end.

use scx_brep::EdgeId;
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};

use super::{Bound, Halt};

/// The rounding of a place read off the net, as a share of the farthest coordinate: a dozen products
/// and sums.
const ROUNDINGS: f64 = 64.0 * f64::EPSILON;

/// Halvings to a place across the plane: past the 52 bits of a parameter.
const HALVINGS: u64 = 64;

/// The axes a face is read in: its plane's normal, the shared edge's direction, and the one across it.
struct Axes {
    at: Point3,
    n: Vec3,
    t: Vec3,
    s: Vec3,
    /// The rounding of a coordinate along any.
    fine: f64,
}

/// The wall as one spline, `(s, h)`, and whether its two ends are one place.
struct Swept {
    line: NurbsCurve<3>,
    closed: bool,
}

/// Whether the wall on `wall` and the face on `plane` with the rims `rims` are within `allowed` of
/// each other only beside the edges `shared` that they part from (module doc).
fn only_part(
    wall: &NurbsSurface<3>,
    (plane, rims): (&Plane, &[Bound<'_>]),
    shared: &[EdgeId],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    if wall.weights().is_some() {
        return Ok(false);
    }
    pay(rims.len() as u64 * shared.len() as u64, budget, stop)?;
    let edges: Vec<[Point3; 2]> = (rims.iter())
        .filter(|r| shared.contains(&r.edge))
        .filter_map(ends)
        .collect();
    // The proof holds from whichever edge it is made: the answer is the same for every order of them.
    for first in &edges {
        if parts_along(first, wall, (plane, rims), &edges, allowed, budget, stop)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// [`only_part`] for a wall swept along the edge `first`, one of the shared `edges`.
fn parts_along(
    first: &[Point3; 2],
    wall: &NurbsSurface<3>,
    (plane, rims): (&Plane, &[Bound<'_>]),
    edges: &[[Point3; 2]],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    pay(wall.points().points().len() as u64, budget, stop)?;
    let at = plane.frame().origin();
    let far = (wall.points().points().iter().flatten())
        .chain([first[0].x, first[0].y, first[0].z, at.x, at.y, at.z].iter())
        .fold(0.0_f64, |m, x| m.max(x.abs()));
    let n = plane.frame().z().as_vec();
    let Some(t) = (first[1] - first[0]).normalized() else {
        return Ok(false);
    };
    let ax = Axes {
        at,
        n,
        t: *t,
        s: n.cross(*t),
        fine: ROUNDINGS * far.max(allowed),
    };
    pay((rims.len() + edges.len()) as u64, budget, stop)?;
    let Some([[s0, s1], [t0, t1]]) = reach(rims, &ax, budget, stop)? else {
        return Ok(false);
    };
    // which side of the face is a shared edge from end to end
    let mut kept = [false; 2];
    for &[p, q] in edges {
        let along = [p, q].map(|p| (p - ax.at).dot(ax.t));
        let whole =
            along[0].min(along[1]) <= t0 + allowed && t1 - allowed <= along[0].max(along[1]);
        for (kept, side) in kept.iter_mut().zip([s0, s1]) {
            *kept |= whole
                && [p, q]
                    .iter()
                    .all(|&p| ((p - ax.at).dot(ax.s) - side).abs() <= allowed);
        }
    }
    if kept == [false; 2] {
        return Ok(false);
    }
    let Some(swept) = Swept::of(wall, &ax, budget, stop)? else {
        return Ok(false);
    };
    let Some(runs) = swept.near([s0, s1], allowed + ax.fine, budget, stop)? else {
        return Ok(false);
    };
    for run in &runs {
        if !swept.parts(run, [s0, s1], kept, (allowed, ax.fine), budget, stop)? {
            return Ok(false);
        }
    }
    Ok(!runs.is_empty())
}

/// Charges `units` before the work they stand for, and asks the stop.
fn pay(units: u64, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    stop.check().map_err(|_| Halt::Cancelled)?;
    budget.charge(units).map_err(|_| Halt::Exhausted)
}

/// The two ends of a straight rim.
fn ends(r: &Bound<'_>) -> Option<[Point3; 2]> {
    matches!(r.curve, Curve::Line(_))
        .then(|| [r.over.min(), r.over.max()].map(|t| r.curve.point(t)))
}

/// What the rims reach across the shared edge and along it: a straight one's ends, another's box, and no
/// farther than the control points of a spline of positive weights.
fn reach(
    rims: &[Bound<'_>],
    ax: &Axes,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[[f64; 2]; 2]>, Halt> {
    let mut out = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
    let over = |places: &[Point3], along: Vec3| {
        (places.iter().map(|&p| (p - ax.at).dot(along))).fold(
            [f64::INFINITY, f64::NEG_INFINITY],
            |[lo, hi], x| {
                // one that is no number leaves no finite reach
                if x.is_finite() {
                    [lo.min(x), hi.max(x)]
                } else {
                    [f64::NEG_INFINITY, f64::INFINITY]
                }
            },
        )
    };
    for r in rims {
        let places: Vec<Point3> = if let Some(ends) = ends(r) {
            ends.to_vec()
        } else {
            let [x, y, z] = &r.bx;
            let two = |i: &scx_num::interval::Ivl| [i.lo, i.hi];
            (two(x).into_iter())
                .flat_map(|x| two(y).map(|y| (x, y)))
                .flat_map(|(x, y)| two(z).map(|z| Point3::new(x, y, z)))
                .collect()
        };
        let poles: Vec<Point3> = match r.curve {
            Curve::Nurbs(n) if n.weights().is_none_or(|w| w.iter().all(|w| *w > 0.0)) => {
                pay(n.points().len() as u64, budget, stop)?;
                n.points().iter().copied().map(Point3::from).collect()
            }
            _ => Vec::new(),
        };
        for ([lo, hi], along) in out.iter_mut().zip([ax.s, ax.t]) {
            let mut x = over(&places, along);
            if !poles.is_empty() {
                let y = over(&poles, along);
                x = [x[0].max(y[0]), x[1].min(y[1])];
            }
            (*lo, *hi) = (lo.min(x[0]), hi.max(x[1]));
        }
    }
    let [[s0, s1], [t0, t1]] = out;
    let read = out.iter().flatten().all(|x| x.is_finite()) && s0 < s1 && t0 < t1;
    Ok(read.then_some(out))
}

impl Swept {
    /// The wall `n` as a spline across `t`, where it is swept along it: `None` where its places along `t`
    /// differ by more than the rounding.
    fn of(
        n: &NurbsSurface<3>,
        ax: &Axes,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Self>, Halt> {
        let net = n.points();
        let count = |axis| n.knot_vector(axis).point_count();
        for axis in [ParamAxis::U, ParamAxis::V] {
            let (many, other) = match axis {
                ParamAxis::U => (count(ParamAxis::U), count(ParamAxis::V)),
                ParamAxis::V => (count(ParamAxis::V), count(ParamAxis::U)),
            };
            pay(net.points().len() as u64, budget, stop)?;
            let place = |i: usize, j: usize| {
                let p = match axis {
                    ParamAxis::U => net.get(i, j),
                    ParamAxis::V => net.get(j, i),
                };
                p.map(|&p| {
                    let d = Point3::from(p) - ax.at;
                    [d.dot(ax.s), d.dot(ax.n), 0.0]
                })
            };
            let row = |i: usize| {
                let first = place(i, 0)?;
                let same = (1..other).all(|j| {
                    place(i, j).is_some_and(|p| {
                        p.iter().zip(&first).all(|(x, y)| (x - y).abs() <= ax.fine)
                    })
                });
                same.then_some(first)
            };
            let Some(points) = (0..many).map(row).collect::<Option<Vec<_>>>() else {
                continue;
            };
            let closed = matches!((points.first(), points.last()), (Some(a), Some(b))
                if a.iter().zip(b).all(|(x, y)| (x - y).abs() <= ax.fine));
            let knots: &KnotVector = n.knot_vector(axis);
            return Ok(NurbsCurve::new(knots.clone(), points, None)
                .ok()
                .map(|line| Self { line, closed }));
        }
        Ok(None)
    }

    /// The runs of spans whose control points' hull meets both `over` and the heights to `reach`, each in
    /// order; one through the cut of a closed spline ends with its first spans. `None` where every span
    /// is one: there is no place to start.
    fn near(
        &self,
        [s0, s1]: [f64; 2],
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Vec<Vec<usize>>>, Halt> {
        let (p, knots, points) = (self.line.degree(), self.line.knots(), self.line.points());
        pay(points.len() as u64 * (p as u64 + 1), budget, stop)?;
        let mut runs: Vec<Vec<usize>> = Vec::new();
        let (mut first, mut last, mut open) = (None, None, false);
        for k in p..points.len() {
            let long = matches!((knots.get(k), knots.get(k + 1)), (Some(a), Some(b)) if a < b);
            if !long {
                continue;
            }
            let Some(hull) = points.get(k - p..=k) else {
                return Ok(None);
            };
            let of = |c: usize| {
                hull.iter()
                    .filter_map(|q| q.get(c))
                    .fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], x| {
                        [a.min(*x), b.max(*x)]
                    })
            };
            let ([a, b], [low, high]) = (of(0), of(1));
            let meets = a <= s1 + reach && s0 - reach <= b && low <= reach && -reach <= high;
            first = first.or(Some(meets));
            last = Some(meets);
            match runs.last_mut().filter(|_| open) {
                Some(run) if meets => run.push(k),
                None if meets => runs.push(vec![k]),
                _ => {}
            }
            open = meets;
        }
        if self.closed && first == Some(true) && last == Some(true) {
            if runs.len() == 1 {
                return Ok(None);
            }
            let head = runs.remove(0);
            if let Some(tail) = runs.last_mut() {
                tail.extend(head);
            }
        }
        Ok(Some(runs))
    }

    /// Whether the spline over the spans `run` meets 1 to 4 of the module doc.
    fn parts(
        &self,
        run: &[usize],
        [s0, s1]: [f64; 2],
        kept: [bool; 2],
        (allowed, fine): (f64, f64),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Halt> {
        let (p, points) = (self.line.degree(), self.line.points());
        let work = (run.len() + p) as u64;
        pay(work + 2 * HALVINGS, budget, stop)?;
        // the control points of the run, those of the spans before a cut and then those after it
        let mut control: Vec<[f64; 2]> = Vec::new();
        let mut before: Option<usize> = None;
        for &k in run {
            let from = match before {
                Some(j) if j < k => j + 1,
                _ => k - p,
            };
            control.extend(
                points
                    .get(from..=k)
                    .into_iter()
                    .flatten()
                    .map(|q| [q[0], q[1]]),
            );
            before = Some(k);
        }
        let steps = |c: usize, sign: f64| {
            (control.windows(2)).filter_map(move |w| match w {
                [a, b] => Some(sign * (b.get(c)? - a.get(c)?)),
                _ => None,
            })
        };
        let Some(up) = [1.0, -1.0]
            .into_iter()
            .find(|&up| steps(0, up).all(|d| d >= -fine))
        else {
            return Ok(false);
        };
        // where the run crosses the face's two sides, the nearer end where it doesn't reach one
        let (low, high) = if up > 0.0 { (s0, s1) } else { (-s1, -s0) };
        let kept = if up > 0.0 { kept } else { [kept[1], kept[0]] };
        let from = self.across(run, |s| up * s >= low);
        let to = self.across(run, |s| up * s >= high);
        let on = |[s, _]: [f64; 2], side: f64| (up * s - side).abs() <= allowed;
        let (Some(from), Some(to)) = (from, to) else {
            return Ok(false);
        };
        pay(work, budget, stop)?;
        let between = |x: [f64; 2], a: [f64; 2]| up * x[0] > up * a[0];
        let kept = [kept[0] && on(from, low), kept[1] && on(to, high)];
        let inner: Vec<[f64; 2]> = (run.iter())
            .filter_map(|&k| {
                let (a, b) = (*self.line.knots().get(k)?, *self.line.knots().get(k + 1)?);
                Some([a, 0.5 * (a + b)].map(|u| self.at(u)))
            })
            .flatten()
            .filter(|&x| between(x, from) && between(to, x))
            .collect();
        Ok([1.0, -1.0].into_iter().any(|side| {
            let first_down = steps(1, side).position(|d| d < -fine);
            let hill = first_down.is_none_or(|k| steps(1, side).skip(k).all(|d| d <= fine));
            let end = |[_, h]: [f64; 2], kept: bool| {
                let f = side * h;
                f > allowed + fine || (kept && f >= -allowed)
            };
            hill && end(from, kept[0])
                && end(to, kept[1])
                && (inner.iter().chain([&from, &to])).any(|x| side * x[1] > allowed + fine)
        }))
    }

    /// The place `(s, h)` at `u`.
    fn at(&self, u: f64) -> [f64; 2] {
        self.line
            .point(u, Approach::Above)
            .map_or([f64::NAN; 2], |[s, h, _]| [s, h])
    }

    /// The first place of the run past which `past` holds of `s`: its last where it never does, its
    /// first where it does from the start.
    fn across(&self, run: &[usize], past: impl Fn(f64) -> bool) -> Option<[f64; 2]> {
        let knots = self.line.knots();
        let span = |k: usize| Some((*knots.get(k)?, *knots.get(k + 1)?));
        let ends: Vec<(f64, f64)> = run.iter().map(|&k| span(k)).collect::<Option<_>>()?;
        let below = |u: f64| {
            self.line
                .point(u, Approach::Below)
                .ok()
                .map(|q| [q[0], q[1]])
        };
        let (start, _) = *ends.first()?;
        if past(self.at(start)[0]) {
            return Some(self.at(start));
        }
        let k = ends.partition_point(|&(_, b)| below(b).is_some_and(|q| !past(q[0])));
        let Some(&(mut a, mut b)) = ends.get(k) else {
            return below(ends.last()?.1);
        };
        for _ in 0..HALVINGS {
            let mid = 0.5 * (a + b);
            if mid <= a || b <= mid {
                break;
            }
            if past(self.at(mid)[0]) {
                b = mid;
            } else {
                a = mid;
            }
        }
        below(b)
    }
}

/// The plane of the face on `s`: its own, or for a net the one through its corners where every control
/// point lies on it to the rounding.
fn plane_of(s: &Surface, budget: &mut Budget, stop: &Stop) -> Result<Option<Plane>, Halt> {
    let n = match s {
        Surface::Plane(p) => return Ok(Some(*p)),
        Surface::Nurbs(n) if core::ptr::eq(n.as_ref(), n.formula()) => n.as_ref(),
        _ => return Ok(None),
    };
    let net = n.points();
    pay(net.points().len() as u64, budget, stop)?;
    let row = |points: Option<&[[f64; 3]]>| {
        points.map(|r| [r.first(), r.last()].map(|p| p.copied().map(Point3::from)))
    };
    let (Some([Some(a), Some(b)]), Some([Some(c), Some(d)])) =
        (row(net.rows().next()), row(net.rows().next_back()))
    else {
        return Ok(None);
    };
    let Some(frame) = Frame::new(a, (d - a).cross(c - b), d - a) else {
        return Ok(None);
    };
    let far = (net.points().iter().flatten()).fold(0.0_f64, |m, x| m.max(x.abs()));
    let normal = frame.z().as_vec();
    let flat =
        (net.points().iter()).all(|&p| (Point3::from(p) - a).dot(normal).abs() <= ROUNDINGS * far);
    Ok(flat.then(|| Plane::new(frame)))
}

/// [`only_part`] of the two faces on `s` with the rims `rims`, whichever of them is the wall.
pub(super) fn faces_only_part(
    s: [&Surface; 2],
    rims: [&[Bound<'_>]; 2],
    shared: &[EdgeId],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let [a, b] = s;
    let [ra, rb] = rims;
    let planes = (plane_of(a, budget, stop)?, plane_of(b, budget, stop)?);
    let (wall, plane, rims) = match (&planes, a, b) {
        ((None, Some(p)), Surface::Nurbs(n), _) => (n, p, rb),
        ((Some(p), None), _, Surface::Nurbs(n)) => (n, p, ra),
        _ => return Ok(false),
    };
    if !core::ptr::eq(wall.as_ref(), wall.formula()) {
        return Ok(false);
    }
    only_part(wall, (plane, rims), shared, allowed, budget, stop)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::cast_precision_loss)]
mod tests {
    use scx_brep::{Draft, EdgeGeom, EdgeShape, VertexRecord};
    use scx_curve::Line;
    use scx_num::extent1d::Extent1d;
    use scx_num::interval::Ivl;
    use scx_nurbs_surface::Net;

    use super::*;

    const ALLOWED: f64 = 1e-5;

    /// `[s, h, t]` as it is, or turned by the matrix with the rows `(2, -1, 2) / 3`, `(2, 2, -1) / 3` and
    /// `(-1, 2, 2) / 3`.
    fn placed([s, h, t]: [f64; 3], turned: bool) -> [f64; 3] {
        if turned {
            [
                (2.0 * s - h + 2.0 * t) / 3.0,
                (2.0 * s + 2.0 * h - t) / 3.0,
                (-s + 2.0 * h + 2.0 * t) / 3.0,
            ]
        } else {
            [s, h, t]
        }
    }

    /// A closed wall on the control points `poles`, `(s, h)`, of degree 2, 10 long, cut after the pole `cut`;
    /// `back` runs it the other way round, `swap` has it across `u`.
    fn wall(poles: &[[f64; 2]], cut: usize, [back, swap, turned]: [bool; 3]) -> Surface {
        let n = poles.len();
        let pole = |k: usize| {
            let k = (k + cut) % n;
            poles[if back { n - 1 - k } else { k }]
        };
        let ([a, b], [c, d]) = (pole(0), pole(1));
        let seam = [0.5 * (a + c), 0.5 * (b + d)];
        let section: Vec<[f64; 2]> = ([seam].into_iter())
            .chain((1..=n).map(pole))
            .chain([seam])
            .collect();
        let around: Vec<f64> = ([0.0; 2].into_iter())
            .chain((0..=n).map(|k| k as f64))
            .chain([n as f64; 2])
            .collect();
        let long = [0.0, 0.0, 1.0, 1.0].to_vec();
        let at = |[s, h]: [f64; 2], t: f64| placed([s, h, t], turned);
        let ends = [-2.0, 8.0];
        let (u, v, net) = if swap {
            let points = (ends.iter())
                .flat_map(|&t| section.iter().map(move |&p| at(p, t)))
                .collect();
            ((1, long), (2, around), Net::new(2, section.len(), points))
        } else {
            let points = (section.iter())
                .flat_map(|&p| ends.map(|t| at(p, t)))
                .collect();
            ((2, around), (1, long), Net::new(section.len(), 2, points))
        };
        let knots = |(p, k): (usize, Vec<f64>)| KnotVector::new(p, k).unwrap();
        NurbsSurface::new(knots(u), knots(v), net.unwrap(), None)
            .unwrap()
            .into()
    }

    /// The face `h = 0` over `s` and `t` from 0 to 3, `net` of it a net. Its sides `s[0]` and `s[1]` are
    /// shared as `kept` says.
    struct Asked {
        s: [f64; 2],
        kept: [bool; 2],
        net: bool,
        /// How far along `t` the shared sides go.
        long: f64,
    }

    impl Asked {
        fn only_part(
            &self,
            wall: &Surface,
            turned: bool,
            budget: &mut Budget,
            stop: &Stop,
        ) -> Result<bool, Halt> {
            let [s0, s1] = self.s;
            let place = |s: f64, t: f64| placed([s, 0.0, t], turned);
            let corners = [
                [place(s0, 0.0), place(s0, self.long)],
                [place(s0, 3.0), place(s1, 3.0)],
                [place(s1, self.long), place(s1, 0.0)],
                [place(s1, 0.0), place(s0, 0.0)],
            ];
            let mut d = Draft::new();
            let over = Extent1d::new(0.0, 1.0).unwrap();
            let lines = corners.map(|[a, b]| {
                let (a, b) = (Point3::from(a), Point3::from(b));
                (Curve::Line(Line::new(a, b - a).unwrap()), a, b)
            });
            let ids: Vec<EdgeId> = (lines.iter())
                .map(|(curve, a, b)| {
                    let ends = [a, b].map(|p| d.add_vertex(VertexRecord::new(*p)).unwrap());
                    let shape = EdgeShape::Curve {
                        curve: curve.clone(),
                        interval: over,
                    };
                    d.add_edge(EdgeGeom::new(shape, ends)).unwrap()
                })
                .collect();
            let rims: Vec<Bound<'_>> = (lines.iter().zip(&ids))
                .map(|((curve, ..), &edge)| Bound {
                    edge,
                    curve,
                    over,
                    bx: [Ivl::new(-1e3, 1e3); 3],
                    uv: None,
                })
                .collect();
            let shared: Vec<EdgeId> = ([0, 2].into_iter().zip(self.kept))
                .filter_map(|(k, kept)| kept.then_some(ids[k]))
                .collect();
            let [o, x, y] =
                [(0.0, 0.0), (5.0, 0.0), (0.0, 5.0)].map(|(s, t)| Point3::from(place(s, t)));
            let flat: Surface = if self.net {
                let points = [(-9.0, -9.0), (-9.0, 9.0), (9.0, -9.0), (9.0, 9.0)]
                    .map(|(s, t)| place(s, t))
                    .to_vec();
                let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
                NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None)
                    .unwrap()
                    .into()
            } else {
                let frame = Frame::new(o, (x - o).cross(y - o), x - o).unwrap();
                Surface::Plane(Plane::new(frame))
            };
            let forth =
                faces_only_part([wall, &flat], [&[], &rims], &shared, ALLOWED, budget, stop)?;
            let back =
                faces_only_part([&flat, wall], [&rims, &[]], &shared, ALLOWED, budget, stop)?;
            assert_eq!(forth, back, "the order of the faces");
            Ok(forth)
        }
    }

    /// The wall's section: flat at `h = 0` to `s = 0`, off by half of `e` at `s = 2` and by `e` at 4, then away
    /// to `h = far / 2` at 6, and closed far below.
    fn section(e: f64, far: f64) -> Vec<[f64; 2]> {
        vec![
            [-5.0, 0.0],
            [-3.0, 0.0],
            [-1.0, 0.0],
            [1.0, 0.0],
            [3.0, e],
            [5.0, e],
            [7.0, far],
            [7.0, -30.0],
            [-9.0, -30.0],
            [-9.0, -9.0],
        ]
    }

    /// The answer, the same for every cut, way round, axis, place and kind of the flat face.
    fn told(poles: &[[f64; 2]], asked: &Asked) -> bool {
        let mut all = Vec::new();
        for cut in 0..poles.len() {
            for k in 0..8 {
                let how = [k & 1 == 1, k & 2 == 2, k & 4 == 4];
                for net in [false, true] {
                    let asked = Asked { net, ..*asked };
                    let w = wall(poles, cut, how);
                    let got = asked.only_part(&w, how[2], &mut Budget::unlimited(), &Stop::new());
                    all.push(((cut, how, net), got.ok().unwrap()));
                }
            }
        }
        let first = all[0].1;
        let other: Vec<_> = all.iter().filter(|x| x.1 != first).collect();
        assert!(other.is_empty(), "{first} but for {other:?}");
        first
    }

    fn from_edge(s: [f64; 2]) -> Asked {
        Asked {
            s,
            kept: [true, false],
            net: false,
            long: 3.0,
        }
    }

    #[test]
    fn a_wedge_that_opens_past_the_allowance_only_parts() {
        for e in [1.1e-5_f64, -1.1e-5, 3e-5] {
            // it goes on away from the face, or comes back through its plane past the face
            for far in [e.signum(), -e.signum()] {
                assert!(told(&section(e, far), &from_edge([2.0, 4.0])), "{e} {far}");
            }
        }
        // from the edge at 0 on, and from one to the other of a lens
        assert!(told(&section(1.1e-5, -1.0), &from_edge([0.0, 4.0])));
        let lens = Asked {
            kept: [true, true],
            ..from_edge([2.0, 4.009_380_7])
        };
        assert!(told(&section(1.1e-5, -1.0), &lens));
    }

    #[test]
    fn a_fin_that_stays_within_the_allowance_does_not_part() {
        for e in [0.0, 9e-6, 1e-5] {
            assert!(!told(&section(e, 1.0), &from_edge([2.0, 4.0])), "{e}");
        }
    }

    #[test]
    fn a_wall_that_comes_back_to_the_face_or_goes_through_it_does_not_only_part() {
        // back through the face's plane 1e-5 and more from any shared edge
        assert!(!told(&section(1.1e-5, -1.0), &from_edge([2.0, 6.0])));
        // off by 1.1e-5 one way, then a crossing to 0.001 the other way, still over the face
        let mut there = section(1.1e-5, -1.0);
        there.splice(5..6, [[4.0, -0.001], [5.0, -0.001]]);
        assert!(!told(&there, &from_edge([2.0, 5.0])));
        // off by 3e-5, nearly back, and off again: a touch away from the edge
        let mut again = section(3e-5, 1.0);
        again.splice(5..6, [[4.0, 0.0], [4.5, 0.0], [5.0, 0.0], [6.0, 3e-5]]);
        assert!(!told(&again, &from_edge([2.0, 5.5])));
    }

    #[test]
    fn an_edge_that_is_shared_in_part_or_at_the_other_side_is_none() {
        let poles = section(1.1e-5, 1.0);
        let short = Asked {
            long: 2.0,
            ..from_edge([2.0, 4.0])
        };
        assert!(!told(&poles, &short));
        let other = Asked {
            kept: [false, true],
            ..from_edge([2.0, 4.0])
        };
        assert!(!told(&poles, &other));
    }

    #[test]
    fn the_answer_is_paid_for_and_stops() {
        let (w, asked) = (
            wall(&section(1.1e-5, -1.0), 4, [false; 3]),
            from_edge([2.0, 4.0]),
        );
        let mut all = Budget::unlimited();
        let never = Stop::new();
        assert!(matches!(
            asked.only_part(&w, false, &mut all, &never),
            Ok(true)
        ));
        let cost = all.used();
        let exact = asked.only_part(&w, false, &mut Budget::new(cost), &never);
        assert!(matches!(exact, Ok(true)));
        for short in 1..=cost {
            let got = asked.only_part(&w, false, &mut Budget::new(cost - short), &never);
            assert!(matches!(got, Err(Halt::Exhausted)), "{short}");
        }
        let stop = Stop::new();
        stop.set();
        let got = asked.only_part(&w, false, &mut Budget::unlimited(), &stop);
        assert!(matches!(got, Err(Halt::Cancelled)));
    }
}
