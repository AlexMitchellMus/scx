// Written for solidcorex. Apache-2.0.
//! The common point of a round and its two end faces where one of the three has no implicit
//! form (row `PF9673`: the crease two rounds of a waisted bore meet along, a sampled mitre a
//! recorded distance from both).
//!
//! The solve is Newton's on the three tangent planes ([`common_foot`]). It starts at the
//! crossing of the round with the edge, and nothing holds it to the root beside that start: at a
//! graze a step can pass the nearer root and settle on one farther along the crease. So what it
//! settles on is taken only where it is proved the one common point of the three surfaces' parts
//! round it ([`alone`]) in the whole ball the move stays in, and where it stands on all three as
//! points of space, not only along their normals.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::{Ivl, norm3_upper};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_nurbs_surface::closure::ends_within;
use scx_surface::Surface;

use crate::foot::{Footless, on_surface};

/// The most steps [`common_foot`] takes: each squares what is left of a crossing no more than a
/// zone off.
const STEPS: usize = 12;

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

/// The common point of the round and its two end faces `[round, f0, f1]` near `p`: from `p`, the
/// crossing of the three tangent planes at its feet, again until it stands. `None` where
///
/// - a foot or a normal is not read, or the steps do not settle;
/// - the point is not on all three to a thousandth of `tol`, foot to point (a foot on a net's
///   side can be far off with nothing of it along the normal);
/// - it is farther along the crease than an edge `off` the faces can have put the crossing:
///   twice `off` over the sine the crease meets the round at (so also where the faces are
///   tangent and have no crease there);
/// - another common point is not excluded as near to `p` ([`alone`]).
pub(crate) fn common_foot(
    surfaces: [&Surface; 3],
    p: Point3,
    (off, tol): (f64, f64),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point3>, Footless> {
    let mut x = p;
    let mut last = f64::INFINITY;
    let mut first = None;
    for _ in 0..STEPS {
        // (a spent budget is the caller's to answer)
        budget.charge(1).map_err(Footless::Exhausted)?;
        let mut feet = [Foot::default(); 3];
        for (s, foot) in surfaces.iter().zip(&mut feet) {
            let within = match s {
                Surface::Nurbs(net) => Some(net.domain()),
                _ => None,
            };
            let found = s.invert(x, None, within.as_ref(), budget, stop);
            let Some(found) = on_surface(found)? else {
                return Ok(None);
            };
            let at = found.into_foot().at;
            let Some(normal) = s.normal(at, ABOVE) else {
                return Ok(None);
            };
            *foot = Foot {
                at,
                normal: normal.as_vec(),
                gap: s.point(at) - x,
            };
        }
        let start = *first.get_or_insert(feet);
        let [round, f0, f1] = feet.map(|f| f.normal);
        let [g, g0, g1] = feet.map(|f| f.gap.dot(f.normal));
        let crease = f0.cross(f1);
        let step = (crease * g + f1.cross(round) * g0 + round.cross(f0) * g1) / round.dot(crease);
        let size = step.length();
        if !size.is_finite() {
            return Ok(None);
        }
        let on_all = feet.iter().all(|f| f.gap.length() <= 1e-3 * tol);
        // settled on all three (far off, a step under the zero there can leave it well off them),
        // or no nearer than the feet are read to
        if (on_all && size <= crate::geom::zero_at(x)) || size >= 0.5 * last {
            let sine = round.dot(crease).abs() / crease.length();
            let near = (x - p).length() * sine <= 2.0 * off;
            let taken = on_all && near && (x == p || alone(surfaces, (p, start), (x, feet)));
            return Ok(taken.then_some(x));
        }
        last = size;
        x += step;
    }
    Ok(None)
}

/// A surface's foot of a point: its parameters, the normal there, and the way from the point to
/// it.
#[derive(Clone, Copy)]
struct Foot {
    at: Point2,
    normal: Vec3,
    gap: Vec3,
}

impl Default for Foot {
    fn default() -> Self {
        let none = Vec3::new(0.0, 0.0, 0.0);
        Self {
            at: Point2::new(0.0, 0.0),
            normal: none,
            gap: none,
        }
    }
}

/// Whether `x` (its feet `feet`) is the only point the three surfaces can have in common as near
/// to `p` (its feet `start`) as `x` is, on their parts that run on from those feet.
///
/// On each part, from the feet out to all it has in that ball ([`Part::round`]), a chord `w`
/// between two of its points leaves the plane square to the normal `n_i` at `x`'s foot by no more
/// than `s_i |w|`. Two common points would be such a chord of all three at once, and
/// `w = sum (n_i . w) (n_j x n_k) / det` then gives `|w| <= sum s_i |n_j x n_k| / |det| |w|`: none
/// where that factor is under 1. In intervals throughout, so it is proved, not sampled.
fn alone(
    surfaces: [&Surface; 3],
    (p, start): (Point3, [Foot; 3]),
    (x, feet): (Point3, [Foot; 3]),
) -> bool {
    let lift = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
    let way = |a: Point3, b: Point3| {
        norm3_upper([
            Ivl::difference(a.x, b.x).mag(),
            Ivl::difference(a.y, b.y).mag(),
            Ivl::difference(a.z, b.z).mag(),
        ])
    };
    let travel = way(x, p);
    let n = feet.map(|f| lift(f.normal));
    let [round, f0, f1] = n;
    let det = round.dot(f0.cross(f1));
    let faces = [f0.cross(f1), f1.cross(round), round.cross(f0)];
    let mut all = Ivl::from(0.0);
    for (((s, from), foot), across) in surfaces.iter().zip(start).zip(feet).zip(faces) {
        // from `x`'s foot to anything in the ball round `p` through `x`, and to `p`'s own foot
        let at = s.point(foot.at);
        let reach = [way(at, x), travel, travel, way(s.point(from.at), p)]
            .into_iter()
            .fold(Ivl::from(0.0), |a, b| a + Ivl::from(b))
            .hi;
        let Some(slope) = Part::round(s, foot, from.at, reach) else {
            return false;
        };
        all = all
            + Ivl::from(slope)
                * Ivl::from(norm3_upper([
                    across.x.mag(),
                    across.y.mag(),
                    across.z.mag(),
                ]));
    }
    all.hi < det.mig()
}

/// A surface's part round a foot.
struct Part;

impl Part {
    /// How far a chord between two points of the part of `s` that runs on from `foot` inside the
    /// ball of radius `reach` round it can lean out of the plane square to the foot's normal, as
    /// a share of its length. `None` where that part is not enclosed: the partials are not (an
    /// offset's, a sweep's), they turn too much over the box, the box runs over a side a net
    /// closes at, or the foot or `other`, another foot in the ball, is not in it.
    ///
    /// In the box `|d_k| <= h_k` round the foot, a chord is `w = J d` with `J` in the partials'
    /// enclosure (the mean value, over a box, so convex). With `t_k` the vectors dual to the
    /// partials at the foot and `D = max |d_k| / h_k`, `t_k . w` is `d_k` up to `q h_k D`, so
    /// `D (1 - q) <= max |t_k| / h_k |w|`. The box is made so that a chord from the foot to its
    /// border is longer than `reach`: what lies in the ball beyond the border, on this part,
    /// would have to cross it. A net's own sides end the part, so the box is cut there.
    fn round(s: &Surface, foot: Foot, other: Point2, reach: f64) -> Option<f64> {
        // (a blend's face is its net)
        let s = &*s.exact();
        let jet = s.jet::<1>(foot.at, ABOVE);
        let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
        let (uu, uv, vv) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = uu * vv - uv * uv;
        let dual = [(su * vv - sv * uv) / det, (sv * uu - su * uv) / det];
        let lift = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
        let long = dual.map(|t| norm3_upper([t.x, t.y, t.z]));
        let mid = [foot.at.x, foot.at.y];
        // (never under what a parameter there resolves)
        let mut h = [0.0; 2];
        for ((h, t), m) in h.iter_mut().zip(long).zip(mid) {
            *h = (4.0 * t * reach).max(1e-12 * (1.0 + m.abs()));
        }
        if !h.iter().all(|h| h.is_finite()) {
            return None;
        }
        let mut lo = [mid[0] - h[0], mid[1] - h[1]];
        let mut hi = [mid[0] + h[0], mid[1] + h[1]];
        // the foot's own turn of a direction that repeats
        let domain = s.domain();
        let near = |d: scx_num::domain::ParamDomain, t: f64, m: f64| {
            d.period().map_or(t, |p| t + p * ((m - t) / p).round())
        };
        let other = [
            near(domain.u, other.x, mid[0]),
            near(domain.v, other.y, mid[1]),
        ];
        if let Surface::Nurbs(net) = s {
            let whole = net.domain();
            let ends = [
                (domain.u, ParamAxis::U, whole.x_interval()),
                (domain.v, ParamAxis::V, whole.y_interval()),
            ];
            for ((lo, hi), (d, axis, end)) in lo.iter_mut().zip(&mut hi).zip(ends) {
                if d.period().is_some() || (*lo >= end.min() && *hi <= end.max()) {
                    continue;
                }
                if ends_within(net, axis, reach) {
                    return None;
                }
                (*lo, *hi) = (lo.max(end.min()), hi.min(end.max()));
            }
        }
        let inside = [mid, other]
            .iter()
            .all(|at| (lo.iter().zip(&hi).zip(at)).all(|((lo, hi), t)| lo <= t && t <= hi));
        if !inside {
            return None;
        }
        let over = Extent2d::from_bounds(lo[0], lo[1], hi[0], hi[1])?;
        let j = s.swept_jet_over(over)?;
        let partials = [j.su, j.sv];
        // the most a row of `t_k . J - 1` in the box's own units adds up to
        let mut q = 0.0_f64;
        for ((k, t), hk) in dual.into_iter().enumerate().zip(h) {
            let mut row = Ivl::from(0.0);
            for ((i, d), hi) in partials.into_iter().enumerate().zip(h) {
                let kept = lift(t).dot(d) - Ivl::from(if i == k { 1.0 } else { 0.0 });
                row = row + Ivl::from(kept.mag()) * Ivl::from(hi);
            }
            q = q.max((row / Ivl::from(hk)).hi);
        }
        // `D <= 1/4 / (1 - q)` in the ball: under 1, so short of the border
        if q > 0.5 {
            return None;
        }
        let most = (Ivl::from(long[0]) / Ivl::from(h[0]))
            .hi
            .max((Ivl::from(long[1]) / Ivl::from(h[1])).hi);
        let n = lift(foot.normal);
        let lean = (partials.into_iter().zip(h)).fold(Ivl::from(0.0), |a, (d, h)| {
            a + Ivl::from(n.dot(d).mag()) * Ivl::from(h)
        });
        Some((lean * Ivl::from(most) / (Ivl::from(1.0) - Ivl::from(q))).hi)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::frame::Frame;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::Plane;

    const TOL: f64 = 5e-6;
    const OFF: f64 = 4e-6;

    fn plane(at: [f64; 3], normal: Vec3) -> Surface {
        let [x, y, z] = at;
        let other = Vec3::new(normal.y, normal.z, normal.x);
        Surface::Plane(Plane::new(
            Frame::new(Point3::new(x, y, z), normal, other).unwrap(),
        ))
    }

    /// The clamped net, linear in `v`, of `rows`: each a point at `v = 0` and one at `v = 1`.
    fn net(rows: &[[[f64; 3]; 2]], [from, to]: [f64; 2]) -> Surface {
        let n = rows.len() - 1;
        let u = KnotVector::new(n, [vec![from; n + 1], vec![to; n + 1]].concat()).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = Net::new(rows.len(), 2, rows.concat()).unwrap();
        Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(u, v, points, None).unwrap(),
        ))
    }

    fn solve(surfaces: [&Surface; 3], p: Point3) -> Option<Point3> {
        common_foot(
            surfaces,
            p,
            (OFF, TOL),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    }

    /// `(a t, y, d (1 - 2t/3) (1 - t^2))` over `-2 <= t <= 2`, `-1 <= y <= 1`: the graph of
    /// review 1320E, its cubic's control heights by blossoming. It meets the line `y = z = 0` at
    /// `t = -1`, `1` and `1.5`.
    fn graph(a: f64, d: f64) -> Surface {
        // the blossom of 1 - 2t/3 - t^2 + 2t^3/3
        let height = |r: f64, s: f64, t: f64| {
            1.0 - 2.0 * (r + s + t) / 9.0 - (r * s + s * t + t * r) / 3.0 + 2.0 * r * s * t / 3.0
        };
        let rows = [
            [-2.0, -2.0, -2.0],
            [-2.0, -2.0, 2.0],
            [-2.0, 2.0, 2.0],
            [2.0; 3],
        ]
        .map(|[r, s, t]| {
            let (x, z) = (a * (r + s + t) / 3.0, d * height(r, s, t));
            [[x, -1.0, z], [x, 1.0, z]]
        });
        net(&rows, [-2.0, 2.0])
    }

    /// Review 1320E: from `t = 0` the first tangent plane lands on `t = 1.5`, past the nearer
    /// roots at `-1` and `1`, on all three surfaces and within what the edge's record admits. It
    /// is not taken. From beside the root at `1`, that root is.
    #[test]
    fn a_root_past_a_nearer_one_is_not_taken() {
        let d = 3e-6;
        let faces = [
            plane([0.0; 3], Vec3::new(0.0, 1.0, 0.0)),
            plane([0.0; 3], Vec3::new(0.0, 0.0, 1.0)),
        ];
        for a in [0.001, 0.01, 0.1] {
            let round = graph(a, d);
            let at = round.point(Point2::new(1.0, 0.5));
            assert!((at - Point3::new(a, 0.0, 0.0)).length() < 1e-15, "{at:?}");
            let on = [&round, &faces[0], &faces[1]];
            assert_eq!(solve(on, Point3::new(0.0, 0.0, d)), None, "{a}");
            let near = solve(on, Point3::new(1.002 * a, 0.0, 0.0)).unwrap();
            assert!((near.x - a).abs() < 1e-3 * a, "{a}: {near:?}");
        }
    }

    /// The net's side stands 0.01 short of the crossing: what is left lies across its normal, so
    /// the steps end there, a hundredth off it. Not taken, at home or 2^35 along `x`, where a step
    /// of 0.034 already counts as none. A net that reaches the crossing gives it at both.
    #[test]
    fn a_crossing_past_a_nets_side_is_not_taken() {
        for x in [0.0, 34_359_738_368.0] {
            let faces = [
                plane([x, 0.0, 0.0], Vec3::new(0.0, 1.0, 0.0)),
                plane([x, 0.0, 0.0], Vec3::new(0.0, 0.0, 1.0)),
            ];
            let wall = |from: f64| {
                net(
                    &[
                        [[x, from, -1.0], [x, from, 1.0]],
                        [[x, 1.0, -1.0], [x, 1.0, 1.0]],
                    ],
                    [0.0, 1.0],
                )
            };
            let p = Point3::new(x, 1e-6, 1e-6);
            let (short, whole) = (wall(0.01), wall(-1.0));
            assert_eq!(solve([&short, &faces[0], &faces[1]], p), None, "{x}");
            let got = solve([&whole, &faces[0], &faces[1]], p).unwrap();
            assert!((got - Point3::new(x, 0.0, 0.0)).length() < 5e-9, "{got:?}");
        }
    }

    /// A round of radius 1 as its net across a crease that leans 0.17 to it, `off` from the
    /// start: the case of `PF9673`, its one crossing taken.
    #[test]
    fn a_crossing_with_nothing_near_it_is_taken() {
        let (s, c) = (0.17_f64, (1.0 - 0.17_f64 * 0.17).sqrt());
        let round = net(
            &[
                [[-1.0, -1.0, 0.5], [-1.0, 1.0, 0.5]],
                [[0.0, -1.0, -0.5], [0.0, 1.0, -0.5]],
                [[1.0, -1.0, 0.5], [1.0, 1.0, 0.5]],
            ],
            [0.0, 1.0],
        );
        let faces = [
            plane([0.0; 3], Vec3::new(0.0, 1.0, 0.0)),
            plane([0.0; 3], Vec3::new(-s, 0.0, c)),
        ];
        let p = Point3::new(1e-5 * c, 0.0, 1e-5 * s + 1e-6);
        let got = solve([&round, &faces[0], &faces[1]], p).unwrap();
        assert!(
            (got - Point3::new(0.0, 0.0, 0.0)).length() < 1e-12,
            "{got:?}"
        );
    }
}
