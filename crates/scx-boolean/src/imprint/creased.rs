// Written for solidcorex. Apache-2.0.
//! The plane the walk round a vertex on a crease of its face is seen in (PF12978).
//!
//! A net may bend sharply along one of its own lines: where it closes on itself (the wall of an
//! outline drawn as one spline from a corner back to it) or at a knot repeated to its degree. The
//! two sides have a normal each there. Seen along the one side's, the other side folds back over it
//! as soon as they part by a quarter turn or more, and the half-edges on it come out in the wrong
//! order. Seen along the middle of the two, either side leans by half the angle between them, less
//! than a quarter turn, so the face is seen one to one and its half-edges in their own order,
//! however sharp the crease.

use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::TIE;

/// A line of the chart the surface may bend sharply across: its place on either side, and the side.
type Line = [(f64, Approach); 2];

/// How a face is seen from a vertex.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Seen {
    /// No crease passes the vertex: its one normal holds.
    Smooth,
    /// Along this, which every side of the crease faces.
    Along(Vec3),
    /// No direction faces every side: the sides lie back to back.
    Folded,
}

/// The lines of a surface it may bend sharply across.
#[derive(Debug, Default)]
pub(super) struct Creases {
    /// Those of constant u, then those of constant v.
    lines: [Vec<Line>; 2],
}

impl Creases {
    /// Those of `surface`.
    // perf: added work (PF12978): once per traced face on a net, its closure along either
    // direction and a pass over its knots.
    pub(super) fn of(surface: &Surface) -> Self {
        let net = match surface {
            Surface::Nurbs(net) => Some(&**net),
            Surface::Procedural(p) => p.exact_net(),
            _ => None,
        };
        let Some(net) = net else {
            return Self::default();
        };
        let lines = [ParamAxis::U, ParamAxis::V].map(|axis| {
            let knots = net.knot_vector(axis);
            let (lo, hi) = knots.ends();
            let mut lines: Vec<Line> = knots
                .breakpoints()
                .filter(|&(k, times)| lo < k && k < hi && times >= knots.degree())
                .map(|(k, _)| [(k, Approach::Above), (k, Approach::Below)])
                .collect();
            if net.closes(axis) && !net.closes_smoothly(axis) {
                lines.push([(lo, Approach::Above), (hi, Approach::Below)]);
            }
            lines
        });
        Self { lines }
    }

    /// How the face on `surface` is seen from its point `p`, whose uv point is `at`: a line passes
    /// it where the surface at the line, beside `at`, is within `zone` of `p`.
    pub(super) fn seen(&self, surface: &Surface, p: Point3, at: Point2, zone: f64) -> Seen {
        let along = |axis: usize, k: f64| match axis {
            0 => Point2::new(k, at.y),
            _ => Point2::new(at.x, k),
        };
        let sides = |axis: usize, lines: &[Line]| -> Vec<(f64, Approach)> {
            let own = if axis == 0 { at.x } else { at.y };
            lines
                .iter()
                .find(|l| {
                    l.iter()
                        .any(|&(k, _)| (surface.point(along(axis, k)) - p).length() <= zone)
                })
                .map_or_else(|| vec![(own, Approach::Above)], |l| l.to_vec())
        };
        let [us, vs] = [0, 1].map(|i| sides(i, self.lines.get(i).map_or(&[], Vec::as_slice)));
        if us.len() == 1 && vs.len() == 1 {
            return Seen::Smooth;
        }
        let normals: Vec<Vec3> = us
            .iter()
            .flat_map(|&u| vs.iter().map(move |&v| (u, v)))
            .filter_map(|((u, su), (v, sv))| surface.normal(Point2::new(u, v), [su, sv]))
            .map(UnitVec3::as_vec)
            .collect();
        let Some(&first) = normals.first() else {
            return Seen::Smooth;
        };
        if normals.iter().all(|n| (*n - first).length() <= TIE) {
            return Seen::Smooth;
        }
        let sum = normals.iter().fold(Vec3::ZERO, |s, n| s + *n);
        match sum.normalized().map(UnitVec3::as_vec) {
            Some(m) if normals.iter().all(|n| n.dot(m) > TIE) => Seen::Along(m),
            _ => Seen::Folded,
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use std::sync::Arc;

    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};

    use super::*;

    /// The wall of height 1 over the polyline through `at`, one knot at each point.
    fn wall(at: &[[f64; 2]]) -> Surface {
        let last = at.len() - 1;
        let mut knots = vec![0.0];
        knots.extend((0..=last).map(|i| f64::from(u32::try_from(i).unwrap())));
        knots.push(*knots.last().unwrap());
        let points = at.iter().flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]]);
        let net = Net::new(at.len(), 2, points.collect()).unwrap();
        let u = KnotVector::new(1, knots).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    }

    /// How `s` is seen from its point at `u`, half way up.
    fn at(s: &Surface, u: f64) -> Seen {
        let uv = Point2::new(u, 0.5);
        Creases::of(s).seen(s, s.point(uv), uv, 1e-5)
    }

    /// A kite's wall, its sharp corner of about 11 degrees at the ends and one of its two blunt ones at
    /// the first knot: from either both sides are faced, at the ends from either end's place.
    #[test]
    fn a_crease_is_seen_from_the_middle_of_its_sides() {
        let kite = wall(&[
            [10.0, 0.0],
            [0.0, 1.0],
            [-1.0, 0.0],
            [0.0, -1.0],
            [10.0, 0.0],
        ]);
        for u in [0.0, 4.0] {
            let Seen::Along(n) = at(&kite, u) else {
                panic!("a crease at {u}");
            };
            assert!((n - Vec3::X).length() < 1e-12, "{n:?}");
        }
        let Seen::Along(n) = at(&kite, 1.0) else {
            panic!("a crease at the knot");
        };
        for beside in [0.5, 1.5] {
            let side = kite.normal(Point2::new(beside, 0.5), [Approach::Above; 2]);
            assert!(side.unwrap().dot(n) > 0.7);
        }
        assert_eq!(at(&kite, 0.5), Seen::Smooth);
    }

    /// A knot the wall runs straight across is no crease, nor are the ends of an open wall.
    #[test]
    fn a_straight_knot_is_no_crease() {
        let straight = wall(&[[0.0, 0.0], [1.0, 0.0], [3.0, 0.0]]);
        for u in [0.0, 1.0, 2.0] {
            assert_eq!(at(&straight, u), Seen::Smooth);
        }
    }

    /// Two sides on one another have no direction both face.
    #[test]
    fn a_wall_folded_back_on_itself_is_not_seen_along_a_normal() {
        let folded = wall(&[[0.0, 0.0], [1.0, 0.0], [0.0, 0.0]]);
        assert_eq!(at(&folded, 1.0), Seen::Folded);
    }
}
