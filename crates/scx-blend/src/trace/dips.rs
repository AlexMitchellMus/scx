// Written for solidcorex. Apache-2.0.
//! Where a rail on a plane face runs over the face's edges and back between two of its knots (row
//! `PF12016`): the stored rail met with the edges themselves, so that neither the length it is off
//! the face for nor the way a circle is divided into edges matters.

use std::sync::Arc;

use scx_brep::{EdgeId, EdgeShape, Face, UvSide};
use scx_curve::{Curve, CurveError, Line, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};

use super::side_told_within;
use crate::TraceError;

/// The shares of the rail's span, in its order, that lie half way between two of its meetings with
/// the edges of the plane face `face` and off the face there: the rail is the cubic with the control
/// points `controls` in the face's parameters, `own` tells the edge it is the rail of. A share is
/// where the stored rail is off the face: its station is still to be read.
/// perf: a unit an edge of the face before its box is read; the meetings of each edge whose box the
/// rail comes to; the region and the look at it for each place between two meetings, on the face or
/// off it
///
/// # Errors
///
/// The budget's and the stop's.
pub(super) fn passages(
    face: Face<'_>,
    own: impl Fn(EdgeId) -> bool,
    controls: [Point2; 4],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<f64>, TraceError> {
    let mut out = Vec::new();
    // a plane's points are affine in its parameters: these are the stored rail's own
    let points = controls.map(|c| face.surface().point(c));
    let (Some(rail), Some(whole), Some(near)) = (
        stored_rail(points, 0.1 * tol),
        Extent1d::new(0.0, 1.0),
        Extent3d::hull(points).and_then(|h| h.expanded(tol)),
    ) else {
        return Ok(out);
    };
    let mut met: Vec<f64> = Vec::new();
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        #[cfg(test)]
        super::centre::sets_the_stop(stop, budget.used());
        stop.check()?;
        budget.charge(1)?;
        let e = u.edge();
        if own(e.id()) || e.bounding_box().is_some_and(|b| b.are_disjoint(&near, 0.0)) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let got = match rail.meetings(whole, curve, *interval, tol, budget, stop) {
            Ok(got) => got,
            Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(TraceError::Stopped),
            Err(_) => continue,
        };
        for m in got.meets {
            match m {
                Meeting::Point { t, .. } => met.push(t[0]),
                Meeting::Overlap { over, .. } => met.extend([over[0].min(), over[0].max()]),
            }
        }
    }
    met.sort_by(f64::total_cmp);
    for w in met.windows(2) {
        let &[p, q] = w else { continue };
        // two edges met at one place, where they join
        if rail.point(p).distance(rail.point(q)) <= tol {
            continue;
        }
        let share = 0.5 * (p + q);
        let side = side_told_within(face, cubic_at(controls, share), budget, stop)?;
        if side == Some(UvSide::Outside) {
            out.push(share);
        }
    }
    Ok(out)
}

/// The cubic with the control points `c` at `s` of its range.
fn cubic_at(c: [Point2; 4], s: f64) -> Point2 {
    let [a, b, c, d] = c;
    let mix = |p: Point2, q: Point2| p + (q - p) * s;
    let [p, q, r] = [mix(a, b), mix(b, c), mix(c, d)];
    mix(mix(p, q), mix(q, r))
}

/// The cubic with the control points `points`, over 0 to 1: a line where they stand on one, evenly,
/// within `tol`. `None` where it has no length or is not finite.
fn stored_rail(points: [Point3; 4], tol: f64) -> Option<Curve> {
    let [p, q, r, s] = points;
    let along = s - p;
    let len = along.length();
    if !(len.is_finite() && len > tol) {
        return None;
    }
    let third = |k: f64| p + along * (k / 3.0);
    if q.distance(third(1.0)) <= tol && r.distance(third(2.0)) <= tol {
        return Line::through(p, s).ok().map(Curve::Line);
    }
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).ok()?;
    let held = points.iter().map(|p| [p.x, p.y, p.z]).collect();
    let cubic = NurbsCurve::new(knots, held, None).ok()?;
    Some(Curve::Nurbs(Arc::new(cubic)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

    use scx_brep::{Brep, Document};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_testkit::bodies::made::{self, Region, Segment, Span};

    use super::super::centre::stopped_at;
    use super::*;

    const TOL: f64 = 1e-5;

    fn q(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    /// The circle of radius `r` round `o` as the edges between the angles `at` (in turns).
    fn round(o: Point2, r: f64, at: &[f64]) -> Vec<Segment> {
        let place = |k: usize| {
            let (sin, cos) = fmath::sin_cos(-at[k % at.len()] * core::f64::consts::TAU);
            q(o.x + r * cos, o.y + r * sin)
        };
        (0..at.len())
            .map(|k| Segment::arc(o, place(k), place(k + 1), Sense::Reversed))
            .collect()
    }

    /// A plate of 100 by 60 by 10 with the openings `inner`.
    fn plate(inner: Vec<Vec<Segment>>) -> Brep {
        let doc = Document::default();
        let corners = [q(0.0, 0.0), q(100.0, 0.0), q(100.0, 60.0), q(0.0, 60.0)];
        let outer = (0..4).map(|k| Segment::line(corners[k], corners[(k + 1) % 4]));
        let region = Region::new(outer.collect(), inner, doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
        made::extrude(&region, &Frame::WORLD, span, &doc)
            .unwrap()
            .body
    }

    fn top(b: &Brep) -> Face<'_> {
        b.faces()
            .find(|f| {
                let b = f.bounding_box().unwrap();
                b.min().z > 9.0
            })
            .unwrap()
    }

    /// The passages of a rail along x at `y`, from x = 40 to x = 60, on the plate's top.
    fn along(b: &Brep, y: f64, budget: &mut Budget, stop: &Stop) -> Result<Vec<f64>, TraceError> {
        let f = top(b);
        let at = [0.0, 1.0, 2.0, 3.0].map(|k| {
            let p = Point3::new(40.0 + 20.0 * k / 3.0, y, 10.0);
            let scx_surface::Surface::Plane(s) = f.surface() else {
                panic!("a plane")
            };
            let d = p - s.frame().origin();
            q(d.dot(*s.frame().x()), d.dot(*s.frame().y()))
        });
        passages(f, |_| false, at, TOL, budget, stop)
    }

    fn free(b: &Brep, y: f64) -> Vec<f64> {
        along(b, y, &mut Budget::unlimited(), &Stop::new()).unwrap()
    }

    /// A rail that runs two resolutions into a round opening is off the face there for a five
    /// hundredth of its span: found however the circle is divided, an edge's end in the passage or
    /// beside it.
    #[test]
    fn how_a_circle_is_divided_changes_nothing() {
        for at in [
            &[0.0, 0.5][..],
            &[0.25, 0.75],
            &[0.2, 0.25, 0.3],
            &[0.249, 0.2505, 0.6],
        ] {
            let b = plate(vec![round(q(50.0, 9.0), 8.0, at)]);
            for (y, off) in [(0.9, false), (1.000_02, true), (1.002, true), (4.0, true)] {
                let got = free(&b, y);
                assert_eq!(got.len(), usize::from(off), "{at:?} at {y}: {got:?}");
                assert!(got.iter().all(|s| (s - 0.5).abs() < 1e-3), "{got:?}");
            }
        }
    }

    /// The corner of a straight opening, and two openings one after the other.
    #[test]
    fn a_corner_and_two_openings() {
        let ring = |c: &[Point2]| {
            (0..c.len())
                .map(|k| Segment::line(c[k], c[(k + 1) % c.len()]))
                .collect::<Vec<_>>()
        };
        let b = plate(vec![ring(&[q(50.0, 1.0), q(47.0, 8.0), q(53.0, 8.0)])]);
        assert!(free(&b, 0.999).is_empty());
        assert_eq!(free(&b, 1.000_1).len(), 1);
        let two = [44.0, 55.0].map(|x| round(q(x, 5.0), 4.0, &[0.25, 0.75]));
        let got = free(&plate(two.into()), 1.001);
        assert_eq!(got.len(), 2);
        assert!(got[0] < 0.25 && got[1] > 0.7, "{got:?}");
    }

    /// Every edge of the face is paid for before its box is read, on a miss too: twice the
    /// openings take about twice the work, no smaller grant gets through, and a stop ends it at the
    /// next edge.
    #[test]
    fn a_perforated_face_is_paid_for() {
        let cost = [24, 48].map(|n: u32| {
            let far = (0..n).map(|k| {
                let (i, j) = (f64::from(k % 24), f64::from(k / 24));
                round(q(4.0 + 4.0 * i, 30.0 + 4.0 * j), 1.0, &[0.0, 0.5])
            });
            let near = round(q(50.0, 9.0), 8.0, &[0.0, 0.5]);
            let b = plate(core::iter::once(near).chain(far).collect());
            let spent = |y: f64| {
                let mut all = Budget::unlimited();
                let got = along(&b, y, &mut all, &Stop::new()).unwrap();
                (got.len(), all.used())
            };
            // the rail comes to no edge: the uses alone
            let (none, miss) = spent(0.5);
            assert_eq!((none, miss), (0, u64::from(2 * n) + 6));
            let (one, hit) = spent(1.001);
            assert_eq!(one, 1);
            // the meetings, the region and the look at the place between them
            assert!(hit > 2 * miss, "{hit} for {miss}");
            for (y, whole) in [(0.5, miss), (1.001, hit)] {
                for grant in (0..12).map(|k| whole * k / 12).chain([whole - 1]) {
                    let got = along(&b, y, &mut Budget::new(grant), &Stop::new());
                    assert!(matches!(got, Err(TraceError::Exhausted(_))), "{y}: {grant}");
                }
                assert!(along(&b, y, &mut Budget::new(whole), &Stop::new()).is_ok());
                for at in [0, whole / 2, whole - 1] {
                    let mut budget = Budget::unlimited();
                    let got = stopped_at(at, |stop| along(&b, y, &mut budget, stop));
                    assert!(matches!(got, Err(TraceError::Stopped)), "{y}: {at}");
                    assert!(budget.used() <= whole, "{y}: {at}");
                }
            }
            [miss, hit]
        });
        for k in 0..2 {
            assert!(2 * cost[1][k] > 3 * cost[0][k], "{cost:?}");
        }
    }
}
