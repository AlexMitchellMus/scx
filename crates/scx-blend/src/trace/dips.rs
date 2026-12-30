// Written for solidcorex. Apache-2.0.
//! Where a rail on a plane face runs over the face's edges and back between two of its knots (row
//! `PF12016`): the stored rail read against the edges themselves, so that neither the length it is
//! off the face for nor the way a circle is divided into edges matters.
//!
//! Where the meetings with an edge are proved to be all of them ([`scx_curve::Meetings::proved`]), they
//! bound the stretches. Where they are not (the two run together, or touch at a small angle), they are
//! put aside and the rail is halved against the edge until every piece is proved apart from it or
//! proved within the tolerance of it all along ([`beside`]): nothing is searched for there, so nothing
//! is missed. An edge that [`MOST`] pieces do not tell is a doubt, and the round is refused.

use std::sync::Arc;

use scx_brep::{EdgeId, EdgeShape, Face, UvSide};
use scx_curve::{Curve, CurveError, Line, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};

use super::side_told_within;
use crate::TraceError;

/// The most pieces of a rail read against one edge. A crossing takes two for each halving down to the
/// tolerance, about fifty; a touch or a run beside the edge some hundreds.
pub(super) const MOST: usize = 4096;

/// The places of a passage that are looked at, as shares of it: the middle first. A passage's depth is
/// nought at its ends, and a corner of the face may lie anywhere between.
pub(super) const PLACES: [f64; 7] = [0.5, 0.25, 0.75, 0.125, 0.375, 0.625, 0.875];

/// The stretches of the rail's span, in its order, that run past no edge of the plane face `face` and
/// are not read on the face at their middle: off it, or not told. One whose
/// whole curve, not its chord, is proved within a tenth of the tolerance of its middle is one place of
/// an edge read twice, as where the rail goes over a corner of two edges: it is no stretch, since no
/// point of it is further than a fifth of the tolerance from where the rail is at an edge. The rail is the cubic with the control
/// points `controls` in the face's parameters, `own` tells the edge it is the rail of. The span's two
/// ends bound stretches as the edges do. None where the rail comes to no edge: it is then on one side
/// all along, which its ends tell.
/// perf: a unit an edge of the face before its box is read; the meetings of each edge whose box the rail
/// comes to, and where they are not proved a unit a piece and what the proofs ask; the region and the look at the middle of each
/// stretch, on the face or off it
///
/// # Errors
///
/// [`TraceError::RegionUnproved`] where an edge is not told in `most` pieces, or the rail has no curve;
/// the budget's and the stop's.
pub(super) fn passages(
    face: Face<'_>,
    own: impl Fn(EdgeId) -> bool,
    controls: [Point2; 4],
    (tol, most): (f64, usize),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<[f64; 2]>, TraceError> {
    let untold = || TraceError::RegionUnproved { face: face.id() };
    let mut out = Vec::new();
    // a plane's points are affine in its parameters: these are the stored rail's own
    let points = controls.map(|c| face.surface().point(c));
    let hull = Extent3d::hull(points).ok_or_else(untold)?;
    // the whole span, not its chord, is within a tenth of the tolerance of its ends, which the march reads
    if hull.min().distance(hull.max()) <= 0.1 * tol {
        return Ok(out);
    }
    let near = hull.expanded(tol).ok_or_else(untold)?;
    let rail = stored_rail(points, 0.1 * tol).ok_or_else(untold)?;
    let whole = Extent1d::new(0.0, 1.0).ok_or_else(untold)?;
    let mut held: Vec<[f64; 2]> = Vec::new();
    for u in face.loops().flat_map(scx_brep::Loop::uses) {
        #[cfg(test)]
        super::sets_the_stop(stop, budget.used());
        stop.check()?;
        budget.charge(1)?;
        let e = u.edge();
        if own(e.id()) || e.bounding_box().is_some_and(|b| b.are_disjoint(&near, 0.0)) {
            continue;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let found = match rail.meetings(whole, curve, *interval, tol, budget, stop) {
            Ok(got) if got.proved && got.owed.is_none() => {
                held.extend(got.meets.iter().map(|m| match m {
                    Meeting::Point { t, .. } => [t[0], t[0]],
                    Meeting::Overlap { over, .. } => [over[0].min(), over[0].max()],
                }));
                continue;
            }
            Err(e @ (CurveError::Exhausted(_) | CurveError::Stopped)) => Err(e),
            _ => beside(&rail, curve, *interval, (tol, most), budget, stop),
        };
        match found {
            Ok(got) => held.extend(got.ok_or_else(untold)?),
            Err(CurveError::Exhausted(x)) => return Err(TraceError::Exhausted(x)),
            Err(CurveError::Stopped) => return Err(TraceError::Stopped),
            Err(_) => return Err(untold()),
        }
    }
    if held.is_empty() {
        return Ok(out);
    }
    held.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let mut from = 0.0_f64;
    for [lo, hi] in held.into_iter().chain([[1.0, 1.0]]) {
        budget.charge(1)?;
        let mid = 0.5 * (from + lo);
        if from < lo && !rail.stays_within(from, lo, rail.point(mid), 0.1 * tol) {
            let side = side_told_within(face, cubic_at(controls, mid), budget, stop)?;
            if side != Some(UvSide::Inside) {
                out.push([from, lo]);
            }
        }
        from = from.max(hi);
    }
    Ok(out)
}

/// The stretches of `rail`, over 0 to 1, that are not proved apart from `edge` over `on`: each is proved
/// within `tol` of it all along. `None` where more than `most` pieces are read before all are told.
fn beside(
    rail: &Curve,
    edge: &Curve,
    on: Extent1d,
    (tol, most): (f64, usize),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<[f64; 2]>>, CurveError> {
    let mut out: Vec<[f64; 2]> = Vec::new();
    let mut left = vec![[0.0, 1.0]];
    let mut read = 0;
    while let Some([a, b]) = left.pop() {
        #[cfg(test)]
        super::sets_the_stop(stop, budget.used());
        stop.check()?;
        budget.charge(1)?;
        read += 1;
        let mid = 0.5 * (a + b);
        let Some(piece) = Extent1d::new(a, b).filter(|_| read <= most && a < mid && mid < b) else {
            return Ok(None);
        };
        if rail.proved_apart_within(piece, edge, on, Length::ZERO, budget, stop)? {
            continue;
        }
        if rail.proved_near(&piece, edge, &on, tol, &[], budget, stop)? {
            match out.last_mut() {
                Some(last) if last[1] >= a => last[1] = b,
                _ => out.push([a, b]),
            }
            continue;
        }
        left.extend([[mid, b], [a, mid]]);
    }
    Ok(Some(out))
}

/// Where a rail's foot is against its face.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Place {
    /// Inside its region.
    On,
    /// At an edge of it, within the tolerance.
    Held,
    /// Off it by more than that.
    Off,
    /// The region does not tell, and no edge is near.
    Untold,
}

/// What the places of a stretch say of it ([`first_off`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Stretch<T> {
    /// It is on the face, or held at its edges.
    On,
    /// It is off the face, with what was read at the first place that is.
    Off(T),
    /// A place is not told and no other speaks for it.
    Untold,
}

/// The first of the places `at` of one stretch of [`passages`] that `look` reads as off the face, with
/// what it read there. A stretch passes no edge, so one place on the face speaks for all of it; one held says nothing of the
/// others.
///
/// # Errors
///
/// The one `look` gives.
pub(super) fn first_off<T, E>(
    at: impl Iterator<Item = f64>,
    mut look: impl FnMut(f64) -> Result<(T, Place), E>,
) -> Result<Stretch<T>, E> {
    let mut told = true;
    for t in at {
        match look(t)? {
            (_, Place::On) => return Ok(Stretch::On),
            (read, Place::Off) => return Ok(Stretch::Off(read)),
            (_, Place::Held) => {}
            (_, Place::Untold) => told = false,
        }
    }
    Ok(if told { Stretch::On } else { Stretch::Untold })
}

/// The cubic with the control points `c` at `s` of its range.
fn cubic_at(c: [Point2; 4], s: f64) -> Point2 {
    let [a, b, c, d] = c;
    let mix = |p: Point2, q: Point2| p + (q - p) * s;
    let [p, q, r] = [mix(a, b), mix(b, c), mix(c, d)];
    mix(mix(p, q), mix(q, r))
}

/// The cubic with the control points `points`, over 0 to 1: a line where they stand on one, evenly,
/// within `tol`. One whose ends are near each other is a cubic all the same. `None` where it has no
/// knots or is not finite.
fn stored_rail(points: [Point3; 4], tol: f64) -> Option<Curve> {
    let [p, q, r, s] = points;
    let along = s - p;
    let third = |k: f64| p + along * (k / 3.0);
    if along.length() > tol && q.distance(third(1.0)) <= tol && r.distance(third(2.0)) <= tol {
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

    use super::super::stopped_at;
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

    /// The control points of a rail along x at `y`, from x = 40 to x = 60, in the parameters of `f`.
    fn rail_at(f: Face<'_>, y: f64) -> [Point2; 4] {
        [0.0, 1.0, 2.0, 3.0].map(|k| {
            let p = Point3::new(40.0 + 20.0 * k / 3.0, y, 10.0);
            let scx_surface::Surface::Plane(s) = f.surface() else {
                panic!("a plane")
            };
            let d = p - s.frame().origin();
            q(d.dot(*s.frame().x()), d.dot(*s.frame().y()))
        })
    }

    /// The middles of the passages of a rail along x at `y`, from x = 40 to x = 60, on the plate's top.
    fn along(b: &Brep, y: f64, budget: &mut Budget, stop: &Stop) -> Result<Vec<f64>, TraceError> {
        let f = top(b);
        let at = rail_at(f, y);
        let got = passages(f, |_| false, at, (TOL, MOST), budget, stop)?;
        Ok(got.iter().map(|[a, b]| 0.5 * (a + b)).collect())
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
            // a touch is no passage; a place there may be given, for the station to be held
            let got = free(&b, 1.0);
            assert!(
                got.len() <= 1 && got.iter().all(|s| (s - 0.5).abs() < 1e-3),
                "{got:?}"
            );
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

    /// A rail along one edge of an opening, then through the opening past the edge's end. The meetings
    /// with the edge it runs along are not proved to be all of them: the pieces tell it. Fewer pieces
    /// than that takes are a doubt, by name, never a face without a passage.
    #[test]
    fn an_edge_that_is_not_told_is_a_doubt() {
        let c = [
            [44.0, 5.0],
            [48.0, 5.0],
            [48.0, 4.0],
            [56.0, 4.0],
            [56.0, 8.0],
            [44.0, 8.0],
        ]
        .map(|[x, y]| q(x, y));
        let b = plate(vec![
            (0..c.len())
                .map(|k| Segment::line(c[k], c[(k + 1) % c.len()]))
                .collect(),
        ]);
        let line = [40.0, 60.0].map(|x| Point3::new(x, 5.0, 10.0));
        let rail = Curve::Line(Line::through(line[0], line[1]).unwrap());
        let whole = Extent1d::new(0.0, 1.0).unwrap();
        let mut doubts = 0;
        for e in top(&b)
            .loops()
            .flat_map(scx_brep::Loop::uses)
            .map(scx_brep::Use::edge)
        {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("a curve")
            };
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let got = (rail.meetings(whole, curve, *interval, TOL, &mut budget, &stop)).unwrap();
            if !got.proved || got.owed.is_some() {
                doubts += 1;
                let runs = beside(&rail, curve, *interval, (TOL, MOST), &mut budget, &stop);
                let [[lo, hi]] = runs.unwrap().unwrap()[..] else {
                    panic!("one run")
                };
                assert!(
                    (lo - 0.2).abs() < 1e-5 && (hi - 0.4).abs() < 1e-5,
                    "{lo} {hi}"
                );
            }
        }
        assert_eq!(doubts, 1);
        let ask = |most: usize| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let at = rail_at(top(&b), 5.0);
            passages(top(&b), |_| false, at, (TOL, most), &mut budget, &stop)
        };
        for most in [0, 1, 8] {
            let got = ask(most);
            assert!(
                matches!(got, Err(TraceError::RegionUnproved { .. })),
                "{most}: {got:?}"
            );
        }
        let got = ask(MOST).unwrap();
        let [.., [lo, hi]] = got[..] else {
            panic!("the passage")
        };
        assert!(
            (lo - 0.4).abs() < 1e-5 && (hi - 0.8).abs() < 1e-5,
            "{got:?}"
        );
    }

    /// The pieces find what the meetings do, at a touch, two resolutions past it and well over it.
    #[test]
    fn the_pieces_and_the_meetings_agree() {
        let o = Point3::new(50.0, 9.0, 10.0);
        let frame = Frame::new(o, scx_num::vector3d::Vec3::Z, scx_num::vector3d::Vec3::X).unwrap();
        let circle = scx_curve::Circle::new(frame, Length::from_mm(8.0), Sense::Forward).unwrap();
        let circle = Curve::Circle(circle);
        let on = Extent1d::new(0.0, core::f64::consts::TAU).unwrap();
        for (y, off) in [
            (0.9, None),
            (1.0, Some(0.0)),
            (1.000_02, Some(1.0)),
            (3.0, Some(1.0)),
        ] {
            let line = [40.0, 60.0].map(|x| Point3::new(x, y, 10.0));
            let rail = Curve::Line(Line::through(line[0], line[1]).unwrap());
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let got = beside(&rail, &circle, on, (TOL, MOST), &mut budget, &stop);
            let got = got.unwrap().unwrap();
            let runs = off.map_or(0, |off: f64| if off > 0.0 { 2 } else { 1 });
            assert_eq!(got.len(), runs, "{y}: {got:?}");
            if let [a, b] = got[..] {
                let half = (64.0_f64 - (9.0 - y) * (9.0 - y)).sqrt() / 20.0;
                for (run, x) in [(a, 0.5 - half), (b, 0.5 + half)] {
                    assert!(run[0] <= x && x <= run[1], "{y}: {got:?} at {x}");
                }
            }
        }
    }

    /// A rail over the end that two edges of the face's rim share is met there by each of them, a rounding
    /// apart or none: one place, not a stretch with a side to be read.
    #[test]
    fn a_corner_of_two_edges_is_one_place() {
        for x in [44.0, 43.999_999_999, 47.123_456_789] {
            for tip in [1.0, 1.7] {
                let c = [[x, 5.0], [52.0, tip], [52.0, 9.0]].map(|[x, y]| q(x, y));
                let b = plate(vec![
                    (0..3)
                        .map(|k| Segment::line(c[k], c[(k + 1) % 3]))
                        .collect(),
                ]);
                // in over the corner, out over the far side
                let got = free(&b, 5.0);
                assert_eq!(got.len(), 1, "{x} {tip}: {got:?}");
                assert!(
                    (got[0] - (0.5 * (x + 52.0) - 40.0) / 20.0).abs() < 1e-5,
                    "{got:?}"
                );
            }
        }
    }

    /// One place on the face speaks for a stretch and one off it is its station; places held at an
    /// edge leave it, and one not told is a doubt unless another speaks.
    #[test]
    fn a_side_that_is_not_told_is_a_doubt() {
        use Place::{Held, Off, On, Untold};
        let read = |places: &[Place]| {
            let mut left = places.iter();
            first_off(PLACES.into_iter().take(places.len()), |t| {
                Ok::<_, ()>((t, *left.next().unwrap()))
            })
            .unwrap()
        };
        assert_eq!(read(&[On]), Stretch::On);
        assert_eq!(read(&[Off]), Stretch::Off(0.5));
        assert_eq!(read(&[Held, Held, Off]), Stretch::Off(0.75));
        assert_eq!(read(&[Held; 7]), Stretch::On);
        assert_eq!(read(&[Untold, Off]), Stretch::Off(0.25));
        assert_eq!(read(&[Untold, Held, On]), Stretch::On);
        assert_eq!(read(&[Untold; 7]), Stretch::Untold);
        assert_eq!(read(&[Held, Untold, Held]), Stretch::Untold);
    }

    /// A rail that starts at an edge, within the tolerance, and one that ends there: the span's end
    /// bounds the passage. And a bent one whose ends are one point, off the face between.
    #[test]
    fn a_passage_from_the_spans_end() {
        let ring = |c: &[Point2]| {
            (0..c.len())
                .map(|k| Segment::line(c[k], c[(k + 1) % c.len()]))
                .collect::<Vec<_>>()
        };
        let b = plate(vec![ring(&[
            q(40.0, 5.0),
            q(40.0, 15.0),
            q(70.0, 15.0),
            q(70.0, 5.0),
        ])]);
        let f = top(&b);
        let ask = |c: [Point2; 4]| {
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            passages(f, |_| false, c, (TOL, MOST), &mut budget, &stop).unwrap()
        };
        let o = rail_at(f, 0.0)[0] - q(40.0, 0.0);
        let at = |c: [[f64; 2]; 4]| c.map(|[x, y]| q(x, y) + o);
        // from the edge over the corner of the opening and out again below it
        let first = ask(at([
            [45.0, 5.000_005],
            [46.0, 5.1],
            [47.0, 5.1],
            [48.0, 4.8],
        ]));
        assert_eq!(first.len(), 1, "{first:?}");
        assert!(first[0][0] < 1e-3 && first[0][1] < 1.0, "{first:?}");
        let last = ask(at([
            [48.0, 4.8],
            [47.0, 5.1],
            [46.0, 5.1],
            [45.0, 5.000_005],
        ]));
        assert_eq!(last.len(), 1, "{last:?}");
        assert!(last[0][1] > 0.999 && last[0][0] > 0.0, "{last:?}");
        // the two ends of this one are one place, and it is off the face between them
        let loop_ = ask(at([[45.0, 4.9], [44.0, 6.0], [46.0, 6.0], [45.0, 4.9]]));
        assert_eq!(loop_.len(), 1, "{loop_:?}");
        assert!(ask(at([[45.0, 4.9]; 4])).is_empty());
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
