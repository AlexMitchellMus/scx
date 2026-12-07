// Written for solidcorex. Apache-2.0.
//! A profile loop's runs of arcs of one circle, joined before a revolve turns them so the
//! run gets one wall (the pin's `join_profile_arcs`, #18538, which the pin's Revolve feature
//! takes by default). A revolve joins unless told not to (`RevolveOptions::join_arcs`); the
//! walls are still reported per segment as given, each segment of a run naming the run's wall.

use scx_num::certified::{Bounded, distance, gamma};
use scx_num::fmath;
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Segment, Sense};

/// One segment of a joined loop and the indices of the given segments it stands for, in
/// the loop's order.
#[derive(Debug, Clone, PartialEq)]
pub struct ArcRun {
    /// The segment: a joined run's one arc or whole circle, or a segment as given.
    pub segment: Segment,
    /// The indices, into the loop given, of the segments it stands for (one for a segment
    /// kept as given).
    pub members: Vec<usize>,
}

/// The closed loop `segments` with every segment a run of its own.
pub(crate) fn lone(segments: &[Segment]) -> Vec<ArcRun> {
    segments
        .iter()
        .enumerate()
        .map(|(i, &segment)| ArcRun {
            segment,
            members: vec![i],
        })
        .collect()
}

/// The closed loop `segments` with each run of arcs of one circle that meet end to end (the
/// same centre and sense, the end of one exactly the start of the next) joined into one arc.
/// A loop that is all one such run is its whole circle, seamed at its first arc's start. A run
/// whose arcs turn a whole time or more, other segments, and a lone segment are kept as given.
/// A run may cross the loop's start.
///
/// Arcs join only where they share their circle and meet exactly, as a planar loop's
/// segments share their vertices: the pin's `join_profile_arcs`, which asks the same
/// identical circle. [`join_circle_runs`] is the pin's `join_circle_runs`, which proves the
/// circle and the meetings to a tolerance instead.
///
/// Public for SolidCraft's sweeps (smlib `sweeps`, through the pin's `join_profile_arcs`);
/// a revolve here joins them itself (`RevolveOptions::join_arcs`).
#[must_use]
pub fn join_circle_arcs(segments: &[Segment]) -> Vec<ArcRun> {
    let joins = |i: usize, j: usize| match (segments.get(i), segments.get(j)) {
        (
            Some(&Segment::Arc {
                centre: c0,
                end,
                sense: s0,
                ..
            }),
            Some(&Segment::Arc {
                centre: c1,
                start,
                sense: s1,
                ..
            }),
        ) => c0 == c1 && s0 == s1 && end == start,
        _ => false,
    };
    // Each arc of an exact run is on the first's circle: nothing more to prove.
    runs(segments, true, joins, |_| true)
}

/// The chain `segments` with each run of arcs on one circle, end to end, joined into one arc,
/// as the pin's `join_circle_runs` (#18538) joins a profile's before a straight extrusion
/// (SolidCraft's `smlib_extrude`, at the model's zone): every comparison proved to `res`'s
/// zone, a verdict left undecided by the rounding joining nothing.
///
/// - The chain is closed where its last segment's end meets its first's start, and a run may
///   then cross its start; an open chain's runs end at its ends. (The pin finds a curve
///   list's loops by their meetings; a scx profile's loops are given one by one.)
/// - Two consecutive arcs join where the first's end meets the second's start, their senses
///   agree and their centres and radii (each arc's start from its centre) are within the zone:
///   the pin's `curves_meet` and `arcs_on_one_circle`.
/// - A run is joined only where every arc in it is on the first's circle (centre and radius
///   within the zone) and ends within the zone of that circle, so nothing drifts along it:
///   the pin's `join_arcs`. It refuses a run whose arcs turn a whole time or more.
/// - The joined arc is the first arc's circle from the run's first start to its last end:
///   the run's own vertices, so the segments either side still meet it where they met the
///   run. (The pin ends it at the running angle of the sweeps summed, on the first's circle;
///   its end then lies within the zone of the last arc's.) A closed chain that is all one run
///   is its whole circle, seamed at its first arc's start (PF1043), where the pin seams it at
///   the pieces' shared frame or the middle of the longest: a scx arc has no frame of its own.
///
/// Every other segment, and every run not joined, is kept as given.
#[must_use]
pub fn join_circle_runs(segments: &[Segment], res: Resolution) -> Vec<ArcRun> {
    let tol = res.zone().mm();
    let arc = |i: usize| match segments.get(i) {
        Some(&Segment::Arc {
            centre,
            start,
            end,
            sense,
        }) => Some((lift(centre), lift(start), lift(end), sense)),
        _ => None,
    };
    // Two arcs on one circle: the same sense, centres and radii within the zone.
    let one_circle = |i: usize, j: usize| match (arc(i), arc(j)) {
        (Some((c0, s0, _, d0)), Some((c1, s1, _, d1))) => {
            d0 == d1
                && distance(c0, c1)
                    .at_most(tol)
                    .and(apart(distance(s0, c0), distance(s1, c1)).at_most(tol))
                    .is_yes()
        }
        _ => false,
    };
    let meets = |i: usize, j: usize| match (end_of(segments.get(i)), start_of(segments.get(j))) {
        (Some(e), Some(s)) => distance(lift(e), lift(s)).at_most(tol).is_yes(),
        _ => false,
    };
    let joins = |i: usize, j: usize| one_circle(i, j) && meets(i, j);
    let on_first = |run: &[usize]| {
        let Some(&f) = run.first() else {
            return false;
        };
        let Some((c0, s0, _, _)) = arc(f) else {
            return false;
        };
        let r0 = distance(s0, c0);
        run.iter().all(|&i| {
            one_circle(f, i)
                && arc(i)
                    .is_some_and(|(_, _, e, _)| apart(distance(e, c0), r0).at_most(tol).is_yes())
        })
    };
    let n = segments.len();
    let closed = n > 0 && meets(n - 1, 0);
    runs(segments, closed, joins, on_first)
}

/// The runs of `segments` as `joins` (whether segment `i` goes on into segment `j` on one
/// circle) finds them and `joined` (whether a run of two or more may be one arc) admits them:
/// the walk [`join_circle_arcs`] and [`join_circle_runs`] share. A closed chain's runs may
/// cross its start; a chain that is all one run is its first arc's whole circle.
fn runs(
    segments: &[Segment],
    closed: bool,
    joins: impl Fn(usize, usize) -> bool,
    joined: impl Fn(&[usize]) -> bool,
) -> Vec<ArcRun> {
    let n = segments.len();
    let lone = || lone(segments);
    if n < 2 {
        return lone();
    }
    let wraps = |i: usize| closed && joins((i + n - 1) % n, i);
    if (0..n).all(wraps) {
        let all: Vec<usize> = (0..n).collect();
        if let Some(&Segment::Arc {
            centre,
            start,
            sense,
            ..
        }) = segments.first()
            && turned(segments) < 1.5 * TURN_LIMIT
            && joined(&all)
            && let Some(seam) = (start - centre).normalized()
        {
            // seamed at the first arc's start, the loop's own vertex (PF1043)
            return vec![ArcRun {
                segment: Segment::circle_from(
                    centre,
                    fmath::hypot(start.x - centre.x, start.y - centre.y),
                    seam,
                    sense,
                ),
                members: all,
            }];
        }
        return lone();
    }
    // Start at a segment no run comes into, so runs end at the loop's own seams.
    let begin = (0..n).find(|&i| !wraps(i)).unwrap_or(0);
    let order: Vec<usize> = (0..n).map(|k| (begin + k) % n).collect();
    let mut out = Vec::with_capacity(n);
    let mut k = 0;
    while k < n {
        let mut last = k;
        while let (Some(&a), Some(&b)) = (order.get(last), order.get(last + 1)) {
            if !joins(a, b) {
                break;
            }
            last += 1;
        }
        let members: Vec<usize> = order.get(k..=last).unwrap_or_default().to_vec();
        let run: Vec<Segment> = members
            .iter()
            .filter_map(|&j| segments.get(j).copied())
            .collect();
        match (run.first(), run.last()) {
            (
                Some(&Segment::Arc {
                    centre,
                    start,
                    sense,
                    ..
                }),
                Some(&Segment::Arc { end, .. }),
            ) if run.len() > 1 && turned(&run) < TURN_LIMIT && joined(&members) => {
                out.push(ArcRun {
                    segment: Segment::arc(centre, start, end, sense),
                    members,
                });
            }
            _ => out.extend(members.iter().zip(run).map(|(&i, segment)| ArcRun {
                segment,
                members: vec![i],
            })),
        }
        k = last + 1;
    }
    out
}

/// A planar point on the plane `z = 0`, for the certified distances.
fn lift(p: Point2) -> Point3 {
    Point3::new(p.x, p.y, 0.0)
}

/// `|a - b|` of two certified values: their bounds and the subtraction's rounding.
fn apart(a: Bounded, b: Bounded) -> Bounded {
    let value = (a.value - b.value).abs();
    Bounded {
        value,
        bound: a.bound + b.bound + gamma(1) * value,
    }
}

/// A segment's first end (none for a whole circle, which has no ends to meet).
fn start_of(s: Option<&Segment>) -> Option<Point2> {
    s.filter(|s| !matches!(s, Segment::Circle { .. }))
        .map(Segment::start)
}

/// A segment's last end (none for a whole circle).
fn end_of(s: Option<&Segment>) -> Option<Point2> {
    s.filter(|s| !matches!(s, Segment::Circle { .. }))
        .map(Segment::end)
}

/// A run of arcs turning this far or more (a hair under a whole turn) is not one arc; a
/// whole loop of them, which turns a whole number of times, is its circle only when it turns
/// once (less than one and a half times this).
const TURN_LIMIT: f64 = 2.0 * core::f64::consts::PI - 1e-9;

/// How far a run of arcs of one circle turns, in radians: each arc's own sweep, from its
/// start to its end the way its sense runs, added up.
fn turned(run: &[Segment]) -> f64 {
    let tau = 2.0 * core::f64::consts::PI;
    run.iter()
        .map(|s| match *s {
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let a = fmath::atan2(start.y - centre.y, start.x - centre.x);
                let b = fmath::atan2(end.y - centre.y, end.x - centre.x);
                let d = if sense == Sense::Forward {
                    b - a
                } else {
                    a - b
                };
                let d = d.rem_euclid(tau);
                if d == 0.0 { tau } else { d }
            }
            _ => tau,
        })
        .sum()
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::vector2d::Point2;

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    fn line(a: (f64, f64), b: (f64, f64)) -> Segment {
        Segment::line(p(a.0, a.1), p(b.0, b.1))
    }

    fn segments(runs: &[ArcRun]) -> Vec<Segment> {
        runs.iter().map(|r| r.segment).collect()
    }

    /// #18538: a circle drawn as two half arcs is its whole circle; drawn whole it is kept.
    #[test]
    fn a_circle_in_two_arcs_joins_into_its_whole_circle() {
        let c = p(20.0, 0.0);
        let halves = [
            Segment::arc(c, p(25.0, 0.0), p(15.0, 0.0), Sense::Forward),
            Segment::arc(c, p(15.0, 0.0), p(25.0, 0.0), Sense::Forward),
        ];
        let got = join_circle_arcs(&halves);
        assert_eq!(
            segments(&got),
            vec![Segment::circle(c, 5.0, Sense::Forward)]
        );
        assert_eq!(got[0].members, vec![0, 1]);
        let whole = [Segment::circle(c, 5.0, Sense::Reversed)];
        assert_eq!(segments(&join_circle_arcs(&whole)), whole.to_vec());
    }

    /// A quarter disc whose arc is in two pieces, its loop started inside the arc or not,
    /// has one arc; arcs of another circle, another sense, or with a gap stay apart, and so
    /// do lines.
    #[test]
    fn arcs_of_one_circle_end_to_end_join_and_nothing_else_does() {
        let (o, h) = (p(0.0, 0.0), 10.0 * fmath::sin(core::f64::consts::FRAC_PI_4));
        let mid = p(h, h);
        let a1 = Segment::arc(o, p(10.0, 0.0), mid, Sense::Forward);
        let a2 = Segment::arc(o, mid, p(0.0, 10.0), Sense::Forward);
        let (l1, l2) = (line((0.0, 10.0), (0.0, 0.0)), line((0.0, 0.0), (10.0, 0.0)));
        let joined = Segment::arc(o, p(10.0, 0.0), p(0.0, 10.0), Sense::Forward);
        let got = join_circle_arcs(&[l2, a1, a2, l1]);
        assert_eq!(segments(&got), vec![l2, joined, l1]);
        assert_eq!(got[1].members, vec![1, 2]);
        // Started between the two arcs: the run crosses the loop's start.
        let got = join_circle_arcs(&[a2, l1, l2, a1]);
        assert_eq!(got.len(), 3, "{got:?}");
        let run = got.iter().find(|r| r.segment == joined).expect("joined");
        assert_eq!(run.members, vec![3, 0]);
        // Another sense, another centre, or a gap: kept as given.
        let back = Segment::arc(o, mid, p(0.0, 10.0), Sense::Reversed);
        let off = Segment::arc(p(0.0, 1e-12), mid, p(0.0, 10.0), Sense::Forward);
        let gap = Segment::arc(o, p(h, h + 1e-12), p(0.0, 10.0), Sense::Forward);
        for other in [back, off, gap] {
            let given = [l2, a1, other, l1];
            assert_eq!(segments(&join_circle_arcs(&given)), given.to_vec());
        }
    }
    /// The pin's `the_runs_of_a_profile_join_as_join_arcs_joins_them` (#18538): a circle in
    /// two halves is its whole circle, seamed at the first half's start; a half disc's two
    /// quarter arcs are one arc and its line stays; a square is as given; so is nothing.
    #[test]
    fn the_runs_of_a_chain_join_as_the_pin_joins_them() {
        let res = Resolution::DEFAULT;
        let c = p(20.0, 0.0);
        let halves = [
            Segment::arc(c, p(25.0, 0.0), p(15.0, 0.0), Sense::Forward),
            Segment::arc(c, p(15.0, 0.0), p(25.0, 0.0), Sense::Forward),
        ];
        let got = join_circle_runs(&halves, res);
        assert_eq!(
            segments(&got),
            vec![Segment::circle(c, 5.0, Sense::Forward)]
        );
        assert_eq!(got[0].members, vec![0, 1]);
        let o = p(0.0, 0.0);
        let disc = [
            Segment::arc(o, p(10.0, 0.0), p(0.0, 10.0), Sense::Forward),
            Segment::arc(o, p(0.0, 10.0), p(-10.0, 0.0), Sense::Forward),
            line((-10.0, 0.0), (10.0, 0.0)),
        ];
        let got = join_circle_runs(&disc, res);
        assert_eq!(
            segments(&got),
            vec![
                Segment::arc(o, p(10.0, 0.0), p(-10.0, 0.0), Sense::Forward),
                disc[2]
            ]
        );
        let square = [
            line((0.0, 0.0), (1.0, 0.0)),
            line((1.0, 0.0), (1.0, 1.0)),
            line((1.0, 1.0), (0.0, 1.0)),
            line((0.0, 1.0), (0.0, 0.0)),
        ];
        assert_eq!(segments(&join_circle_runs(&square, res)), square.to_vec());
        assert!(join_circle_runs(&[], res).is_empty());
    }

    /// Within the zone the pin's tolerance join joins what the exact join keeps apart: a
    /// centre or a joint 1e-9 off. A centre 1e-3 off, or another sense, joins nothing. The
    /// joined arc keeps the run's own end vertices.
    #[test]
    fn arcs_within_the_zone_join_and_arcs_past_it_do_not() {
        let res = Resolution::DEFAULT;
        let o = p(0.0, 0.0);
        let (a, b, d) = (p(10.0, 0.0), p(0.0, 10.0), p(-10.0, 0.0));
        let close = line((-10.0, 0.0), (10.0, 0.0));
        let first = Segment::arc(o, a, b, Sense::Forward);
        // the second arc's centre 1e-9 off: within the zone
        let nudged = [
            first,
            Segment::arc(p(1e-9, 0.0), b, d, Sense::Forward),
            close,
        ];
        assert_eq!(segments(&join_circle_arcs(&nudged)), nudged.to_vec());
        let got = join_circle_runs(&nudged, res);
        assert_eq!(
            segments(&got),
            vec![Segment::arc(o, a, d, Sense::Forward), close]
        );
        assert_eq!(got[0].members, vec![0, 1]);
        // the joint 1e-9 apart: the second starts off the first's end
        let gap = [
            first,
            Segment::arc(o, p(0.0, 10.0 + 1e-9), d, Sense::Forward),
            close,
        ];
        assert_eq!(
            segments(&join_circle_runs(&gap, res)),
            vec![Segment::arc(o, a, d, Sense::Forward), close]
        );
        // past the zone, or the other way round: as given
        let far = [
            first,
            Segment::arc(p(1e-3, 0.0), p(1e-3, 10.0), d, Sense::Forward),
            close,
        ];
        assert_eq!(segments(&join_circle_runs(&far, res)), far.to_vec());
        let back = [first, Segment::arc(o, b, d, Sense::Reversed), close];
        assert_eq!(segments(&join_circle_runs(&back, res)), back.to_vec());
    }

    /// Arcs each within the zone of the one before but drifting past it from the first (the
    /// centres 0.8e-5 apart in turn, 1.6e-5 from first to last) are not one arc: every arc is
    /// compared with the first, as the pin's `join_arcs` compares them.
    #[test]
    fn a_run_drifting_off_its_first_circle_is_kept_as_given() {
        let res = Resolution::DEFAULT;
        let r = 10.0;
        let at = |k: usize, angle: f64| {
            let cx = 0.8e-5 * k as f64;
            p(cx + r * fmath::cos(angle), r * fmath::sin(angle))
        };
        let q = core::f64::consts::FRAC_PI_4;
        let arcs: Vec<Segment> = (0..3)
            .map(|k| {
                Segment::arc(
                    p(0.8e-5 * k as f64, 0.0),
                    at(k, q * k as f64),
                    at(k, q * (k + 1) as f64),
                    Sense::Forward,
                )
            })
            .collect();
        // each pair alone joins
        let pair = join_circle_runs(&arcs[..2], res);
        assert_eq!(pair.len(), 1, "{pair:?}");
        assert_eq!(
            segments(&join_circle_runs(&arcs, res)),
            arcs.clone(),
            "drifted run"
        );
    }
}
