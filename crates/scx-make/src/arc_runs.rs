// Written for solidcorex. Apache-2.0.
//! A profile loop's runs of arcs of one circle, joined before a revolve turns them so the
//! run gets one wall (the pin's `join_profile_arcs`, #18538, which the pin's Revolve feature
//! takes by default). A revolve joins unless told not to (`RevolveOptions::join_arcs`); the
//! walls are still reported per segment as given, each segment of a run naming the run's wall.

use scx_num::fmath;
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
/// segments share their vertices; the pin's `join_profile_arcs` asks the same identical
/// circle, its `join_circle_runs` proves the meeting to a tolerance instead.
///
/// Public for SolidCraft's sweeps, which join a profile's arcs on one circle before a linear
/// or rotational sweep so the run sweeps one wall (smlib `core::sweep` and `sweeps`, and the
/// kernel's OCCT backend, through the pin's `sweep::join_circle_runs` / `join_profile_arcs`);
/// a revolve here joins them itself (`RevolveOptions::join_arcs`).
#[must_use]
pub fn join_circle_arcs(segments: &[Segment]) -> Vec<ArcRun> {
    let n = segments.len();
    let lone = || lone(segments);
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
    if n < 2 {
        return lone();
    }
    let wraps = |i: usize| joins((i + n - 1) % n, i);
    if (0..n).all(wraps) {
        if let Some(&Segment::Arc {
            centre,
            start,
            sense,
            ..
        }) = segments.first()
            && turned(segments) < 1.5 * TURN_LIMIT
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
                members: (0..n).collect(),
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
            ) if run.len() > 1 && turned(&run) < TURN_LIMIT => out.push(ArcRun {
                segment: Segment::arc(centre, start, end, sense),
                members,
            }),
            _ => out.extend(members.iter().zip(run).map(|(&i, segment)| ArcRun {
                segment,
                members: vec![i],
            })),
        }
        k = last + 1;
    }
    out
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
}
