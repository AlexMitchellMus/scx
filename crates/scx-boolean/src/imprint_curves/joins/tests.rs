// Written for solidcorex. Apache-2.0.
//! The walk over the pairs of cuts: paid, and ended wherever it is stopped.

#![allow(clippy::unwrap_used)]

use core::f64::consts::TAU;

use scx_curve::{Circle, Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use super::{Joined, Read, joined};
use crate::error::{BooleanError, BooleanRefusal};
use crate::imprint_curves::CutRefusal;

const ZONE: f64 = 1e-5;

fn cut(curve: impl Into<Curve>, a: f64, b: f64) -> Read {
    Read {
        curve: curve.into(),
        span: Extent1d::new(a, b).unwrap(),
        closed: false,
        atoms: Vec::new(),
    }
}

/// The one pair of `cuts` in the plane through `(x, x, 1)`: how it joins, or `None` where
/// it is drawn twice.
fn pair(x: f64, cuts: &[Read; 2], what: &str) -> Option<Vec<Joined>> {
    let plane = Frame::new(Point3::new(x, x, 1.0), Vec3::Z, Vec3::X).unwrap();
    let ask = |cuts: &[Read]| match joined(cuts, &plane, ZONE, &mut || Ok(())) {
        Ok(j) => Some(j),
        Err(e) => {
            let twice = BooleanRefusal::Cut(CutRefusal::Overlap([0, 1]));
            assert_eq!(e, BooleanError::Refused(twice), "{what}");
            None
        }
    };
    ask(cuts)
}

/// Two arcs of a circle of ten resolutions that share `k` of it at one end and leave a gap of 0.6 at the
/// other, which would take in an error of the angle. Told alike at the origin and 2^29 from it, where a
/// point is rounded to a hundredth of the resolution, which reads 1.005 as less than one. With the
/// circle turned in its plane too, and the second arc drawn from below.
#[test]
fn what_two_arcs_share_is_told_alike_far_from_the_origin() {
    let r = 10.0 * ZONE;
    for x in [0.0, f64::from(1 << 29)] {
        for turn in [0.0, 0.7] {
            let arc = |up: Vec3, a: f64, b: f64| {
                let u = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
                let f = Frame::new(Point3::new(x + 0.5, x + 0.5, 1.0), up, u).unwrap();
                let c = Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
                cut(Curve::Circle(c), a, b)
            };
            for (k, joins) in [(0.995, true), (1.005, false), (1.01, false)] {
                for below in [false, true] {
                    for swap in [false, true] {
                        let what = format!("{x} {turn} {k} {below} {swap}");
                        let second = if below {
                            arc(-Vec3::Z, 0.06, TAU - 0.88)
                        } else {
                            arc(Vec3::Z, 0.88, TAU - 0.06)
                        };
                        let mut cuts = [arc(Vec3::Z, 0.0, 0.88 + 0.1 * k), second];
                        if swap {
                            cuts.reverse();
                        }
                        let made = pair(x, &cuts, &what);
                        assert_eq!(made.is_some(), joins, "{what}");
                        if let Some(j) = made {
                            assert!(j.len() == 1 && j[0].told && j[0].at.len() == 2, "{what}");
                        }
                    }
                }
            }
        }
    }
}

/// So for a line in two pieces, whose lines start 2^29 from the origin with it; and a gap of 0.995 is
/// joined, one of 1.005 is not.
#[test]
fn what_two_lines_share_is_told_alike_far_from_the_origin() {
    for x in [0.0, f64::from(1 << 29)] {
        for u in [Vec3::X, Vec3::new(0.6, 0.8, 0.0)] {
            let from = Point3::new(x + 0.5, x + 0.5, 1.0);
            let line = |a: f64, b: f64| cut(Curve::Line(Line::new(from, u).unwrap()), a, b);
            for (k, joins, met) in [
                (0.995, true, 1),
                (1.005, false, 0),
                (1.01, false, 0),
                (-0.995, true, 1),
                (-1.005, true, 0),
            ] {
                for swap in [false, true] {
                    let mut cuts = [line(-1.0, 0.25 + k * ZONE), line(0.25, 1.0)];
                    if swap {
                        cuts.reverse();
                    }
                    let what = format!("{x} {u:?} {k} {swap}");
                    let made = pair(x, &cuts, &what);
                    assert_eq!(made.is_some(), joins, "{what}");
                    assert_eq!(made.map_or(0, |j| j.len()), met, "{what}");
                }
            }
        }
    }
}

/// A line of four resolutions that leans to the plane by a slope of a third, in two pieces: seen from above
/// an overlap of 1.03 is one of 0.98. It is measured along the line. So where one piece leans and the
/// other is level: the longer of the two ways counts.
#[test]
fn what_two_leaning_lines_share_is_measured_along_them() {
    let u = Vec3::new(0.3, 0.0, 0.1).normalized().unwrap().as_vec();
    let at = Point3::new(0.5, 0.5, 1.0);
    let line = |u: Vec3, a: f64, b: f64| {
        let l = Line::new(at, u).unwrap();
        cut(Curve::Line(l), a * ZONE, b * ZONE)
    };
    let level = 1.0 / u.x;
    for (k, joins) in [(0.5, true), (0.995, true), (1.005, false), (1.03, false)] {
        for (what, cuts) in [
            ("both", [line(u, -2.0, k), line(u, 0.0, 2.0)]),
            ("turned", [line(u, 0.0, 2.0), line(-u, -k, 2.0)]),
            ("one", [line(u, -2.0, k), line(Vec3::X, 0.0, 2.0 * level)]),
        ] {
            let [a, b] = cuts;
            for (order, cuts) in [("ab", [&a, &b]), ("ba", [&b, &a])] {
                let cuts = cuts.map(|c| cut(c.curve.clone(), c.span.min(), c.span.max()));
                let made = pair(0.0, &cuts, what);
                assert_eq!(made.is_some(), joins, "{what} {order} {k}");
            }
        }
    }
}

/// Where the way along a line is itself so long that rounding hides the limit, the pair is not joined: a
/// line that starts at the origin, parted 2^33 along it, has its ends to a tenth of the resolution.
#[test]
fn a_pair_that_rounding_leaves_in_doubt_is_refused() {
    let far = 8_589_934_592.0;
    let line = |a: f64, b: f64| {
        cut(
            Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap()),
            a,
            b,
        )
    };
    let cuts = [line(far - 1.0, far + 0.9 * ZONE), line(far, far + 1.0)];
    assert!(pair(0.0, &cuts, "in doubt").is_none());
}

/// 40 lines side by side, a millimetre apart, none near another: each is read once and each pair once,
/// and the walk goes no step past the one it is stopped at.
#[test]
fn a_walk_over_cuts_that_all_miss_is_paid_and_stops_where_it_is_asked_to() {
    let cuts: Vec<Read> = (0..40)
        .map(|i| Read {
            curve: Curve::Line(Line::new(Point3::new(0.0, f64::from(i), 0.0), Vec3::X).unwrap()),
            span: Extent1d::new(0.0, 9.0).unwrap(),
            closed: false,
            atoms: Vec::new(),
        })
        .collect();
    let run = |end: u32| {
        let mut paid = 0;
        let made = joined(&cuts, &Frame::WORLD, 1e-5, &mut || {
            paid += 1;
            if paid > end {
                Err(BooleanError::Cancelled)
            } else {
                Ok(())
            }
        });
        (made.map(|j| j.len()), paid)
    };
    let all = 40 + 40 * 39 / 2;
    assert_eq!(run(u32::MAX), (Ok(0), all));
    for end in 0..all {
        assert_eq!(run(end), (Err(BooleanError::Cancelled), end + 1));
    }
}
