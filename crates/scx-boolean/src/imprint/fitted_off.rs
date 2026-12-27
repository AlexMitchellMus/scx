// Written for solidcorex. Apache-2.0.
//! How far off a face an edge may be written, and how far off a fitted one stands (PF10078).
//!
//! **What is allowed.** An edge lies on a face within the coincidence of the two ([`super::met`]). One
//! that ends off a merged point's vertex by its own error stands farther off there: its vertex is within
//! the coincidence, and the curve ends beside it. That distance is given to the stretch next to that
//! end only, as a window between two merged points is read ([`window_stands`], PF3261), and the rest
//! of the edge is held to the coincidence alone ([`Allowed`]). A curve that bows off the face between
//! its ends gets nothing for them.
//!
//! **What a fit leaves.** The fitting writer takes a curve off the surface by up to half the zone past
//! the edge's record, so an edge recorded more than half the zone may be farther off than its record
//! says (a section recorded `5.9e-6`, `1.078e-5` off a net). [`stands`] answers how far, in this order:
//! the fit's certified bound within the edge's reach settles it at no cost; else the distance is
//! searched, against the reach first, so that an edge within it records nothing; and past that the
//! lesser of the search's bound and the fit's, where it is within the coincidence, is what the edge
//! records.
//!
//! **What is left as it was.** An edge whose distance [`ASKED`] units of search, or the numbers, do not
//! tell from the coincidence keeps the length it states and owes the proof
//! ([`Owed::OtherWallGap`](scx_num::cert::Owed::OtherWallGap)): a gap that is the coincidence itself, by
//! construction, would spend any budget, and a procedural wall is read off its net, so no search tells
//! a distance from it closer than the net's bound. Neither is ever read as past it. The writer took
//! such an edge by its own rule, which asks nothing of what an end is given; one it took by a record
//! these rules raised is refused where it is not told. A budget the caller's own work spends, and a
//! stop, are the caller's.

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::round_up;
use scx_surface::{Aim, Bracket, GapError, Short, Surface, curve_surface_gap_then};

use crate::faceface::window_stands;

/// The work the search for an edge's distance is given. Of 814 edges the Boolean corpus' NURBS twins
/// ask it of, 12 stay untold, in 7 calls: five of them spend all of it, seven end where the numbers
/// cut no finer.
const ASKED: u64 = 1 << 16;

/// How far off a face an edge may stand.
#[derive(Debug, Clone, Copy)]
pub(super) struct Allowed {
    /// The coincidence of the edge and the face, all along it.
    pub(super) within: f64,
    /// What each end is given past that, at the interval's low and high end: how far the curve ends
    /// off its merged vertex, past the gap its vertices record.
    pub(super) ends: [f64; 2],
    /// Whether the edge's record is one these rules raised: a writer's own rule then takes the edge by
    /// what an end was given, or a fit left, on another face.
    pub(super) raised: bool,
}

impl Allowed {
    /// Whether an end is given anything.
    pub(super) fn widened(&self) -> bool {
        self.ends.iter().any(|&e| e > 0.0)
    }

    /// The most allowed anywhere.
    pub(super) fn most(&self) -> f64 {
        if self.widened() {
            round_up(self.within + self.ends[0].max(self.ends[1]))
        } else {
            self.within
        }
    }

    /// Whether `curve` over `over`, `gap` off `surface`, is within what is allowed; `None` where that
    /// is not told.
    ///
    /// # Errors
    ///
    /// A search of its pieces the budget, a stop or its own fault ended.
    // perf: the pieces' searches only for a gap past the coincidence that an end may explain.
    pub(super) fn holds(
        &self,
        (curve, over): (&Curve, Extent1d),
        surface: &Surface,
        gap: Bracket,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<bool>, GapError> {
        if !self.widened() || gap.exceeds(self.within) == Some(false) {
            return Ok(gap.exceeds(self.within).map(|past| !past));
        }
        if gap.exceeds(self.most()) == Some(true) {
            return Ok(Some(false));
        }
        match window_stands(curve, over, self.ends, surface, self.within, budget, stop) {
            Ok(within) => Ok(within),
            Err(GapError::Undecided {
                why: Short::Precision,
                ..
            }) => Ok(None),
            Err(e) => Err(e),
        }
    }
}

/// How a written edge stands to its face.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Stands {
    /// Within its reach.
    Within,
    /// Past its reach and within what is allowed: at most this far off, in mm, to record.
    Off(f64),
    /// Past what is allowed.
    Past,
    /// Not proved within what is allowed, and past the coincidence or taken by a record these rules
    /// raised.
    Unproved,
    /// Not told from the coincidence, and taken by a record these rules did not make.
    Left,
}

/// `search` with [`ASKED`] units of the caller's, or what the caller has left. What it spent is charged to
/// the caller before its answer is read, the charge that ended it too: an exhaustion handed on in the
/// answer is of [`ASKED`], and the caller had that much. `known` is the bracket an answer holds.
///
/// # Errors
///
/// The caller's own exhaustion. A stop and a fault are the search's answer, whatever it spent.
fn lent<T>(
    budget: &mut Budget,
    known: impl FnOnce(&T) -> Bracket,
    search: impl FnOnce(&mut Budget) -> Result<T, GapError>,
) -> Result<Result<T, GapError>, GapError> {
    let mut own = Budget::new(ASKED.min(budget.remaining()));
    let found = search(&mut own);
    let Err(over) = budget.charge(own.used()) else {
        return Ok(found);
    };
    let reached = match &found {
        Ok(answer) => known(answer),
        Err(GapError::Undecided {
            reached,
            why: Short::Precision | Short::Exhausted(_),
        }) => *reached,
        Err(_) => return Ok(found),
    };
    Err(GapError::Undecided {
        reached,
        why: Short::Exhausted(over),
    })
}

/// How `curve` over `over`, an edge of reach `reach`, stands to `surface`, its image certified within
/// `proved` of it (infinite for no such bound).
///
/// # Errors
///
/// A search the budget, a stop or its own fault ended.
// perf: nothing where `proved` is within the reach; else one search of [`ASKED`] units at most, to its
// bracket only where it stands past the reach, and the pieces' where it stands past the coincidence and an end may explain it.
pub(super) fn stands(
    (curve, over): (&Curve, Extent1d),
    surface: &Surface,
    (reach, proved): (f64, f64),
    allowed: &Allowed,
    width: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Stands, GapError> {
    if proved <= reach {
        return Ok(Stands::Within);
    }
    let bracketed = Aim::Bound {
        allowance: allowed.within,
        width,
    };
    let known = |&(first, then): &(Bracket, Option<Bracket>)| then.unwrap_or(first);
    let found = lent(budget, known, |own| {
        curve_surface_gap_then(
            curve,
            &over,
            surface,
            Aim::Against(reach),
            bracketed,
            |b| b.exceeds(reach) != Some(false),
            own,
            stop,
        )
    })?;
    let gap = match found {
        Ok((first, then)) => then.unwrap_or(first),
        // the bracket holds the distance wherever the search ends
        Err(GapError::Undecided {
            reached,
            why: Short::Precision | Short::Exhausted(_),
        }) => reached,
        Err(e) => return Err(e),
    };
    let bound = gap.upper().min(proved);
    if gap.exceeds(reach) == Some(false) {
        return Ok(Stands::Within);
    }
    if bound <= allowed.within {
        return Ok(Stands::Off(bound));
    }
    let asked = |own: &mut Budget| allowed.holds((curve, over), surface, gap, own, stop);
    let held = lent(budget, |_| gap, asked)?;
    let held = match held {
        Err(GapError::Undecided {
            why: Short::Exhausted(_),
            ..
        }) => None,
        held => held?,
    };
    Ok(match held {
        // the pieces' proof bounds the whole too
        Some(true) => Stands::Off(bound.min(allowed.most())),
        Some(false) => Stands::Past,
        None if allowed.raised || gap.exceeds(allowed.within) == Some(true) => Stands::Unproved,
        None => Stands::Left,
    })
}

#[cfg(test)]
mod tests {
    use std::f64::consts::{PI, TAU};
    use std::sync::Arc;

    use scx_curve::Line;
    use scx_num::units::{Length, Resolution};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Procedural, Screw, Sweep, curve_surface_gap};

    use super::*;

    const T: f64 = 1e-5;
    const WIDTH: f64 = T / 64.0;

    /// The unit square at height 0, as a net.
    fn flat() -> Surface {
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [[0.0, 0.0], [0.0, 1.0], [1.0, 0.0], [1.0, 1.0]];
        let net = Net::new(2, 2, points.map(|[x, y]| [x, y, 0.0]).to_vec()).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(knots(), knots(), net, None).unwrap(),
        ))
    }

    fn unit() -> Extent1d {
        Extent1d::new(0.0, 1.0).unwrap()
    }

    /// A cubic over the square at height 0 but for a peak of 1.08 `T` about `m`, 1/64 wide.
    fn bow(m: f64) -> Curve {
        let mut knots = vec![0.0; 4];
        knots.extend((-2..=2).map(|i| m + f64::from(i) / 256.0));
        knots.extend([1.0; 4]);
        let poles = knots
            .windows(5)
            .enumerate()
            .map(|(i, k)| {
                let y = 0.2 + 0.6 * (k[1] + k[2] + k[3]) / 3.0;
                [0.5, y, if i == 4 { 1.62 * T } else { 0.0 }]
            })
            .collect();
        let knots = KnotVector::new(3, knots).unwrap();
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()))
    }

    /// A line from the height `z` over the square down to it, `long` away along `y`.
    fn slope(z: f64, long: f64) -> Curve {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let poles = vec![[0.5, 0.2, z], [0.5, 0.2 + long, 0.0]];
        Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()))
    }

    fn ask(
        curve: &Curve,
        proved: f64,
        (within, ends): (f64, [f64; 2]),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Stands, GapError> {
        let allowed = Allowed {
            within,
            ends,
            raised: false,
        };
        let read = (T, proved);
        stands(
            (curve, unit()),
            &flat(),
            read,
            &allowed,
            WIDTH,
            budget,
            stop,
        )
    }

    /// The review's peak between stations and its peak on one: past the coincidence, both are found
    /// out; within a wider one it is recorded. A peak between the ends gets nothing for how far an
    /// end is off.
    #[test]
    fn a_bow_between_the_ends_is_never_passed_over() {
        let stop = Stop::new();
        for m in [1.0 / 64.0, 1.0 / 32.0, 0.5] {
            let (c, proved) = (bow(m), 1.081 * T);
            for ends in [[0.0; 2], [0.18 * T, 0.0], [0.18 * T; 2]] {
                let mut budget = Budget::new(100_000);
                let got = ask(&c, proved, (T, ends), &mut budget, &stop).unwrap();
                assert_eq!(got, Stands::Past, "{m} {ends:?}");
                assert!(budget.used() > 0);
            }
            // within a wider coincidence it is recorded, no less than it is, with a bound of the
            // fit's own or without; and a fit proved within the reach asks nothing
            let wide = (2.0 * T, [0.0; 2]);
            for proved in [proved, f64::INFINITY] {
                let mut budget = Budget::new(100_000);
                let got = ask(&c, proved, wide, &mut budget, &stop).unwrap();
                let Stands::Off(mm) = got else {
                    panic!("{m}: {got:?}");
                };
                assert!((1.0799 * T..1.1 * T).contains(&mm), "{m}: {mm:e}");
            }
            let got = ask(&c, T, wide, &mut Budget::new(0), &stop).unwrap();
            assert_eq!(got, Stands::Within);
        }
    }

    /// A curve that leaves the coincidence only beside its merged end: recorded where that end is
    /// given as much, on its own side, and refused where it is given too little, or runs past the
    /// coincidence farther along than the end explains.
    /// The first line falls `0.08 T` within `0.14 T` of its end.
    #[test]
    fn a_merged_end_explains_the_stretch_beside_it() {
        let stop = Stop::new();
        for (long, ends, stood) in [
            (1.5e-5, [0.18 * T, 0.0], true),
            (1.5e-5, [0.0, 0.18 * T], false),
            (1.5e-5, [0.05 * T, 0.0], false),
            (0.5, [0.18 * T, 0.0], false),
        ] {
            let c = slope(1.08 * T, long);
            let mut budget = Budget::new(100_000);
            let got = ask(&c, 1.09 * T, (T, ends), &mut budget, &stop).unwrap();
            if stood {
                let Stands::Off(mm) = got else {
                    panic!("{long:e} {ends:?}: {got:?}");
                };
                assert!((1.0799 * T..=1.09 * T).contains(&mm), "{mm:e}");
            } else {
                assert_eq!(got, Stands::Past, "{long:e} {ends:?}");
            }
        }
    }

    /// A line whose distance is the coincidence itself, which no work tells: left as it was where
    /// these rules made no record of it, refused where they did; and proved where both its ends are
    /// given more and it is no longer than what they are given.
    #[test]
    fn a_gap_that_is_the_coincidence_is_left_only_as_a_writer_took_it() {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let line = |long: f64| {
            let poles = vec![[0.5, 0.2, T], [0.5, 0.2 + long, T]];
            Curve::Nurbs(Arc::new(
                NurbsCurve::new(knots.clone(), poles, None).unwrap(),
            ))
        };
        let told = |c: &Curve, ends, raised| {
            let allowed = Allowed {
                within: T,
                ends,
                raised,
            };
            let mut budget = Budget::new(1 << 20);
            let read = (T, f64::INFINITY);
            stands(
                (c, unit()),
                &flat(),
                read,
                &allowed,
                WIDTH,
                &mut budget,
                &Stop::new(),
            )
            .unwrap()
        };
        for ends in [[0.0; 2], [0.1 * T, 0.0]] {
            assert_eq!(told(&line(0.5), ends, false), Stands::Left, "{ends:?}");
            assert_eq!(told(&line(0.5), ends, true), Stands::Unproved, "{ends:?}");
        }
        let got = told(&line(0.1 * T), [0.1 * T; 2], true);
        assert!(
            matches!(got, Stands::Off(mm) if mm <= 1.1001 * T),
            "{got:?}"
        );
    }

    /// A screw's wall is read off its net, so an edge's distance from it is known no closer than the
    /// net's bound: one the coincidence falls within is not told, and never said to be past it, with
    /// an end that is given something or without. One past the bound is.
    #[test]
    fn a_distance_from_a_screws_wall_is_past_only_beyond_its_nets_bound() {
        let res = Resolution::new(Length::from_mm(T)).unwrap();
        let turn = Extent1d::new(0.0, TAU).unwrap();
        let screw = Screw::new(Point3::ORIGIN, Vec3::Z, 1.0, turn, None, res).unwrap();
        let ray = Curve::Line(Line::new(Point3::new(2.0, 0.0, 0.0), Vec3::X).unwrap());
        let sweep = Sweep::new(&ray, unit(), screw).unwrap();
        let wall = Procedural::new(sweep).unwrap();
        let bound = wall.bound();
        let wall = Surface::Procedural(Arc::new(wall));
        // over the wall's ray at half a turn, whose height is half the pitch
        let (sin, cos) = scx_num::fmath::sin_cos(PI);
        let at = |x: f64| Point3::new(x * cos, x * sin, 0.5 + 2.0 * T);
        let edge = Curve::Line(Line::new(at(2.2), at(2.8) - at(2.2)).unwrap());
        let stop = Stop::new();
        let mut budget = Budget::new(1 << 20);
        let b = curve_surface_gap(&edge, &unit(), &wall, Aim::Width(bound), &mut budget, &stop);
        let b = b.unwrap();
        assert!(bound > 0.0 && b.lower() > 1.1 * T, "{bound:e} {b:?}");
        let told = |within: f64, ends, raised| {
            let allowed = Allowed {
                within,
                ends,
                raised,
            };
            let read = (T, f64::INFINITY);
            let budget = &mut Budget::new(1 << 20);
            stands((&edge, unit()), &wall, read, &allowed, WIDTH, budget, &stop).unwrap()
        };
        for ends in [[0.0; 2], [0.1 * T, 0.0]] {
            let mid = 0.5 * (b.lower() + b.upper());
            assert_eq!(told(mid, ends, false), Stands::Left, "{b:?} {ends:?}");
            assert_eq!(told(mid, ends, true), Stands::Unproved, "{b:?} {ends:?}");
            assert_eq!(told(1.1 * T, ends, false), Stands::Past, "{b:?} {ends:?}");
        }
    }

    /// Far along its parameter the least step of an edge is longer than the stretch its merged end is
    /// given (1348S): the end pays for nothing there, either way round. The line falls `0.95 T` over
    /// `1.4 T`, so at 3/4 of it, `1.27 T` along, it is still `1.19 T` off.
    #[test]
    fn an_end_pays_for_no_step_of_the_parameter_longer_than_it_is_given() {
        let line = |lo: f64, hi: f64, back: bool| {
            let knots = KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap();
            let mut poles = vec![[0.5, 0.2, 1.9 * T], [0.5, 0.2 + 1.4 * T, 0.95 * T]];
            if back {
                poles.reverse();
            }
            Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()))
        };
        let far = scx_num::fmath::powi(2.0, 40);
        let mut spans = vec![(0.0, 1.0)];
        for lo in [1.0_f64, far, -far] {
            let mut hi = lo;
            for ulps in 1..=8 {
                hi = hi.next_up();
                if matches!(ulps, 1 | 2 | 3 | 4 | 8) {
                    spans.push((lo, hi));
                }
            }
        }
        for (lo, hi) in spans {
            for back in [false, true] {
                let c = line(lo, hi, back);
                let ends = if back { [0.0, T] } else { [T, 0.0] };
                let allowed = Allowed {
                    within: T,
                    ends,
                    raised: false,
                };
                let over = Extent1d::new(lo, hi).unwrap();
                let budget = &mut Budget::new(100_000);
                let read = (T, 1.91 * T);
                let got = stands(
                    (&c, over),
                    &flat(),
                    read,
                    &allowed,
                    WIDTH,
                    budget,
                    &Stop::new(),
                );
                assert_eq!(got, Ok(Stands::Past), "{lo:e} {hi:e} {back}");
            }
        }
    }

    /// The search's own limit is not work the caller has not got (1348S): the charge that ends it is the
    /// caller's too, so a caller with exactly that limit is spent, and one with more is told nothing.
    #[test]
    fn the_searchs_own_limit_spends_no_unit_the_caller_lacks() {
        let n = 66_000_u32;
        let at = |i: u32| f64::from(i) / f64::from(n);
        let mut knots = vec![0.0];
        knots.extend((0..=n).map(at));
        knots.push(1.0);
        let poles = (0..=n).map(|i| [0.5, 0.2 + 0.6 * at(i), T]).collect();
        let knots = KnotVector::new(1, knots).unwrap();
        let c = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()));
        for (limit, left) in [
            (65_535, false),
            (65_536, false),
            (65_537, true),
            (100_000, true),
        ] {
            let mut budget = Budget::new(limit);
            let got = ask(&c, f64::INFINITY, (T, [0.0; 2]), &mut budget, &Stop::new());
            if left {
                assert_eq!((got, budget.used()), (Ok(Stands::Left), 65_537), "{limit}");
            } else {
                let spent = matches!(
                    got,
                    Err(GapError::Undecided {
                        why: Short::Exhausted(e),
                        ..
                    }) if e.limit == limit
                );
                assert!(spent && budget.used() == limit + 1, "{limit}: {got:?}");
            }
        }
    }

    /// The pieces' search is lent its work as the first is: at every limit short of what the whole answer
    /// takes the caller is exhausted, never answered.
    #[test]
    fn no_limit_short_of_the_answer_gives_one() {
        let c = slope(1.08 * T, 1.5e-5);
        let told = |budget: &mut Budget| {
            let ends = [0.18 * T, 0.0];
            ask(&c, 1.09 * T, (T, ends), budget, &Stop::new())
        };
        let mut whole = Budget::new(100_000);
        assert!(matches!(told(&mut whole), Ok(Stands::Off(_))));
        for limit in 0..whole.used() {
            let got = told(&mut Budget::new(limit));
            let spent = matches!(
                got,
                Err(GapError::Undecided {
                    why: Short::Exhausted(_),
                    ..
                })
            );
            assert!(spent, "{limit} of {}: {got:?}", whole.used());
        }
        assert!(told(&mut Budget::new(whole.used())).is_ok());
    }

    /// A spent budget and a stop are the caller's, whatever the ends are given, with no unit, with
    /// one, and with too few to end the search.
    #[test]
    fn a_search_that_is_ended_is_no_answer() {
        let c = bow(1.0 / 32.0);
        for ends in [[0.0; 2], [0.18 * T, 0.0]] {
            for limit in [0, 1, 20] {
                let mut budget = Budget::new(limit);
                let got = ask(&c, 1.081 * T, (T, ends), &mut budget, &Stop::new());
                assert!(
                    matches!(
                        got,
                        Err(GapError::Undecided {
                            why: Short::Exhausted(_),
                            ..
                        })
                    ),
                    "{limit} {ends:?}: {got:?}"
                );
            }
            // the stop set by the time the first point's own search on the net asks it
            let stop = Stop::new();
            stop.set();
            let got = ask(&c, 1.081 * T, (T, ends), &mut Budget::new(100_000), &stop);
            let stopped = matches!(
                got,
                Err(GapError::Undecided {
                    why: Short::Stopped,
                    ..
                })
            );
            assert!(stopped, "{ends:?}: {got:?}");
        }
    }
}
