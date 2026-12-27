// Written for solidcorex. Apache-2.0.
//! Reading a loop whose boundary holds a segment no longer than the resolution (the pin's
//! `prism::sheet` `short_seg` and `short_runs`, SolidCraft #24489).
//!
//! A [`Region`] keeps its rule: no segment is no longer than the resolution
//! ([`Degenerate::Short`](crate::Degenerate)). The pin's loose profile keeps such a segment: a
//! sheet whose strip is no wider than the tolerance has one across the strip's end. A reader
//! of such a profile ([`Region::new_collapsing`]) merges its two ends instead: the segment
//! goes, and its neighbours meet where it was, within the resolution, so the strip reads back
//! within the resolution of the pin's answer.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `short_seg(s, near)`: every point of `s` within `near` of its start, by a bound for the whole segment | [`is_short`]: a line's end; an arc's end where it turns at most half a turn, its diameter where it turns more; a cubic's control points; an ellipse arc and a whole circle never (a circle has no ends, and the ellipse's bound is its box) |
//! | `short_runs`: a chain of short segments is one run | a chain of short segments is removed whole; the joint it leaves must close within the resolution, as every joint of a [`Region`] (`PlanarError::Open` where the chain is longer) |
//! | the loop kept with the short segment, its starts not split as one point | the loop without it |
//! | `region_loops_with_data`, `sheet_regions_with_data`, `planar_face_regions_with_data`: data per segment | the data of the piece a boundary came from is the arrangement's own (`Kept`, [`Profile::outer_pieces`](crate::Profile)) |

use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};

use crate::region::joint_closes;
use crate::winding::arc_sweep;
use crate::{PlanarError, Region, Segment};

/// Whether every point of `s` lies within `near` of its start, by a bound that holds for the
/// whole segment.
#[must_use]
pub fn is_short(s: &Segment, near: f64) -> bool {
    let start = s.start();
    let within = |q: Point2| q.distance(start) <= near;
    match *s {
        Segment::Line { end, .. } => within(end),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            if !within(end) {
                return false;
            }
            // within half a turn the end is the farthest point; past it, the diameter bounds
            let turn = {
                let a = scx_num::fmath::atan2(start.y - centre.y, start.x - centre.x);
                let b = scx_num::fmath::atan2(end.y - centre.y, end.x - centre.x);
                let d = match sense {
                    Sense::Forward => b - a,
                    Sense::Reversed => a - b,
                };
                d.rem_euclid(core::f64::consts::TAU)
            };
            turn <= core::f64::consts::PI || 2.0 * centre.distance(start) <= near
        }
        Segment::Cubic { c1, c2, end, .. } => [c1, c2, end].into_iter().all(within),
        // within the hull of its control points (positive weights)
        Segment::Conic { apex, end, .. } => [apex, end].into_iter().all(within),
        Segment::Bezier(b) => b.controls().iter().skip(1).copied().all(within),
        Segment::Circle { .. } | Segment::Ellipse { .. } => false,
    }
}

/// `loop_`'s segments less those no longer than `near` (the chains of them whole), and less the
/// sliver such a removal leaves: where the two lines either side of what was removed run back
/// along each other within `near`, the shorter is gone and the longer is cut where the shorter
/// began (a strip no wider than `near` and its short end are both within the resolution, and
/// a region could not hold the two sides touching). Where both go, their neighbours are made to
/// meet if the sliver's ends stood further apart than `near`, where that leaves every point within
/// `near` of the loop as it was ([`met`]); else the joint stays open. A loop of no short segment
/// comes back as it is.
#[must_use]
pub fn without_short(loop_: Vec<Segment>, near: f64) -> Vec<Segment> {
    if !loop_.iter().any(|s| is_short(s, near)) {
        return loop_;
    }
    // (segment, whether a removed run follows it)
    let mut kept: Vec<(Segment, bool)> = Vec::new();
    let loop_first_short = loop_.first().is_some_and(|s| is_short(s, near));
    for s in loop_ {
        if is_short(&s, near) {
            if let Some(last) = kept.last_mut() {
                last.1 = true;
            }
        } else {
            kept.push((s, false));
        }
    }
    // The loop is cyclic: a run removed before the first kept segment follows the last.
    if loop_first_short && let Some(last) = kept.last_mut() {
        last.1 = true;
    }
    while let Some(k) = kept.iter().position(|x| x.1) {
        // turned so that the joint's two segments are the last and the first
        kept.rotate_left(k + 1);
        let (Some(&(a, _)), Some(&(b, _))) = (kept.last(), kept.first()) else {
            break;
        };
        let found = (kept.len() > 2).then(|| sliver(&a, &b, near)).flatten();
        match found {
            Some(Sliver::A(cut)) => {
                // `a` goes and `b` starts where it began; the joint before `a` is one now
                kept.pop();
                if let Some(first) = kept.first_mut() {
                    first.0 = cut;
                }
                if let Some((before, _)) = kept.pop() {
                    // the joint, made to meet where `b` now starts
                    let moved = before.moved_to([before.start(), cut.start()]);
                    kept.extend(moved.segments().iter().map(|&s| (s, false)));
                }
                if let Some(before) = kept.last_mut() {
                    before.1 = true;
                }
            }
            Some(Sliver::B(mut cut)) => {
                kept.remove(0);
                if let Some(first) = kept.first_mut() {
                    if let Segment::Line { end, .. } = first.0 {
                        first.0 = Segment::line(cut.end(), end);
                    } else if let Some((met, _)) = met(&cut, &first.0, near) {
                        // a curved neighbour stays as it is, and the cut meets its start
                        cut = met;
                    }
                }
                if let Some(last) = kept.last_mut() {
                    *last = (cut, true);
                }
            }
            Some(Sliver::Both) => {
                kept.pop();
                kept.remove(0);
                if kept.len() >= 2
                    && let Some(&(last, _)) = kept.last()
                    && let Some((first, _)) = kept.first_mut()
                    && let Some((moved, next)) = met(&last, first, near)
                {
                    *first = next;
                    if let Some(last) = kept.last_mut() {
                        last.0 = moved;
                    }
                }
                if let Some(before) = kept.last_mut() {
                    before.1 = true;
                }
            }
            None => {
                if let Some(last) = kept.last_mut() {
                    last.1 = false;
                }
            }
        }
    }
    kept.into_iter().map(|(s, _)| s).collect()
}

/// `last` and `first` made to meet, where the sliver between them left them apart by more than
/// [`Region::new`] closes and no more than its own two ends can be, `near` along it and `near`
/// across. `None` where they are as they should be: joined by [`Region::new`] itself, or further
/// apart than that, or not to be joined with every point of the segment that moves proved within
/// `near` of the loop. Those stay open, and [`Region::new`] names the joint.
///
/// - Two lines meet half way, so each end moves by at most `near / sqrt(2)`.
/// - Beside a curve a line alone moves, to the curve's end, by up to `sqrt(2) near` but at most
///   `near` across itself ([`line_reaches`]).
/// - Of an arc and the curve after it the arc's end moves, about its own centre
///   ([`arc_reaches`]).
/// - Any other curve before a curve stays, and the joint open: its end would move by more than
///   `near`, and its end tangent says nothing of how far the rest of it goes.
fn met(last: &Segment, first: &Segment, near: f64) -> Option<(Segment, Segment)> {
    let (from, to) = (last.end(), first.start());
    let reach = near * (1.0 + 1e-9);
    if joint_closes(from, to, near) || from.distance(to) > core::f64::consts::SQRT_2 * reach {
        return None;
    }
    match (*last, *first) {
        (Segment::Line { start, .. }, Segment::Line { end, .. }) => {
            let mid = from + (to - from) * 0.5;
            Some((Segment::line(start, mid), Segment::line(mid, end)))
        }
        (_, Segment::Line { end, .. }) => {
            line_reaches(end, to, from, reach).then(|| (*last, Segment::line(from, end)))
        }
        (Segment::Line { start, .. }, _) => {
            line_reaches(start, from, to, reach).then(|| (Segment::line(start, to), *first))
        }
        (
            Segment::Arc {
                centre,
                start,
                sense,
                ..
            },
            _,
        ) => arc_reaches(centre, [start, from, to], sense, reach)
            .then(|| (Segment::arc(centre, start, to, sense), *first)),
        _ => None,
    }
}

/// Whether the line from `held` to `from`, its end put at `to` instead, stays within `reach` of
/// where it was and of `to`, no further from `from` than `sqrt(2) reach`: `to` is within `reach`
/// of the line. Past the old end a point of the new line is in the box of `from` and `to` along
/// and across the line, and no point of that box is further than `reach` from both.
fn line_reaches(held: Point2, from: Point2, to: Point2, reach: f64) -> bool {
    let along = from - held;
    (to - from).cross(along).abs() <= reach * along.length()
}

/// Whether the arc about `centre` from `start` to `from`, its end put at `to` instead, stays within
/// `reach` of where it was and of `to`, and turns the way it did: it neither loses its sweep nor
/// gains a whole turn.
///
/// Over the angles it had, a point moves by no more than the radii differ. Past them the arc is in
/// the box `[0, l] x [0, h]` of angle and radius that has `from` and `to` at opposite corners (`l`
/// the angle at the greatest radius, so no distance is longer than it is in the box), and no point
/// of a box is further than `(l^2 + h^2) / (2 max(l, h))` from the nearer of the two.
fn arc_reaches(centre: Point2, ends: [Point2; 3], sense: Sense, reach: f64) -> bool {
    let [start, from, to] = ends;
    let [r0, r1, r2] = ends.map(|q| q.distance(centre));
    let (u, v) = (from - centre, to - centre);
    let turn = sense.sign() * scx_num::fmath::atan2(u.cross(v), u.dot(v));
    let sweep = |end| sense.sign() * arc_sweep(centre, start, end, sense);
    // the same angle but for whole turns
    if (sweep(to) - (sweep(from) + turn)).abs() > 1.0 {
        return false;
    }
    let (l, h) = (r0.max(r1).max(r2) * turn.max(0.0), (r2 - r1).abs());
    let past = if l > 0.0 {
        (l * l + h * h) / (2.0 * l.max(h))
    } else {
        0.0
    };
    // (an arc given with its ends on two circles is that much nearer neither)
    past.max(h) + (r1 - r0).abs() <= reach
}

/// What of two lines running back along each other is left.
enum Sliver {
    /// The first is within `near` of the second: it goes, and the second starts here.
    A(Segment),
    /// The second is within `near` of the first: it goes, and the first ends here.
    B(Segment),
    /// Each is within `near` of the other.
    Both,
}

/// The sliver of the lines `a` then `b` (a joint where a short run was removed): their
/// directions are opposite and the one's ends are within `near` of the other's line.
fn sliver(a: &Segment, b: &Segment, near: f64) -> Option<Sliver> {
    let (Segment::Line { start: a0, end: a1 }, Segment::Line { start: b0, end: b1 }) = (*a, *b)
    else {
        return None;
    };
    let (da, db) = (a1 - a0, b1 - b0);
    let (la, lb) = (da.length(), db.length());
    if !(la > 0.0 && lb > 0.0) {
        return None;
    }
    let (ua, ub) = (da * (1.0 / la), db * (1.0 / lb));
    // opposite, and a hair off parallel over the shorter: `near` at its far end
    if !(ua.dot(ub) < 0.0 && (ua.x * ub.y - ua.y * ub.x).abs() * la.min(lb) <= near * (1.0 + 1e-9))
    {
        return None;
    }
    // the first's start is within `near` of the second's line, and the second's end of the first's
    let off = |p: Point2, q: Point2, u: Vec2| {
        let d = p - q;
        (d.x * u.y - d.y * u.x).abs()
    };
    // (`near` to a rounding: a strip exactly the resolution wide is one)
    let reach = near * (1.0 + 1e-9);
    if off(a0, b0, ub) > reach || off(b1, a0, ua) > reach {
        return None;
    }
    let onto = |p: Point2, q: Point2, u: Vec2| {
        let d = p - q;
        q + u * (d.x * u.x + d.y * u.y)
    };
    if la + near < lb {
        // `b` runs on past where `a` began: it starts there
        Some(Sliver::A(Segment::line(onto(a0, b0, ub), b1)))
    } else if lb + near < la {
        Some(Sliver::B(Segment::line(a0, onto(b1, a0, ua))))
    } else {
        Some(Sliver::Both)
    }
}

impl Region {
    /// [`Region::new`] over loops whose segments no longer than the resolution are merged
    /// away first ([`without_short`] at `res.zone()`; module docs): the reader of a sheet.
    ///
    /// # Errors
    ///
    /// Those of [`Region::new`]; a loop all of whose segments are short is
    /// [`PlanarError::Empty`].
    pub fn new_collapsing(
        outer: Vec<Segment>,
        holes: Vec<Vec<Segment>>,
        res: Resolution,
    ) -> Result<Self, PlanarError> {
        let near = res.zone().mm();
        Self::new(
            without_short(outer, near),
            holes.into_iter().map(|h| without_short(h, near)).collect(),
            res,
        )
    }
}

#[cfg(test)]
#[allow(clippy::expect_used)]
mod tests {
    use super::*;

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    #[test]
    fn sliver_both_with_diagonal_offset_stays_closed() {
        let res = Resolution::DEFAULT;
        let d = 0.9 * res.zone().mm();
        // Horizontal sliver sticking right from (0,0) to (10,0), short vertical tip `d`,
        // returning slightly longer to (-d, d); main square lies above y = d.
        let outer = vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, d)),
            Segment::line(p(10.0, d), p(-d, d)),
            Segment::line(p(-d, d), p(-d, 10.0)),
            Segment::line(p(-d, 10.0), p(-10.0, 10.0)),
            Segment::line(p(-10.0, 10.0), p(-10.0, 0.0)),
            Segment::line(p(-10.0, 0.0), p(0.0, 0.0)),
        ];
        let region = Region::new_collapsing(outer, Vec::new(), res).expect("region closes");
        assert!(
            (region.area() - 100.0).abs() < 1e-3,
            "area {}",
            region.area()
        );
    }

    #[test]
    fn sliver_b_followed_by_arc_snaps_arc_start() {
        let res = Resolution::DEFAULT;
        let near = res.zone().mm();
        let y0 = near;
        let y1 = near * (1.0 + 5e-10);
        // `a`: (0,0)->(10,0), short: (10,0)->(10,y0) (length near <= near),
        // `b`: (10,y0)->(4,y1) (lb ≈ 6 < la = 10 -> Sliver::B; off(b1, a0, ua) = y1 > near),
        // followed by a semicircle arc from (4,y1) up to (4, 4+y1), then closing back to (0,0).
        let outer = vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, y0)),
            Segment::line(p(10.0, y0), p(4.0, y1)),
            Segment::arc(
                p(4.0, 2.0 + y1),
                p(4.0, y1),
                p(4.0, 4.0 + y1),
                Sense::Forward,
            ),
            Segment::line(p(4.0, 4.0 + y1), p(0.0, 4.0 + y1)),
            Segment::line(p(0.0, 4.0 + y1), p(0.0, 0.0)),
        ];
        let region = Region::new_collapsing(outer, Vec::new(), res).expect("region closes");
        assert!(region.area() > 5.0);
    }

    /// A turn about the origin and then a move, by which a loop is placed.
    type Place = (f64, Vec2);

    fn placed(q: Point2, (angle, by): Place) -> Point2 {
        let (s, c) = scx_num::fmath::sin_cos(angle);
        p(q.x * c - q.y * s, q.x * s + q.y * c) + by
    }

    /// The sliver of the first test, `d` along by `d` across, between the neighbours `last` (ending
    /// at the origin) and `first` (starting where the sliver ends), the loop closed by `rest`, from
    /// every start, both ways round, as drawn, turned and 1000 mm off.
    fn between(
        last: Segment,
        d: f64,
        first: Segment,
        rest: &[Segment],
    ) -> Vec<(Vec<Segment>, Place)> {
        let mut loop_ = vec![
            last,
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, d)),
            Segment::line(p(10.0, d), first.start()),
            first,
        ];
        loop_.extend_from_slice(rest);
        let back: Vec<Segment> = loop_.iter().rev().map(Segment::reversed).collect();
        let mut all = Vec::new();
        for l in [loop_, back] {
            for k in 0..l.len() {
                for angle in [0.0, 0.7, 2.9] {
                    for by in [Vec2::new(0.0, 0.0), Vec2::new(1000.0, -1000.0)] {
                        let to = |q| placed(q, (angle, by));
                        let mut turned: Vec<Segment> = l
                            .iter()
                            .map(|s| match *s {
                                Segment::Arc {
                                    centre,
                                    start,
                                    end,
                                    sense,
                                } => Segment::arc(to(centre), to(start), to(end), sense),
                                Segment::Cubic { start, c1, c2, end } => {
                                    Segment::cubic(to(start), to(c1), to(c2), to(end))
                                }
                                Segment::Line { start, end } => Segment::line(to(start), to(end)),
                                _ => unreachable!("no loop here has another kind"),
                            })
                            .collect();
                        turned.rotate_left(k);
                        all.push((turned, (angle, by)));
                    }
                }
            }
        }
        all
    }

    /// Each arc's centre, and how far its two ends are from it.
    fn arcs(segments: &[Segment]) -> Vec<(Point2, [f64; 2])> {
        segments
            .iter()
            .filter_map(|s| match *s {
                Segment::Arc {
                    centre, start, end, ..
                } => Some((centre, [start, end].map(|q| centre.distance(q)))),
                _ => None,
            })
            .collect()
    }

    /// Between two lines the joint is half way: neither end moves by the zone.
    #[test]
    fn two_lines_meet_half_way() {
        let res = Resolution::DEFAULT;
        let d = 0.9 * res.zone().mm();
        let last = Segment::line(p(-10.0, 0.0), p(0.0, 0.0));
        let first = Segment::line(p(-d, d), p(-d, 10.0));
        let rest = [
            Segment::line(p(-d, 10.0), p(-10.0, 10.0)),
            Segment::line(p(-10.0, 10.0), p(-10.0, 0.0)),
        ];
        for (l, place) in between(last, d, first, &rest) {
            let region = Region::new_collapsing(l, Vec::new(), res).expect("closes");
            let segments = region.outer().segments();
            assert_eq!(segments.len(), 4);
            let mid = placed(p(-0.5 * d, 0.5 * d), place);
            let off = segments
                .iter()
                .map(|s| s.start().distance(mid))
                .fold(f64::INFINITY, f64::min);
            assert!(off < 1e-11, "{off:e}");
            // the trapezoid's corners are the square's, but the joint at (-d/2, d/2)
            let want = 100.0 - 10.0 * d + 0.25 * d * d;
            assert!((region.area() - want).abs() < 1e-7, "{}", region.area());
        }
    }

    /// Beside one arc or between two, every arc keeps its centre and its radius, whichever side of
    /// the sliver it is on; one beside a line keeps both its ends too.
    #[test]
    fn an_arc_beside_a_sliver_stays_on_its_circle() {
        let res = Resolution::DEFAULT;
        let d = 0.8 * res.zone().mm();
        // a quarter arc into the origin from below left, its tangent there along +x
        let into = Segment::arc(p(0.0, 5.0), p(-5.0, 5.0), p(0.0, 0.0), Sense::Forward);
        // a half arc from the sliver's end up and round to the left, over the first one's start
        let out = Segment::arc(p(-d, 5.0 + d), p(-d, d), p(-d, 10.0 + d), Sense::Forward);
        // a quarter arc up from the sliver's end; at each arc's ends the loop has a corner, for an
        // arc that ends beside its circle is not proved clear of a neighbour that runs on smoothly
        let up = Segment::arc(
            p(-3.0 - d, d),
            p(-d, d),
            p(-3.0 - d, 3.0 + d),
            Sense::Forward,
        );
        let two = between(
            into,
            d,
            up,
            &[
                Segment::line(p(-3.0 - d, 3.0 + d), p(-3.0 - d, 12.0)),
                Segment::line(p(-3.0 - d, 12.0), p(-8.0, 12.0)),
                Segment::line(p(-8.0, 12.0), p(-8.0, 5.0)),
                Segment::line(p(-8.0, 5.0), p(-5.0, 5.0)),
            ],
        );
        let one = between(
            Segment::line(p(-10.0, 0.0), p(0.0, 0.0)),
            d,
            out,
            &[
                Segment::line(p(-d, 10.0 + d), p(-10.0, 10.0 + d)),
                Segment::line(p(-10.0, 10.0 + d), p(-10.0, 0.0)),
            ],
        );
        for (loops, count) in [(one, 1), (two, 2)] {
            for (l, _) in loops {
                let had = arcs(&l);
                let region = Region::new_collapsing(l, Vec::new(), res).expect("closes");
                let got = arcs(region.outer().segments());
                assert_eq!((had.len(), got.len()), (count, count));
                let mut moved = 0;
                for (c, [r, _]) in &had {
                    let (_, ends) = got.iter().find(|(k, _)| k == c).expect("its centre");
                    let off = ends.map(|q| (q - r).abs());
                    assert!(off.iter().all(|&o| o <= 1.01 * d), "{off:?}");
                    assert!(off.iter().any(|&o| o <= 1e-11), "{off:?}");
                    moved += usize::from(off.iter().any(|&o| o > 1e-11));
                }
                // of two arcs one ends beside its circle, as where a region closes a joint
                assert_eq!(moved, count - 1);
            }
        }
    }

    /// What `met` will not do: a joint further apart than a sliver's own ends stays open, and so
    /// does one whose line would leave where it was by more than `near` across.
    #[test]
    fn a_joint_no_sliver_explains_is_left_open() {
        let near = 1e-5;
        let line = |a: Point2, b: Point2| Segment::line(a, b);
        let arc = |s: Point2| Segment::arc(p(s.x, s.y + 2.0), s, p(s.x, s.y + 4.0), Sense::Forward);
        let last = line(p(-10.0, 0.0), p(0.0, 0.0));
        let at = |x: f64, y: f64| p(x * near, y * near);
        // within `near`: every reader closes it
        assert!(met(&last, &arc(at(0.5, 0.5)), near).is_none());
        // along the line and across it, each within `near`: the line meets the arc
        let (moved, first) = met(&last, &arc(at(0.9, 0.9)), near).expect("met");
        assert_eq!(moved, line(p(-10.0, 0.0), at(0.9, 0.9)));
        assert_eq!(first, arc(at(0.9, 0.9)));
        // the same gap all across the line
        assert!(met(&last, &arc(at(0.0, 1.2)), near).is_none());
        // two lines take it, half each
        assert!(met(&last, &line(at(0.0, 1.2), p(0.0, 9.0)), near).is_some());
        // too far for a sliver no wider than `near`
        assert!(met(&last, &line(at(1.1, 1.1), p(0.0, 9.0)), near).is_none());
    }

    /// The reviewer's loop on PR #921: a cubic into the origin, a sliver `d` by `d`, and an arc from
    /// its end. The cubic's end tangent is along the sliver, so its end moves by `d` across it, but
    /// with the end the curve goes 1.22 zones off just before it: it stays open, as it does where
    /// the last inner control is the end and there is no tangent. The same loop backwards moves the
    /// arc, which has a bound, and a line in the arc's place meets the cubic's end.
    #[test]
    fn a_cubic_before_a_curve_is_left_open() {
        let res = Resolution::DEFAULT;
        let near = res.zone().mm();
        let d = 0.95 * near;
        let rest = |end: Point2| {
            [
                Segment::line(end, p(0.0, 17.0)),
                Segment::line(p(0.0, 17.0), p(-10.0, 10.0)),
            ]
        };
        let arc = Segment::arc(
            p(10.0 + d, d),
            p(d, d),
            p(10.0 + d, 10.0 + d),
            Sense::Reversed,
        );
        let line = Segment::line(p(d, d), p(5.0, 12.0));
        // the second is straight: a region holds it as a line
        for (c1, c2, straight) in [
            (p(-5.0, 5.0), p(-near, 0.0), false),
            (p(-5.0, 5.0), p(0.0, 0.0), true),
            (p(-5.0, 6.0), p(0.0, 0.0), false),
        ] {
            let cubic = Segment::cubic(p(-10.0, 10.0), c1, c2, p(0.0, 0.0));
            let loops = between(cubic, d, arc, &rest(arc.end()));
            let half = loops.len() / 2;
            for (i, (l, _)) in loops.into_iter().enumerate() {
                let had = arcs(&l);
                let got = Region::new_collapsing(l, Vec::new(), res);
                if i < half {
                    assert!(matches!(got, Err(PlanarError::Open { .. })), "{got:?}");
                    continue;
                }
                let region = got.expect("the arc moves");
                let now = arcs(region.outer().segments());
                let ([(c, [r, _])], [(k, ends)]) = (had.as_slice(), now.as_slice()) else {
                    panic!("one arc, {had:?}, {now:?}");
                };
                assert_eq!(c, k);
                assert!(ends.iter().all(|q| (q - r).abs() <= 1.001 * d), "{ends:?}");
            }
            for (l, _) in between(cubic, d, line, &rest(line.end())) {
                let had = cubics(&l);
                let region = Region::new_collapsing(l, Vec::new(), res).expect("the line moves");
                // a region turns its outer loop counter-clockwise
                let got = cubics(region.outer().segments());
                let back: Vec<Segment> = got.iter().map(Segment::reversed).collect();
                let kept = if straight {
                    got.is_empty()
                } else {
                    got == had || back == had
                };
                assert!(kept, "{got:?}, {had:?}");
            }
        }
    }

    fn cubics(segments: &[Segment]) -> Vec<Segment> {
        let cubic = |s: &&Segment| matches!(s, Segment::Cubic { .. });
        segments.iter().filter(cubic).copied().collect()
    }

    /// The reviewer's second loop: a gap [`Region::new`] closes is that reader's, to the bit, and
    /// one just over the zone is met half way.
    #[test]
    fn a_gap_within_the_zone_is_the_readers() {
        let res = Resolution::DEFAULT;
        let near = res.zone().mm();
        let a = 0.6 * near;
        for (d, own) in [
            (0.799_999_999_5 * near, true),
            (0.800_000_000_5 * near, false),
        ] {
            let corners = [
                p(-a, d),
                p(-a, 10.0),
                p(-10.0, 10.0),
                p(-10.0, 0.0),
                p(0.0, 0.0),
                p(10.0, 0.0),
                p(10.0, d),
            ];
            let line = |i: usize| Segment::line(corners[i], corners[(i + 1) % 7]);
            let loop_: Vec<Segment> = (0..7).map(line).collect();
            let bare: Vec<Segment> = (0..4).map(line).collect();
            let back =
                |l: &[Segment]| -> Vec<Segment> { l.iter().rev().map(Segment::reversed).collect() };
            // the joint is where the segment after it starts
            for (l, bare, at) in [
                (back(&loop_), back(&bare), corners[4]),
                (loop_, bare, corners[0]),
            ] {
                let plain = Region::new(bare, Vec::new(), res);
                assert_eq!(plain.is_ok(), own);
                let region = Region::new_collapsing(l, Vec::new(), res).expect("closes");
                let starts: Vec<Point2> = region
                    .outer()
                    .segments()
                    .iter()
                    .map(Segment::start)
                    .collect();
                assert_eq!(starts.contains(&at), own);
                assert_eq!(starts.contains(&p(-0.5 * a, 0.5 * d)), !own);
                if let Ok(plain) = plain {
                    assert!(
                        plain
                            .outer()
                            .segments()
                            .iter()
                            .all(|s| starts.contains(&s.start()))
                    );
                }
            }
        }
        // ulp by ulp at the border, what one leaves the other takes
        let last = Segment::line(p(-10.0, 0.0), p(0.0, 0.0));
        for ulp in 0..9_u64 {
            let gap = f64::from_bits(near.to_bits() - 4 + ulp);
            let first = Segment::line(p(0.0, gap), p(-5.0, 9.0));
            let bare = vec![last, first, Segment::line(p(-5.0, 9.0), p(-10.0, 0.0))];
            let open = Region::new(bare, Vec::new(), res).is_err();
            assert_eq!(met(&last, &first, near).is_some(), open, "{ulp}");
        }
    }

    /// Of the curves only an arc has its end moved, and only where it keeps the way it turns: the
    /// other kinds are held, before a line or after one.
    #[test]
    fn only_a_line_or_an_arc_moves() {
        let near = 1e-5;
        let at = |x: f64, y: f64| p(x * near, y * near);
        let o = p(0.0, 0.0);
        let next = Segment::arc(p(0.0, 5.0), at(0.9, 0.9), p(5.0, 5.0), Sense::Forward);
        let up = Segment::line(at(0.9, 0.9), p(0.0, 9.0));
        let start = p(-4.0, 1.0);
        let curves = [
            Segment::cubic(start, p(-3.0, 0.0), p(-1.0, 0.0), o),
            Segment::conic(start, p(-2.0, 0.0), o, 0.7).expect("conic"),
        ];
        for c in curves {
            assert!(met(&c, &next, near).is_none(), "{c:?}");
            let (held, line) = met(&c, &up, near).expect("the line moves");
            assert_eq!((held, line), (c, Segment::line(o, p(0.0, 9.0))));
            let (line, held) = met(&up.reversed(), &c.reversed(), near).expect("the line moves");
            assert_eq!((line.end(), held), (o, c.reversed()));
        }
        // an arc a little longer than the gap: its end would pass its start and turn all but once
        let tiny = |sense| Segment::arc(p(-0.55 * near, -9.0), at(-1.1, 0.0), o, sense);
        let behind = Segment::line(at(-1.2, 0.5), p(-5.0, 9.0));
        let back = Segment::cubic(behind.start(), p(-1.0, 3.0), p(-2.0, 5.0), p(-5.0, 9.0));
        assert!(met(&tiny(Sense::Reversed), &back, near).is_none());
        // one that turns all but once, its end past its start
        let r = 9.0;
        let whole = Segment::arc(p(0.0, r), at(0.5, 0.0), at(-0.7, 0.0), Sense::Forward);
        let on = Segment::cubic(at(0.6, 0.2), p(1.0, -3.0), p(2.0, -5.0), p(5.0, -9.0));
        assert!(met(&whole, &on, near).is_none());
    }
}
