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

use crate::{Moved, PlanarError, Region, Segment};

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
/// meet if the sliver's ends stood further apart than `near`, no point moved by more than `near`
/// ([`met`]). A loop of no short segment comes back as
/// it is.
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
                    } else if let Some((Moved::One(met), _)) = met(&cut, &first.0, near) {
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
                    kept.pop();
                    kept.extend(moved.segments().iter().map(|&s| (s, false)));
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
/// `near` and no more than its own two ends can be, `near` along it and `near` across. `None`
/// where they are as they should be: within `near`, which every reader of the loop closes, or
/// further apart than that, or not to be joined with no point moved further than `near`. Those stay
/// open, and [`Region::new`] names the joint.
///
/// - Two lines meet half way, so each end moves by at most `near / sqrt(2)`.
/// - Beside a curve the line alone moves, to the curve's end: an arc keeps its centre and radius.
///   Of two curves the first one's end moves along or off itself, as [`Region::new`] closes a joint.
///   Such an end may go up to `sqrt(2) near`, but at most `near` square to its own direction: the
///   rest is along itself, where its new end is one the loop had.
fn met(last: &Segment, first: &Segment, near: f64) -> Option<(Moved, Segment)> {
    let (from, to) = (last.end(), first.start());
    let reach = near * (1.0 + 1e-9);
    let gap = from.distance(to);
    if gap <= near * (1.0 - 1e-9) || gap > core::f64::consts::SQRT_2 * reach {
        return None;
    }
    let beside = |s: &Segment, at: f64| {
        let along = s.derivative_at(at);
        ((to - from).cross(along)).abs() <= reach * along.length()
    };
    match (last, first) {
        (Segment::Line { start, .. }, Segment::Line { end, .. }) => {
            let mid = from + (to - from) * 0.5;
            Some((
                Moved::One(Segment::line(*start, mid)),
                Segment::line(mid, *end),
            ))
        }
        (_, Segment::Line { end, .. }) => {
            beside(first, 0.0).then(|| (Moved::One(*last), Segment::line(from, *end)))
        }
        _ => beside(last, 1.0).then(|| (last.moved_to([last.start(), to]), *first)),
    }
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
                                s => Segment::line(to(s.start()), to(s.end())),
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
        assert_eq!(moved.segments(), [line(p(-10.0, 0.0), at(0.9, 0.9))]);
        assert_eq!(first, arc(at(0.9, 0.9)));
        // the same gap all across the line
        assert!(met(&last, &arc(at(0.0, 1.2)), near).is_none());
        // two lines take it, half each
        assert!(met(&last, &line(at(0.0, 1.2), p(0.0, 9.0)), near).is_some());
        // too far for a sliver no wider than `near`
        assert!(met(&last, &line(at(1.1, 1.1), p(0.0, 9.0)), near).is_none());
    }
}
