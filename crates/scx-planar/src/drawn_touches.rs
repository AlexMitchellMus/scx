// Written for solidcorex. Apache-2.0.
//! Where the loops of a drawing touch part way along their segments, for
//! [`Region::drawn`](crate::Region::drawn) (PF10442): a circle against the side of a slot, two
//! circles side by side, a hole's corner on another's side, an outline that comes back to
//! itself. Each such place gets a vertex in every segment through it, one point for all of them,
//! which is the form a region holds a touch in ([`crate::pinch`]).
//!
//! Nothing is proved here. A place found is where two segments come nearer each other than the
//! resolution without a joint of theirs there; the region is built on the vertices only once its
//! own checks have proved that the loops meet nowhere else and do not cross there
//! ([`crate::Region::with_pinches`]). A place not found, or one those checks do not pass, is
//! refused by them.
//!
//! - **Which places.** An end of one segment on the other, and the point where two of them run
//!   side by side: a line and an arc or a circle, two of those, and a curve of another kind
//!   against one of the three ([`crate::touch_split`]). Two curves of other kinds are not looked
//!   at. The gap or the overlap there is less than the resolution by more than the rounding it is
//!   read with; a wall of exactly the resolution stays a wall, so its loops do not touch.
//! - **Which point.** A vertex a loop has there, the least by `(x, y)`; else a point of a circle
//!   or an arc; else the one found on the other two. The segments through the place are moved to
//!   it, by less than the resolution, as the two ends at a joint are.
//! - **A circle on its own** that meets the rest once starts there instead of at its seam: its
//!   wall begins and ends at the edge the touch makes, and is one wall wherever the circle was
//!   drawn from. Where no direction puts its start on the point to the last bit, and where it
//!   meets the rest more than once, it is arcs.

use scx_algo::box_tree::BoxTree;
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::{Point2, Vec2};

use crate::region::Pending;
use crate::segment::Segment;

/// The segments of the loops of a drawing with a vertex at every touch.
pub(crate) struct Met {
    pub(crate) loops: Vec<Pending>,
    /// For each loop, the segment given that each of its segments is or is a piece of.
    pub(crate) from: Vec<Vec<usize>>,
}

/// A segment by its loop and its place there.
type At = (usize, usize);

/// Two segments that touch, and the point of it on each.
struct Touch {
    at: [At; 2],
    on: [Point2; 2],
}

/// `loops`, a vertex put where they touch part way along a segment; `None` where they do not.
/// `zone` is the resolution's.
pub(crate) fn met(loops: &[Pending], zone: f64) -> Option<Met> {
    let touches = touches(loops, zone);
    if touches.is_empty() {
        return None;
    }
    let places = places(loops, &touches, zone);
    let mut out = Vec::with_capacity(loops.len());
    let mut from = Vec::with_capacity(loops.len());
    for (l, given) in loops.iter().enumerate() {
        let (segments, of) = through(l, &given.segments, &places, zone);
        out.push(Pending { segments, ..*given });
        from.push(of);
    }
    Some(Met { loops: out, from })
}

/// Every pair of segments that touch away from a joint they share, least pair first.
fn touches(loops: &[Pending], zone: f64) -> Vec<Touch> {
    let mut all: Vec<(At, &Segment)> = Vec::new();
    let mut boxes: Vec<Extent2d> = Vec::new();
    for (l, given) in loops.iter().enumerate() {
        for (i, s) in given.segments.iter().enumerate() {
            // A segment with no box has a number out of range, which the region refuses.
            let Some(b) = s.bounds() else {
                return Vec::new();
            };
            let grow = Vec2::new(zone, zone);
            boxes.extend(Extent2d::hull([b.min() - grow, b.max() + grow]));
            all.push(((l, i), s));
        }
    }
    if boxes.len() != all.len() {
        return Vec::new();
    }
    // perf: the region goes through the same pairs of boxes in its contact test
    let mut pairs = BoxTree::new(&boxes).self_pairs(0.0);
    pairs.sort_unstable();
    let mut out = Vec::new();
    for (i, j) in pairs {
        let (Some(&(p, a)), Some(&(q, b))) = (all.get(i), all.get(j)) else {
            continue;
        };
        let own = loops.get(p.0).filter(|_| p.0 == q.0);
        if own.is_some_and(|l| next(&l.segments, p.1, q.1, zone)) {
            continue;
        }
        let vertex = |s: &Segment, p: Point2| s.start() == p || s.end() == p;
        // where each has a vertex at the one point the loops are drawn as a region holds them
        let drawn = |on: &[Point2; 2]| on[0] == on[1] && vertex(a, on[0]) && vertex(b, on[1]);
        let on = pair(a, b, zone).filter(|on| !drawn(on));
        out.extend(on.map(|on| Touch { at: [p, q], on }));
    }
    out
}

/// Whether nothing longer than `zone` stands between segments `i < j` of a loop, one way round it
/// or the other: they meet at their joint, or at the short pieces it is drawn with.
fn next(segments: &[Segment], i: usize, j: usize, zone: f64) -> bool {
    let short = |s: &Segment| s.length_bound() <= zone;
    let between = segments.get(i + 1..j).unwrap_or_default();
    let mut round = segments.iter().skip(j + 1).chain(segments.iter().take(i));
    between.iter().all(short) || round.all(short)
}

/// Whether `a` and `b` are nearer each other than `zone` by more than the rounding of numbers of
/// their size.
fn within(a: Point2, b: Point2, scale: f64, zone: f64) -> bool {
    a.distance(b) + gamma(16) * scale < zone
}

/// The largest coordinate of `s`, by its box.
fn scale(s: &Segment) -> f64 {
    s.bounds().map_or(f64::INFINITY, |b| {
        [b.min().x, b.min().y, b.max().x, b.max().y]
            .into_iter()
            .fold(0.0, |m, v| f64::max(m, v.abs()))
    })
}

/// The centre and the radius of an arc or a circle.
fn round(s: &Segment) -> Option<(Point2, f64)> {
    match *s {
        Segment::Arc { centre, start, .. } => Some((centre, centre.distance(start))),
        Segment::Circle { centre, radius, .. } => Some((centre, radius)),
        _ => None,
    }
}

/// Where `a` and `b` touch: the point on each, in order along `a`.
fn pair(a: &Segment, b: &Segment, zone: f64) -> impl Iterator<Item = [Point2; 2]> {
    let size = scale(a).max(scale(b));
    let near = |s: &Segment, p: Point2| s.closest_param(p).map(|t| s.points().point(t));
    let mut out: Vec<[Point2; 2]> = Vec::new();
    // side by side: the point found on one, and the nearest to it on the other
    for p in beside(a, b, zone) {
        if let Some(q) = near(b, p)
            && let Some(p) = near(a, q)
        {
            out.push([p, q]);
        }
    }
    let ends = |s: &Segment| {
        let own = !matches!(s, Segment::Circle { .. });
        [s.start(), s.end()].into_iter().filter(move |_| own)
    };
    out.extend(ends(a).filter_map(|p| Some([p, near(b, p)?])));
    out.extend(ends(b).filter_map(|q| Some([near(a, q)?, q])));
    out.retain(|&[p, q]| within(p, q, size, zone));
    out.into_iter()
}

/// The points of `a` where it runs beside `b`: where the gap between the two curves they are
/// pieces of is stationary, on `a`'s curve.
fn beside(a: &Segment, b: &Segment, zone: f64) -> Vec<Point2> {
    let towards = |from: Point2, to: Point2, by: f64| {
        let v = to - from;
        let l = v.length();
        (l > zone).then(|| from + v * (by / l))
    };
    let foot = |line: &Segment, c: Point2| {
        let (s, e) = (line.start(), line.end());
        let d = e - s;
        let t = (c - s).dot(d) / d.dot(d);
        (t > 0.0 && t < 1.0).then(|| s + d * t)
    };
    match (a, b, round(a), round(b)) {
        (Segment::Line { .. }, _, _, Some((c, _))) => foot(a, c).into_iter().collect(),
        (_, Segment::Line { .. }, Some((c, r)), _) => foot(b, c)
            .and_then(|f| towards(c, f, r))
            .into_iter()
            .collect(),
        // Two circles: on the line of their centres, the side the other is on, or away from it
        // where one lies inside the other.
        (_, _, Some((c, r)), Some((d, q))) => {
            let apart = c.distance(d);
            let side = if (apart - (r + q)).abs() < zone || apart > r {
                r
            } else if q > r {
                -r
            } else {
                r
            };
            towards(c, d, side).into_iter().collect()
        }
        _ if a.is_general() => crate::touch_split::beside(a, b, zone),
        _ if b.is_general() => crate::touch_split::beside(b, a, zone),
        _ => Vec::new(),
    }
}

/// A place where segments touch: its one point, and the segments through it.
struct Place {
    at: Point2,
    through: Vec<At>,
}

/// The touches that are at one place, each place with its point ([module](self)).
fn places(loops: &[Pending], touches: &[Touch], zone: f64) -> Vec<Place> {
    let segment = |(l, i): At| loops.get(l).and_then(|l| l.segments.get(i));
    let mut left: Vec<&Touch> = touches.iter().collect();
    let mut out = Vec::new();
    while !left.is_empty() {
        let first = left.remove(0);
        let mut here = vec![first];
        // the touches nearer than the resolution to the first; one further along is a place of
        // its own, and the region says whether the two are apart
        left.retain(|t| {
            let same =
                t.on.iter()
                    .any(|p| first.on.iter().any(|q| p.distance(*q) < zone));
            if same {
                here.push(t);
            }
            !same
        });
        let near = |p: Point2| first.on.iter().any(|q| p.distance(*q) < zone);
        let mut through: Vec<At> = here.iter().flat_map(|t| t.at).collect();
        through.sort_unstable();
        through.dedup();
        let vertex = through
            .iter()
            .filter_map(|&at| segment(at))
            .flat_map(|s| [s.start(), s.end()])
            .filter(|&p| near(p))
            .min_by(|a, b| crate::pinch::in_order(*a, *b));
        let on_round = here.iter().find_map(|t| {
            t.at.iter()
                .zip(t.on)
                .find(|&(&at, _)| segment(at).is_some_and(|s| round(s).is_some()))
                .map(|(_, p)| p)
        });
        let Some(at) = vertex.or(on_round).or_else(|| first.on.first().copied()) else {
            continue;
        };
        out.push(Place { at, through });
    }
    out
}

/// Loop `l`'s `segments` with a vertex at each of `places` they go through, and the segment
/// each piece is of.
fn through(
    l: usize,
    segments: &[Segment],
    places: &[Place],
    zone: f64,
) -> (Vec<Segment>, Vec<usize>) {
    // a joint of the loop near a place is that place, whether the place names its segment or not
    let joint = |p: Point2, k: usize| {
        let here = |q: &&Place| q.through.iter().any(|&(m, i)| m == l && i == k);
        let mut near = places.iter().filter(|q| q.at.distance(p) < zone);
        near.find(here).map(|q| q.at)
    };
    let n = segments.len();
    let (mut out, mut from) = (Vec::with_capacity(n), Vec::with_capacity(n));
    for (i, s) in segments.iter().enumerate() {
        let on = places.iter().filter(|q| q.through.contains(&(l, i)));
        if n == 1 && matches!(s, Segment::Circle { .. }) {
            let pieces = circle(s, on.map(|q| q.at).collect());
            from.extend(pieces.iter().map(|_| i));
            out.extend(pieces);
            continue;
        }
        let ends = [
            joint(s.start(), i).or_else(|| joint(s.start(), (i + n - 1) % n)),
            joint(s.end(), i).or_else(|| joint(s.end(), (i + 1) % n)),
        ];
        let ends = [
            ends[0].unwrap_or_else(|| s.start()),
            ends[1].unwrap_or_else(|| s.end()),
        ];
        let mut cuts: Vec<(f64, Point2)> = on
            .filter(|q| !ends.contains(&q.at))
            .filter_map(|q| Some((s.closest_param(q.at)?, q.at)))
            .filter(|&(t, _)| t > 0.0 && t < 1.0)
            .collect();
        cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
        if cuts.is_empty() && ends == [s.start(), s.end()] {
            out.push(*s);
            from.push(i);
            continue;
        }
        let (mut t0, mut p0) = (0.0, ends[0]);
        for (t1, p1) in cuts.into_iter().chain([(1.0, ends[1])]) {
            let Some(piece) = s.part(t0, t1) else {
                continue;
            };
            let moved = piece.moved_to([p0, p1]);
            out.extend(moved.segments().iter().copied());
            from.extend(moved.segments().iter().map(|_| i));
            (t0, p0) = (t1, p1);
        }
    }
    (out, from)
}

/// The circle `s`, a loop on its own, through the points `at` ([module](self)).
fn circle(s: &Segment, at: Vec<Point2>) -> Vec<Segment> {
    let &Segment::Circle {
        centre,
        radius,
        sense,
        ..
    } = s
    else {
        return vec![*s];
    };
    let mut at: Vec<(f64, Point2)> = at
        .into_iter()
        .filter_map(|p| Some((s.closest_param(p)?, p)))
        .collect();
    at.sort_by(|a, b| a.0.total_cmp(&b.0));
    match at.as_slice() {
        [] => vec![*s],
        &[(_, p)] => {
            if let Some(whole) = starting_at(centre, radius, p, sense) {
                return vec![whole];
            }
            // the point across it, which a direction and a radius give
            let across = centre + (centre - p) * (radius / centre.distance(p));
            vec![
                Segment::arc(centre, p, across, sense),
                Segment::arc(centre, across, p, sense),
            ]
        }
        many => many
            .iter()
            .zip(many.iter().cycle().skip(1))
            .map(|(a, b)| Segment::arc(centre, a.1, b.1, sense))
            .collect(),
    }
}

/// The whole circle that starts at `p` to the last bit. The direction to `p` can give a start a
/// bit beside it; the directions to the points a few bits away are tried then.
fn starting_at(
    centre: Point2,
    radius: f64,
    p: Point2,
    sense: scx_num::frame::Sense,
) -> Option<Segment> {
    let steps = [0.0, 1.0, -1.0, 2.0, -2.0].map(|k| k * 0.25 * f64::EPSILON);
    let size = p.x.abs().max(p.y.abs()).max(radius);
    steps
        .iter()
        .flat_map(|dy| steps.iter().map(move |dx| Vec2::new(*dx, *dy)))
        .filter_map(|d| Segment::circle_seamed_at(centre, radius, p + d * size, sense))
        .find(|c| c.start() == p)
}
