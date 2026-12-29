// Written for solidcorex. Apache-2.0.
//! Where the loops of a drawing touch part way along their segments, for
//! [`Region::drawn`](crate::Region::drawn) (PF10442): a circle against the side of a slot, two
//! circles side by side, a hole's corner on another's side, an outline that comes back to
//! itself. Each such place gets a vertex in every segment through it, one point for all of them,
//! which is the form a region holds a touch in ([`crate::pinch`]).
//!
//! Nothing is proved here. A place found is where two segments meet as nearly as their numbers can
//! say; the region is built on the vertices only once its own checks have proved that the loops meet
//! nowhere else and do not cross there ([`crate::Region::with_pinches`]). A place not found, or one
//! those checks do not pass, is refused by them.
//!
//! - **Which places.** An end of one segment on the other, and the point where two of them run
//!   side by side: a line and an arc or a circle, two of those, and a curve of another kind
//!   against one of the three ([`crate::touch_split`]). Two curves of other kinds are not looked
//!   at. The two points there are no farther apart than the rounding they are read with
//!   ([`rounding`]). A gap or an overlap of more is one the drawing has, and is left as it is: to
//!   close it would move a side, by an amount that hangs on which side.
//! - **Which point.** A vertex a loop has there, else a point found on one of the segments: the
//!   least by `(x, y)` of those every circle on its own there can start at, else of all. Where a circle on its own starts is no vertex: neither that nor the order
//!   of the loops says which point it is. Where the points at a place, or a vertex near it, are
//!   apart by more than rounding, the place is left out.
//! - **A circle on its own** that meets the rest once starts there instead of at its seam: its
//!   wall begins and ends at the edge the touch makes, and is one wall wherever the circle was
//!   drawn from. Where no direction puts its start on the point to the last bit, and where it
//!   meets the rest more than once, it is arcs.
//! - **How much is looked at** ([`most`]) grows with the segments. A drawing that needs more is
//!   taken as given, so a touch in it is refused as one.

use scx_algo::box_tree::BoxTree;
use scx_base::union_find::{join, root};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::{Point2, Vec2};
use std::collections::BTreeMap;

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
    let places = Places::of(places(loops, &touches(loops, zone)?, zone));
    if places.all.is_empty() {
        return None;
    }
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
/// `None` where that takes more than [`most`].
fn touches(loops: &[Pending], zone: f64) -> Option<Vec<Touch>> {
    let mut all: Vec<(At, &Segment)> = Vec::new();
    let mut boxes: Vec<Extent2d> = Vec::new();
    for (l, given) in loops.iter().enumerate() {
        for (i, s) in given.segments.iter().enumerate() {
            // A segment with no box has a number out of range, which the region refuses.
            let b = s.bounds()?;
            let grow = Vec2::new(zone, zone);
            boxes.extend(Extent2d::hull([b.min() - grow, b.max() + grow]));
            all.push(((l, i), s));
        }
    }
    if boxes.len() != all.len() {
        return None;
    }
    let mut left = most(all.len());
    // perf: the region goes through the same pairs of boxes in its contact test
    let mut pairs = BoxTree::new(&boxes)
        .self_pairs_until(0.0, || {
            left = left.checked_sub(1).ok_or(())?;
            Ok::<(), ()>(())
        })
        .ok()?;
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
        let on = pair(a, b, zone, &mut left).into_iter();
        let on = on.filter(|on| !drawn(on));
        out.extend(on.map(|on| Touch { at: [p, q], on }));
        if left == 0 {
            return None;
        }
    }
    Some(out)
}

/// The most steps the touches of `segments` segments are looked for with: a step of the search
/// for pairs of boxes that meet, such a pair, or a stretch of a curve. A plate of holes has a few
/// for each segment; the first term leaves small drawings every pair of theirs.
const fn most(segments: usize) -> usize {
    (1 << 16) + 64 * segments
}

/// Whether nothing longer than `zone` stands between segments `i < j` of a loop, one way round it
/// or the other: they meet at their joint, or at the short pieces it is drawn with.
fn next(segments: &[Segment], i: usize, j: usize, zone: f64) -> bool {
    let short = |s: &Segment| s.length_bound() <= zone;
    let between = segments.get(i + 1..j).unwrap_or_default();
    let mut round = segments.iter().skip(j + 1).chain(segments.iter().take(i));
    between.iter().all(short) || round.all(short)
}

/// The most that rounding puts between two readings of one point, from numbers no larger than
/// `scale`: each is a chain of fewer than eight rounded operations (as
/// [`crate::pinch::touches_to_rounding`] reads a pinch).
fn rounding(scale: f64) -> f64 {
    gamma(16) * 2.0 * scale
}

/// The largest number a point of `s` is read from: a coordinate of its box, and for an arc or a
/// circle of its centre with the radius.
fn scale(s: &Segment) -> f64 {
    let mag = |p: Point2| p.x.abs().max(p.y.abs());
    let box_ = s
        .bounds()
        .map_or(f64::INFINITY, |b| mag(b.min()).max(mag(b.max())));
    round(s).map_or(box_, |(c, r)| box_.max(mag(c) + r))
}

/// The centre and the radius of an arc or a circle.
fn round(s: &Segment) -> Option<(Point2, f64)> {
    match *s {
        Segment::Arc { centre, start, .. } => Some((centre, centre.distance(start))),
        Segment::Circle { centre, radius, .. } => Some((centre, radius)),
        _ => None,
    }
}

/// The point `by` from `from` towards `to` (away from it, for a `by` below zero).
fn towards(from: Point2, to: Point2, by: f64) -> Option<Point2> {
    let v = to - from;
    let l = v.length();
    (l > 0.0).then(|| from + v * (by / l))
}

/// The point of `s` nearest `p`. A circle's does not hang on where it starts.
fn near(s: &Segment, p: Point2) -> Option<Point2> {
    match *s {
        Segment::Circle { centre, radius, .. } => towards(centre, p, radius),
        _ => s.closest_param(p).map(|t| s.points().point(t)),
    }
}

/// Where `a` and `b` touch: the point on each. What is looked at is taken from `left`.
fn pair(a: &Segment, b: &Segment, zone: f64, left: &mut usize) -> Vec<[Point2; 2]> {
    let most = rounding(scale(a).max(scale(b)));
    // a point found on the curve a segment is a piece of, where it is on the piece
    let on = |s: &Segment, p: Point2| near(s, p).is_some_and(|q| q.distance(p) <= most);
    let mut out = beside(a, b, zone, left);
    out.retain(|&[p, q]| on(a, p) && on(b, q));
    let ends = |s: &Segment| {
        let own = !matches!(s, Segment::Circle { .. });
        [s.start(), s.end()].into_iter().filter(move |_| own)
    };
    out.extend(ends(a).filter_map(|p| Some([p, near(b, p)?])));
    out.extend(ends(b).filter_map(|q| Some([near(a, q)?, q])));
    out.retain(|&[p, q]| p.distance(q) <= most);
    out
}

/// Where the curves `a` and `b` are pieces of run beside each other, their gap stationary: the point
/// on each, the same two whichever is given first.
fn beside(a: &Segment, b: &Segment, zone: f64, left: &mut usize) -> Vec<[Point2; 2]> {
    let turned = |v: Vec<[Point2; 2]>| v.into_iter().map(|[p, q]| [q, p]).collect();
    if a.is_general() {
        let on = crate::touch_split::beside(a, b, zone, left);
        return on
            .into_iter()
            .filter_map(|p| Some([p, near(b, p)?]))
            .collect();
    }
    if b.is_general() {
        return turned(beside(b, a, zone, left));
    }
    let found = match (round(a), round(b)) {
        (None, Some((c, r))) => {
            let (s, e) = (a.start(), a.end());
            let d = e - s;
            let t = (c - s).dot(d) / d.dot(d);
            let foot = s + d * t;
            (t > 0.0 && t < 1.0)
                .then(|| towards(c, foot, r).map(|p| [foot, p]))
                .flatten()
        }
        (Some(_), None) => return turned(beside(b, a, zone, left)),
        (Some((c, r)), Some((d, q))) => {
            // side by side, or the smaller inside the larger: then its point is away from the
            // larger's centre
            let apart = c.distance(d);
            let outside = (apart - (r + q)).abs() <= (apart - (r - q).abs()).abs();
            let by = |own: f64, other: f64| if outside || own > other { own } else { -own };
            towards(c, d, by(r, q))
                .zip(towards(d, c, by(q, r)))
                .map(|(p, q)| [p, q])
        }
        (None, None) => None,
    };
    found.into_iter().collect()
}

/// A place where segments touch: its one point, and the segments through it.
struct Place {
    at: Point2,
    through: Vec<At>,
}

/// The places of a drawing, and those each segment goes through.
struct Places {
    all: Vec<Place>,
    of: BTreeMap<At, Vec<usize>>,
}

impl Places {
    fn of(all: Vec<Place>) -> Self {
        let mut of: BTreeMap<At, Vec<usize>> = BTreeMap::new();
        for (k, place) in all.iter().enumerate() {
            for &at in &place.through {
                of.entry(at).or_default().push(k);
            }
        }
        Self { all, of }
    }

    /// The points of the places segment `at` goes through.
    fn on(&self, at: At) -> impl Iterator<Item = Point2> + '_ {
        let of = self.of.get(&at).into_iter().flatten();
        of.filter_map(|&k| self.all.get(k)).map(|q| q.at)
    }
}

/// The touches that are at one place, each place with its point ([module](self)).
///
/// They are gathered by the cells, a resolution wide, that their points lie in: those in one cell
/// or in two that meet are one place. Two real places are never that near, as the region asks more
/// than that between two joints, and one gathered from such two is left out.
fn places(loops: &[Pending], touches: &[Touch], zone: f64) -> Vec<Place> {
    let segment = |(l, i): At| loops.get(l).and_then(|l| l.segments.get(i));
    #[allow(clippy::cast_possible_truncation, reason = "at most 1e9 over 1e-7")]
    let cell = |p: Point2| ((p.x / zone).floor() as i64, (p.y / zone).floor() as i64);
    // perf: nine looks into the cells for each point, whatever else is in the drawing
    let mut parent: Vec<usize> = (0..touches.len()).collect();
    let mut cells: BTreeMap<(i64, i64), usize> = BTreeMap::new();
    for (k, t) in touches.iter().enumerate() {
        for (x, y) in t.on.map(cell) {
            for dx in -1..=1 {
                for dy in -1..=1 {
                    if let Some(&other) = cells.get(&(x + dx, y + dy)) {
                        join(&mut parent, other, k);
                    }
                }
            }
            cells.entry((x, y)).or_insert(k);
        }
    }
    let mut groups: BTreeMap<usize, Vec<&Touch>> = BTreeMap::new();
    for (k, t) in touches.iter().enumerate() {
        groups.entry(root(&mut parent, k)).or_default().push(t);
    }
    groups
        .into_values()
        .filter_map(|here| {
            let mut through: Vec<At> = here.iter().flat_map(|t| t.at).collect();
            through.sort_unstable();
            through.dedup();
            let lone = |(l, _): At| {
                let one = loops.get(l).map(|l| l.segments.as_slice());
                matches!(one, Some([Segment::Circle { .. }]))
            };
            let most = through.iter().filter_map(|&at| segment(at)).map(scale);
            let most = rounding(most.fold(0.0, f64::max));
            let found: Vec<Point2> = here.iter().flat_map(|t| t.on).collect();
            let first = *found.first()?;
            let vertices: Vec<Point2> = through
                .iter()
                .filter(|&&at| !lone(at))
                .filter_map(|&at| segment(at))
                .flat_map(|s| [s.start(), s.end()])
                .filter(|p| p.distance(first) < zone)
                .collect();
            let least = |of: &[Point2]| {
                let of = of.iter().copied();
                of.min_by(|a, b| crate::pinch::in_order(*a, *b))
            };
            // a point found on one circle can be a bit off another, which then cannot start there
            let starts = |p: &Point2| {
                let alone = through.iter().filter(|&&at| lone(at));
                alone.filter_map(|&at| segment(at)).all(|s| match *s {
                    Segment::Circle {
                        centre,
                        radius,
                        sense,
                        ..
                    } => starting_at(centre, radius, *p, sense).is_some(),
                    _ => true,
                })
            };
            let whole: Vec<Point2> = found.iter().copied().filter(starts).collect();
            let at = least(&vertices)
                .or_else(|| least(&whole))
                .or_else(|| least(&found))?;
            let mut points = found.iter().chain(&vertices);
            let one = points.all(|p| p.distance(at) <= most);
            one.then_some(Place { at, through })
        })
        .collect()
}

/// Loop `l`'s `segments` with a vertex at each of `places` they go through, and the segment
/// each piece is of.
fn through(
    l: usize,
    segments: &[Segment],
    places: &Places,
    zone: f64,
) -> (Vec<Segment>, Vec<usize>) {
    // a joint of the loop near a place is that place, whichever of its two segments it names
    let joint = |p: Point2, k: usize| places.on((l, k)).find(|q| q.distance(p) < zone);
    let n = segments.len();
    let (mut out, mut from) = (Vec::with_capacity(n), Vec::with_capacity(n));
    for (i, s) in segments.iter().enumerate() {
        let on = places.on((l, i));
        if n == 1 && matches!(s, Segment::Circle { .. }) {
            let pieces = circle(s, on.collect());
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
            .filter(|q| !ends.contains(q))
            .filter_map(|q| Some((s.closest_param(q)?, q)))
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
        &[(_, p)] if s.start() == p => vec![*s],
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
