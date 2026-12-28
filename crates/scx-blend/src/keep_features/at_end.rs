// Written for solidcorex. Apache-2.0.
//! A boss on the face a concave straight blend ends on (rows `PF10803`, `PF10804`): a post on a
//! floor, close to the corner of two walls whose upright edge is blended until the fill runs into it.
//!
//! The fill only adds material, so the post keeps its place and stands through the fill, the same set as
//! for a boss on a face the blend rolls on (the parent's docs): the blend of the body without the post,
//! with the post back on its foot. A post lower than the walls ends in the fill, which goes on over it.
//!
//! **Decided before the blend** ([`Fill::meets`]), in the section square to the edge. The fill lies
//! in the triangle of the edge and its two contacts; a round's lies outside its ball as well. The boss is
//! seen along the edge as an outline that holds its shadow: its extents along a number of ways. The part of
//! the triangle in that outline is convex, so its corner furthest from
//! the ball's centre tells a round's fill; the outline is drawn closer there until a round post is told
//! within the resolution. The outline may be too large (a boss that is hollow towards the fill), never too
//! small: a boss that only comes near the fill is taken off and put back, and the body is the same.
//!
//! Read between two planes, or nets proved planes (with promotion off a boss on a net is put back as it stands,
//! [`super::Column::alone`], row `PF10851`), for a blend of one size. Not read, and left to the blend as it is: a law's
//! size, a corner with a curved wall, a boss that touches a wall or reaches a ceiling (its foot
//! is no loop of its own, or its faces are not cut off), and a hole.

use super::{
    Along, BTreeMap, BTreeSet, Bend, BlendAsk, Brep, Character, Curve, Cx, EdgeShape, FaceId,
    Feature, Frame, InsertError, KeepError, Point3, Surface, TraceError, Vec2, Vec3, corners,
    feature, footprint, line_of, loop_box,
};
use crate::Size;
use crate::retried::Retried;
use scx_brep::EdgeId;
use scx_num::fmath;
use scx_surface::blend::Section;

/// The ways a boss's outline is measured to begin with, besides the fill's own normals.
const WAYS: u32 = 16;

/// The least turn between two ways: a round outline of 1 m is drawn within a nanometre there.
const LEAST_TURN: f64 = 1e-4;

/// How often the outline is drawn closer.
const CLOSER: u32 = 128;

/// The fill of a concave straight blend in the section square to its edge, which is the origin.
struct Fill {
    /// The section's axes.
    axes: [Vec3; 2],
    /// The contacts on the two faces.
    feet: [Vec2; 2],
    /// A round's ball: its centre and its radius.
    ball: Option<(Vec2, f64)>,
}

impl Fill {
    /// The fill between two planes from the edge through `origin` along `dir` to the contacts `feet`;
    /// `None` where the three lie on a line.
    fn of(origin: Point3, dir: Vec3, feet: [Point3; 2], round: bool) -> Option<Self> {
        let off = |p: Point3| {
            let w = p - origin;
            w - dir * w.dot(dir)
        };
        let [a, b] = feet.map(off);
        let x = a / a.length();
        let axes = [x, dir.cross(x)];
        let [a, b] = [a, b].map(|v| Vec2::new(v.dot(axes[0]), v.dot(axes[1])));
        let turn = a.x * b.y - a.y * b.x;
        if !(turn.is_finite() && turn != 0.0) {
            return None;
        }
        // the ball rests on each plane at its contact: its centre `c` has `c . a = a . a`, `c . b = b . b`
        let (aa, bb) = (a.x * a.x + a.y * a.y, b.x * b.x + b.y * b.y);
        let c = Vec2::new((aa * b.y - bb * a.y) / turn, (bb * a.x - aa * b.x) / turn);
        let ball = round.then(|| (c, fmath::hypot(c.x - a.x, c.y - a.y)));
        Some(Self {
            axes,
            feet: [a, b],
            ball,
        })
    }

    /// Whether a boss whose furthest reach along a way square to the edge, from the edge, is at
    /// most `reach`'s comes into the fill by more than `zone`.
    fn meets(&self, reach: impl Fn(Vec3) -> f64, zone: f64) -> bool {
        let [a, b] = self.feet;
        let unit = |x: f64, y: f64| {
            let l = fmath::hypot(x, y);
            Vec2::new(x / l, y / l)
        };
        let chord = unit(b.y - a.y, a.x - b.x);
        // away from the edge
        let far = chord.x * a.x + chord.y * a.y;
        let (chord, far) = if far < 0.0 {
            (Vec2::new(-chord.x, -chord.y), -far)
        } else {
            (chord, far)
        };
        let depth = |p: Vec2| match self.ball {
            Some((c, r)) => fmath::hypot(p.x - c.x, p.y - c.y) - r,
            None => far - chord.x * p.x - chord.y * p.y,
        };
        let own = [chord, unit(-a.y, a.x), unit(-b.y, b.x)];
        let turn = core::f64::consts::TAU;
        let mut turns: Vec<f64> = (own.into_iter())
            .map(|v| fmath::atan2(v.y, v.x))
            .flat_map(|t| [t.rem_euclid(turn), (t + 0.5 * turn).rem_euclid(turn)])
            .chain((0..WAYS).map(|i| turn * f64::from(i) / f64::from(WAYS)))
            .collect();
        turns.sort_unstable_by(f64::total_cmp);
        turns.dedup_by(|t, u| *t - *u < LEAST_TURN);
        let way = |t: f64| {
            let n = Vec2::new(fmath::cos(t), fmath::sin(t));
            (t, n, reach(self.axes[0] * n.x + self.axes[1] * n.y))
        };
        let mut ways: Vec<(f64, Vec2, f64)> = turns.into_iter().map(way).collect();
        let mut left = vec![Vec2::new(0.0, 0.0), a, b];
        for (_, n, most) in &ways {
            left = cut_back(&left, *n, *most);
        }
        // the outline is drawn closer round its corner deepest in the fill, until that is no corner in the
        // fill or none that a closer outline would cut off
        for _ in 0..CLOSER {
            let deepest = left
                .iter()
                .copied()
                .max_by(|p, q| depth(*p).total_cmp(&depth(*q)))
                .filter(|p| depth(*p) > zone);
            let Some(p) = deepest else {
                return false;
            };
            let slack = |(_, n, most): &(f64, Vec2, f64)| most - n.x * p.x - n.y * p.y;
            let tight = (ways.iter().enumerate())
                .min_by(|(_, v), (_, w)| slack(v).total_cmp(&slack(w)))
                .filter(|(_, w)| slack(w) <= zone);
            let Some((i, &(t, ..))) = tight else {
                return true;
            };
            let before = (i.checked_sub(1).and_then(|i| ways.get(i)))
                .or_else(|| ways.last())
                .map_or(t, |w| w.0);
            let after = ways.get(i + 1).or_else(|| ways.first()).map_or(t, |w| w.0);
            let gaps = [
                -0.5 * (t - before).rem_euclid(turn),
                0.5 * (after - t).rem_euclid(turn),
            ];
            let closer = gaps.into_iter().filter(|g| g.abs() > LEAST_TURN);
            let closer: Vec<_> = closer.map(|g| way((t + g).rem_euclid(turn))).collect();
            if closer.is_empty() {
                return true;
            }
            for (_, n, most) in &closer {
                left = cut_back(&left, *n, *most);
            }
            ways.extend(closer);
            ways.sort_unstable_by(|v, w| v.0.total_cmp(&w.0));
        }
        true
    }
}

/// The part of the convex polygon `points` no further along `n` than `most`.
fn cut_back(points: &[Vec2], n: Vec2, most: f64) -> Vec<Vec2> {
    let over = |p: Vec2| n.x * p.x + n.y * p.y - most;
    let mut left = Vec::with_capacity(points.len() + 1);
    let nexts = points.iter().cycle().skip(1);
    for (&p, &q) in points.iter().zip(nexts) {
        let (d, e) = (over(p), over(q));
        if d <= 0.0 {
            left.push(p);
        }
        if (d < 0.0 && e > 0.0) || (d > 0.0 && e < 0.0) {
            let t = d / (d - e);
            left.push(Vec2::new(p.x + (q.x - p.x) * t, p.y + (q.y - p.y) * t));
        }
    }
    left
}

/// The furthest the faces of a boss reach along the unit `n` from `o`, or more: a plane, a
/// cylinder and a cone lie in the hull of their edges, any other face in its box. `None` where a face has
/// no box.
fn furthest(body: &Brep, faces: &[FaceId], o: Point3, n: Vec3) -> Option<f64> {
    let along = |p: Point3| (p - o).dot(n);
    let boxed = |b: scx_num::extent3d::Extent3d| {
        corners(b)
            .into_iter()
            .map(along)
            .fold(f64::NEG_INFINITY, f64::max)
    };
    let mut most = f64::NEG_INFINITY;
    for &f in faces {
        let face = body.face(f)?;
        let ruled = matches!(
            face.surface(),
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
        );
        if !ruled {
            most = most.max(boxed(face.bounding_box()?));
            continue;
        }
        for u in face.uses() {
            most = most.max(along(u.start().point()));
            let edge = u.edge();
            let EdgeShape::Curve { curve, .. } = edge.shape() else {
                continue;
            };
            let far = match curve {
                Curve::Line(_) => along(u.end().point()),
                Curve::Circle(c) => {
                    let z = n.dot(c.frame().z().into());
                    along(c.frame().origin()) + c.radius().mm() * (1.0 - z * z).max(0.0).sqrt()
                }
                Curve::Ellipse(e) => {
                    let g = e.frame();
                    let x = e.semi_x().mm() * n.dot(g.x().into());
                    let y = e.semi_y().mm() * n.dot(g.y().into());
                    along(g.origin()) + fmath::hypot(x, y)
                }
                _ => boxed(edge.bounding_box()?),
            };
            most = most.max(far);
        }
    }
    most.is_finite().then_some(most)
}

/// The concave straight edges of `asks` that end on `support`: their fills stand on it, as those of the
/// edges that roll on it do.
///
/// # Errors
///
/// A spent budget and a stop, from reading an edge.
pub(super) fn ending_on(
    body: &Brep,
    asks: &[BlendAsk],
    support: FaceId,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<BTreeSet<EdgeId>, InsertError> {
    let mut found = BTreeSet::new();
    for ask in asks {
        for &edge in &ask.edges {
            if !ends(body, edge).iter().any(|(f, _)| *f == support) {
                continue;
            }
            let size = ask.size.scale().mm();
            let bend = crate::plan::character(body, edge, size, budget, cx.stop)
                .map_err(InsertError::Plan)?;
            if matches!(bend, Character::Sharp(Bend::Concave)) {
                found.insert(edge);
            }
        }
    }
    Ok(found)
}

/// The faces at the ends of a straight `edge` that are not beside it, each with that end.
fn ends(body: &Brep, edge: EdgeId) -> Vec<(FaceId, Point3)> {
    let Some(e) = body.edge(edge) else {
        return Vec::new();
    };
    let near = 1e-3 * body.resolution().zone().mm();
    match e.shape() {
        EdgeShape::Curve { curve, interval } if line_of(curve, *interval, near).is_some() => {}
        _ => return Vec::new(),
    }
    let beside: Vec<FaceId> = e.fins().map(|f| f.face).collect();
    let mut found: Vec<(FaceId, Point3)> = Vec::new();
    for v in e.ends().into_iter().filter_map(|v| body.vertex(v)) {
        for near in v.edges() {
            for f in near.fins().map(|x| x.face) {
                if !beside.contains(&f) && !found.iter().any(|(g, _)| *g == f) {
                    found.push((f, v.point()));
                }
            }
        }
    }
    found
}

/// The plane `f` is, or is proved to be; `None` for any other face.
///
/// # Errors
///
/// A spent budget and a stop.
pub(super) fn plane_of(
    body: &Brep,
    f: FaceId,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Option<Surface>, InsertError> {
    let near = 1e-3 * body.resolution().zone().mm();
    let read = crate::flat::read_as(body, f, near, budget, cx.stop)
        .map_err(|h| InsertError::Plan(h.into()))?;
    Ok(read.filter(|s| matches!(s, Surface::Plane(_))))
}

/// The inner loops of `f` that hold no asked edge, by their place.
fn inner(body: &Brep, f: FaceId, asked: &BTreeSet<EdgeId>) -> Vec<usize> {
    let Some(face) = body.face(f) else {
        return Vec::new();
    };
    let told = face.loops().zip(&face.record().loops).enumerate();
    told.filter(|(_, (l, record))| {
        record.is_outer(face.surface()) == Some(false)
            && !l.uses().any(|u| asked.contains(&u.edge().id()))
    })
    .map(|(at, _)| at)
    .collect()
}

/// The bosses on the faces the concave straight edges of `asks` end on that the fill runs into (module
/// docs), each with its edge, and whether a contact read took a refusal as none.
///
/// # Errors
///
/// A spent budget and a stop.
pub(super) fn standing(
    body: &Brep,
    asks: &[BlendAsk],
    asked: &BTreeSet<EdgeId>,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Retried<Vec<(EdgeId, Feature)>>, InsertError> {
    let zone = body.resolution().zone().mm();
    let mut found = Vec::new();
    let mut retried = None;
    // each loop's boss, read once for all the edges that end on its face
    let mut read: BTreeMap<(FaceId, usize), Option<Feature>> = BTreeMap::new();
    for ask in asks {
        if matches!(ask.size, Size::Law(_)) {
            continue;
        }
        for &edge in &ask.edges {
            let on: Vec<(FaceId, Point3, Vec<usize>)> = ends(body, edge)
                .into_iter()
                .map(|(f, p)| (f, p, inner(body, f, asked)))
                .filter(|(_, _, loops)| !loops.is_empty())
                .collect();
            if on.is_empty() {
                continue;
            }
            let Some(e) = body.edge(edge) else { continue };
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let sides: Vec<_> = e.fins().map(|f| f.face).collect();
            let &[fa, fb] = sides.as_slice() else {
                continue;
            };
            let (Some(sa), Some(sb)) = (
                plane_of(body, fa, budget, cx)?,
                plane_of(body, fb, budget, cx)?,
            ) else {
                continue;
            };
            let Some(Along::Line(dir)) = Along::of(zone, e.ends(), curve, *interval, [&sa, &sb])
            else {
                continue;
            };
            let size = ask.size.scale().mm();
            let bend = crate::plan::character(body, edge, size, budget, cx.stop)
                .map_err(InsertError::Plan)?;
            if !matches!(bend, Character::Sharp(Bend::Concave)) {
                continue;
            }
            let contact = match crate::trace::contact(
                body,
                edge,
                &ask.size,
                ask.section,
                cx.doc.resolution().approx(),
                budget,
                cx.stop,
            ) {
                Ok(read) => {
                    retried = retried.or(read.retried);
                    read.value
                }
                Err(TraceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
                Err(_) => return Err(InsertError::Stopped),
            };
            let Some(contact) = contact else { continue };
            let feet = contact.station.feet();
            let (Some(&p), Some(&q)) = (feet.first(), feet.get(1)) else {
                continue;
            };
            let origin = curve.point(interval.min());
            let round = ask.section == Section::Circle;
            let Some(fill) = Fill::of(origin, dir, [p, q], round) else {
                continue;
            };
            for (support, at, loops) in on {
                for which in loops {
                    budget.charge(1)?;
                    if let std::collections::btree_map::Entry::Vacant(e) =
                        read.entry((support, which))
                    {
                        e.insert(boss(body, (support, which), at, asked, size, budget, cx)?);
                    }
                    let Some(held) = read.get_mut(&(support, which)) else {
                        continue;
                    };
                    let near = held.as_ref().is_some_and(|b| {
                        // a face without a box is taken to reach everywhere
                        let reach =
                            |n: Vec3| furthest(body, &b.faces, origin, n).unwrap_or(f64::INFINITY);
                        fill.meets(reach, zone)
                    });
                    if near {
                        found.extend(held.take().map(|b| (edge, b)));
                    }
                }
            }
        }
    }
    Ok(Retried {
        value: found,
        retried,
    })
}

/// The boss whose foot is loop `which` of the plane `support`, its frame at `at`; `None` for a hole, and for
/// one that is not read: the fill then takes it as it is.
///
/// # Errors
///
/// A spent budget and a stop.
fn boss(
    body: &Brep,
    (support, which): (FaceId, usize),
    at: Point3,
    asked: &BTreeSet<EdgeId>,
    size: f64,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Option<Feature>, InsertError> {
    let zone = body.resolution().zone().mm();
    let Some(face) = body.face(support) else {
        return Ok(None);
    };
    let Some(Surface::Plane(plane)) = plane_of(body, support, budget, cx)? else {
        return Ok(None);
    };
    let normal: Vec3 = plane.frame().z().into();
    let Some(l) = face.loops().nth(which) else {
        return Ok(None);
    };
    let (Some(footbox), Some(frame)) = (
        loop_box(l),
        Frame::new(at, normal, plane.frame().x().into()),
    ) else {
        return Ok(None);
    };
    let rim: Vec<_> = l.uses().map(|u| u.edge().id()).collect();
    let foot = (
        Some((normal, frame, footprint(l, &frame, normal, zone))),
        footbox,
    );
    let how = (size, true, false);
    match feature(body, support, &rim, asked, foot, how, budget, cx) {
        Ok(f) => Ok(f.filter(|f| f.column.is_some())),
        // it may stand clear of the fill: no reason to refuse the blend
        Err(InsertError::Kept {
            cause: KeepError::BoreNotCarried { .. } | KeepError::SidesNotTold { .. },
            ..
        }) => Ok(None),
        Err(e) => Err(e),
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    /// A blend of 8 in the corner of two walls, its edge along z, and a round post r 6 as far from both.
    fn meets(gap: f64, round: bool) -> bool {
        let foot = |x: f64, y: f64| Point3::new(x, y, 3.0);
        let up = Vec3::new(0.0, 0.0, 1.0);
        let feet = [foot(8.0, 0.0), foot(0.0, 8.0)];
        let fill = Fill::of(Point3::new(0.0, 0.0, 0.0), up, feet, round).unwrap();
        let c = 6.0 + gap;
        fill.meets(|n| c * n.x + c * n.y + 6.0, 1e-6)
    }

    #[test]
    fn a_post_is_told_from_the_fill_it_misses() {
        let root = core::f64::consts::SQRT_2;
        // the round touches the post at r = 6 + (2 + sqrt 2) gap
        let touch = 2.0 / (2.0 + root);
        assert!(meets(touch - 1e-5, true) && !meets(touch + 1e-6, true));
        // the chamfer stands 8 / sqrt 2 off the edge
        let touch = (8.0 / root + 6.0) / root - 6.0;
        assert!(meets(touch - 1e-5, false) && !meets(touch + 1e-6, false));
    }
}
