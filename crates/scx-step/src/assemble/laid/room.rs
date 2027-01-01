// Written for solidcorex. Apache-2.0.
//! Whether a seam has the room to be laid on its wall (module [`laid`](super)).
//!
//! Laid, a line moves by as much as its gap. Beside a trim closer than that, or on a patch no wider,
//! it could come to lie on the other side of its neighbour, or turn about: past a ball's pole the
//! foot of its end is half a turn round. So it is laid only where
//!
//! - it is longer than twice the way it moves, and so is every edge that ends where it does;
//! - every other edge of its faces is farther than that from the line as drawn, over the whole of both
//!   (their boxes are, split where they are not: [`Room::apart`]);
//! - an edge that shares its corner leaves that at 45 degrees or more, seen on the wall. As long as
//!   both turn by no more than 20 degrees from there, proved by their tangents' cones ([`Run`]), they
//!   meet at most once, at the corner or as near it as the line's end moves: no turning back. Every
//!   other piece of it is farther than half the way the line moves from the line as drawn and from the
//!   new one: so it is not between the two, where each point is as near as that to one of them;
//! - the new line leaves its ends the way the old one did, seen on the wall;
//! - the wall is wider there than twice what the line may move to either side, or is at its pole
//!   ([`narrow`]).
//!
//! Every edge is read as the file draws it, not as laid, so the order of the seams changes nothing.

use core::ops::ControlFlow;
use std::collections::BTreeMap;

use scx_algo::box_tree::BoxTree;
use scx_brep::{EdgeId, VertexId};
use scx_curve::Curve;
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::super::seam::Work;
use super::super::{Assembler, Result, box_over};
use super::Laid;

/// The cosine of the least angle at which a neighbour may leave the corner of a seam.
const LEAST_ANGLE: f64 = core::f64::consts::FRAC_1_SQRT_2;

/// The most a run may turn, in radians: with [`LEAST_ANGLE`] between two of them, neither reaches the
/// other.
const TURN: f64 = 0.349;

/// How often a run is halved before it is said to turn too much.
const HALVINGS: u32 = 16;

/// The least cosine between the ways the old line and the new one leave an end.
const SAME_WAY: f64 = 0.8;

/// The share of the distance asked for below which pieces are not split any further: they are near.
const LEAST_PIECE: f64 = 1.0 / 16.0;

/// An edge as it is drawn.
struct Drawn {
    id: EdgeId,
    curve: Curve,
    interval: Extent1d,
    ends: [VertexId; 2],
    /// The faces that use it.
    faces: Vec<usize>,
}

/// The edges of a body as they are drawn, to be asked which are near one.
pub(super) struct Room {
    edges: Vec<Drawn>,
    /// Each one's place there.
    place: BTreeMap<EdgeId, usize>,
    tree: BoxTree<Extent3d>,
    /// Whether an edge has no finite box: nothing is said then of what is near another.
    blind: bool,
}

/// The first stretch of a curve from a corner, over which it turns little.
struct Run {
    over: Extent1d,
    /// The way it goes there, seen along the wall's normal at the corner. Every tangent of it, seen so,
    /// is within [`TURN`] of that.
    way: Vec3,
}

/// An end of a seam.
struct End {
    vertex: VertexId,
    /// Where the line as drawn ends.
    at: Point3,
    /// The wall's normal there, where it has one, and the first runs of the old line and the new.
    runs: Option<(UnitVec3, [Run; 2])>,
}

/// A piece of a curve.
type Piece<'a> = (&'a Curve, Extent1d);

impl Room {
    /// The edges of `asm` that `on` names, each with the faces that use it.
    ///
    /// perf: a box for each edge and a tree of them, once for a body with a seam to be laid.
    pub(super) fn new(
        asm: &Assembler<'_>,
        on: &BTreeMap<EdgeId, Vec<usize>>,
        work: &mut Work<'_>,
    ) -> Result<Self> {
        let mut edges = Vec::new();
        let mut boxes = Vec::new();
        for e in &asm.edges {
            work.charge(weight(&e.curve))?;
            let Some(faces) = on.get(&e.id) else {
                continue;
            };
            let Some(b) = box_over(&e.curve, e.interval) else {
                return Ok(Self {
                    edges: Vec::new(),
                    place: BTreeMap::new(),
                    tree: BoxTree::new(&[]),
                    blind: true,
                });
            };
            edges.push(Drawn {
                id: e.id,
                curve: e.curve.clone(),
                interval: e.interval,
                ends: e.ends,
                faces: faces.clone(),
            });
            boxes.push(b);
        }
        work.charge(boxes.len())?;
        let place = edges.iter().enumerate().map(|(k, e)| (e.id, k)).collect();
        Ok(Self {
            edges,
            place,
            tree: BoxTree::new(&boxes),
            blind: false,
        })
    }

    /// Whether edge `id` of `faces` may be put on `laid`, no point of it moving farther than `by`.
    ///
    /// perf: the edges whose boxes are near the seam's, and pieces of those near it.
    pub(super) fn takes(
        &self,
        (id, faces): (EdgeId, &[usize]),
        surface: &Surface,
        laid: &Laid,
        [by, zone]: [f64; 2],
        work: &mut Work<'_>,
    ) -> Result<bool> {
        work.charge(1)?;
        if self.blind {
            return Ok(false);
        }
        let Some(edge) = self.place.get(&id).and_then(|&k| self.edges.get(k)) else {
            return Ok(false);
        };
        let old = (&edge.curve, edge.interval);
        let new = (&laid.curve, laid.over);
        let far = 2.0 * by;
        if laid
            .ends
            .iter()
            .any(|&p| narrow(surface, p, laid.across_u, [by, zone]))
        {
            return Ok(false);
        }
        let Some(own) = box_over(old.0, old.1).filter(|b| b.max_length() > far) else {
            return Ok(false);
        };
        let mut ends: Vec<End> = Vec::new();
        for (k, v) in edge.ends.into_iter().enumerate() {
            let normal = laid
                .ends
                .get(k)
                .and_then(|&p| surface.normal(p, [Approach::Above; 2]));
            let t = if k == 0 { old.1.min() } else { old.1.max() };
            let at = old.0.point(t);
            let runs = match normal {
                Some(n) => {
                    let from = |c: Piece<'_>| c.0.point(if k == 0 { c.1.min() } else { c.1.max() });
                    let ([a, b], true) = (
                        [run(old, k == 0, n, work)?, run(new, k == 0, n, work)?],
                        aside(from(new) - at, n) <= by,
                    ) else {
                        return Ok(false);
                    };
                    match (a, b) {
                        (Some(a), Some(b)) if a.way.dot(b.way) >= SAME_WAY => Some((n, [a, b])),
                        _ => return Ok(false),
                    }
                }
                // at a pole there is no normal, and no way to tell the ways of two apart
                None => None,
            };
            ends.push(End {
                vertex: v,
                at,
                runs,
            });
        }
        // Each box looked at is paid for before the next is, whether it is near or not.
        let walked = self.tree.visit_pruned(
            work,
            |_, _| false,
            |work, b| match work.charge(1) {
                Ok(()) => ControlFlow::Continue(!b.are_disjoint(&own, far)),
                Err(e) => ControlFlow::Break(Err(e)),
            },
            |work, k| {
                let clear = self.edges.get(k).map_or(Ok(true), |other| {
                    let beside = other.id != id && other.faces.iter().any(|f| faces.contains(f));
                    if beside {
                        Self::clear_of(other, [old, new], &ends, by, work)
                    } else {
                        Ok(true)
                    }
                });
                match clear {
                    Ok(true) => ControlFlow::Continue(()),
                    not => ControlFlow::Break(not),
                }
            },
        );
        match walked {
            ControlFlow::Continue(()) => Ok(true),
            ControlFlow::Break(not) => not,
        }
    }

    /// Whether `other`, an edge of the seam's faces, leaves the seam the room to go from `old` to `new`.
    fn clear_of(
        other: &Drawn,
        [old, new]: [Piece<'_>; 2],
        ends: &[End],
        by: f64,
        work: &mut Work<'_>,
    ) -> Result<bool> {
        let (piece, far) = ((&other.curve, other.interval), 2.0 * by);
        // the stretches of the old line and of this edge that a corner parts, and those of the new line
        let (mut before, mut after) = (Vec::new(), Vec::new());
        for end in ends {
            for (first, v) in [(true, other.ends[0]), (false, other.ends[1])] {
                if v != end.vertex {
                    continue;
                }
                let Some((n, [was, now])) = &end.runs else {
                    return Ok(false);
                };
                let t = if first { piece.1.min() } else { piece.1.max() };
                let Some(own) = run(piece, first, *n, work)? else {
                    return Ok(false);
                };
                let apart = [was, now].iter().all(|x| own.way.dot(x.way) <= LEAST_ANGLE);
                if !apart || aside(piece.0.point(t) - end.at, *n) > by {
                    return Ok(false);
                }
                before.push((was.over, own.over));
                after.push((now.over, own.over));
            }
        }
        if before.is_empty() {
            return Self::apart(old, piece, far, &[], work);
        }
        if box_over(piece.0, piece.1).is_none_or(|b| b.max_length() <= far) {
            return Ok(false);
        }
        Ok(Self::apart(old, piece, 0.5 * by, &before, work)?
            && Self::apart(new, piece, 0.5 * by, &after, work)?)
    }

    /// Whether every point of `a` is farther than `need` from every point of `b`, but for the pairs of
    /// stretches of the two in `but`. Proved by boxes, split in halves; `false` too where pieces of a sixteenth of
    /// `need` do not tell.
    ///
    /// perf: a unit, and one for each pole of a spline, for each pair of pieces.
    fn apart(
        a: Piece<'_>,
        b: Piece<'_>,
        need: f64,
        but: &[(Extent1d, Extent1d)],
        work: &mut Work<'_>,
    ) -> Result<bool> {
        let mut left = vec![(a.1, b.1)];
        while let Some((s, t)) = left.pop() {
            work.charge(weight(a.0) + weight(b.0))?;
            let (Some(p), Some(q)) = (box_over(a.0, s), box_over(b.0, t)) else {
                return Ok(false);
            };
            if p.min_distance(&q) > need || but.iter().any(|(a, b)| holds(a, &s) && holds(b, &t)) {
                continue;
            }
            let [x, y] = [p.max_length(), q.max_length()];
            if x.max(y) <= LEAST_PIECE * need {
                return Ok(false);
            }
            let (split, other) = if x >= y { (s, t) } else { (t, s) };
            let mid = split.min() + (split.max() - split.min()) / 2.0;
            let halves = [
                Extent1d::new(split.min(), mid),
                Extent1d::new(mid, split.max()),
            ];
            for half in halves {
                // a range that rounding cannot halve
                let Some(half) = half.filter(|h| *h != split) else {
                    return Ok(false);
                };
                left.push(if x >= y { (half, other) } else { (other, half) });
            }
        }
        Ok(true)
    }
}

/// What reading a piece of `curve` costs.
fn weight(curve: &Curve) -> usize {
    match curve {
        Curve::Nurbs(n) => 1 + n.points().len(),
        _ => 1,
    }
}

/// Whether `a` holds all of `b`.
fn holds(a: &Extent1d, b: &Extent1d) -> bool {
    a.min() <= b.min() && b.max() <= a.max()
}

/// How long `v` is, seen along `normal`.
fn aside(v: Vec3, normal: UnitVec3) -> f64 {
    (v - *normal * v.dot(*normal)).length()
}

/// The run of `piece` from its start (`first`) or its end, seen along `normal`: the whole of it, or a half,
/// a quarter and so on, the longest whose tangents are all proved within [`TURN`] of its chord. `None`
/// where none is.
///
/// A unit tangent in a cone of half angle `h` about the unit chord `c` is within `h` of `c`. Seen
/// along the normal, where `c` is `l` long, it is within `asin(h / l)` of the way of `c`.
///
/// perf: the hull of the curve over each stretch, as a piece's box.
fn run(
    (curve, over): Piece<'_>,
    first: bool,
    normal: UnitVec3,
    work: &mut Work<'_>,
) -> Result<Option<Run>> {
    let mut long = over.max() - over.min();
    for _ in 0..HALVINGS {
        work.charge(weight(curve))?;
        let part = if first {
            Extent1d::new(over.min(), (over.min() + long).min(over.max()))
        } else {
            Extent1d::new((over.max() - long).max(over.min()), over.max())
        };
        let Some(part) = part else {
            return Ok(None);
        };
        if let Some(cone) = curve.tangent_cone(part.min(), part.max()) {
            let chord = if first { cone.axis } else { -cone.axis };
            let flat = chord - *normal * chord.dot(*normal);
            let seen = flat.length();
            if cone.half_angle <= seen * fmath::sin(TURN) {
                return Ok(Some(Run {
                    over: part,
                    way: flat / seen,
                }));
            }
        }
        long /= 2.0;
    }
    Ok(None)
}

/// Whether `surface` across a seam that ends at `end` is no wider than twice what the seam may move to
/// either side, `by`: the ring round it there, or the row of a patch. Not where that is one point to
/// the zone: the end is at the pole.
fn narrow(surface: &Surface, end: Point2, across_u: bool, [by, zone]: [f64; 2]) -> bool {
    let domain = surface.domain();
    let (over, at) = if across_u {
        (domain.u, end.x)
    } else {
        (domain.v, end.y)
    };
    let places = match over {
        ParamDomain::Periodic { period, .. } => [at + 0.25 * period, at + 0.5 * period, at],
        ParamDomain::Bounded(x) => [x.min(), x.min() + (x.max() - x.min()) / 2.0, x.max()],
        _ => return false,
    };
    let p = surface.point(end);
    let wide = places
        .map(|x| {
            surface.point(if across_u {
                Point2::new(x, end.y)
            } else {
                Point2::new(end.x, x)
            })
        })
        .into_iter()
        .fold(0.0, |m: f64, q| m.max(p.distance(q)));
    wide > zone && wide <= 4.0 * by
}
