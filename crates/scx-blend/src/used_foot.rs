// Written for solidcorex. Apache-2.0.
//! Equal chamfers round the whole mouth of a slot or a step, as wide as it is deep or wider (row
//! `PF12247`).
//!
//! A slot in a post, 6 deep, its mouth chamfered 7: the chamfers of the edges over the walls want
//! 7 of walls that are 6 high, and reach past the walls' feet, the concave edges where the walls
//! stand on the floor, which nobody picked. As elsewhere a face used up is rolled past, with a
//! warning (Brett D134 to D136): the walls keep the slope they have at the floor, nothing jumps at 6, and the
//! floor grows by what the walls gave way. So the space the mouth takes is that of the same
//! slot sunk deeper, its mouth chamfered (the walls moved back at every height), as far down as
//! the chamfered floor. In a pocket whose floor's edges are not picked the ordinary blend builds
//! the same.
//!
//! [`read`] tells such a mouth: one flat floor, every edge of it either picked (its rim) or the
//! foot of a flat wall square to it, the walls round one convex floor, a rim's end where the wall's
//! own rim is picked, no pick but those of the mouth; and a chamfer as wide as a wall is high, or one whose contact lines meet off
//! the face over the wall, which the corners of the one blend are not built with. [`blend`] then:
//!
//! 1. sinks the floor by [`SINK`] sizes and blends the picks but the floor's rim on that part;
//! 2. takes the part under the floor, out past all the chamfers of step 1 take there
//!    ([`Mouth::behind`]), and blends the floor's rim on it, along the faces it is on;
//! 3. joins the two and their histories: outside the mouth each has what the part has, whatever else
//!    stands or is cut there.
//!
//! Where a step gives nothing the ordinary blend answers, on what is left of the one allowance, and
//! its refusal names the size.
//!
//! The pin refuses such a chamfer (docs/12 `mouth-chamfer-past-the-slot-s-depth-refused`).

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, Event, Report, settle};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin, VertexId};
use scx_curve::Curve;
use scx_make::Span;
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Hull3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::balance::{noted, on_balance};
use crate::carry_on::{concave_edge, failed, own_by};
use crate::flat::Halt;
use crate::insert::{Blended, InsertError, MadeFace};
use crate::opposite::pay;
use crate::past_opening::{
    Beside, Gone, Meter, caps_merged, edge_middle, edge_middle_along, edges_beside, edges_through,
    faces_of,
};
use crate::{BlendAsk, BlendOptions, Chamfer, CornerChoice, EdgeOverflow, Size};

/// How far the floor is sunk, in sizes: a chamfer reaches one size down the walls, with one to spare.
const SINK: f64 = 2.0;

/// How far the part under the floor is taken behind the walls, in how far their chamfers reach there
/// ([`Mouth::behind`]): a tenth to spare. A choice, no bound: more of the rim is chamfered than is
/// needed, and the less of it the less of what else stands beside the mouth it meets.
const SPARE: f64 = 1.1;

/// How far from a round rim's axis a cut across its chamfer may lie, in radii of the chamfer's inner
/// contact circle: past this it meets that circle at under 37 degrees, from 1 on not at all. A choice
/// between two ways of building one body ([`Mouth::behind`]), no bound.
const STEEP: f64 = 0.8;

/// The directions' cosine off square, or off one line, that still counts as it, where it leaves the
/// line by no more than the resolution over the length it is used on ([`mouth`]).
const SQUARE: f64 = 1.0e-9;

/// A wall's plane in the floor's coordinates: a point on its foot and its unit normal out of the
/// part.
type Side = ([f64; 2], [f64; 2]);

/// An edge of a body in between and the pick it is a piece of.
type Piece = (EdgeId, EdgeId);

/// A mouth the chamfers use a wall of up ([`read`]).
pub(crate) struct Mouth {
    /// The chamfer's size.
    size: f64,
    /// The floor, its plane's normal out of the part along `z`.
    floor: Frame,
    /// The walls' planes in `floor`'s coordinates.
    walls: Vec<Side>,
    /// The floor's picked edges, each with its other face.
    rim: Vec<(EdgeId, FaceId)>,
    /// The pick a defect of a step names: the first over a wall.
    named: EdgeId,
    /// The other picks: the uprights at the floor's corners and the edges over the walls.
    others: Vec<EdgeId>,
    /// The floor's own edges and vertices.
    bounds: Gone,
    /// Of all picks, the ones over a wall lower than the chamfer is wide.
    past: Vec<EdgeId>,
    /// The least height of a picked edge over the floor.
    height: f64,
    /// How far behind the walls the chamfers over them may reach under the floor, in sizes
    /// ([`beside_upright`]); `None` where no bound is read.
    reach: Option<f64>,
}

/// The picks of a request, each once, and those that end at each vertex.
struct Picks {
    /// Every picked edge.
    all: BTreeSet<EdgeId>,
    /// The picked edges ending at a vertex.
    at: BTreeMap<VertexId, Vec<EdgeId>>,
    /// The box round their ends.
    within: Hull3d,
}

/// The faces beside edge `e` other than `f`, where there is one.
fn across(body: &Brep, e: EdgeId, f: FaceId) -> Option<FaceId> {
    match *faces_of(body, e).as_slice() {
        [a, b] if a == f => Some(b),
        [a, b] if b == f => Some(a),
        _ => None,
    }
}

/// The unit normal of `f` out of the part at `at`, where `f` is a plane.
fn flat_out(body: &Brep, f: FaceId, at: Point3) -> Option<Vec3> {
    matches!(body.face(f)?.surface(), Surface::Plane(_))
        .then(|| crate::cliff::outward_at(body, f, at))
        .flatten()
}

/// The one mouth of `asks` whose floor's walls the chamfers use up, or whose corners over them they
/// pass (module docs); `None` for any other request.
///
/// A step read from its floor and from its wall is the same mouth and the same body: the lower wall
/// decides, and the edges passed over are named from both.
///
/// Every step is paid before it is taken, and the stop asked.
///
/// # Errors
///
/// A spent budget, a stop, or a bend not read.
pub(crate) fn read(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Mouth>, InsertError> {
    let plain = opts.setbacks.is_empty()
        && opts.edge_turns.is_empty()
        && opts.corner == CornerChoice::Auto
        && opts.corner_at.is_empty()
        && opts.end_at.is_empty()
        && opts.edge_extensions.is_empty();
    // a mouth has a rim, an upright and an edge over a wall: a request of fewer costs nothing
    if !plain || (asks.len() < 3 && asks.iter().map(|a| a.edges.len()).sum::<usize>() < 3) {
        return Ok(None);
    }
    let mut size = None;
    let mut all = BTreeSet::new();
    let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    let mut within = Hull3d::EMPTY;
    for a in asks {
        pay(budget, cx.stop, 1)?;
        let (Size::Chamfer(Chamfer::Equal(d)), Section::Chord) = (&a.size, a.section) else {
            return Ok(None);
        };
        if *size.get_or_insert_with(|| d.mm()) != d.mm() {
            return Ok(None);
        }
        for &e in &a.edges {
            pay(budget, cx.stop, 1)?;
            if all.insert(e) {
                for v in body.edge(e).into_iter().flat_map(scx_brep::Edge::ends) {
                    at.entry(v).or_default().push(e);
                    if let Some(v) = body.vertex(v) {
                        within.add(v.point());
                    }
                }
            }
        }
    }
    let Some(size) = size else { return Ok(None) };
    let picks = Picks { all, at, within };
    let mut floors: BTreeSet<FaceId> = BTreeSet::new();
    let mut best: Option<Mouth> = None;
    let mut past = Vec::new();
    for &e in &picks.all {
        for f in faces_of(body, e) {
            pay(budget, cx.stop, 1)?;
            if !floors.insert(f) {
                continue;
            }
            let Some(mut m) = mouth(body, f, size, &picks, budget, cx)? else {
                continue;
            };
            past.append(&mut m.past);
            if best.as_ref().is_none_or(|b| m.height < b.height) {
                best = Some(m);
            }
        }
    }
    past.sort_unstable();
    past.dedup();
    Ok(best.map(|m| Mouth { past, ..m }))
}

/// The edges of a floor's loop, and its corners ([`outline`]).
type Outline = (Vec<EdgeId>, BTreeSet<VertexId>);

/// The edges of `f`'s one loop, and the vertices where a picked one meets another that is not, at
/// one of which a pick off the face ends; `None` where `f` is no flat floor with such a corner.
fn outline(
    body: &Brep,
    f: FaceId,
    picks: &Picks,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Outline>, InsertError> {
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let mut loops = face.loops();
    let (Some(outer), None) = (loops.next(), loops.next()) else {
        return Ok(None);
    };
    if !matches!(face.surface(), Surface::Plane(_)) {
        return Ok(None);
    }
    let mut edges = Vec::new();
    let mut corners = BTreeSet::new();
    for u in outer.uses() {
        pay(budget, stop, 1)?;
        let (e, next) = (u.edge().id(), u.next().edge().id());
        if picks.all.contains(&e) != picks.all.contains(&next) {
            corners.insert(u.end().id());
        }
        edges.push(e);
    }
    // one pick there lies on the floor
    let upright = |v: &VertexId| picks.at.get(v).is_some_and(|here| here.len() == 2);
    Ok(corners.iter().any(upright).then_some((edges, corners)))
}

/// [`read`] of the floor `f`.
#[allow(clippy::too_many_lines)]
fn mouth(
    body: &Brep,
    f: FaceId,
    size: f64,
    picks: &Picks,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Mouth>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    let Some((edges, corners)) = outline(body, f, picks, budget, cx.stop)? else {
        return Ok(None);
    };
    let Some(at) = edges.first().and_then(|e| edge_middle(body, *e)) else {
        return Ok(None);
    };
    let Some(up) = flat_out(body, f, at) else {
        return Ok(None);
    };
    let Some(floor) = Frame::toward_first(at, up, &[Vec3::X, Vec3::Y]) else {
        return Ok(None);
    };
    let flat = |p: Point3| {
        let q = floor.to_local(p);
        [q.x, q.y]
    };
    // how far from the floor's frame the reading looks: over the picks and the floor
    let on_floor: BTreeSet<EdgeId> = edges.iter().copied().collect();
    let mut within = picks.within;
    let mut ends = BTreeSet::new();
    for edge in edges.iter().filter_map(|e| body.edge(*e)) {
        pay(budget, cx.stop, 1)?;
        ends.extend(edge.ends());
        within.add(edge.start().point());
        within.add(edge.end().point());
    }
    let Some(within) = within.finish() else {
        return Ok(None);
    };
    let span = (within.max() - within.min()).length();
    // no line or plane taken as square to the floor, or along it, leaves it by the resolution there
    let square = SQUARE.min(tol / (2.0 * span + 2.0 * SINK * size));
    let mut walls: BTreeMap<FaceId, Side> = BTreeMap::new();
    let mut rim = Vec::new();
    for &e in &edges {
        pay(budget, cx.stop, 1)?;
        let (Some(other), Some(mid)) = (across(body, e, f), edge_middle(body, e)) else {
            return Ok(None);
        };
        let concave = concave_edge(body, e, size, budget, cx)?;
        if picks.all.contains(&e) {
            if concave != Some(false) {
                return Ok(None);
            }
            rim.push((e, other));
            continue;
        }
        let Some(n) = flat_out(body, other, mid) else {
            return Ok(None);
        };
        if concave != Some(true) || n.dot(up).abs() > square {
            return Ok(None);
        }
        let n = floor.dir_to_local(n);
        walls.insert(other, (flat(mid), [n.x, n.y]));
    }
    // one convex floor: every corner of it on the open side of every wall
    for &e in &edges {
        pay(budget, cx.stop, walls.len())?;
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let p = flat(edge.start().point());
        let q = flat(edge.end().point());
        let open = |p: [f64; 2], (o, n): &Side| (p[0] - o[0]) * n[0] + (p[1] - o[1]) * n[1] >= -tol;
        if !walls.values().all(|w| open(p, w) && open(q, w)) {
            return Ok(None);
        }
    }
    let corners: Vec<[f64; 2]> = (corners.iter())
        .filter_map(|v| Some(flat(body.vertex(*v)?.point())))
        .collect();
    // read one by one up to the first that is not the mouth's: most floors are turned down by it
    let others = (picks.all.iter().copied()).filter(|e| !on_floor.contains(e));
    let Some(over) = over_walls(body, &floor, others, &walls, &corners, square, budget, cx)? else {
        return Ok(None);
    };
    let Over {
        lines,
        reach,
        picks: others,
    } = over;
    let height = lines.iter().map(|o| o.height).fold(f64::INFINITY, f64::min);
    let used = size > height - tol || off_top(body, &lines, size, tol, budget, cx)?;
    let past = lines.iter().filter(|o| size > o.height + tol);
    let Some(named) = lines.first().map(|o| o.edge) else {
        return Ok(None);
    };
    Ok(used.then(|| Mouth {
        size,
        named,
        floor,
        walls: walls.into_values().collect(),
        rim,
        past: past.map(|o| o.edge).collect(),
        others,
        bounds: (on_floor, ends),
        height,
        reach,
    }))
}

/// A picked edge over a wall: straight and along the floor, the face over it flat.
struct Line {
    edge: EdgeId,
    /// The face over it.
    top: FaceId,
    /// Its middle.
    mid: Point3,
    /// How high it stands over the floor.
    height: f64,
    /// The unit direction square to it on `top`, away from it.
    into: Vec3,
}

/// The picks of a mouth off its floor.
struct Over {
    /// The edges over the walls.
    lines: Vec<Line>,
    /// [`Mouth::reach`].
    reach: Option<f64>,
    /// All of them.
    picks: Vec<EdgeId>,
}

/// The picks `others` as the edges over the walls and the uprights at the floor's `corners`; `None`
/// where one is neither: the part under the floor would give back what its chamfer takes there.
#[allow(clippy::too_many_arguments)]
fn over_walls(
    body: &Brep,
    floor: &Frame,
    others: impl Iterator<Item = EdgeId>,
    walls: &BTreeMap<FaceId, Side>,
    corners: &[[f64; 2]],
    square: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Over>, InsertError> {
    let (up, tol) = (floor.z().as_vec(), cx.doc.resolution().approx().mm());
    let mut over = Over {
        lines: Vec::new(),
        reach: Some(0.0),
        picks: Vec::new(),
    };
    for e in others {
        pay(budget, cx.stop, 1)?;
        over.picks.push(e);
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        } = edge.shape()
        else {
            return Ok(None);
        };
        let Some((mid, along)) = edge_middle_along(body, e) else {
            return Ok(None);
        };
        let Some(wall) = faces_of(body, e)
            .into_iter()
            .find(|f| walls.contains_key(f))
        else {
            return Ok(None);
        };
        let (Some(top), Some(n)) = (across(body, e, wall), flat_out(body, wall, mid)) else {
            return Ok(None);
        };
        if along.cross(up).length() <= square {
            // one piece of an upright, or all of it: it stands over a corner of the floor
            pay(budget, cx.stop, corners.len())?;
            let foot = floor.to_local(mid);
            let over_it = |p: &[f64; 2]| fmath::hypot(p[0] - foot.x, p[1] - foot.y) <= tol;
            if foot.z <= 0.0 || !corners.iter().any(over_it) {
                return Ok(None);
            }
            let past = beside_upright(body, top, n, mid);
            over.reach = over.reach.zip(past).map(|(a, b)| a.max(b));
            continue;
        }
        let Some(t) = flat_out(body, top, mid) else {
            return Ok(None);
        };
        let into = t * n.dot(t) - n;
        let height = floor.to_local(mid).z;
        if along.dot(up).abs() > square || into.length() <= SQUARE || height <= 0.0 {
            return Ok(None);
        }
        over.lines.push(Line {
            edge: e,
            top,
            mid,
            height,
            into: into * (1.0 / into.length()),
        });
    }
    Ok((!over.lines.is_empty()).then_some(over))
}

/// How far from an upright, in sizes, the chamfer over the wall beside it runs on in the part past
/// it: the wall's normal out of the part is `n`, the upright's other face `g`, a plane or a cylinder
/// round the part. The stock beside the upright lies behind that face's tangent plane, and the chamfer
/// takes a strip one size wide behind the wall, so it is out of that stock no further along than the
/// plane's slope lets it. `None` for another face.
fn beside_upright(body: &Brep, g: FaceId, n: Vec3, at: Point3) -> Option<f64> {
    let out = crate::cliff::outward_at(body, g, at)?;
    let round = match body.face(g)?.surface() {
        Surface::Plane(_) => true,
        Surface::Cylinder(c) => {
            let (z, r) = (c.frame().z().as_vec(), at - c.frame().origin());
            out.dot(r - z * r.dot(z)) > 0.0
        }
        _ => false,
    };
    let (cos, sin) = (out.dot(n), out.cross(n).length());
    (round && sin > SQUARE).then(|| cos.abs() / sin)
}

/// Whether a contact line `size` from the edges `lines` leaves the face over the wall: at an edge's
/// middle, or where the lines of two edges that meet do.
fn off_top(
    body: &Brep,
    lines: &[Line],
    size: f64,
    tol: f64,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let mut at: BTreeMap<(VertexId, FaceId), Vec<&Line>> = BTreeMap::new();
    let mut points = Vec::new();
    for l in lines {
        pay(budget, cx.stop, 1)?;
        points.push((l.top, l.mid + l.into * size));
        for v in body.edge(l.edge).into_iter().flat_map(scx_brep::Edge::ends) {
            at.entry((v, l.top)).or_default().push(l);
        }
    }
    for ((v, top), here) in at {
        pay(budget, cx.stop, 1)?;
        let ([a, b], Some(v)) = (here.as_slice(), body.vertex(v)) else {
            continue;
        };
        let cos = a.into.dot(b.into);
        if cos > -1.0 + SQUARE {
            points.push((top, v.point() + (a.into + b.into) * (size / (1.0 + cos))));
        }
    }
    for (top, p) in points {
        cx.stop.check()?;
        let on = crate::tight::on_face_within(body, top, p, tol, false, budget, cx.stop).map_err(
            |h| match h {
                Halt::Exhausted(x) => InsertError::Exhausted(x),
                Halt::Stopped => InsertError::Stopped,
            },
        )?;
        if on == Some(false) {
            return Ok(true);
        }
    }
    Ok(false)
}

impl Mouth {
    /// How far behind the walls the part under the floor is taken: past all the chamfers over them
    /// take under it, or to `far`, all round.
    ///
    /// The chamfer over a wall is one size wide from its edge and one behind the wall, and two walls
    /// that meet at any angle bound each other's, so under the floor it stays one size behind both.
    /// An upright's stands at a corner of the floor, on a line square to it, and past the wall's end
    /// the part goes on for [`Self::reach`] sizes at most: so no more than `1 + reach` from that
    /// corner, which lies before every wall.
    ///
    /// Where the floor's rim is round and a cut that far behind a wall would meet its chamfer's inner
    /// contact circle at a flat angle, or miss it, the chamfer has no clean end there, and the part is
    /// not cut behind that wall. Either way gives the same body: [`STEEP`] chooses the one that
    /// is easier to build and says nothing of what else stands there.
    ///
    /// One for each of the walls, in their order.
    fn behind(&self, body: &Brep, far: f64) -> Vec<f64> {
        let round: Vec<(Point3, f64)> = (self.rim.iter())
            .filter_map(|(e, _)| match body.edge(*e)?.shape() {
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => Some((
                    self.floor.to_local(c.frame().origin()),
                    c.radius().mm() - self.size,
                )),
                _ => None,
            })
            .collect();
        let behind = |(o, n): &Side| {
            let behind = SPARE * (1.0 + self.reach?) * self.size;
            let grazes = round.iter().any(|(q, inner)| {
                let off = (q.x - o[0]) * n[0] + (q.y - o[1]) * n[1] + behind;
                off.abs() > STEEP * inner
            });
            (!grazes).then_some(behind)
        };
        (self.walls.iter())
            .map(|w| behind(w).unwrap_or(far))
            .collect()
    }

    /// The prism on the space between the walls, each moved back by its own of `behind`, out to `far` from the
    /// floor's frame, from `down` under the floor up to it; `None` where it is not made.
    fn under(
        &self,
        behind: &[f64],
        down: f64,
        far: f64,
        left: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Brep>, InsertError> {
        let mut at = vec![[-far, -far], [far, -far], [far, far], [-far, far]];
        for ((o, n), behind) in self.walls.iter().zip(behind) {
            noted(left, cx, |left, cx| pay(left, cx.stop, at.len()))?;
            let h = |p: &[f64; 2]| (p[0] - o[0]) * n[0] + (p[1] - o[1]) * n[1] + behind;
            let mut kept = Vec::with_capacity(at.len() + 1);
            for (i, p) in at.iter().enumerate() {
                let Some(q) = at.get((i + 1) % at.len()) else {
                    continue;
                };
                let (hp, hq) = (h(p), h(q));
                if hp >= 0.0 {
                    kept.push(*p);
                }
                if (hp > 0.0 && hq < 0.0) || (hp < 0.0 && hq > 0.0) {
                    let t = hp / (hp - hq);
                    kept.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]);
                }
            }
            at = kept;
        }
        let corner = |p: &[f64; 2]| Point2::new(p[0], p[1]);
        let sides = at.iter().zip(at.iter().cycle().skip(1));
        let sides = sides.map(|(p, q)| Segment::line(corner(p), corner(q)));
        let Ok(region) = Region::new(sides.collect(), Vec::new(), cx.doc.resolution()) else {
            return Ok(None);
        };
        let span = Span::new(Length::from_mm(-down), Length::from_mm(0.0));
        let make = |cx: &mut Cx<'_>| scx_make::extrude(&region, &self.floor, span, cx);
        // the maker charges the scratch itself
        match on_balance(left, cx, make, |_| 0)? {
            Ok(made) => Ok(Some(made.body)),
            Err(e) => failed(e, self.named, cx).map(|()| None),
        }
    }

    /// `a` with `b` by `how` on what is `left`; `None` where it is refused.
    ///
    /// # Errors
    ///
    /// A spent budget, a stop, or a defect.
    fn booled(
        &self,
        a: &Brep,
        b: &Brep,
        how: BooleanOp,
        left: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Done<NoItems>>, InsertError> {
        let work = |r: &Result<Done<NoItems>, _>| r.as_ref().map_or(0, |d| d.report.work);
        match on_balance(left, cx, |cx| boolean(a, b, how, cx), work)? {
            Ok(done) => Ok(Some(done)),
            Err(e) => failed(e, self.named, cx).map(|()| None),
        }
    }
}

/// The edges of `body`, `edges` with their faces, through the middle of the pick `e` of `from`
/// ([`edges_through`]), on what is `left`; `None` where the pick has no middle.
fn through(
    (body, edges): (&Brep, &Beside),
    from: &Brep,
    e: EdgeId,
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Vec<EdgeId>>, InsertError> {
    let Some(mid) = edge_middle_along(from, e) else {
        return Ok(None);
    };
    let tol = cx.doc.resolution().approx().mm();
    let read = |cx: &mut Cx<'_>| edges_through(body, edges, mid, tol, None, cx);
    on_balance(left, cx, read, |_| 0)?
}

/// `blend`'s answer within the route on what is `left`: `None` where it is refused.
///
/// # Errors
///
/// A spent budget, a stop, or a defect.
fn step(
    body: &Brep,
    ask: &BlendAsk,
    opts: &BlendOptions,
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let asks = core::slice::from_ref(ask);
    let earlier = crate::plan::Earlier::default();
    let build = |cx: &mut Cx<'_>| crate::insert::blend_seams(body, asks, opts, earlier, cx);
    let work = |r: &Result<Blended, InsertError>| r.as_ref().map_or(0, |m| m.done.report.work);
    match on_balance(left, cx, build, work)? {
        Ok(made) => Ok(Some(made)),
        Err(e) if matches!(e.kind(), ErrorKind::Refused | ErrorKind::Unsupported) => Ok(None),
        Err(e) => Err(e),
    }
}

/// The mouth of `asks`, where it is one ([`read`]), built as the module says; `None` for any other
/// request and where a step gives nothing, with nothing noted but the work.
///
/// The reading and every step are on what is `left`, charged once and noted in the scratch, whether
/// or not the mouth is built.
///
/// # Errors
///
/// A spent budget, a stop, or a defect of a step.
pub(crate) fn blend(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let Some(m) = noted(left, cx, |left, cx| read(body, asks, opts, left, cx))? else {
        return Ok(None);
    };
    let mark = cx.scratch.owed_mark();
    let Some((mut out, changes, faces)) = steps(body, asks, opts, &m, left, cx)? else {
        drop(cx.scratch.take_owed(mark));
        return Ok(None);
    };
    let mut warnings = settle(&mut out, cx.scratch, mark);
    if opts.edge_overflow != EdgeOverflow::RollPast {
        warnings.extend(m.past.iter().map(|&e| crate::insert::rolled_past(e)));
    }
    let report = Report::new(warnings, Vec::new(), Vec::new(), left.used());
    Ok(Some(Blended::new(
        Done::new(out, changes, report),
        faces,
        Vec::new(),
    )))
}

/// The faces `made` on the pieces `by`, each named by the picks it runs on, their chains counted
/// from `chains`. Each piece, face and name is paid for before it is read.
///
/// # Errors
///
/// The one `pay` gives.
fn named<E>(
    made: &[MadeFace],
    by: &[Piece],
    ask_of: &BTreeMap<EdgeId, usize>,
    chains: usize,
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Vec<MadeFace>, E> {
    let mut picks: BTreeMap<EdgeId, Vec<EdgeId>> = BTreeMap::new();
    for &(now, pick) in by {
        pay(1)?;
        picks.entry(now).or_default().push(pick);
    }
    let mut out = Vec::new();
    for f in made {
        pay(1)?;
        for &edge in picks.get(&f.edge).into_iter().flatten() {
            pay(1)?;
            if let Some(&ask) = ask_of.get(&edge) {
                out.push(MadeFace {
                    edge,
                    chain: f.chain + chains,
                    ask,
                    ..f.clone()
                });
            }
        }
    }
    Ok(out)
}

/// The made faces of both operands of the join as they are in its result `body` after `changes`: those of the
/// first, `walls`, and of the second, `under`, each face with each pick once. The records are read once, each
/// entry and each origin of it paid for before.
///
/// # Errors
///
/// The one `pay` gives.
fn joined<E>(
    [walls, under]: [&[MadeFace]; 2],
    changes: &Changes,
    body: &Brep,
    mut pay: impl FnMut(usize) -> Result<(), E>,
) -> Result<Vec<MadeFace>, E> {
    let kept = changes.faces.kept_index(&mut pay)?;
    let mut of_tool: BTreeMap<Entity, Vec<FaceId>> = BTreeMap::new();
    let tool = Operand::from_raw(1);
    let created = (changes.faces.created.iter()).map(|(f, os)| (*f, os.as_slice()));
    let merged = (changes.faces.merged.iter()).map(|m| (m.survivor, m.taken.as_slice()));
    for (f, from) in created.chain(merged) {
        pay(1)?;
        for o in from {
            pay(1)?;
            if let Origin::Operand(k, e @ Entity::Face(_)) = *o
                && k == tool
            {
                of_tool.entry(e).or_default().push(f);
            }
        }
    }
    let (mut out, mut known) = (Vec::new(), BTreeSet::new());
    let mut add = |m: &MadeFace, face: FaceId| {
        if body.face(face).is_some() && known.insert((face, m.edge)) {
            out.push(MadeFace { face, ..m.clone() });
        }
    };
    for m in walls {
        pay(1)?;
        for face in kept.of(m.face) {
            pay(1)?;
            add(m, face);
        }
    }
    for m in under {
        pay(1)?;
        for &face in of_tool.get(&Entity::Face(m.face)).into_iter().flatten() {
            pay(1)?;
            add(m, face);
        }
    }
    Ok(out)
}

/// The steps of [`blend`]: the body, its changes and the faces made.
#[allow(clippy::type_complexity, clippy::too_many_lines)]
fn steps(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    m: &Mouth,
    left: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<(Brep, Changes, Vec<MadeFace>)>, InsertError> {
    let zone = cx.doc.resolution().zone().mm();
    let paid = |n: usize, left: &mut Budget, cx: &mut Cx<'_>| {
        noted(left, cx, |left, cx| pay(left, cx.stop, n))
    };
    let Some(first) = asks.first() else {
        return Ok(None);
    };
    // the boxes of a body never asked for one are all read at once
    paid(body.face_slots() + body.edge_slots(), left, cx)?;
    let Some(bb) = body.bounding_box() else {
        return Ok(None);
    };
    let sink = SINK * m.size;
    let corners = bb.corners();
    let reach = corners.iter().map(|p| (*p - m.floor.origin()).length());
    let far = 2.0 * reach.fold(sink, f64::max) + sink;
    let ask = |edges: Vec<EdgeId>| BlendAsk {
        edges,
        size: first.size.clone(),
        section: first.section,
    };
    // the floor sunk, the walls and their upright rims run on down in one piece
    cx.trace.event(Event::Phase("mouth.sink"));
    let Some(slot) = m.under(&vec![0.0; m.walls.len()], sink, far, left, cx)? else {
        return Ok(None);
    };
    let Some(sunk) = m.booled(body, &slot, BooleanOp::Subtract, left, cx)? else {
        return Ok(None);
    };
    // the walls' feet and what else bounded the floor there go with it; a line drawn beside the slot stays
    let level = [(m.floor.origin(), m.floor.z().as_vec())];
    let merge = |cx: &mut Cx<'_>| {
        let mut meter = Meter::new(cx, 0, false, None)?;
        let within = [(&level[..], &slot)];
        caps_merged(
            &sunk.body,
            &within,
            &sunk.changes,
            &m.bounds,
            zone,
            &mut meter,
            cx,
        )
    };
    let merged = on_balance(left, cx, merge, |_| 0)??;
    let (sunk, changes) = match merged {
        Some((merged, c)) => {
            let c = noted(left, cx, |left, cx| {
                (sunk.changes).then_by(c, &merged, |o| o, |n| pay(left, cx.stop, n))
            })?;
            (merged, c)
        }
        None => (sunk.body, sunk.changes),
    };
    cx.trace.event(Event::Phase("mouth.walls"));
    let mut picks: Vec<Piece> = Vec::with_capacity(m.others.len());
    let beside = on_balance(left, cx, |cx| edges_beside(&sunk, cx), |_| 0)??;
    for &e in &m.others {
        let Some(through) = through((&sunk, &beside), body, e, left, cx)?.filter(|t| !t.is_empty())
        else {
            return Ok(None);
        };
        picks.extend(through.into_iter().map(|now| (now, e)));
    }
    let edges: BTreeSet<EdgeId> = picks.iter().map(|p| p.0).collect();
    let edges = edges.into_iter().collect();
    let Some(walls) = step(&sunk, &ask(edges), opts, left, cx)? else {
        return Ok(None);
    };
    // the part under the floor, the floor's rim run on behind the walls
    cx.trace.event(Event::Phase("mouth.under"));
    paid(m.rim.len() * m.walls.len(), left, cx)?;
    let behind = m.behind(body, far);
    let Some(slab) = m.under(&behind, sink, far, left, cx)? else {
        return Ok(None);
    };
    let Some(slab) = m.booled(body, &slab, BooleanOp::Intersect, left, cx)? else {
        return Ok(None);
    };
    let kept = noted(left, cx, |left, cx| {
        slab.changes.faces.kept_index(|n| pay(left, cx.stop, n))
    })?;
    let at_level = |p: Point3| m.floor.to_local(p).z.abs() <= zone;
    // each edge of the rim run on, with a pick on the side it is on
    let mut rims: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    let mut sides: BTreeSet<FaceId> = BTreeSet::new();
    for &(e, side) in &m.rim {
        if !sides.insert(side) {
            continue;
        }
        for face in kept.of(side).filter_map(|f| slab.body.face(f)) {
            for x in face.uses().map(scx_brep::Use::edge) {
                paid(1, left, cx)?;
                if at_level(x.start().point())
                    && at_level(x.end().point())
                    && edge_middle(&slab.body, x.id()).is_some_and(at_level)
                {
                    rims.entry(x.id()).or_insert(e);
                }
            }
        }
    }
    cx.trace.event(Event::Phase("mouth.rim"));
    // each piece named by the picks that lie in it: the wall's seam may part the picks' rim and not
    // this one, or this one and not the picks'
    // (every pick has one on the side it is on: one with none is not all chamfered here)
    let mut by: Vec<Piece> = Vec::new();
    let beside = on_balance(left, cx, |cx| edges_beside(&slab.body, cx), |_| 0)??;
    for &(e, _) in &m.rim {
        let through = through((&slab.body, &beside), body, e, left, cx)?;
        let mut on_rim = (through.into_iter().flatten())
            .filter(|now| rims.contains_key(now))
            .peekable();
        if on_rim.peek().is_none() {
            return Ok(None);
        }
        by.extend(on_rim.map(|now| (now, e)));
    }
    // and what they run on into behind the walls: a piece of the rim that something else parts from
    // them is not the mouth's
    let mut on: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
    for &x in rims.keys() {
        for v in slab.body.edge(x).into_iter().flat_map(scx_brep::Edge::ends) {
            on.entry(v).or_default().push(x);
        }
    }
    let mut next: Vec<EdgeId> = Vec::new();
    for &(now, _) in &by {
        if rims.remove(&now).is_some() {
            next.push(now);
        }
    }
    let mut edges = next.clone();
    while let Some(x) = next.pop() {
        for v in slab.body.edge(x).into_iter().flat_map(scx_brep::Edge::ends) {
            for y in on.remove(&v).into_iter().flatten() {
                paid(1, left, cx)?;
                if let Some(e) = rims.remove(&y) {
                    by.push((y, e));
                    edges.push(y);
                    next.push(y);
                }
            }
        }
    }
    edges.sort_unstable();
    let Some(under) = step(&slab.body, &ask(edges), opts, left, cx)? else {
        return Ok(None);
    };
    cx.trace.event(Event::Phase("mouth.join"));
    let (a, b) = (&walls.done.body, &under.done.body);
    let Some(joined) = m.booled(a, b, BooleanOp::Union, left, cx)? else {
        return Ok(None);
    };
    // the faces made, each named by the picks it runs on
    let mut ask_of: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for (i, a) in asks.iter().enumerate() {
        paid(a.edges.len(), left, cx)?;
        for &e in &a.edges {
            ask_of.entry(e).or_insert(i);
        }
    }
    // both parts are the one body's, so what either kept of it is its own: a hole that lies in the
    // sunk space comes back with the part under the floor
    let (out, joined) = (joined.body, joined.changes);
    let (faces, changes) = noted(left, cx, |left, cx| {
        let mut pay = |n: usize| pay(left, cx.stop, n);
        let walls_made = named(&walls.made, &picks, &ask_of, 0, &mut pay)?;
        let chains = walls_made.iter().map(|f| f.chain + 1).max().unwrap_or(0);
        let under_made = named(&under.made, &by, &ask_of, chains, &mut pay)?;
        let faces = self::joined([&walls_made, &under_made], &joined, &out, &mut pay)?;
        let (above, below) = (walls.done, under.done);
        let above = changes.then_by(above.changes, &above.body, |o| o, &mut pay)?;
        let below = (slab.changes).then_by(below.changes, &below.body, |o| o, &mut pay)?;
        let changes = above.reunite_by(&below, joined, &out, &mut pay)?;
        let changes = own_by(changes, &faces, &mut pay)?;
        Ok::<_, InsertError>((faces, changes))
    })?;
    Ok(Some((out, changes, faces)))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)] // test

    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};

    use super::*;

    /// The reading of the top of a plate of `n` sides, all of its rim picked but `open` edges side by
    /// side, on `grant` units: whether it answered, and what it charged.
    fn plate(n: u32, open: usize, grant: u64) -> (Result<bool, ErrorKind>, u64) {
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let at = |i: u32| {
            let a = f64::from(i) * core::f64::consts::TAU / f64::from(n);
            Point2::new(100.0 * fmath::cos(a), 100.0 * fmath::sin(a))
        };
        let sides = (0..n).map(|i| Segment::line(at(i), at((i + 1) % n)));
        let region = Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        let body = scx_make::extrude(&region, &Frame::WORLD, span, cx)
            .unwrap()
            .body;
        let top = (body.faces())
            .find(|f| f.outward_flat().is_some_and(|(_, n)| n.z > 0.5))
            .unwrap();
        let ask = BlendAsk {
            edges: top.uses().map(|u| u.edge().id()).skip(open).collect(),
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(0.5))),
            section: Section::Chord,
        };
        let mut left = Budget::new(grant);
        let read = read(&body, &[ask], &BlendOptions::default(), &mut left, cx);
        (read.map(|m| m.is_some()).map_err(|e| e.kind()), left.used())
    }

    /// A floor that is none is paid for by its edges, once each and not pair by pair, the picks before
    /// they are sorted; the reading ends on its last unit and not on one less.
    #[test]
    fn a_large_floor_turned_down_is_paid_for_edge_by_edge() {
        for open in [0, 1, 30] {
            let (small, few) = plate(60, open, u64::MAX);
            let (large, many) = plate(600, open, u64::MAX);
            assert_eq!((small, large), (Ok(false), Ok(false)), "{open}");
            assert!(
                few <= 20 * 60 && many <= 20 * 600,
                "{open}: {few} and {many}"
            );
            assert_eq!(plate(600, open, many).0, Ok(false), "{open}");
            for grant in [0, 100, many - 1] {
                let (got, used) = plate(600, open, grant);
                assert_eq!(got, Err(ErrorKind::Exhausted), "{open}: {grant}");
                assert!(used <= grant + 1, "{open}: {used} of {grant}");
            }
        }
    }

    /// A block with `n` blocks beside it that were appended and taken away again: their slots stay.
    fn with_empty_slots(n: u32) -> Brep {
        let doc = Document::default();
        let made = |x: f64| {
            let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            scx_make::block(&at, [Length::from_mm(1.0); 3], cx)
                .unwrap()
                .body
        };
        let one = made(0.0);
        let mut draft = one.edit();
        for i in 0..n {
            draft.append(&made(f64::from(i + 1) * 3.0)).unwrap();
        }
        let faces: Vec<_> = draft.faces().map(scx_brep::Face::id).collect();
        for f in faces.into_iter().filter(|&f| one.face(f).is_none()) {
            draft.remove_face(f).unwrap();
        }
        let edges: Vec<_> = draft.edges().map(scx_brep::Edge::id).collect();
        for e in edges.into_iter().filter(|&e| one.edge(e).is_none()) {
            draft.remove_edge(e).unwrap();
        }
        let vertices: Vec<_> = draft.vertices().map(scx_brep::Vertex::id).collect();
        for v in vertices.into_iter().filter(|&v| one.vertex(v).is_none()) {
            draft.remove_vertex(v).unwrap();
        }
        let shells: Vec<_> = draft.shells().map(scx_brep::Shell::id).collect();
        for s in shells.into_iter().filter(|&s| one.shell(s).is_none()) {
            draft.remove_shell(s).unwrap();
        }
        let regions: Vec<_> = draft.regions().map(scx_brep::Region::id).collect();
        for r in regions.into_iter().filter(|&r| one.region(r).is_none()) {
            draft.remove_region(r).unwrap();
        }
        draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// The edges of a body are gathered once for all its picks, every slot paid for, an empty one too; each
    /// pick then pays for each edge it is told against, one it misses too. A short grant and a stop end
    /// either before it reads on.
    #[test]
    fn the_walks_for_the_picks_are_paid_for() {
        let doc = Document::default();
        // the pieces found by `picks` reads, the units of the gathering and of all
        let run = |b: &Brep, picks: usize, grant: u64, halt: bool| {
            let settings = Settings::new().with_budget(grant);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            if halt {
                stop.set();
            }
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut left = cx.budget();
            let read = (|| {
                let beside = on_balance(&mut left, cx, |cx| edges_beside(b, cx), |_| 0)??;
                let gathered = left.used();
                let e = b.edges().next().unwrap().id();
                let mut found = 0;
                for _ in 0..picks {
                    let got = through((b, &beside), b, e, &mut left, cx)?;
                    found += got.unwrap().len();
                }
                Ok::<_, InsertError>((found, gathered))
            })();
            (read.map_err(|e| e.kind()), left.used())
        };
        let free = u64::MAX;
        let [none, some, many] = [0, 40, 400].map(with_empty_slots);
        let (few, bare) = run(&none, 3, free, false);
        let (found, first) = few.unwrap();
        assert_eq!(found, 3);
        for b in [&some, &many] {
            assert_eq!(b.edges().len(), 12);
            let empty = (b.edge_slots() - none.edge_slots()) as u64;
            assert!(empty >= 480, "{empty}");
            let (got, all) = run(b, 3, free, false);
            // once for the body, whatever the picks
            assert_eq!(got, Ok((3, first + empty)));
            assert_eq!(all, bare + empty);
            assert!(run(b, 3, all, false).0.is_ok());
            for grant in [0, first, empty / 2, all - 1] {
                let (got, used) = run(b, 3, grant, false);
                assert_eq!(got, Err(ErrorKind::Exhausted), "{grant} of {all}");
                assert!(used <= grant + 256, "{used} of {grant}");
            }
            assert_eq!(run(b, 3, free, true), (Err(ErrorKind::Cancelled), 0));
        }
        let (_, twice) = run(&none, 6, free, false);
        assert_eq!(twice - first, 2 * (bare - first));
        assert!(bare - first >= 3 * 12, "each edge, met or missed");
    }
}
