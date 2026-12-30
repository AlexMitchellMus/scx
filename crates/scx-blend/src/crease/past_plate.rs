// Written for solidcorex. Apache-2.0.
//! The foot round of a boss of any outline, wider than the flat floor the boss stands on (row
//! `PF10786`): an oval boss on a block, its round's contact past the block's edges.
//!
//! **The pin's method** (`rails_fit::concave_blend_walls_past`, then
//! `FilletSession::trim_at_creases`): the rounds are traced on the floor carried on past its rims,
//! and their sheet is cut by the walls that stand under the rims and sewn in.
//!
//! **Here** the same in Booleans, on a body whose floor has room:
//! 1. the foot is traced on the floor carried on, which says how far the contact runs;
//! 2. a slab under the floor's plane, as wide as that and a little more, is joined to the body, so
//!    the floor runs on past its rims;
//! 3. the foot is rounded there as any other;
//! 4. what lies outside the floor's outline, from under the slab to over the round, is cut off
//!    again, so the walls under the rims run up to the round.
//!
//! No Boolean meets a round where it is tangent to a face: the round is written on the floor and
//! on the boss's walls by the insert, and only cut across after.
//!
//! **What it takes** ([`read`]) is read from the body and the plan before anything is made: one
//! closed concave chain of rounds of one radius, running on smoothly all the way round, one flat
//! face on its one side and the boss's walls on the other; every overflow off that floor; a foot
//! that is not all lines and circles, which the crease trim does exactly.
//!
//! **Why the outline is right.** Every rim of the floor the slab can reach belongs to one loop
//! round the foot, its wall stands square to the floor, and from every point of the foot every point
//! of the rim lies on the wall's outer side ([`faces_away`]). So a ray leaving the foot crosses the
//! rims once at the most, and what is past them is what lies outside the outline. A rim that is not
//! so refuses the size, as before.
//!
//! **What is checked after.** The steps together may change the floor, the boss's walls and the
//! walls under the rims reached, and nothing else, no face of the cut may stand alone,
//! and the cut may meet no wall of the boss ([`RollWhy::Blocked`]): a part of the body beside or over
//! the floor that the slab or the cut met is told so.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, FaceSide, Origin};
use scx_curve::{AxialRange, Curve};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Place, Region, Segment};
use scx_surface::blend::Section;

use super::{Continued, CreaseError, Creased, changed_off, own_region, solids, without_rewritten};
use crate::fill_past_rim::seen;
use crate::{
    Bend, BlendAsk, BlendOptions, CornerKind, InsertError, JoinKind, MadeFace, NamedFit, Overflow,
    Plan, RollWhy, Size, TraceError,
};

/// The pieces an edge is enclosed in where the rims the slab can reach are told.
const PIECES: usize = 16;

/// How far the slab runs past the contact and the cut past the slab, in radii: any length clear of
/// the resolution does, and neither shows in the result.
const PAST: f64 = 0.25;

/// A foot this module takes, read from the body.
pub(crate) struct Foot {
    /// The flat face the boss stands on.
    floor: FaceId,
    /// Its way out of the body.
    up: Vec3,
    /// Per link of the chain, in order: its edge and the boss's wall there.
    links: Vec<(EdgeId, FaceId)>,
    /// The radius.
    radius: f64,
    /// The overflow a refusal names.
    overflow: Overflow,
}

/// The foot `plan` rounds, where it is this module's (module docs, "What it takes"); `None` for
/// any other plan.
///
/// # Errors
///
/// A spent budget and a stop.
pub(crate) fn read(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Foot>, InsertError> {
    let Some((common, links, radius)) = round_a_boss(body, plan, asks, tol) else {
        return Ok(None);
    };
    let Some(acc) = Accuracy::new(Length::from_mm(tol)) else {
        return Ok(None);
    };
    let mut floors = Vec::new();
    for f in common {
        if let Some(up) = out_of(body, f, acc, budget, stop)? {
            floors.push((f, up));
        }
    }
    let [(floor, up)] = floors[..] else {
        return Ok(None);
    };
    let on_floor = |o: &Overflow| match *o {
        Overflow::Leaves {
            chain, run, leave, ..
        } => plan
            .chains()
            .get(chain)
            .and_then(crate::Planned::trace)
            .and_then(|t| t.runs().get(run))
            .and_then(|r| r.faces().get(leave.rail).copied())
            .is_some_and(|f| f == floor),
        // off it, or a contact that touches a rim and does not cross it: read again with the floor
        // carried on
        Overflow::Off { face, .. }
        | Overflow::Unsettled {
            cause: TraceError::NoCrossing { face, .. },
            ..
        } => face == floor,
        _ => false,
    };
    let Some(&overflow) = plan.overflows().first() else {
        return Ok(None);
    };
    if !plan.overflows().iter().all(on_floor) {
        return Ok(None);
    }
    let links = links
        .into_iter()
        .map(|(e, on)| Some((e, on.into_iter().find(|f| *f != floor)?)))
        .collect::<Option<Vec<_>>>();
    let Some(links) = links else {
        return Ok(None);
    };
    Ok(Some(Foot {
        floor,
        up,
        links,
        radius,
        overflow,
    }))
}

/// The unit way out of the body across `f`, a plane or a net proved within `acc` of one with its side
/// known; `None` for any other face. The net is only read: it stays the surface it is.
fn out_of(
    body: &Brep,
    f: FaceId,
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, InsertError> {
    let read = crate::flat::flat_normal(body, f, acc, budget, stop)?;
    let (Some((n, true)), Some(face)) = (read, body.face(f)) else {
        return Ok(None);
    };
    let solid = face.shell(FaceSide::Front).region().is_solid();
    Ok(Some(if solid { -n } else { n }))
}

/// The faces every edge of `plan`'s one chain has in common, its edges each with its two faces, and
/// the radius, where it is a chain this module takes.
#[allow(clippy::type_complexity)]
fn round_a_boss(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    tol: f64,
) -> Option<(BTreeSet<FaceId>, Vec<(EdgeId, BTreeSet<FaceId>)>, f64)> {
    let [one] = plan.chains() else {
        return None;
    };
    let ask = asks.get(one.ask())?;
    let Size::Radius(radius) = ask.size else {
        return None;
    };
    if one.bend() != Bend::Concave
        || !one.chain().is_closed()
        || ask.section != Section::Circle
        || !plan
            .corners()
            .iter()
            .all(|c| c.kind() == CornerKind::Join(JoinKind::Plain))
    {
        return None;
    }
    let mut pairs = Vec::new();
    let mut plain = true;
    for l in one.chain().links() {
        let edge = l.pieces().single()?;
        let e = body.edge(edge)?;
        let on: BTreeSet<FaceId> = e.fins().map(|f| f.face).collect();
        if on.len() != 2 {
            return None;
        }
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        plain &= matches!(curve, Curve::Line(_) | Curve::Circle(_))
            || crate::flat::line_of(curve, *interval, tol).is_some();
        pairs.push((edge, on));
    }
    // lines and circles are the crease trim's
    if plain {
        return None;
    }
    let first = pairs.first()?.1.clone();
    let common = pairs.iter().fold(first, |a, (_, b)| &a & b);
    Some((common, pairs, radius.mm()))
}

/// The box of `c` over `[a, b]`.
fn held(c: &Curve, a: f64, b: f64) -> Option<Extent3d> {
    let e = c.enclose_over(a, b);
    Extent3d::from_corners(
        Point3::new(e.x.lo, e.y.lo, e.z.lo),
        Point3::new(e.x.hi, e.y.hi, e.z.hi),
    )
}

/// The `k`th of [`PIECES`] equal parts of `o`.
fn part(o: Extent1d, k: usize) -> (f64, f64) {
    let at = |k: usize| {
        if k == PIECES {
            o.max()
        } else {
            o.min() + o.length() * k as f64 / PIECES as f64
        }
    };
    (at(k), at(k + 1))
}

/// The wall across the rim `rim` of the floor, where a round that leaves the foot runs past that
/// rim outwards wherever it reaches it: the wall stands square to the floor, and every point of
/// the rim lies on the wall's outer side of every point of the foot. `None` where that is not
/// shown.
fn faces_away(
    body: &Brep,
    foot: &Foot,
    rim: EdgeId,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, InsertError> {
    let Some(edge) = body.edge(rim) else {
        return Ok(None);
    };
    let mut across = edge.fins().map(|x| x.face).filter(|f| *f != foot.floor);
    let (Some(g), None) = (across.next(), across.next()) else {
        return Ok(None);
    };
    let mut wall = Continued::of(body, g, foot.up);
    if wall.is_none()
        && let Some(acc) = Accuracy::new(Length::from_mm(tol))
        && let Some(normal) = out_of(body, g, acc, budget, stop)?
    {
        let at = edge.start().point();
        wall = Some(Continued::Plane { at, normal });
    }
    let Some(wall) = wall.filter(|w| w.ruled() && w.square(foot.up)) else {
        return Ok(None);
    };
    let shapes: Vec<(&Curve, Extent1d)> = foot
        .links
        .iter()
        .filter_map(|(e, _)| match body.edge(*e)?.shape() {
            EdgeShape::Curve { curve, interval } => Some((curve, *interval)),
            EdgeShape::Collapsed => None,
        })
        .collect();
    let away = match wall {
        // the whole foot behind the plane
        Continued::Plane { at, normal } => {
            let mut range = normal
                .normalized()
                .and_then(|n| AxialRange::new(at, n, tol));
            for (c, o) in &shapes {
                if let Some(r) = &mut range
                    && r.add(c, *o).is_none()
                {
                    return Ok(None);
                }
            }
            match range {
                None => false,
                Some(r) => match r.outward(budget, stop) {
                    Ok(h) => h.is_some_and(|h| h[1] < 0.0),
                    Err(scx_curve::CurveError::Exhausted(x)) => {
                        return Err(InsertError::Exhausted(x));
                    }
                    Err(scx_curve::CurveError::Stopped) => return Err(InsertError::Stopped),
                    Err(_) => false,
                },
            }
        }
        // on a cylinder the way out turns along the rim: `(q - p) . out(q) > 0` over boxes of both
        Continued::Cone { origin, inside, .. } => {
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                return Ok(None);
            };
            let sign = Ivl::from(if inside { 1.0 } else { -1.0 });
            let mut all = true;
            for i in 0..PIECES {
                let (a, b) = part(*interval, i);
                let q = curve.enclose_over(a, b);
                for (c, o) in &shapes {
                    for j in 0..PIECES {
                        crate::insert::spend(budget, stop)?;
                        let (a, b) = part(*o, j);
                        let p = c.enclose_over(a, b);
                        // the two lie in the floor, square to the axis: the axis's own share of
                        // `q - origin` meets nothing of `q - p`
                        let dot = (q.x - p.x) * (q.x - Ivl::from(origin.x))
                            + (q.y - p.y) * (q.y - Ivl::from(origin.y))
                            + (q.z - p.z) * (q.z - Ivl::from(origin.z));
                        all &= (dot * sign).lo > 0.0;
                    }
                }
            }
            all
        }
    };
    Ok(away.then_some(g))
}

/// Where the round is made and cut: seen along `frame`'s z axis, the floor's way out.
struct Kept {
    frame: Frame,
    /// The floor's outline.
    region: Region,
    /// The foot, the contact and a margin.
    strip: Extent2d,
    /// The walls under the rims the slab can reach.
    walls: Vec<FaceId>,
    /// How deep the slab lies: the cut runs twice as deep, still beside the walls alone.
    depth: f64,
}

/// `b` seen along `frame`'s z axis.
fn seen_box(frame: &Frame, b: Extent3d) -> Option<Extent2d> {
    let (lo, hi) = (b.min(), b.max());
    (0..8)
        .map(|i| {
            let of = |k: u32, a: f64, b: f64| if i >> k & 1 == 0 { a } else { b };
            let p = Point3::new(of(0, lo.x, hi.x), of(1, lo.y, hi.y), of(2, lo.z, hi.z));
            Extent2d::from_point(seen(frame, p))
        })
        .reduce(|a, b| Some(a?.union(b?)))?
}

/// The foot and the contact on the floor of `plan`, traced with the floor carried on, seen along
/// `frame`'s z axis. A run in closed form (a line, a circle) has no spans to read: its contact is
/// taken within two radii of its edge. Where it runs further (a wall that leans far over the floor)
/// the round on the wide floor still leaves it, and that is refused.
fn strip(body: &Brep, foot: &Foot, plan: &Plan, frame: &Frame) -> Option<Extent2d> {
    let floor = body.face(foot.floor)?.surface();
    let mut out: Option<Extent2d> = None;
    let mut add = |b: Extent2d| out = Some(out.map_or(b, |o| o.union(b)));
    for (e, _) in &foot.links {
        let EdgeShape::Curve { curve, interval } = body.edge(*e)?.shape() else {
            return None;
        };
        for k in 0..PIECES {
            let (a, b) = part(*interval, k);
            add(seen_box(frame, held(curve, a, b)?)?);
        }
    }
    for run in plan.chains().first()?.trace()?.runs() {
        let rail = run.faces().iter().position(|f| *f == foot.floor)?;
        for s in run.spans() {
            add(seen_box(frame, floor.box_over(*s.cells().get(rail)?)?)?);
        }
        if run.spans().is_empty() {
            for (e, _) in &foot.links {
                let EdgeShape::Curve { curve, interval } = body.edge(*e)?.shape() else {
                    return None;
                };
                let b = held(curve, interval.min(), interval.max())?;
                add(seen_box(frame, b)?.expanded(2.0 * foot.radius)?);
            }
        }
    }
    out?.expanded(PAST * foot.radius)
}

/// What [`fill`] cuts by, where every rim of the floor the slab can reach is a side of its outline
/// that faces away from the foot ([`faces_away`]) and its wall is deep enough to hold the slab and
/// the cut; `None` otherwise. What this misses (the rims are read in boxes, the walls' depth at the
/// vertices) is still refused after, by the faces changed.
fn kept(
    body: &Brep,
    foot: &Foot,
    plan: &Plan,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Kept>, InsertError> {
    let start = foot.links.first().and_then(|(e, _)| body.edge(*e));
    let Some(frame) =
        start.and_then(|e| crate::fill_past_rim::frame_square_to(e.start().point(), foot.up))
    else {
        return Ok(None);
    };
    let (Some(strip), Some(floor)) = (strip(body, foot, plan, &frame), body.face(foot.floor))
    else {
        return Ok(None);
    };
    let mut reached = Vec::new();
    for u in floor.uses() {
        let e = u.record().edge;
        if foot.links.iter().any(|(f, _)| *f == e) {
            continue;
        }
        let Some(EdgeShape::Curve { curve, interval }) = body.edge(e).map(scx_brep::Edge::shape)
        else {
            return Ok(None);
        };
        for k in 0..PIECES {
            crate::insert::spend(budget, stop)?;
            let (a, b) = part(*interval, k);
            let Some(x) = held(curve, a, b).and_then(|x| seen_box(&frame, x)) else {
                return Ok(None);
            };
            if x.intersect(strip).is_some() {
                reached.push(e);
                break;
            }
        }
    }
    // none: the slab makes no room, and a foot that leaves the wide floor again ends here
    let Some(&rim) = reached.first() else {
        return Ok(None);
    };
    let Some((region, along)) = crate::fill_past_rim::outline_at(body, &[foot.floor], rim, &frame)
    else {
        return Ok(None);
    };
    // round the foot, not a hole beside it
    if !matches!(region.classify(Point2::new(0.0, 0.0)), Ok(Place::Inside)) {
        return Ok(None);
    }
    let mut walls = Vec::new();
    for e in reached {
        if !along.contains(&e) {
            return Ok(None);
        }
        let Some(g) = faces_away(body, foot, e, tol, budget, stop)? else {
            return Ok(None);
        };
        walls.push(g);
    }
    // the least depth of a vertex under the floor, of the walls reached and of what lies under the
    // slab
    let mut depth = foot.radius;
    let under: BTreeSet<_> = walls
        .iter()
        .filter_map(|g| body.face(*g))
        .flat_map(|g| g.uses().map(|u| u.start().id()))
        .collect();
    for v in body.vertices() {
        crate::insert::spend(budget, stop)?;
        let p = v.point();
        let below = -(p - frame.origin()).dot(foot.up);
        let on = Extent2d::from_point(seen(&frame, p)).and_then(|p| p.intersect(strip));
        if below > tol && (on.is_some() || under.contains(&v.id())) {
            depth = depth.min(below);
        }
    }
    let depth = PAST * depth;
    // a slab the resolution would take for a face
    Ok((depth > 8.0 * tol).then_some(Kept {
        frame,
        region,
        strip,
        walls,
        depth,
    }))
}

/// The prism over `region`, seen in `frame`, from `span[0]` to `span[1]` along its z axis.
fn prism(
    region: &Region,
    frame: &Frame,
    span: [f64; 2],
    cx: &mut Cx<'_>,
) -> Result<Brep, CreaseError> {
    let span = Span::new(Length::from_mm(span[0]), Length::from_mm(span[1]));
    let made = extrude(region, frame, span, cx).map_err(CreaseError::Make)?;
    Ok(made.body)
}

/// The rectangle `b`.
fn rectangle(b: Extent2d, cx: &Cx<'_>) -> Option<Region> {
    let (lo, hi) = (b.min(), b.max());
    let (right, left) = (Point2::new(hi.x, lo.y), Point2::new(lo.x, hi.y));
    let sides = [(lo, right), (right, hi), (hi, left), (left, lo)];
    let sides = sides.into_iter().map(|(a, b)| Segment::line(a, b));
    Region::new(sides.collect(), Vec::new(), cx.doc.resolution()).ok()
}

/// The body with the foot `foot` of `plan` rounded past the floor's rims (module docs).
///
/// # Errors
///
/// [`InsertError::Unrolled`] where a rim the slab reaches is not one the outline ends the round at,
/// or the steps change another face; [`InsertError::Crease`] with the cause of a step that did not
/// finish; the round's own on the wide floor; a spent budget or a stop.
#[allow(clippy::too_many_arguments)]
pub(crate) fn fill(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    foot: &Foot,
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    let tolerance = cx.doc.resolution().approx();
    let tol = tolerance.mm();
    // a floor and walls that are nets proved planes put on their planes first: that body's foot is
    // read afresh
    let edges = foot.links.iter().map(|(e, _)| *e);
    let with = crate::flat::wall_flats(body, edges, budget, cx)?;
    if !with.is_empty() {
        let (flat, first) = cx
            .metered(budget, |cx| {
                crate::flat::flatten_beside_procedural(body, &with, tol, cx)
            })
            .map_err(|e| InsertError::Crease {
                chain: 0,
                cause: CreaseError::Flatten(e),
            })?;
        let made = cx.metered(budget, |cx| {
            let earlier = crate::plan::Earlier::default();
            crate::insert::blend_placed(&flat, asks, opts, earlier, cx)
        })?;
        let corners = crate::made_corner::traced(made.corners, &first);
        let changes = first.then(made.done.changes, &made.done.body, |o| o);
        return Ok((made.done.body, changes, made.made, corners));
    }
    let refuse = |why| InsertError::Unrolled {
        overflow: Box::new(foot.overflow),
        why,
    };
    let blocked = || refuse(RollWhy::Blocked { face: foot.floor });
    let failed = |cause: CreaseError| cause.or(|cause| InsertError::Crease { chain: 0, cause });
    let ask = plan.chains().first().map_or(0, crate::Planned::ask);
    // perf: PF10786: the foot is traced twice more, here with the floor alone carried on past its
    // rims (the plan's own trace ends, or never starts, where a contact is off the floor) and on
    // the wide floor; and five Booleans of a few faces each
    let wide_plan = crate::plan::plan_continuing(
        body,
        asks,
        [foot.floor; 2],
        [None; 2],
        tolerance,
        budget,
        cx.stop,
        opts.reads(cx.settings.proofs),
        cx.promotes(),
    )
    .map_err(InsertError::Plan)?;
    let Some(kept) = kept(body, foot, &wide_plan, tol, budget, cx.stop)? else {
        return Err(blocked());
    };
    let past = PAST * foot.radius;
    let slab = rectangle(kept.strip, cx).ok_or_else(blocked)?;
    let around = kept.strip.expanded(past).and_then(|b| rectangle(b, cx));
    let around = around.ok_or_else(blocked)?;
    // the ball stands on the floor: over it by no more than its width
    let (deep, tall) = (-2.0 * kept.depth, 2.0 * foot.radius + past);

    // the floor made wide
    let slab = prism(&slab, &kept.frame, [-kept.depth, 0.0], cx).map_err(failed)?;
    let wide = joined(body, &slab, BooleanOp::Union, budget, cx).map_err(failed)?;
    // the slab's top goes into the floor: a floor kept a net (geometry promotion off) does not take it,
    // and the rims would still stand in the round's way
    let top = |f: FaceId| {
        let out = crate::runout::outward(&wide.body, f);
        out.is_some_and(|n| n.dot(foot.up) > 0.5)
    };
    let of_slab = |o: &Origin| matches!(o, Origin::Operand(..));
    let mut new = wide.changes.faces.created.iter();
    if new.any(|(f, origins)| origins.iter().all(of_slab) && top(*f)) {
        return Err(blocked());
    }
    let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    let mut on_wide = Vec::new();
    for (e, _) in &foot.links {
        let [now] = wide.changes.edges.kept(*e)[..] else {
            return Err(blocked());
        };
        edges.insert(now, *e);
        on_wide.push(now);
    }
    let asked = asks.get(ask).ok_or_else(blocked)?;
    let on_wide = BlendAsk {
        edges: on_wide,
        ..asked.clone()
    };

    // the foot rounded there; the size that fits, if it does not, is the caller's to look for
    let opts = BlendOptions {
        named_fit: NamedFit::Estimated,
        ..opts.clone()
    };
    let rounded = cx.metered(budget, |cx| {
        let earlier = crate::plan::Earlier::default();
        crate::insert::blend_placed(&wide.body, &[on_wide], &opts, earlier, cx)
    })?;
    if !rounded.corners.is_empty() {
        return Err(blocked());
    }

    // and what is past the outline cut off again
    let around = prism(&around, &kept.frame, [deep, tall], cx).map_err(failed)?;
    let within =
        prism(&kept.region, &kept.frame, [deep - past, tall + past], cx).map_err(failed)?;
    let ring = joined(&around, &within, BooleanOp::Subtract, budget, cx).map_err(failed)?;
    let blended = rounded.done;
    let cut = joined(&blended.body, &ring.body, BooleanOp::Subtract, budget, cx).map_err(failed)?;
    if solids(&cut.body) != solids(body) {
        return Err(blocked());
    }
    // a new face of the cut alone, none of it the body's: it stands free
    let lip = cut.changes.faces.created.iter().any(|(f, origins)| {
        cut.body.face(*f).is_some() && origins.iter().all(|o| matches!(o, Origin::Operand(..)))
    });
    if lip {
        return Err(blocked());
    }
    // nor may the cut meet a wall of the boss, one that runs out over the floor's outline higher up:
    // the boss stands whole
    let mut boss = BTreeSet::new();
    for (_, w) in &foot.links {
        for w in wide.changes.faces.kept(*w) {
            for w in blended.changes.faces.kept(w) {
                boss.extend(cut.changes.faces.kept(w));
            }
        }
    }
    let of_boss = |e: EdgeId| {
        let edge = cut.body.edge(e);
        edge.is_some_and(|e| e.fins().any(|f| boss.contains(&f.face)))
    };
    if cut.changes.edges.created.iter().any(|(e, _)| of_boss(*e)) {
        return Err(blocked());
    }
    let mut made = Vec::new();
    for m in rounded.made {
        let edge = *edges.get(&m.edge).ok_or_else(blocked)?;
        for face in cut.changes.faces.kept(m.face) {
            budget.charge(1)?;
            if cut.body.face(face).is_some() {
                made.push(MadeFace {
                    face,
                    edge,
                    chain: 0,
                    ask,
                    blend: m.blend.clone(),
                });
            }
        }
    }
    if made.is_empty() {
        return Err(failed(CreaseError::NoRound));
    }
    let changes = wide
        .changes
        .then(blended.changes, &blended.body, |o| o)
        .then(cut.changes, &cut.body, |o| o);
    // the slab and the cut are no operands of the blend's
    let (changes, _) = own_region(changes, Vec::new(), BTreeMap::new());
    let mut ok = vec![foot.floor];
    ok.extend(foot.links.iter().map(|(_, w)| *w));
    ok.extend(&kept.walls);
    let changed = without_rewritten(body, &cut.body, &changes, &mut || {
        cx.stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(1).map_err(InsertError::Exhausted)
    })?;
    if let Some(face) = changed_off(body, (body, None), &ok, &changed) {
        return Err(refuse(RollWhy::Blocked { face }));
    }
    Ok((cut.body, changes, made, Vec::new()))
}

/// `a` and `b` under `op`, its work `budget`'s.
fn joined(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, CreaseError> {
    cx.stop.check().map_err(|_| CreaseError::Stopped)?;
    cx.metered(budget, |cx| boolean(a, b, op, cx))
        .map_err(CreaseError::Boolean)
}
