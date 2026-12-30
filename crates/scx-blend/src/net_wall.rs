// Written for solidcorex. Apache-2.0.
//! A convex blend that runs into a wall standing on a NURBS face beside its edge, all of it on
//! the faces' own nets: no face is read as a plane or a cylinder (#1085).
//!
//! A hole's rim on a floor beside a wall: the floor between the rim and the wall's foot is
//! narrower than the blend, or narrows to a point where the rim touches the foot. The blend users
//! draw is the hole's as the part would have it without the wall, kept at its size and cut off by
//! the wall carried on through the floor ([`crate::round_into_wall`], which builds it from the
//! floor's plane and the wall's ruling). Here, on nets:
//!
//! 1. the floor's net is carried on past its face and the part split by it ([`split`]): what is
//!    under it is the part without the wall;
//! 2. the edges, found again there, are blended as asked, and what the blend took is that part
//!    less the blended one. Where a wall's foot only touches the edges, the blend's face ends there
//!    ([`BlendOptions`]): the wall takes the whole of its width, and the face runs on over the seams
//!    of the faces it is between, as it does where they lie elsewhere;
//! 3. what it took is split by each near wall's net carried on through the floor, and the piece in
//!    front of the wall kept;
//! 4. that piece is taken from the part itself, each of those walls on its net carried on, so the
//!    wall's face grows down to the blend and no edge is left at its foot.
//!
//! A hole that touches two walls parts its floor in two faces. Those the same net carries, at the same
//! parameters, are carried on as one ([`on_one_net`]), and their walls are all cut with.
//!
//! Nothing but what the blend took in front of the walls leaves the part, so what stands behind
//! a wall or on the floor is the part's, untouched. **Proved** at the end ([`Taken::holds`]): every
//! face the cut made is the blend's or lies on a wall carried on, and every new edge is the
//! blend's or is such a wall's and not on the floor. A blend that ran on under a wall not carried on, or a
//! wall carried on past the end of its foot, leaves a face of the floor's or a step in the floor;
//! it is not built here and the refusal stands.
//!
//! A foot that runs along all of the edge is kept unless rolling past is asked ([`EdgeOverflow`]):
//! the blend ends on it, which is not built here ([`rests_on_floor`]).
//!
//! Tried after the blend's refusal and after [`crate::round_into_wall`], where the faces are nets.
//! Its steps are a split, a blend and Booleans as any others: they owe what they owe themselves.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_base::union_find::Sets;
use scx_boolean::{BooleanOp, Tool, split};
use scx_brep::op::{Cx, Done, Report, settle};
use scx_brep::{Brep, Changes, EdgeId, Entity, FaceId, FaceSide, Operand, Origin, VertexId};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::vector2d::Vec2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::carry_on::{concave_edge, own, stopped, stops};
use crate::insert::{Blended, InsertError, MadeFace};
use crate::past_opening::{edge_middle_along, edges_through, faces_of, op};
use crate::round_into_wall::{Pick, carried, followed, joined_on, picks, vertex_near};
use crate::{BlendAsk, BlendOptions, EdgeOverflow, NetGoal};

/// A NURBS face beside picked edges, and what stands on it.
struct Floor {
    face: FaceId,
    /// The side of its surface the part's material is on.
    under: FaceSide,
    /// Its concave edges that are not picked, each with the NURBS face it is the foot of.
    walls: Vec<(EdgeId, FaceId)>,
}

/// What the blend takes from the part ([`taken`]).
struct Taken {
    body: Brep,
    /// The blend's faces on it, each for the edge of the part it is of.
    made: Vec<MadeFace>,
    /// Its faces on the walls carried on.
    cuts: Vec<FaceId>,
    /// The walls carried on, each with its net.
    walls: Vec<(FaceId, Surface)>,
    /// The part's faces on the floor's net carried on.
    floor: Vec<FaceId>,
    work: u64,
}

/// The blend of `asks` on `body`, refused as running into a wall, built on the nets of the floor
/// beside its edges and of the walls on it (the module docs). `None`, the refusal standing, where
/// an edge is not convex, no NURBS wall stands on a NURBS face beside them near enough, a step
/// gives nothing, or the result is not proved the blend cut off by the walls.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: only where a blend was refused into a wall and no route on planes took it: two splits, two
// Booleans and the blend on the part without the walls
pub(crate) fn blend_beside_net_walls(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let mark = cx.scratch.owed_mark();
    let Some(each) = picks(asks) else {
        return Ok(None);
    };
    pay(body.faces().len() + body.edges().len() + each.len(), cx)?;
    let floors = floors(body, &each, cx)?;
    if floors.is_empty() {
        return Ok(None);
    }
    for p in &each {
        if bends_in(body, p.edge, p.reach, cx)? != Some(false) {
            return Ok(None);
        }
    }
    for floor in &floors {
        let made = blend_on((floor, &floors), body, asks, opts, &each, cx)?;
        if made.is_some() {
            return Ok(made);
        }
        // (what a floor that gave nothing noted goes with it)
        cx.scratch.take_owed(mark);
    }
    Ok(None)
}

/// Charges `work`, the entities about to be read, and looks at the stop.
///
/// # Errors
///
/// A spent budget or a stop.
fn pay(work: usize, cx: &mut Cx<'_>) -> Result<(), InsertError> {
    let mut budget = cx.budget();
    let paid = budget.charge(work as u64);
    cx.scratch.note_charged(budget.used());
    paid.map_err(InsertError::Exhausted)?;
    Ok(cx.stop.check()?)
}

/// [`blend_beside_net_walls`] on the first of `floor`, one of them all.
///
/// # Errors
///
/// As there.
fn blend_on(
    floor: (&Floor, &[Floor]),
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    each: &[Pick],
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    let mark = cx.scratch.owed_mark();
    let Some(taken) = taken(body, asks, opts, each, floor, cx)? else {
        return Ok(None);
    };
    let Some(part) = on_surfaces(body, &taken.walls, cx) else {
        return Ok(None);
    };
    let Some(first) = each.first() else {
        return Ok(None);
    };
    let cut = match crate::set_aside::cut(&part, first.edge, &taken.body, cx) {
        Ok(Some(done)) => done,
        Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
        Ok(None) | Err(_) => return Ok(None),
    };
    let left = crate::crease::solids(&cut.body);
    pay(cut.changes.faces.created.len() * taken.made.len(), cx)?;
    let made = joined_on(&taken.made, &cut.changes, &cut.body);
    let faces = &cut.changes.faces;
    let kept: Vec<FaceId> = taken.floor.iter().flat_map(|f| faces.kept(*f)).collect();
    let blended: BTreeSet<EdgeId> = made.iter().map(|m| m.edge).collect();
    // the faces a blend runs out tangent on, beside its floor
    let smooth = |p: &&Pick| {
        asks.get(p.ask)
            .is_none_or(|a| !matches!(a.section, Section::Chord))
    };
    let smooth: BTreeSet<FaceId> = (each.iter().filter(smooth))
        .flat_map(|p| faces_of(body, p.edge))
        .filter(|f| !taken.floor.contains(f))
        .flat_map(|f| faces.kept(f))
        .collect();
    if left == 0
        || left > crate::crease::solids(body)
        || !each.iter().all(|p| blended.contains(&p.edge))
        || !taken.holds((&cut.body, &cut.changes), &made, &kept, &smooth)
        || keeps_feet(opts) && !rests_on_floor(body, each, (&cut.body, &made), &kept)
    {
        return Ok(None);
    }
    let work = taken.work + cut.report.work;
    let (mut out, changes) = (cut.body, own(cut.changes, &made));
    let warnings = settle(&mut out, cx.scratch, mark);
    let report = Report::new(warnings, Vec::new(), Vec::new(), work);
    Ok(Some(Blended::new(
        Done::new(out, changes, report),
        made,
        Vec::new(),
    )))
}

/// Whether a wall's foot that runs along all of an edge is kept, the blend ending on it
/// ([`EdgeOverflow`]).
fn keeps_feet(opts: &BlendOptions) -> bool {
    !matches!(
        opts.edge_overflow,
        EdgeOverflow::RollPast | EdgeOverflow::NoFarEdge
    )
}

/// Whether the blend `made` on `out` comes to rest on the `floor` somewhere along each run of
/// picked edges of `body` that share vertices. One that does not has a foot beside it all along: a
/// blend that keeps its feet ends there, and is not this one, cut off behind them.
fn rests_on_floor(
    body: &Brep,
    each: &[Pick],
    (out, made): (&Brep, &[MadeFace]),
    floor: &[FaceId],
) -> bool {
    let mut runs = Sets::default();
    for [a, b] in each.iter().filter_map(|p| Some(body.edge(p.edge)?.ends())) {
        runs.add(a);
        runs.join(a, b);
    }
    let run = |e: EdgeId| body.edge(e).map(|e| runs.root(e.ends()[0]));
    let floor: BTreeSet<FaceId> = floor.iter().copied().collect();
    let rests = |m: &&MadeFace| {
        out.face(m.face).is_some_and(|f| {
            f.uses()
                .flat_map(|u| faces_of(out, u.edge().id()))
                .any(|g| floor.contains(&g))
        })
    };
    let rest: BTreeSet<_> = (made.iter().filter(rests))
        .filter_map(|m| run(m.edge))
        .collect();
    each.iter()
        .all(|p| run(p.edge).is_some_and(|r| rest.contains(&r)))
}

/// [`concave_edge`], its work noted.
///
/// # Errors
///
/// A spent budget or a stop.
fn bends_in(
    body: &Brep,
    e: EdgeId,
    size: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<bool>, InsertError> {
    let mut budget = cx.budget();
    let concave = concave_edge(body, e, size, &mut budget, cx);
    cx.scratch.note_charged(budget.used());
    concave
}

/// The NURBS faces beside the edges of `each` with a wall's foot near those edges, the nearest
/// first (equally near ones in the order of the faces, whatever the order of the picks): the side
/// of a hole or a pocket is one too, its own floor or its next side the wall, and gives nothing.
/// Only a foot whose box is within the blend's own box of the edge's counts: twice its size, which
/// holds a contact line at an edge of 53 degrees or more, as [`crate::round_into_wall::REACH`] says.
///
/// # Errors
///
/// A spent budget or a stop.
fn floors(body: &Brep, each: &[Pick], cx: &mut Cx<'_>) -> Result<Vec<Floor>, InsertError> {
    let mut found: Vec<(f64, Floor)> = Vec::new();
    let size = each.iter().map(|p| p.reach).fold(0.0, f64::max);
    let picked: BTreeSet<EdgeId> = each.iter().map(|p| p.edge).collect();
    // each side of a pick, with the boxes of the picks beside it and how far each's own box goes
    let mut sides: BTreeMap<FaceId, Vec<(Extent3d, f64)>> = BTreeMap::new();
    for p in each {
        let Some(held) = edge_box(body, p.edge) else {
            continue;
        };
        for f in faces_of(body, p.edge) {
            sides.entry(f).or_default().push((held, p.reach));
        }
    }
    for (face, on) in sides {
        let Some(f) = body.face(face) else { continue };
        if !matches!(f.surface(), Surface::Nurbs(_)) {
            continue;
        }
        let Some(under) = material(body, face) else {
            continue;
        };
        let feet: BTreeSet<EdgeId> = f.uses().map(|u| u.edge().id()).collect();
        // perf: each edge of the face against each pick beside it, boxes alone
        pay(feet.len() * on.len(), cx)?;
        let (mut walls, mut near) = (Vec::new(), f64::INFINITY);
        for g in feet.into_iter().filter(|g| !picked.contains(g)) {
            let Some(held) = edge_box(body, g) else {
                continue;
            };
            let Some(gap) = (on.iter())
                .map(|(pick, reach)| (pick.min_distance_squared(&held), 4.0 * reach * reach))
                .filter_map(|(gap, most)| (gap <= most).then_some(gap))
                .reduce(f64::min)
            else {
                continue;
            };
            let beside = faces_of(body, g);
            let mut others = beside.into_iter().filter(|w| *w != face);
            let (Some(wall), None) = (others.next(), others.next()) else {
                continue;
            };
            let is_net = |w: &scx_brep::Face<'_>| matches!(w.surface(), Surface::Nurbs(_));
            if !body.face(wall).as_ref().is_some_and(is_net)
                || bends_in(body, g, size, cx)? != Some(true)
            {
                continue;
            }
            walls.push((g, wall));
            near = near.min(gap);
        }
        if !walls.is_empty() {
            found.push((near, Floor { face, under, walls }));
        }
    }
    found.sort_by(|(a, _), (b, _)| a.total_cmp(b));
    Ok(found.into_iter().map(|(_, floor)| floor).collect())
}

/// What the blend takes from the part under `floor`, one of `floors`, in front of its walls and of
/// those of the others that are parts of it (the module docs, 1 to 3). `None` where a step gives
/// nothing.
///
/// # Errors
///
/// A spent budget or a stop.
fn taken(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    each: &[Pick],
    (floor, floors): (&Floor, &[Floor]),
    cx: &mut Cx<'_>,
) -> Result<Option<Taken>, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    // the picks' own solids alone, their ids kept: another, however far off, has no say in how far
    // the floor is carried on, nor in what is cut
    let asked: BTreeSet<EdgeId> = each.iter().map(|p| p.edge).collect();
    let others = crate::set_aside::unpicked(body, &|e| asked.contains(&e));
    let parted;
    let body = if others.is_empty() {
        body
    } else {
        let kept: Vec<_> = body.lumps().filter(|r| !others.contains(r)).collect();
        let Ok((alone, _)) = body.part(&kept, cx.doc) else {
            return Ok(None);
        };
        parted = alone;
        &parted
    };
    let Some(all) = body.bounding_box() else {
        return Ok(None);
    };
    // the nets read below: each at most twice, and the floor's and the walls' own carried on
    let poles = |f: scx_brep::Face<'_>| match f.surface() {
        Surface::Nurbs(n) => n.points().nrows() * n.points().ncols(),
        _ => 1,
    };
    pay(2 * body.faces().map(poles).sum::<usize>(), cx)?;
    // the part without the walls: under the floor's net carried on past all of it
    let Some(net) = carried_on(body, floor.face, all.size().length(), tol) else {
        return Ok(None);
    };
    // a hole that touches two walls parts the floor between them, each part maybe on its own net
    let parts = on_one_net(body, &net, floor.under, tol);
    let on: Vec<(FaceId, Surface)> = parts.iter().map(|f| (*f, net.clone())).collect();
    let Some(part) = on_surfaces(body, &on, cx) else {
        return Ok(None);
    };
    let walls: Vec<(EdgeId, FaceId)> = core::iter::once(floor)
        .chain(
            floors
                .iter()
                .filter(|x| x.face != floor.face && parts.contains(&x.face)),
        )
        .flat_map(|x| x.walls.iter().copied())
        .collect();
    let Some(low) = side_of(&part, &net, floor.under, cx)? else {
        return Ok(None);
    };
    let picked: BTreeSet<VertexId> = (each.iter().filter_map(|p| body.edge(p.edge)))
        .flat_map(scx_brep::Edge::ends)
        .collect();
    let low = low.one_face_across(&picked, cx);
    let mut found = Vec::with_capacity(each.len());
    for p in each {
        let Some((m, along)) = edge_middle_along(body, p.edge) else {
            return Ok(None);
        };
        match edges_through(&low.body, m, along, tol, None, cx)? {
            Some(e) if !e.is_empty() => found.push(e),
            _ => return Ok(None),
        }
    }
    let Some((moved, mut moved_opts)) =
        carried(body, &low.body, &low.changes, asks, opts, each, &found, tol)
    else {
        return Ok(None);
    };
    // where a wall's foot ends on the edges it only touches them, and cuts the blend off to nothing
    let feet = walls.iter().filter_map(|&(foot, _)| body.edge(foot));
    moved_opts.pinched = (feet.flat_map(scx_brep::Edge::ends))
        .filter(|v| picked.contains(v))
        .filter_map(|v| vertex_near(&low.body, body.vertex(v)?.point(), tol))
        .collect();
    // a net within the tolerance stands to one side of the blend all round: a chamfer of 4 on a rim of
    // radius 5 then takes up to 1.6e-4 too much, a tenth of the tolerance 2.5e-5
    if asks.iter().all(|a| matches!(a.section, Section::Chord)) {
        moved_opts.net_goal = NetGoal::Tenth;
    }
    let earlier = crate::plan::Earlier::default();
    let done = match crate::insert::blend_seams(&low.body, &moved, &moved_opts, earlier, cx) {
        Ok(done) => done,
        Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
        // (a defect too: the blend was refused at the wall before the floor was carried on)
        Err(_) => return Ok(None),
    };
    let mut work = low.work + done.done.report.work;
    let Some(less) = op(&low.body, &done.done.body, BooleanOp::Subtract, cx)? else {
        return Ok(None);
    };
    work += less.report.work;
    // the blend's faces on what it took, each for the part's own edge
    let mut made = Vec::new();
    let of: BTreeMap<EdgeId, &Pick> = (each.iter().zip(&found).rev())
        .flat_map(|(p, now)| now.iter().map(move |e| (*e, p)))
        .collect();
    pay(less.changes.faces.created.len() * done.made.len(), cx)?;
    for m in joined_on(&done.made, &less.changes, &less.body) {
        let Some(p) = of.get(&m.edge) else {
            return Ok(None);
        };
        made.push(MadeFace {
            edge: p.edge,
            ask: p.ask,
            ..m
        });
    }
    let mut out = Taken {
        body: less.body,
        made,
        cuts: Vec::new(),
        walls: Vec::new(),
        floor: parts,
        work,
    };
    let mut cut_by = BTreeSet::new();
    for (foot, wall) in walls {
        if cut_by.contains(&wall) {
            continue;
        }
        let (Some(held), Some(at)) = (out.body.bounding_box(), edge_box(body, foot)) else {
            return Ok(None);
        };
        if scx_num::certified::above(held.min_distance_squared(&at), tol * tol) {
            continue;
        }
        // (the foot is in the box, so the net carried on by its size passes all of it)
        let both = held.union(at);
        let reach = both.size().length();
        let (Some(net), Some(behind)) = (carried_on(body, wall, reach, tol), material(body, wall))
        else {
            return Ok(None);
        };
        let Some(front) = side_of(&out.body, &net, behind.other(), cx)? else {
            return Ok(None);
        };
        out.made = followed(&out.made, &front.changes, &front.body);
        let faces = &front.changes.faces;
        let mut cuts: Vec<FaceId> = out.cuts.iter().flat_map(|c| faces.kept(*c)).collect();
        cuts.extend(front.by.iter().copied());
        cuts.retain(|c| front.body.face(*c).is_some());
        out.cuts = cuts;
        cut_by.insert(wall);
        out.walls.push((wall, net));
        out.work += front.work;
        out.body = front.body;
    }
    Ok((!out.walls.is_empty()).then_some(out))
}

impl Taken {
    /// Whether `out`, the part less this by the edit `changes`, is the blend cut off by the walls
    /// and nothing else: every face that came of this is one of `made` or on a wall carried on, and
    /// every edge the cut made has one of `made` beside it or such a wall and none of `floor`.
    /// (A wall that leans away from the edge comes back under it, and ends below on the edge's
    /// other face.)
    ///
    /// No wall may end so on a face of `smooth`, one a blend runs out tangent on: the wall, the blend
    /// and that face then meet where the last two part by less than the blend's net is off over
    /// microns of width, the three edges there are not told apart, and the check finds two of them
    /// crossed at some places of the seam. A chamfer meets that face at an angle.
    fn holds(
        &self,
        (out, changes): (&Brep, &Changes),
        made: &[MadeFace],
        floor: &[FaceId],
        smooth: &BTreeSet<FaceId>,
    ) -> bool {
        let tool = Operand::from_raw(1);
        let cuts: BTreeSet<FaceId> = self.cuts.iter().copied().collect();
        let cut = |o: &Origin| matches!(o, Origin::Operand(k, Entity::Face(f)) if *k == tool && cuts.contains(f));
        let made: BTreeSet<FaceId> = made.iter().map(|m| m.face).collect();
        let is_made = |f: FaceId| made.contains(&f);
        let floor: BTreeSet<FaceId> = floor.iter().copied().collect();
        let mut walls: BTreeSet<FaceId> = BTreeSet::new();
        for (w, _) in &self.walls {
            walls.extend(changes.faces.kept(*w));
        }
        for (f, from) in &changes.faces.created {
            if from.iter().any(cut) {
                walls.insert(*f);
            }
            let ours = from.iter().any(|o| matches!(o, Origin::Face(_)));
            if !ours && !is_made(*f) && !walls.contains(f) {
                return false;
            }
        }
        changes.edges.created.iter().all(|(e, from)| {
            if from.iter().any(|o| matches!(o, Origin::Edge(_))) {
                return true;
            }
            let beside = faces_of(out, *e);
            beside.iter().any(|f| is_made(*f))
                || beside.iter().any(|f| walls.contains(f))
                    && !(beside.iter()).any(|f| floor.contains(f) || smooth.contains(f))
        })
    }
}

/// The side of `f`'s surface the material is on, where it is on one side alone.
fn material(body: &Brep, f: FaceId) -> Option<FaceSide> {
    let face = body.face(f)?;
    let solid = |s: FaceSide| face.shell(s).region().is_solid();
    match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (true, false) => Some(FaceSide::Front),
        (false, true) => Some(FaceSide::Back),
        _ => None,
    }
}

fn edge_box(body: &Brep, e: EdgeId) -> Option<Extent3d> {
    body.edge(e)?.bounding_box()
}

/// The net of `face` carried on at least `reach` past its own ends in each direction that does not
/// close, as the same surface to within `tol`: each direction by as many times its own size as
/// its shortest line of control points spans, end to end, of `reach`. `None` for another surface,
/// a net closed both ways, or one whose rounding past its ends is not proved within `tol`.
fn carried_on(body: &Brep, face: FaceId, reach: f64, tol: f64) -> Option<Surface> {
    let Surface::Nurbs(n) = body.face(face)?.surface() else {
        return None;
    };
    let to = grown_domain(n, reach, tol)?;
    // (no joint where its own net ended: a rail would meet a knot there)
    let grown = n.lengthened(to).ok()?;
    let within = grown.apart_repeating(n, n.domain())?;
    (within <= tol).then(|| Surface::Nurbs(Arc::new(grown)))
}

/// The faces of `body`, their material on the side `under`, that the net `on` runs through at their
/// own parameters, to within `tol`: a face on it needs no new pcurves.
fn on_one_net(body: &Brep, on: &Surface, under: FaceSide, tol: f64) -> Vec<FaceId> {
    let Surface::Nurbs(grown) = on else {
        return Vec::new();
    };
    let holds = |f: &scx_brep::Face<'_>| {
        let Surface::Nurbs(n) = f.surface() else {
            return false;
        };
        // perf: one point first, the bound over the whole net only where that is on it
        let (d, at) = (n.domain(), n.domain().min());
        d.is_contained_by(&grown.domain(), 0.0)
            && (f.surface().point(at) - on.point(at)).length() <= tol
            && grown.apart_repeating(n, d).is_some_and(|by| by <= tol)
            && material(body, f.id()) == Some(under)
    };
    body.faces().filter(holds).map(scx_brep::Face::id).collect()
}

/// The domain of [`carried_on`].
fn grown_domain(n: &NurbsSurface<3>, reach: f64, tol: f64) -> Option<Extent2d> {
    let net = n.points();
    let at = |i: usize, j: usize| net.get(i, j).map(|p| Point3::new(p[0], p[1], p[2]));
    let (rows, cols) = (net.nrows(), net.ncols());
    let (i1, j1) = (rows.checked_sub(1)?, cols.checked_sub(1)?);
    let shortest = |least: f64, line: Vec3| least.min(line.length());
    let along_u = (0..cols)
        .map(|j| Some(at(i1, j)? - at(0, j)?))
        .try_fold(f64::INFINITY, |least, line| Some(shortest(least, line?)))?;
    let along_v = (0..rows)
        .map(|i| Some(at(i, j1)? - at(i, 0)?))
        .try_fold(f64::INFINITY, |least, line| Some(shortest(least, line?)))?;
    let d = n.domain();
    let by = |size: f64, along: f64| {
        if along > tol {
            size * reach / along
        } else {
            0.0
        }
    };
    let grow = Vec2::new(
        by(d.x_interval().length(), along_u),
        by(d.y_interval().length(), along_v),
    );
    if grow.x == 0.0 && grow.y == 0.0 {
        return None;
    }
    d.expanded_vec(grow)
}

/// `body` with each face of `with` on its surface, the face's own net carried on: every point
/// keeps its parameters, so nothing but the surface's record changes. `None` where the body does
/// not finish.
fn on_surfaces(body: &Brep, with: &[(FaceId, Surface)], cx: &Cx<'_>) -> Option<Brep> {
    let mut d = body.edit();
    for (face, s) in with {
        d.face_mut(*face)?.surface = s.clone();
    }
    d.finish(cx.doc).ok().map(|(b, _)| b)
}

/// The part of a body on one side of a surface ([`side_of`]).
struct Part {
    body: Brep,
    changes: Changes,
    /// Its faces on the surface, cut by it.
    by: Vec<FaceId>,
    work: u64,
}

impl Part {
    /// This with each face the cut made one with those beside it on the same record: the floor and
    /// what the walls stood on, which the blend runs over. Two that are not made one stay two, and
    /// a vertex of `kept` stays: where a rim touches a wall's foot the wall touches what the blend
    /// takes, and is found there at the vertex the part has.
    fn one_face_across(self, kept: &BTreeSet<VertexId>, cx: &Cx<'_>) -> Self {
        let none = BTreeSet::new();
        let mut d = self.body.edit();
        let mut at = BTreeSet::new();
        let cut = self.by.iter().filter_map(|f| self.body.face(*f));
        for e in cut.flat_map(|f| f.uses().map(|u| u.edge().id())) {
            if d.merge_faces_across(e, &none, cx.doc).is_ok() {
                at.extend(self.body.edge(e).into_iter().flat_map(scx_brep::Edge::ends));
            }
        }
        if at.is_empty() {
            return self;
        }
        at.retain(|v| !kept.contains(v));
        d.join_edges_among(&at, cx.doc);
        let Ok((body, changes)) = d.finish(cx.doc) else {
            return self;
        };
        let by = self.by.iter().flat_map(|f| changes.faces.kept(*f));
        Self {
            by: by.collect(),
            changes: self.changes.then(changes, &body, |o| o),
            body,
            work: self.work,
        }
    }
}

/// What of `body` is on the `side` of `by`. `None` where `by` does not divide it, or the split or
/// the part is refused.
///
/// # Errors
///
/// A spent budget or a stop.
fn side_of(
    body: &Brep,
    by: &Surface,
    side: FaceSide,
    cx: &mut Cx<'_>,
) -> Result<Option<Part>, InsertError> {
    let sides = match split(body, &Tool::Surface(by), cx) {
        Ok(sides) => sides,
        Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
        Err(_) => return Ok(None),
    };
    let keep = match side {
        FaceSide::Front => &sides.front,
        FaceSide::Back => &sides.back,
    };
    if keep.is_empty() {
        return Ok(None);
    }
    let Ok((part, parted)) = sides.done.body.part(keep, cx.doc) else {
        return Ok(None);
    };
    let tool = |o: &Origin| matches!(o, Origin::Operand(k, Entity::Face(_)) if k.raw() == 1);
    let faces = &sides.done.changes.faces;
    let by = faces
        .created
        .iter()
        .filter(|(f, from)| from.iter().any(tool) && part.face(*f).is_some())
        .map(|(f, _)| *f)
        .collect();
    let changes = sides.done.changes.then(parted, &part, |o| o);
    Ok(Some(Part {
        body: part,
        changes,
        by,
        work: sides.done.report.work,
    }))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_boolean::boolean;
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, PlainCx, Scratch, Settings};
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    use super::*;
    use crate::{Chamfer, Size};

    /// A plate 40 x 30 x 10 with `posts` posts far from a hole of radius 5 that touches the wall on
    /// it (its foot in two edges, parted at the touch), every face a net, and the hole's rim.
    fn plate(posts: u32) -> (Brep, Vec<EdgeId>) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let mm = Length::from_mm;
        let at = |x, y, z| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
        let block = |x: f64, y: f64, z: f64, size: [f64; 3], cx: &mut Cx<'_>| {
            scx_make::block(&at(x, y, z), size.map(mm), cx)
                .unwrap()
                .body
        };
        let mut b = block(0.0, 0.0, -10.0, [40.0, 30.0, 10.0], cx);
        let wall = block(0.0, 20.0, 0.0, [40.0, 10.0, 10.0], cx);
        b = boolean(&b, &wall, BooleanOp::Union, cx).unwrap().body;
        for i in 0..posts {
            let post = block(1.0 + 2.0 * f64::from(i), 1.0, 0.0, [1.0, 1.0, 1.0], cx);
            b = boolean(&b, &post, BooleanOp::Union, cx).unwrap().body;
        }
        let hole = scx_make::cylinder(&at(20.0, 15.0, -5.0), mm(5.0), mm(5.0), cx).unwrap();
        b = boolean(&b, &hole.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let on_rim = |p: Point3| {
            p.z.abs() < 1e-7 && (Vec2::new(p.x - 20.0, p.y - 15.0).length() - 5.0).abs() < 1e-7
        };
        let rim = (b.edges())
            .filter(|e| match e.shape() {
                scx_brep::EdgeShape::Curve { curve, interval } => {
                    ([0.0, 0.3, 1.0].into_iter()).all(|t| on_rim(curve.point(interval.evaluate(t))))
                }
                scx_brep::EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect();
        (b, rim)
    }

    /// The feet beside a rim's blend, found with `budget` units a step, and what that charged.
    fn feet(
        body: &Brep,
        rim: &[EdgeId],
        budget: u64,
        stop: &Stop,
    ) -> (Result<Vec<usize>, InsertError>, u64) {
        let doc = Document::default();
        let (settings, mut scratch) = (Settings::new().with_budget(budget), Scratch::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        let ask = BlendAsk {
            edges: rim.to_vec(),
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(2.0))),
            section: Section::Chord,
        };
        let each = picks(&[ask]).unwrap();
        let found = floors(body, &each, cx);
        let found = found.map(|f| f.iter().map(|f| f.walls.len()).collect());
        (found, cx.scratch.charged())
    }

    /// Each edge of the floor is paid for before its box is read against the rim's: four edges a post
    /// more, a budget one short of the edges is spent there, and a stop is seen.
    #[test]
    fn the_feet_beside_a_rim_are_paid_for_before_they_are_read() {
        let stop = Stop::new();
        let [few, many] = [2, 10].map(|posts| {
            let (b, rim) = plate(posts);
            let (found, charged) = feet(&b, &rim, u64::MAX, &stop);
            assert_eq!(found.unwrap(), [2]);
            let edges = u64::from(4 * posts);
            let short = feet(&b, &rim, edges, &stop).0;
            assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
            charged
        });
        assert!(many >= few + 32, "{few} units, then {many}");
        let (b, rim) = plate(1);
        let set = Stop::new();
        set.set();
        let stopped = feet(&b, &rim, u64::MAX, &set).0;
        assert!(matches!(stopped, Err(InsertError::Stopped)), "{stopped:?}");
    }
}
