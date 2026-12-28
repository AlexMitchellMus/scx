// Written for solidcorex. Apache-2.0.
//! A round of a varying radius law whose rail runs past the far edge of a flat face it rolls on,
//! on a chain the crease trim does not take (row `PF10879`, the case lab's `variable_fillets`: a
//! plate's front top line and its two arcs, the law's middle radius wider than the top is deep).
//!
//! The ball of a law rolls on the planes of its two faces, carried on past their edges, and the
//! part's other faces cut the round. So the body is the one the round makes of the part with
//! the flat face carried on over the passed edge, cut again at the face past that edge. It is built
//! so, by the parent module's steps: a column stood on the face past the edge, filled with the
//! material behind the round's two faces (a concave round: behind either), the asks blended on the
//! filled part, and the column cut away again but for what the part had in it. Every edge passed
//! gets its column before the one blend. A constant round is cut the same way by the crease trim
//! ([`crate::crease`]), whose regions are of one size along each edge; it takes a law on a single
//! edge too, but not on the two or more links a law cuts its edge into at its breaks.
//!
//! **Decided from the geometry**, before anything is built ([`carried`]): on a chain of two links or
//! more (a law cut at its breaks among them) sized by a law that varies, a foot of the ball stands
//! past a flat face across a straight edge of the round's own flat face. Between two flat faces, or
//! a flat one and a cylinder square to it, a foot is at the law's setback from the edge, so no
//! trace is needed; beside another wall the rail is traced where it may come so far, and the
//! highest contact proved. The feet are read and not the plan's overflows: where the rail is off
//! its face at the joint of two links, the plan reads no crossing. Not taken: feet past the chain's
//! own end face up to that end, a plan with another chain's overflow, and a face passed that
//! another asked edge is on.
//!
//! **The column.** Along the passed edge it reaches from one side of the contacts past it to the
//! other. A side stands between the first contact short of the edge and the edge's own end,
//! halfway, or half the largest radius on where that is nearer. Where the contacts are past it up
//! to the chain's free end, the end face there is carried on with it and bounds the fill.
//!
//! **Flat faces written as nets** are read as the planes they are, and a pass on one, or past one,
//! by more than the resolution is refused: the column is of planes, and the law is placed on the
//! edges' own parameters, which putting the nets on their planes would change.
//!
//! **Refused by name**: feet past a face along an arc of the chain, a pass on a net,
//! and a step that gives nothing ([`RollWhy::Partway`]). The refusal of a law too
//! steep for a ball to roll is the blend's own.
//!
//! **Sampled: how wide.** The stations choose the column's extent, no part of the answer: where the
//! blend comes on one of the column's own faces, or beside it, no body is given.

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report, settle};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::Budget;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Law;
use scx_surface::{Plane, Surface};

use super::past_face::contacts_along;
use super::{
    Columns, FIND, Meter, OUTSIDE, PastOpening, Quadric, Step, Support, columns, edge_middle,
    faces_at, faces_of, join_run_on, on_columns, splits_merged, support, then, untouched,
};
use crate::carry_on::{own, stops};
use crate::insert::{Blended, InsertError};
use crate::plan::{Earlier, Overflow, Plan};
use crate::trace::At;
use crate::{Bend, BlendAsk, BlendOptions, EdgeLaw, RollWhy, Size, TraceError, law_at_wedge};

/// The intervals an edge is read over for the column's extent.
const STATIONS: u32 = 64;

/// The sine between a cylinder's axis and a plane's normal under which its wall stands square on
/// the plane, for how far out feet are looked for.
const OFF_SQUARE: f64 = 1e-9;

/// The rounding of a foot at its setback from the edge, as a share of its coordinates.
const ROUNDING: f64 = 64.0 * f64::EPSILON;

/// How far the column reaches past the contacts read, in largest radii of the law.
const PAST: f64 = 0.5;

/// One contact of a chain's rail on a flat face.
#[derive(Clone, Copy)]
struct Foot {
    at: Point3,
    /// The other face of its link.
    other: FaceId,
    /// Its link, its place on the link and how far to the stations beside it.
    link: EdgeId,
    t: f64,
    step: f64,
    /// Whether its link is a straight edge.
    straight: bool,
    /// The free end of the chain it is at.
    end: Option<VertexId>,
}

/// An edge a rail passes, and where.
struct Pass {
    /// The face the round rolls on and the one past the edge.
    on: FaceId,
    past: FaceId,
    /// The frame on the face past the edge: z out of the part, x along the edge.
    frame: Frame,
    /// The column's extent along x.
    along: [f64; 2],
    /// The end faces it is bounded by.
    ends: Vec<FaceId>,
    /// The other faces of the round where it passes the edge.
    others: Vec<FaceId>,
    /// The contacts past the edge.
    feet: Vec<Point3>,
    /// The highest of them over the face past the edge, and its height.
    top: (Point3, f64),
    /// Its link and its place there.
    at: (EdgeId, f64),
}

/// The flat faces written as nets, each with its plane.
struct Flats {
    nets: Vec<(FaceId, Surface)>,
}

impl Flats {
    /// Those among the faces of `edges` and the faces across an edge of those. They are read as
    /// planes and stay nets.
    // perf: PF10879: one recognition per NURBS face about a chain a law rounds
    fn about(
        body: &Brep,
        edges: &[EdgeId],
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Self, InsertError> {
        let tol = cx.doc.resolution().approx().mm();
        let mut faces: Vec<FaceId> = edges
            .iter()
            .flat_map(|&e| faces_of(body, e))
            .filter_map(|f| body.face(f))
            .flat_map(|f| f.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
            .flat_map(|e| faces_of(body, e))
            .filter(|&f| {
                matches!(
                    body.face(f).map(scx_brep::Face::surface),
                    Some(Surface::Nurbs(_))
                )
            })
            .collect();
        faces.sort_unstable();
        faces.dedup();
        let mut nets = Vec::new();
        for f in faces {
            let plane = crate::flat::whole_plane(body, f, tol, budget, cx.stop)?;
            nets.extend(plane.map(|(p, _)| (f, Surface::Plane(p))));
        }
        Ok(Self { nets })
    }

    /// The plane `f` is on: its own, or its net's.
    fn plane(&self, body: &Brep, f: FaceId) -> Option<Plane> {
        let own = body.face(f)?.surface();
        let net = self.nets.iter().find(|(g, _)| *g == f).map(|(_, s)| s);
        match net.unwrap_or(own) {
            Surface::Plane(p) => Some(*p),
            _ => None,
        }
    }

    /// Whether `f` is such a net.
    fn is_net(&self, f: FaceId) -> bool {
        self.nets.iter().any(|(g, _)| *g == f)
    }
}

/// `asks` blended past the flat faces the law's rails pass (module docs).
/// `None` where the route does not apply.
///
/// # Errors
///
/// [`InsertError::Unrolled`] naming the face passed where a step gives nothing; the
/// budget's, a stop's and a defect of the blend on the filled part.
pub(crate) fn carried(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    (opts, earlier): (&BlendOptions, Earlier<'_>),
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Step<Blended> {
    // the ends another pass's chamfer meets are of this body's vertices
    if !earlier.ends.is_empty() {
        return Ok(None);
    }
    let mut found: Vec<(Pass, f64, Bend)> = Vec::new();
    let mut passing: Vec<usize> = Vec::new();
    let mut first = None;
    for (c, chain) in plan.chains().iter().enumerate() {
        let Some(ask) = asks.get(chain.ask()) else {
            continue;
        };
        let edges: Vec<EdgeId> = chain
            .chain()
            .links()
            .iter()
            .flat_map(|l| l.pieces().iter())
            .collect();
        let Size::Law(law) = &ask.size else {
            continue;
        };
        if law.constant().is_some() || edges.len() < 2 {
            continue;
        }
        let reach = law.largest();
        let flats = Flats::about(body, &edges, cx, budget)?;
        let Some(passes) = passes(body, &edges, ask, law, &flats, cx, budget)? else {
            return Ok(None);
        };
        let (Some(p), Some(&edge)) = (passes.first(), edges.first()) else {
            continue;
        };
        let off = Overflow::Off {
            chain: c,
            edge,
            face: p.on,
        };
        let on_net = |p: &Pass| {
            let of = [p.on, p.past].into_iter().chain(p.ends.iter().copied());
            of.chain(p.others.iter().copied()).any(|f| flats.is_net(f))
        };
        if passes.iter().any(on_net) {
            // the column is of planes: a pass no thicker than the resolution is the plan's
            let least = cx.doc.resolution().approx().mm();
            if passes.iter().all(|p| p.top.1 <= least) {
                return Ok(None);
            }
            return Err(InsertError::Unrolled {
                overflow: Box::new(off),
                why: RollWhy::Partway,
            });
        }
        first.get_or_insert(off);
        passing.push(c);
        found.extend(passes.into_iter().map(|p| (p, reach, chain.bend())));
    }
    let Some(first) = first else {
        return Ok(None);
    };
    // an overflow of a chain that passes no edge so is another route's
    let ours = |o: &Overflow| {
        matches!(o, Overflow::Leaves { chain, .. }
            | Overflow::Off { chain, .. }
            | Overflow::Unsettled { chain, .. } if passing.contains(chain))
    };
    if !plan.overflows().iter().all(ours) {
        return Ok(None);
    }
    let refused = || InsertError::Unrolled {
        overflow: Box::new(first),
        why: RollWhy::Partway,
    };
    // a face passed that another pick rounds is no plain wall to cut the round at
    let asked = |f: FaceId| {
        asks.iter()
            .flat_map(|a| &a.edges)
            .any(|&e| faces_of(body, e).contains(&f))
    };
    if found.iter().any(|(p, ..)| asked(p.past)) {
        return Ok(None);
    }
    if found
        .iter()
        .any(|(p, ..)| p.along.iter().any(|x| x.is_nan()))
    {
        return Err(refused());
    }
    let mut plans = Vec::with_capacity(found.len());
    for (p, reach, bend) in &found {
        let Some(planned) = column_of(body, p, *reach, *bend, cx) else {
            return Err(refused());
        };
        plans.push(planned);
    }
    let mark = cx.scratch.owed_mark();
    let mut meter = Meter::new(cx, budget.used(), false, None)?;
    let done = on_columns_built(body, asks, &plans, (opts, earlier), &mut meter, cx);
    budget.record(meter.used().saturating_sub(budget.used()));
    let mut done = done?.ok_or_else(refused)?;
    if crate::crease::solids(&done.done.body) != crate::crease::solids(body) {
        let edge = asks.first().and_then(|a| a.edges.first().copied());
        return Err(edge.map_or_else(refused, |edge| InsertError::Unrolled {
            overflow: Box::new(first),
            why: RollWhy::Loose { edge },
        }));
    }
    let work = meter.used();
    let warnings = settle(&mut done.done.body, cx.scratch, mark);
    let Blended {
        done,
        made,
        corners,
        ends: _,
    } = done;
    let report = Report::new(warnings, Vec::new(), Vec::new(), work);
    Ok(Some(Blended::new(
        Done::new(done.body, done.changes, report),
        made,
        corners,
    )))
}

/// The edges the rails of the round along `chain` pass, on each of its flat faces. `None` where a
/// contact past an edge is not over it. A pass along an arc has an extent that is no number.
fn passes(
    body: &Brep,
    chain: &[EdgeId],
    ask: &BlendAsk,
    law: &EdgeLaw,
    flats: &Flats,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Step<Vec<Pass>> {
    let least = cx.doc.resolution().approx().mm();
    let Some(mut links) = links_of(body, chain, law, flats, cx, budget)? else {
        return Ok(None);
    };
    let near = edges_about(body, chain, &links, flats, least);
    let rims = crate::closed::Rims::new(body);
    // the rail beside a wall not square to its flat face is traced where it may pass an edge;
    // a part with flat nets has none traced: a pass there is refused
    // perf: PF10879: with 65 sections, unproved, and only there
    for link in links.iter_mut().filter(|l| !l.square) {
        if !flats.nets.is_empty() {
            link.stations.clear();
        } else if near.iter().any(|n| n.may_pass(link)) {
            let at: Vec<f64> = link.stations.iter().map(|s| s.t).collect();
            // none where the trace refuses: the plan answers that link
            let traced = sections(body, link.edge, chain, ask, &at, &rims, cx, budget)?;
            link.stations = traced.unwrap_or_default();
        }
    }
    let free = |v: VertexId| {
        let on = |e: &&EdgeId| body.edge(**e).is_some_and(|e| e.ends().contains(&v));
        chain.iter().filter(on).count() == 1
    };
    let mut out = Vec::new();
    for Near {
        on,
        past,
        ends: [p, q],
        n,
    } in near
    {
        let mut feet: Vec<Foot> = Vec::new();
        for link in &links {
            for s in &link.stations {
                let end = link.ends.iter().find(|(t, _)| *t == s.t).map(|(_, v)| *v);
                let foot = s.foot_on(on).map(|(at, other)| Foot {
                    at,
                    other,
                    link: link.edge,
                    t: s.t,
                    step: link.step,
                    straight: link.straight,
                    end: end.filter(|&v| free(v)),
                });
                feet.extend(foot);
            }
        }
        let Some(frame) = Frame::new(p, n, q - p) else {
            return Ok(None);
        };
        let height = |at: Point3| (at - p).dot(n);
        let mut solve = |e: EdgeId, at: &[f64]| match links.iter().find(|l| l.edge == e) {
            Some(l) if l.square => l.read(body, at, cx, budget).map(Some),
            _ => sections(body, e, chain, ask, at, &rims, cx, budget),
        };
        let Some(more) = peaks(body, on, &feet, height, &mut solve)? else {
            return Ok(None);
        };
        feet.extend(more);
        let Some(pass) = pass_over(
            body,
            (on, past),
            &frame,
            (p, q),
            &feet,
            law.largest(),
            (least, flats),
        ) else {
            continue;
        };
        // the one that decides: past the plane by more than the rounding of its setback, or than
        // its proof's bound where it is traced
        let (e, t) = pass.at;
        let shown = if links.iter().any(|l| l.edge == e && l.square) {
            pass.top.1 > ROUNDING * (p.distance(Point3::ORIGIN) + (q - p).length() + law.largest())
        } else {
            let proved = contacts_along(body, e, chain, ask, &[t], &rims, cx, budget);
            read(proved)?.is_some_and(|c| {
                c.iter().any(|c| {
                    let on = c.faces.iter().zip(c.feet).find(|(f, _)| **f == on);
                    on.is_some_and(|(_, at)| height(at) > c.bound)
                })
            })
        };
        if shown {
            out.push(pass);
        }
    }
    Ok(Some(out))
}

/// A link of the chain with the feet of its balls.
struct Link {
    edge: EdgeId,
    /// The law on it.
    law: Law,
    /// Its ends' parameters and vertices, and how far apart its stations are.
    ends: [(f64, VertexId); 2],
    step: f64,
    /// Whether it is a straight edge.
    straight: bool,
    /// Whether its two faces are flat, or one and a cylinder square to it: then a ball's foot on
    /// a flat one is at the setback from the edge, square to it, and no trace is needed.
    square: bool,
    stations: Vec<Section>,
}

impl Link {
    /// The balls' feet at the setbacks of the law at the parameters `at`; a station that does not
    /// read, or whose ball is wider than the cylinder it rolls inside, is left out.
    fn read(
        &self,
        body: &Brep,
        at: &[f64],
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Vec<Section>, InsertError> {
        let mut out = Vec::with_capacity(at.len());
        for &t in at {
            let Some(r) = read(crate::chain::read(body, self.edge, t, budget, cx.stop))? else {
                continue;
            };
            let wedge = fmath::acos(r.into[0].dot(r.into[1]).clamp(-1.0, 1.0));
            let Ok(size) = law_at_wedge(&self.law, self.edge, t, wedge) else {
                continue;
            };
            let [a, b] = size.setbacks;
            let rolls = |(f, into, back): (FaceId, Vec3, f64)| {
                match body.face(f).map(scx_brep::Face::surface) {
                    // the direction into the flat face beside it runs to the axis or from it
                    Some(Surface::Cylinder(c)) => {
                        let to_axis = c.frame().origin() - r.p;
                        let inside = to_axis.dot(into) > 0.0;
                        !inside || back < c.radius().mm()
                    }
                    _ => true,
                }
            };
            if rolls((r.faces[0], r.into[1], b)) && rolls((r.faces[1], r.into[0], a)) {
                out.push(Section {
                    t,
                    edge: r.p,
                    faces: r.faces,
                    feet: [r.p + r.into[0] * a, r.p + r.into[1] * b],
                });
            }
        }
        Ok(out)
    }
}

/// The links of `chain` with a flat face, each read at its stations. `None` where one or the law
/// on it does not read.
fn links_of(
    body: &Brep,
    chain: &[EdgeId],
    law: &EdgeLaw,
    flats: &Flats,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Step<Vec<Link>> {
    let least = cx.doc.resolution().approx().mm();
    let mut out = Vec::with_capacity(chain.len());
    for &e in chain {
        let Some(edge) = body.edge(e) else {
            return Ok(None);
        };
        let Some((curve, [t0, t1])) = read(crate::chain::curve_of(body, e))? else {
            return Ok(None);
        };
        let of = faces_of(body, e);
        let planes: Vec<Plane> = of.iter().filter_map(|&f| flats.plane(body, f)).collect();
        let [plane, ..] = planes[..] else { continue };
        let wall = |f: &FaceId| match body.face(*f).map(scx_brep::Face::surface) {
            Some(Surface::Cylinder(c)) => {
                let (z, n): (Vec3, Vec3) = (c.frame().z().into(), plane.frame().z().into());
                z.cross(n).length() <= OFF_SQUARE
            }
            _ => false,
        };
        let square = planes.len() == 2 || of.iter().any(wall);
        let Ok(law) = law.on(e, curve, [t0, t1], edge.ends()) else {
            return Ok(None);
        };
        let within = Extent1d::new(t0.min(t1), t0.max(t1));
        let straight = within.is_some_and(|x| crate::flat::line_of(curve, x, least).is_some());
        let step = (t1 - t0) / f64::from(STATIONS);
        let mut at: Vec<f64> = (0..STATIONS).map(|i| t0 + step * f64::from(i)).collect();
        at.push(t1);
        let [from, to] = edge.ends();
        let mut link = Link {
            edge: e,
            law,
            ends: [(t0, from), (t1, to)],
            step,
            straight,
            square,
            stations: Vec::new(),
        };
        link.stations = link.read(body, &at, cx, budget)?;
        out.push(link);
    }
    Ok(Some(out))
}

/// A straight edge of a flat face the round rolls on, the part falling away over it.
struct Near {
    /// The face the round rolls on and the one past the edge.
    on: FaceId,
    past: FaceId,
    /// The edge's ends, and the normal of the face past it.
    ends: [Point3; 2],
    n: Vec3,
}

impl Near {
    /// Whether a foot of `link` may be over the edge: on its flat face, at twice the setback its
    /// two faces give where they meet, which their bend past there does not reach.
    fn may_pass(&self, link: &Link) -> bool {
        let height = |p: Point3| (p - self.ends[0]).dot(self.n);
        link.stations.iter().any(|s| {
            let on = s.foot_on(self.on);
            on.is_some_and(|(at, _)| {
                let edge = s.edge;
                height(edge + (at - edge) * 2.0) > 0.0
            })
        })
    }
}

/// The straight edges of the flat faces of `links` to a flat face no edge of `chain` is on, where
/// the part falls away.
fn edges_about(
    body: &Brep,
    chain: &[EdgeId],
    links: &[Link],
    flats: &Flats,
    least: f64,
) -> Vec<Near> {
    let supports: Vec<FaceId> = chain.iter().flat_map(|&e| faces_of(body, e)).collect();
    let mut faces: Vec<FaceId> = links
        .iter()
        .flat_map(|l| faces_of(body, l.edge))
        .filter(|&f| flats.plane(body, f).is_some())
        .collect();
    faces.sort_unstable();
    faces.dedup();
    let mut out = Vec::new();
    for on in faces {
        for edge in body.edges() {
            let of = faces_of(body, edge.id());
            let [a, b] = of[..] else { continue };
            let past = match (a == on, b == on) {
                (true, false) => b,
                (false, true) => a,
                _ => continue,
            };
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            if supports.contains(&past) || crate::flat::line_of(curve, *interval, least).is_none() {
                continue;
            }
            let Some(plane) = flats.plane(body, past) else {
                continue;
            };
            let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
            let Some(n) = crate::cliff::outward_on(body, past, &Surface::Plane(plane), ends[0])
            else {
                continue;
            };
            if falls_away(body, on, n, edge.id()) {
                out.push(Near { on, past, ends, n });
            }
        }
    }
    out
}

/// The contacts about the highest of `feet` on each straight link by `height`, sought on between
/// its neighbours by golden sections where it lies within a step of the edge or past it: a law that
/// peaks at a joint of two links, or between two stations, passes the edge between them. The
/// height rises by less than the way along the link, since no ball of the law holds the next.
fn peaks(
    body: &Brep,
    on: FaceId,
    feet: &[Foot],
    height: impl Fn(Point3) -> f64,
    read: &mut impl FnMut(EdgeId, &[f64]) -> Step<Vec<Section>>,
) -> Step<Vec<Foot>> {
    const GOLDEN: f64 = 0.618_033_988_749_894_9;
    let mut links: Vec<Foot> = Vec::new();
    for f in feet.iter().filter(|f| f.straight) {
        match links.iter_mut().find(|l| l.link == f.link) {
            Some(l) if height(l.at) >= height(f.at) => {}
            Some(l) => *l = *f,
            None => links.push(*f),
        }
    }
    let mut out = Vec::new();
    for top in links {
        let Some(EdgeShape::Curve { curve, interval }) =
            body.edge(top.link).map(scx_brep::Edge::shape)
        else {
            return Ok(None);
        };
        let way = (curve.point(top.t + top.step) - curve.point(top.t)).length();
        let h = height(top.at);
        if h < -way {
            continue;
        }
        let mut a = (top.t - top.step).max(interval.min());
        let mut b = (top.t + top.step).min(interval.max());
        // 40 sections shrink two steps to 1e-8 of them
        for _ in 0..40 {
            let (x, y) = (b - (b - a) * GOLDEN, a + (b - a) * GOLDEN);
            let Some(got) = read(top.link, &[x, y])? else {
                return Ok(None);
            };
            let foot = |c: &Section| {
                let (at, other) = c.foot_on(on)?;
                Some(Foot {
                    at,
                    t: c.t,
                    other,
                    end: None,
                    ..top
                })
            };
            let [Some(p), Some(q)] = [got.first(), got.get(1)].map(|c| c.and_then(foot)) else {
                break;
            };
            if height(p.at) > height(q.at) {
                b = y;
            } else {
                a = x;
            }
            out.extend([p, q]);
        }
    }
    Ok(Some(out))
}

/// The ball's section at a parameter of a link, without its proof: the point of the edge, the
/// faces and the feet on them.
struct Section {
    t: f64,
    edge: Point3,
    faces: [FaceId; 2],
    feet: [Point3; 2],
}

impl Section {
    /// The foot on the face `f`, and the other face.
    fn foot_on(&self, f: FaceId) -> Option<(Point3, FaceId)> {
        let ([g, h], [p, q]) = (self.faces, self.feet);
        match (g == f, h == f) {
            (true, _) => Some((p, h)),
            (_, true) => Some((q, g)),
            _ => None,
        }
    }
}

/// The [`Section`]s at the parameters `at` of the link `e` of `chain`; a station with none is left
/// out. `None` where the trace refuses them.
// perf: PF10879: with its proof every station of a net costs tens of milliseconds
#[allow(clippy::too_many_arguments)] // the trace's reads
fn sections(
    body: &Brep,
    e: EdgeId,
    chain: &[EdgeId],
    ask: &BlendAsk,
    at: &[f64],
    rims: &crate::closed::Rims<'_>,
    cx: &Cx<'_>,
    budget: &mut Budget,
) -> Step<Vec<Section>> {
    let Some((curve, _)) = read(crate::chain::curve_of(body, e))? else {
        return Ok(None);
    };
    let mut out = Vec::with_capacity(at.len());
    let mut asked = at.iter();
    let stations: Vec<Option<f64>> = at.iter().map(|&t| Some(t)).collect();
    let got = crate::trace::sections_along(
        body,
        chain,
        e,
        &ask.size,
        ask.section,
        cx.doc.resolution().approx(),
        &stations,
        budget,
        cx.stop,
        rims,
        |s| {
            if let (Some(&t), At::Contact(c)) = (asked.next(), s) {
                out.push(Section {
                    t,
                    edge: curve.point(t),
                    faces: c.faces,
                    feet: c.near.feet,
                });
            }
            true
        },
    );
    Ok(read(got)?.map(|_| out))
}

/// What a read of the trace gives; `None` where it refuses, which leaves the plan as it was.
fn read<T>(got: Result<T, TraceError>) -> Step<T> {
    match got {
        Ok(got) => Ok(Some(got)),
        Err(TraceError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(TraceError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(None),
    }
}

/// Whether the flat face `f` lies behind the plane through its edge `e` with the normal `n` out of
/// the part: the part turns down over the edge, not up a wall.
fn falls_away(body: &Brep, f: FaceId, n: Vec3, e: EdgeId) -> bool {
    let (Some(mid), Some(face)) = (edge_middle(body, e), body.face(f)) else {
        return false;
    };
    let within = face
        .loops()
        .flat_map(scx_brep::Loop::uses)
        .filter_map(|u| edge_middle(body, u.edge().id()))
        .map(|p| (p - mid).dot(n));
    let (lo, hi) = within.fold((0.0_f64, 0.0_f64), |(lo, hi), h| (lo.min(h), hi.max(h)));
    -lo > hi
}

/// Where the contacts `feet` on the face `on` pass its edge from `p` to `q` onto the plane of
/// `past`, in whose `frame` x runs along the edge; `None` where none is past it.
fn pass_over(
    body: &Brep,
    (on, past): (FaceId, FaceId),
    frame: &Frame,
    (p, q): (Point3, Point3),
    feet: &[Foot],
    reach: f64,
    (least, flats): (f64, &Flats),
) -> Option<Pass> {
    let (x, z): (Vec3, Vec3) = (frame.x().into(), frame.z().into());
    let length = (q - p).dot(x);
    let height = |f: &Foot| (f.at - p).dot(z);
    let along = |f: &Foot| (f.at - p).dot(x);
    // over the edge itself: past its plane beside it, the contact is not across this edge. One at
    // the chain's free end may stand level with the edge's own end, where another does stand over
    // it
    // (an end of the chain lies in its end face's plane, to rounding)
    let is_past = |f: &&Foot| height(f) > if f.end.is_some() { least } else { 0.0 };
    let inside = |f: &&Foot| along(f) > least && along(f) < length - least;
    let beside = |f: &&Foot| along(f) >= -least && along(f) <= length + least;
    if !feet.iter().any(|f| is_past(&f) && inside(&f)) {
        return None;
    }
    let over: Vec<&Foot> = feet
        .iter()
        .filter(|f| is_past(f) && (inside(f) || (f.end.is_some() && beside(f))))
        .collect();
    let highest = over.iter().max_by(|a, b| height(a).total_cmp(&height(b)))?;
    // past the chain's own end face up to that end: the end's cut, not a pass
    let ends_on = |f: &&Foot| f.end.is_some_and(|v| faces_at(body, v).contains(&past));
    if over.iter().any(ends_on) {
        return None;
    }
    let lo = over.iter().map(|f| along(f)).fold(f64::INFINITY, f64::min);
    let hi = over
        .iter()
        .map(|f| along(f))
        .fold(f64::NEG_INFINITY, f64::max);
    let mut ends = Vec::new();
    let mut side = |outer: f64, sign: f64| -> f64 {
        // the first contact short of the edge past the outermost one over it
        let next = feet
            .iter()
            .filter(|f| !is_past(f))
            .map(along)
            .filter(|x| (x - outer) * sign >= 0.0)
            .min_by(|a, b| (a * sign).total_cmp(&(b * sign)));
        let corner = if sign > 0.0 { length } else { 0.0 };
        let free = over
            .iter()
            .filter(|f| (along(f) - outer).abs() <= least)
            .find_map(|f| f.end);
        if let Some(v) = free {
            // past the edge up to the chain's end: its end face is carried on
            let end = faces_at(body, v).into_iter().find(|&f| {
                f != on && flats.plane(body, f).is_some() && faces_of_corner(body, (on, past), f)
            });
            if let Some(end) = end {
                ends.push(end);
                return corner + sign * reach * PAST;
            }
            return f64::NAN;
        }
        match next {
            Some(x) if (corner - x) * sign > least => {
                x + sign * (reach * PAST).min(0.5 * (corner - x) * sign)
            }
            _ => f64::NAN,
        }
    };
    let mut extent = [side(lo, -1.0), side(hi, 1.0)];
    if over.iter().any(|f| !f.straight) {
        extent = [f64::NAN; 2];
    }
    let mut others: Vec<FaceId> = Vec::new();
    for f in &over {
        if !others.contains(&f.other) {
            others.push(f.other);
        }
    }
    Some(Pass {
        on,
        past,
        frame: *frame,
        along: extent,
        ends,
        others,
        feet: over.iter().map(|f| f.at).collect(),
        top: (highest.at, height(highest)),
        at: (highest.link, highest.t),
    })
}

/// Whether some vertex of the part is a corner of `a`, `b` and `c`.
fn faces_of_corner(body: &Brep, (a, b): (FaceId, FaceId), c: FaceId) -> bool {
    body.vertices().any(|v| {
        let of = faces_at(body, v.id());
        [a, b, c].iter().all(|f| of.contains(f))
    })
}

/// The column of the pass `p`: along the edge its own extent; out of the face past it, half the
/// largest radius over the highest contact; across, the whole of the ball's reach.
fn column_of(body: &Brep, p: &Pass, reach: f64, bend: Bend, cx: &Cx<'_>) -> Option<PastOpening> {
    let ext = body.bounding_box()?;
    let near = ext.min().distance(ext.max()) * FIND;
    let past = reach * PAST;
    let (o, y, z): (Point3, Vec3, Vec3) =
        (p.frame.origin(), p.frame.y().into(), p.frame.z().into());
    let x: Vec3 = p.frame.x().into();
    let out = crate::cliff::outward_at(body, p.on, p.top.0)?;
    // the round lies on the material's side of its face, a concave one on the other
    let away = match bend {
        Bend::Convex => [-(reach + past), past],
        Bend::Concave => [-past, reach + past],
    };
    let mut across = [0.0_f64; 2];
    for f in &p.feet {
        for h in away {
            let v = (*f + out * h - o).dot(y);
            across = [across[0].min(v), across[1].max(v)];
        }
    }
    let top = p.top.1 + past;
    let [x0, x1] = p.along;
    let [y0, y1] = across;
    let at = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]].map(|[x, y]| Point2::new(x, y));
    let sides: Vec<Segment> = at
        .iter()
        .zip(at.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(*a, *b))
        .collect();
    let profile = Region::new(sides, Vec::new(), cx.doc.resolution()).ok()?;
    let corners: Vec<Point3> = at
        .iter()
        .flat_map(|q| [0.0, top].map(|h| o + x * q.x + y * q.y + z * h))
        .collect();
    let wide = corners.first()?.distance(*corners.last()?) + x1 - x0 + top + reach;
    let behind = |f: FaceId| {
        let Some(Quadric::Plane { origin, .. }) = Quadric::of(body, f) else {
            return None;
        };
        support(body, f, origin, &corners, wide)
    };
    let held = behind(p.on)?;
    let mut lids: Vec<Support> = p.ends.iter().map(|&f| behind(f)).collect::<Option<_>>()?;
    // a convex round's part lies behind its other face too
    if bend == Bend::Convex {
        for &f in &p.others {
            lids.push(behind(f)?);
        }
    }
    Some(PastOpening {
        frame: p.frame,
        profile,
        levels: [0.0, top],
        stands: None,
        supports: [held.clone(), held],
        lids,
        // over the highest contact, clear of the face past the edge however low that stands
        beyond: p.top.0 + z * (0.5 * past),
        tolerance: near,
        walls: vec![p.past],
        // one support, and what bounds it among the lids
        both: true,
        caps: Vec::new(),
        rest: Vec::new(),
        gives: Vec::new(),
    })
}

/// The asks blended on the part filled within the `plans`' columns, the columns cut away again but
/// for what the part had there; `None` where a step gives nothing.
fn on_columns_built(
    body: &Brep,
    asks: &[BlendAsk],
    plans: &[PastOpening],
    (opts, earlier): (&BlendOptions, Earlier<'_>),
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<Blended> {
    let Columns::Made(cols) = columns(body, plans, true, m, cx)? else {
        return Ok(None);
    };
    let mut filled = body.clone();
    let mut before: Option<Changes> = None;
    let mut solids = Vec::with_capacity(cols.len());
    let mut tools = Vec::with_capacity(cols.len());
    for c in cols {
        for fill in &c.fills {
            let Some(joined) = m.op(&filled, fill, BooleanOp::Union, cx)? else {
                return Ok(None);
            };
            before = Some(then(before, joined.changes, &joined.body));
            filled = joined.body;
        }
        solids.push(c.col);
        tools.push(c.tool);
    }
    let picked = |b: &Brep, v: VertexId| {
        let on = |e: &EdgeId| b.edge(*e).is_some_and(|e| e.ends().contains(&v));
        asks.iter().flat_map(|a| &a.edges).any(on)
    };
    let Some((filled, merges)) = made_whole(filled, &solids, &picked, m, cx)? else {
        return Ok(None);
    };
    let before = then(before, merges, &filled);
    // the law is placed on the asked edges by their own parameters: they are as they were
    let same = |e: EdgeId| {
        let interval = |b: &Brep| match b.edge(e).map(scx_brep::Edge::shape) {
            Some(EdgeShape::Curve { interval, .. }) => Some([interval.min(), interval.max()]),
            _ => None,
        };
        interval(body).is_some() && interval(body) == interval(&filled)
    };
    if !asks.iter().flat_map(|a| &a.edges).all(|&e| same(e)) {
        return Ok(None);
    }
    let sides = on_columns(body, &filled, &before);
    let faces: Vec<FaceId> = (earlier.faces.iter())
        .flat_map(|&f| before.faces.kept(f))
        .collect();
    let earlier = Earlier::of(opts, &faces, &[]);
    let blended = m.run(
        cx,
        |cx| crate::insert::blend_after(&filled, asks, opts, earlier, cx),
        |r| r.as_ref().map_or(0, |b| b.done.report.work),
    )?;
    let Blended {
        done,
        mut made,
        mut corners,
        ends: _,
    } = match blended {
        Ok(done) => done,
        // a stop, the budget's end or a defect is the answer
        Err(e) if stops(e.kind()) || e.kind() == scx_num::error::ErrorKind::Defect => {
            return Err(e);
        }
        // the law is too steep for a ball to roll, on this part as on the other: the edges are
        // the same
        Err(e @ InsertError::Geom { .. }) => return Err(e),
        Err(_) => return Ok(None),
    };
    if !untouched(&sides, &filled, &done.body, &done.changes) {
        return Ok(None);
    }
    let mut changes = before.then(done.changes, &done.body, |o| o);
    let mut out = done.body;
    for tool in &tools {
        let Some(cut) = m.op(&out, tool, BooleanOp::Subtract, cx)? else {
            return Ok(None);
        };
        crate::keep_features::carry_made(&mut made, &mut corners, &cut.changes, &cut.body);
        changes = changes.then(cut.changes, &cut.body, |o| o);
        out = cut.body;
    }
    let Some((whole, merges)) = made_whole(out, &solids, &|_, _| false, m, cx)? else {
        return Ok(None);
    };
    crate::keep_features::carry_made(&mut made, &mut corners, &merges, &whole);
    let changes = changes.then(merges, &whole, |o| o);
    if made.is_empty() {
        return Ok(None);
    }
    let changes = own(changes, &made);
    let report = Report::new(Vec::new(), Vec::new(), Vec::new(), m.used());
    Ok(Some(Blended::new(
        Done::new(whole, changes, report),
        made,
        corners,
    )))
}

/// `body` with the faces and curves the `columns` parted made one again, but at the vertices
/// `keep` names.
fn made_whole(
    body: Brep,
    columns: &[Brep],
    keep: &dyn Fn(&Brep, VertexId) -> bool,
    m: &mut Meter,
    cx: &mut Cx<'_>,
) -> Step<(Brep, Changes)> {
    let Some((merged, merges)) = splits_merged(body, columns, m, cx)? else {
        return Ok(None);
    };
    let at: Vec<(VertexId, Point3)> = merged
        .vertices()
        .map(|v| (v.id(), v.point()))
        .filter(|(v, _)| !keep(&merged, *v))
        .collect();
    let mut on = Vec::new();
    for (v, q) in at {
        for col in columns {
            if m.class(col, q, cx)?.is_some_and(|c| c != OUTSIDE) {
                on.push(v);
                break;
            }
        }
    }
    let Some((joined, joins)) = join_run_on(merged, &on, cx) else {
        return Ok(None);
    };
    let changes = merges.then(joins, &joined, |o| o);
    Ok(Some((joined, changes)))
}
