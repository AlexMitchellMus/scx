// Written for solidcorex. Apache-2.0.
//! The crease trim (research 80, rows `BL36c`, `BL36d`): where a rail leaves its face
//! partway ([`Overflow::Leaves`]), or the round is wider than a face it rolls on
//! ([`Overflow::Off`]) and the analytic roll-over does not take it, the round runs on past
//! the face's edge and is cut where it meets the body's other faces (the creases), keeping
//! what lies in the material. An `Off` chain has no trace, so its round's definition is
//! built here from the edge and its two planes (the rails continued along the edge).
//!
//! **The pin's method.** The pin's `fillet_overflow` (its `TrimAtCreases` path) builds the
//! round's sheet on the supports continued past their faces' edges, sections it by the body's
//! faces, keeps the pieces in the material, extends the supports to the new boundary and sews
//! the sheet in. The blending literature (Vida, Martin and Várady's survey; Hoschek and
//! Lasser's blending chapter) names the same rule: a round's cross-section is kept and the
//! round is trimmed by the faces it runs into.
//!
//! **Here.** The same order of work as one Boolean per round: each round's region `W`, the
//! solid between its section and the edge it rounds, swept along the edge and cut at its
//! ends, is taken away from the body, `B \ W_1 \ W_2 ...`. The boundary of the result is the
//! round continued to where it meets the body's faces (the section by the creases), only the
//! part in the material kept, the supports run on to it: the trimmed sheet sewn in, built by
//! the Boolean that sections and sews every other body. The round keeps its definition (the
//! run's supports, size and section), so [`MadeFace::blend`](crate::MadeFace::blend) stays the
//! definition the face is.
//!
//! **Taken.** Every chain of the plan convex, every link a line edge between two planes, the
//! ask a circular round or a chord. `W` is the section (the wedge corner, the two feet and
//! the arc or chord between them) extruded along the edge and cut by one plane at each end:
//!
//! - where two rounds of one size meet at a turn of three edges, or a chain runs on from one
//!   link to the next, the mitre plane through the vertex halving the turn, normal
//!   `d1 - d2` for the edges' directions away from it. It is taken only where the two
//!   sections are mirror images in it (certified to the model's resolution), so the two
//!   regions meet on the plane with one face between them;
//! - where the chain ends on a face at a vertex of three edges (an end face), that face's
//!   plane.
//!
//! **Certified.** Every surface is exact: the planes, and the run's cylinder for a circular
//! round; the Boolean's sections and its classification certify the rest. Nothing is fitted.
//!
//! **Refused by name** ([`RollWhy`]): a concave chain ([`RollWhy::Concave`], the region is
//! added there, not taken), a chain with no trace ([`RollWhy::Chain`]), a curved edge or
//! support ([`RollWhy::NotLine`], [`RollWhy::NotPlane`]), another section or size
//! ([`RollWhy::Section`]), a corner that is no turn of two rounds or end face
//! ([`RollWhy::Corner`]), a vertex not of three edges ([`RollWhy::Crowded`]), rounds that do
//! not mirror at their turn ([`RollWhy::NotMirror`]), an edge too short for its two end
//! planes ([`RollWhy::Short`]), a face the round is off running on smoothly into the next
//! ([`RollWhy::Rollover`], the pin's tangent rollover, a different definition), and another
//! overflow in the plan or another chain rounding an edge of the face a round is off
//! ([`RollWhy::Interacts`]).

use std::collections::BTreeMap;
use std::sync::Arc;

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::Cx;
use scx_brep::{
    Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, Operand, Origin, Origins, VertexId,
};

use scx_curve::{Curve, Line};
use scx_make::{MakeError, Span, extrude, polyhedron};
use scx_num::budget::Budget;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::{Blend, Section, Support};
use scx_surface::{Surface, pcurve_of};

use crate::chain::{decide_sides, read};
use crate::overflow::past_cap;
use crate::{
    Bend, BlendAsk, CornerKind, EndKind, InsertError, MadeFace, MadeFill, Overflow, Plan,
    PlanError, RollWhy,
};

/// Why a crease trim the checks took did not finish.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum CreaseError {
    /// A round's region was not made.
    Make(MakeError),
    /// A Boolean did not finish.
    Boolean(BooleanError),
    /// A round's region has no face on the round's surface: a defect.
    NoRound,
}

impl CreaseError {
    /// What kind of failure.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Make(e) => e.kind(),
            Self::Boolean(e) => e.kind(),
            Self::NoRound => ErrorKind::Defect,
        }
    }
}

impl core::fmt::Display for CreaseError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Make(e) => write!(f, "a round's region is not made: {e}"),
            Self::Boolean(e) => write!(f, "the Boolean does not finish: {e}"),
            Self::NoRound => write!(f, "a round's region has no face on the round"),
        }
    }
}

/// The plan's first [`Overflow::Leaves`] the crease trim is for: every overflow a rail
/// leaving and one of them not past a cap. `None` leaves the plan to [`crate::plan_overflow`].
pub(crate) fn leaves(body: &Brep, plan: &Plan) -> Option<Overflow> {
    let all = plan.overflows();
    if !all
        .iter()
        .all(|o| matches!(o, Overflow::Leaves { .. } | Overflow::Off { .. }))
    {
        return None;
    }
    all.iter().copied().find(|o| match o {
        Overflow::Leaves { chain, run, leave } => !past_cap(body, plan, *chain, *run, leave),
        Overflow::Off { .. } => true,
        Overflow::Unsettled { .. } => false,
    })
}

/// The section of one round at the edge's start, and the round's surface.
struct Round {
    chain: usize,
    edge: EdgeId,
    ask: usize,
    /// The edge's start point and unit direction.
    start: Point3,
    dir: Vec3,
    /// The vectors from the edge to the feet, square to it.
    feet: [Vec3; 2],
    /// The circle's centre and radius from the edge, for a circular round.
    circle: Option<(Vec3, f64)>,
    /// The ends: the edge's start and end vertices.
    ends: [VertexId; 2],
    /// The edge's faces, in the order of `feet`.
    faces: [FaceId; 2],
    /// The round's definition, for a chain off its face from the start (no trace to take it
    /// from): the supports are the faces' planes, each rail the edge's copy through a foot.
    blend: Option<Blend>,
}

/// One end plane of a round's region: through `at`, keeping `(p - at) . normal >= 0`.
#[derive(Clone, Copy)]
struct Cut {
    at: Point3,
    normal: Vec3,
}

/// What [`crease`] answers: the body, its changes, the made faces and fills (none).
type Creased = (Brep, Changes, Vec<MadeFace>, Vec<MadeFill>);

/// `Err(why)` out of a check.
type Check<T> = Result<T, RollWhy>;

fn unit(v: Vec3) -> Option<Vec3> {
    let l = v.length();
    (l > 0.0 && l.is_finite()).then(|| v / l)
}

/// The plan's chains, each round taken away from `body` (module docs).
///
/// # Errors
///
/// [`InsertError::Unrolled`] for `overflow` with the [`RollWhy`] where a check refuses;
/// [`InsertError::Crease`] where a region is not made or a Boolean does not finish;
/// [`InsertError::Plan`] where an edge cannot be read.
pub(crate) fn crease(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    overflow: Overflow,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Creased, InsertError> {
    let refuse = |why| InsertError::Unrolled {
        overflow: Box::new(overflow),
        why,
    };
    let tol = cx.doc.resolution().approx().mm();
    let mut rounds = Vec::new();
    for (chain, planned) in plan.chains().iter().enumerate() {
        if planned.bend() != Bend::Convex {
            return Err(refuse(RollWhy::Concave));
        }
        // a chain with no trace is one off its face from the start (its blend made here)
        let off = plan
            .overflows()
            .iter()
            .any(|o| matches!(o, Overflow::Off { chain: c, .. } if *c == chain));
        if planned.trace().is_none() && !off {
            return Err(refuse(RollWhy::Chain));
        }
        let ask = asks
            .get(planned.ask())
            .ok_or_else(|| InsertError::Plan(PlanError::NoEdges { ask: planned.ask() }))?;
        for link in planned.chain().links() {
            budget.charge(1)?;
            let r = match section(
                body,
                chain,
                planned.ask(),
                ask,
                link.edge(),
                off,
                budget,
                cx,
            )? {
                Ok(r) => r,
                Err(why) => return Err(refuse(why)),
            };
            rounds.push(r);
        }
    }
    // a face a round is off that runs on smoothly into the next face is rolled over there,
    // not cut at a crease
    for o in plan.overflows() {
        if let Overflow::Off { edge, face, .. } = o
            && let Some(x) = smooth_edge(body, *face, *edge, budget, cx)?
        {
            return Err(refuse(RollWhy::Rollover { edge: x }));
        }
    }
    // a face a round is off whose other edge another chain rounds: the two rounds meet over
    // the face (a narrow flat both swallow), which their two cut regions do not build
    for o in plan.overflows() {
        let Overflow::Off { chain, edge, face } = o else {
            continue;
        };
        let Some(f) = body.face(*face) else {
            continue;
        };
        let bounds: Vec<EdgeId> = f.uses().map(|u| u.record().edge).collect();
        for (c, other) in plan.chains().iter().enumerate() {
            if c == *chain {
                continue;
            }
            budget.charge(1)?;
            if other
                .chain()
                .links()
                .iter()
                .any(|l| l.edge() != *edge && bounds.contains(&l.edge()))
            {
                return Err(refuse(RollWhy::Interacts { chain: c }));
            }
        }
    }
    // each round's region, cut at both ends
    let mut regions = Vec::with_capacity(rounds.len());
    for r in &rounds {
        let mut cuts = [None; 2];
        for (k, v) in r.ends.into_iter().enumerate() {
            let cut = match end_cut(body, plan, &rounds, r, v, tol) {
                Ok(c) => c,
                Err(why) => return Err(refuse(why)),
            };
            if let Some(slot) = cuts.get_mut(k) {
                *slot = Some(cut);
            }
        }
        let [Some(c0), Some(c1)] = cuts else {
            return Err(refuse(RollWhy::Short { edge: r.edge }));
        };
        budget.charge(1)?;
        let made = match region(r, [c0, c1], cx) {
            Ok(Ok(w)) => w,
            Ok(Err(why)) => return Err(refuse(why)),
            Err(cause) => {
                return Err(InsertError::Crease {
                    chain: r.chain,
                    cause,
                });
            }
        };
        regions.push(made);
    }
    // the Booleans, in plan order, their changes composed into one edit of `body`
    // (step `i`'s region is the composed edit's operand `i + 1`)
    let mut at = body.clone();
    let mut changes: Option<Changes> = None;
    let mut table = Vec::with_capacity(rounds.len());
    for (i, (r, (w, round))) in rounds.iter().zip(&regions).enumerate() {
        budget.charge(1)?;
        cx.stop.check()?;
        let done = boolean(&at, w, BooleanOp::Subtract, cx).map_err(|e| InsertError::Crease {
            chain: r.chain,
            cause: CreaseError::Boolean(e),
        })?;
        let k = u32::try_from(i + 1).unwrap_or(u32::MAX);
        let renumber = |o: Operand| {
            if o.raw() == 1 {
                Operand::from_raw(k)
            } else {
                o
            }
        };
        changes = Some(match changes {
            None => done.changes,
            Some(c) => c.then(done.changes, &done.body, renumber),
        });
        table.push((*round, r.edge));
        at = done.body;
    }
    let changes = own(changes.unwrap_or_default(), &table);
    // the made faces: those the rounds' surfaces left, by the edge each was made along
    let mut by_edge: BTreeMap<EdgeId, &Round> = BTreeMap::new();
    for r in &rounds {
        by_edge.insert(r.edge, r);
    }
    let mut made = Vec::new();
    for (face, origins) in &changes.faces.created {
        let Some(r) = origins.iter().find_map(|o| match o {
            Origin::Edge(e) => by_edge.get(e).copied(),
            _ => None,
        }) else {
            continue;
        };
        let blend = plan
            .chains()
            .get(r.chain)
            .and_then(crate::Planned::trace)
            .and_then(|t| t.runs().iter().find(|run| run.edge() == r.edge))
            .map(|run| run.blend().clone())
            .or_else(|| r.blend.clone());
        if let Some(blend) = blend {
            made.push(MadeFace {
                face: *face,
                edge: r.edge,
                chain: r.chain,
                ask: r.ask,
                blend,
            });
        }
    }
    Ok((at, changes, made, Vec::new()))
}

/// The round of `edge`: its section from the edge's faces and the ask's size.
#[allow(clippy::too_many_arguments)]
fn section(
    body: &Brep,
    chain: usize,
    ask_index: usize,
    ask: &BlendAsk,
    edge: EdgeId,
    off: bool,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Check<Round>, InsertError> {
    let Some(e) = body.edge(edge) else {
        return Ok(Err(RollWhy::NotLine { edge }));
    };
    let EdgeShape::Curve {
        curve: Curve::Line(l),
        interval,
    } = e.shape()
    else {
        return Ok(Err(RollWhy::NotLine { edge }));
    };
    let reading = read(body, edge, interval.mid(), budget, cx.stop)
        .map_err(|cause| InsertError::Plan(PlanError::trace(ask_index, cause)))?;
    for f in reading.faces {
        if !matches!(
            body.face(f).map(scx_brep::Face::surface),
            Some(Surface::Plane(_))
        ) {
            return Ok(Err(RollWhy::NotPlane { face: f }));
        }
    }
    let Some(dir) = unit(l.direction()) else {
        return Ok(Err(RollWhy::NotLine { edge }));
    };
    let [ia, ib] = reading.into;
    let wedge = fmath::acos(ia.dot(ib).clamp(-1.0, 1.0));
    let circle = match ask.section {
        Section::Circle => true,
        Section::Chord => false,
        _ => return Ok(Err(RollWhy::Section)),
    };
    let Ok(at) = ask.size.at_wedge(edge, reading.faces, wedge, ask.section) else {
        return Ok(Err(RollWhy::Section));
    };
    let [sa, sb] = at.setbacks;
    let feet = [ia * sa, ib * sb];
    let circle = if circle {
        let [r, r1] = at.offsets;
        let Some(bis) = unit(ia + ib) else {
            return Ok(Err(RollWhy::Section));
        };
        let half = fmath::sin(0.5 * wedge);
        if !(half > 0.0 && (r - r1).abs() <= 1e-12 * r.max(1.0)) {
            return Ok(Err(RollWhy::Section));
        }
        Some((bis * (r / half), r))
    } else {
        None
    };
    let blend = if off {
        let reach = 2.0 * sa.max(sb) + at.offsets[0].max(at.offsets[1]);
        let len = (l.point(interval.max()) - l.point(interval.min())).length();
        let span = Extent1d::new(-reach, len + reach);
        let (sides, _) = decide_sides(body, edge, &reading, at.offsets[0].max(at.offsets[1]))
            .map_err(|cause| InsertError::Plan(PlanError::trace(ask_index, cause)))?;
        let start = l.point(interval.min());
        let mut supports = Vec::with_capacity(2);
        for ((f, foot), side) in reading.faces.iter().zip(feet).zip(sides) {
            let Some(s) = body.face(*f).map(scx_brep::Face::surface) else {
                return Ok(Err(RollWhy::NotPlane { face: *f }));
            };
            let rail = Line::new(start + foot, dir).map(Curve::Line);
            let pc = match (rail, span) {
                (Ok(c), Some(over)) => pcurve_of(&c, s, over, cx.doc.resolution()).ok(),
                _ => None,
            };
            let Some(pc) = pc else {
                return Ok(Err(RollWhy::NotExact));
            };
            supports.push(Support::new(Arc::new(s.clone()), side, pc));
        }
        let Ok(supports) = <[Support; 2]>::try_from(supports) else {
            return Ok(Err(RollWhy::NotExact));
        };
        match Blend::new(supports, Curve::Line(*l), at.size, ask.section) {
            Ok(b) => Some(b),
            Err(_) => return Ok(Err(RollWhy::NotExact)),
        }
    } else {
        None
    };
    Ok(Ok(Round {
        chain,
        edge,
        ask: ask_index,
        start: l.point(interval.min()),
        dir,
        feet,
        circle,
        ends: [e.start().id(), e.end().id()],
        faces: reading.faces,
        blend,
    }))
}

/// The least sine of the angle between two faces' normals across an edge that is not
/// smooth.
const SMOOTH: f64 = 1e-6;

/// An edge of `face` other than `rounded` across which the face runs on smoothly into the
/// next (normals parallel at the edge's middle, the faces continuing each other).
fn smooth_edge(
    body: &Brep,
    face: FaceId,
    rounded: EdgeId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<EdgeId>, InsertError> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let mut es: Vec<EdgeId> = f.uses().map(|u| u.record().edge).collect();
    es.sort_unstable();
    es.dedup();
    for x in es {
        if x == rounded {
            continue;
        }
        let Some(EdgeShape::Curve { interval, .. }) = body.edge(x).map(scx_brep::Edge::shape)
        else {
            continue;
        };
        budget.charge(1)?;
        let Ok(rd) = read(body, x, interval.mid(), budget, cx.stop) else {
            continue;
        };
        let [n0, n1] = rd.n;
        let [b0, b1] = rd.into;
        if n0.cross(n1).length() <= SMOOTH * n0.length() * n1.length() && b0.dot(b1) <= 0.0 {
            return Ok(Some(x));
        }
    }
    Ok(None)
}

/// The unit direction of `r`'s edge away from `v`.
fn away(r: &Round, v: VertexId) -> Vec3 {
    if r.ends[0] == v { r.dir } else { -r.dir }
}

/// The plane cutting `r`'s region at its end vertex `v` (module docs).
fn end_cut(
    body: &Brep,
    plan: &Plan,
    rounds: &[Round],
    r: &Round,
    v: VertexId,
    tol: f64,
) -> Check<Cut> {
    let Some(vx) = body.vertex(v) else {
        return Err(RollWhy::Crowded { vertex: v });
    };
    let mut es: Vec<EdgeId> = vx.edges().map(scx_brep::Edge::id).collect();
    es.sort_unstable();
    es.dedup();
    if es.len() != 3 {
        return Err(RollWhy::Crowded { vertex: v });
    }
    let at = vx.point();
    // the other round at v: a turn's other edge, or the chain's next link
    let other = rounds
        .iter()
        .find(|o| o.edge != r.edge && o.chain == r.chain && o.ends.contains(&v));
    let corner = plan.corner(v);
    match corner.map(crate::Corner::kind) {
        Some(CornerKind::Turn) | None => {
            let Some(o) = other.or_else(|| {
                let c = corner?;
                let e2 = c.blended().iter().find(|e| **e != r.edge)?;
                rounds.iter().find(|o| o.edge == *e2)
            }) else {
                return Err(RollWhy::Corner { vertex: v });
            };
            mitre(r, o, v, at, tol)
        }
        Some(CornerKind::End(EndKind::OnEndFace)) => {
            // the face at v that is neither of the edge's
            let ours: Vec<FaceId> = body
                .edge(r.edge)
                .map_or_else(Vec::new, |e| e.fins().map(|f| f.face).collect());
            let mut theirs: Vec<FaceId> = es
                .iter()
                .filter(|e| **e != r.edge)
                .filter_map(|e| body.edge(*e))
                .flat_map(|e| e.fins().map(|f| f.face).collect::<Vec<_>>())
                .filter(|f| !ours.contains(f))
                .collect();
            theirs.sort_unstable();
            theirs.dedup();
            let [g] = theirs.as_slice() else {
                return Err(RollWhy::Corner { vertex: v });
            };
            let Some(Surface::Plane(p)) = body.face(*g).map(scx_brep::Face::surface) else {
                return Err(RollWhy::NotPlane { face: *g });
            };
            let n: Vec3 = p.frame().z().into();
            let d = away(r, v);
            let s = n.dot(d);
            if s.abs().partial_cmp(&1e-6) != Some(std::cmp::Ordering::Greater) {
                return Err(RollWhy::Corner { vertex: v });
            }
            // the end face is the cap where each rail ends on it or has left its face before
            // `v`: a rail ends on it where it meets its plane on one of the face's own edges
            // at `v` (the pin's "the rail reaches its face's end there"); a rail that left
            // its face (a Leaves of the plan on this chain, before `v`) is past its face.
            // A rail still on its face past the end face's plane makes the cap depend on
            // more than the vertex (a round at a shallow crease stops on a plane square to
            // the edge; a chamfer over a neighbouring chamfer runs on through the end
            // face): refused by name
            let dn = n.dot(r.dir);
            for (k, foot) in r.feet.into_iter().enumerate() {
                let o = r.start + foot;
                let q = o + r.dir * (n.dot(at - o) / dn);
                let on = es.iter().filter(|e| **e != r.edge).any(|e| {
                    body.edge(*e)
                        .is_some_and(|e| near_segment(q, e.start().point(), e.end().point(), tol))
                });
                if !on && !left(plan, r, k, o, at, d, tol) {
                    return Err(RollWhy::Cap { vertex: v });
                }
            }
            Ok(Cut {
                at,
                normal: if s > 0.0 { n } else { -n },
            })
        }
        Some(_) => Err(RollWhy::Corner { vertex: v }),
    }
}

/// Whether the rail of `r` through `o` (along `r.dir`) leaves its face before the vertex
/// `at`, `d` pointing from `at` back along the edge: a Leaves of the plan on `r`'s chain
/// with its point on that rail, on the edge's side of `at`.
fn left(plan: &Plan, r: &Round, k: usize, o: Point3, at: Point3, d: Vec3, tol: f64) -> bool {
    let face = r.faces.get(k).copied();
    plan.overflows().iter().any(|ov| match ov {
        Overflow::Off { chain, face: f, .. } if *chain == r.chain => face == Some(*f),
        Overflow::Leaves { chain, leave, .. } if *chain == r.chain => {
            let w = leave.point - o;
            let off = w - r.dir * w.dot(r.dir);
            off.dot(off).sqrt() <= tol + leave.bound && (leave.point - at).dot(d) > tol
        }
        _ => false,
    })
}

/// Whether `q` lies within `tol` of the segment `a`-`b`.
fn near_segment(q: Point3, a: Point3, b: Point3, tol: f64) -> bool {
    let ab = b - a;
    let len2 = ab.dot(ab);
    let t = if len2 > 0.0 {
        ((q - a).dot(ab) / len2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let off = q - (a + ab * t);
    off.dot(off) <= tol * tol
}

/// The mitre plane of `r` and `o` at `v`, certified: `o`'s section is `r`'s mirrored in it.
fn mitre(r: &Round, o: &Round, v: VertexId, at: Point3, tol: f64) -> Check<Cut> {
    let (d1, d2) = (away(r, v), away(o, v));
    let Some(m) = unit(d1 - d2) else {
        return Err(RollWhy::NotMirror { vertex: v });
    };
    let mirror = |x: Vec3| x - m * (2.0 * x.dot(m));
    let near = |a: Vec3, b: Vec3| (a - b).length() <= tol;
    let [fa, fb] = r.feet.map(mirror);
    let [ga, gb] = o.feet;
    let feet = (near(fa, ga) && near(fb, gb)) || (near(fa, gb) && near(fb, ga));
    let circles = match (r.circle, o.circle) {
        (Some((c1, r1)), Some((c2, r2))) => near(mirror(c1), c2) && (r1 - r2).abs() <= tol,
        (None, None) => true,
        _ => false,
    };
    if !(feet && circles) {
        return Err(RollWhy::NotMirror { vertex: v });
    }
    Ok(Cut { at, normal: m })
}

/// `r`'s region between `cuts` and the face of it on the round, or the check that refuses.
fn region(
    r: &Round,
    cuts: [Cut; 2],
    cx: &mut Cx<'_>,
) -> Result<Check<(Brep, FaceId)>, CreaseError> {
    let doc = cx.doc;
    let [fa, fb] = r.feet;
    let size = fa.length().max(fb.length());
    // a parallelogram about the section, a little wider: the slab's lines along the edge
    let eps = 0.05 * size;
    let (Some(ua), Some(ub)) = (unit(fa), unit(fb)) else {
        return Ok(Err(RollWhy::Section));
    };
    let (sa, sb) = (fa.length(), fb.length());
    let quad = [
        ua * -eps + ub * -eps,
        ua * (sa + eps) + ub * -eps,
        ua * (sa + eps) + ub * (sb + eps),
        ua * -eps + ub * (sb + eps),
    ];
    let mut corners = Vec::with_capacity(8);
    let mut ts = [[0.0_f64; 2]; 4];
    for (j, q) in quad.iter().enumerate() {
        let base = r.start + *q;
        for (k, c) in cuts.iter().enumerate() {
            let den = r.dir.dot(c.normal);
            let t = (c.at - base).dot(c.normal) / den;
            if !(den.abs() > 1e-9 && t.is_finite()) {
                return Ok(Err(RollWhy::Short { edge: r.edge }));
            }
            if let Some(slot) = ts.get_mut(j).and_then(|x| x.get_mut(k)) {
                *slot = t;
            }
        }
    }
    // the start cut keeps what is past it along the edge, the end cut what is before it
    for t in &ts {
        let [t0, t1] = *t;
        if (t1 - t0).partial_cmp(&eps) != Some(std::cmp::Ordering::Greater) {
            return Ok(Err(RollWhy::Short { edge: r.edge }));
        }
    }
    for k in 0..2 {
        for (q, t) in quad.iter().zip(&ts) {
            corners.push(r.start + *q + r.dir * t.get(k).copied().unwrap_or(0.0));
        }
    }
    let rings = oriented(
        &corners,
        vec![
            vec![0, 1, 2, 3],
            vec![4, 5, 6, 7],
            vec![0, 1, 5, 4],
            vec![1, 2, 6, 5],
            vec![2, 3, 7, 6],
            vec![3, 0, 4, 7],
        ],
    );
    let slab = polyhedron(&corners, &rings, doc)
        .map_err(CreaseError::Make)?
        .body;
    // the section in the frame at the edge's start, x along the first foot
    let Some(frame) = Frame::new(r.start, r.dir, ua) else {
        return Ok(Err(RollWhy::Section));
    };
    let (x, y): (Vec3, Vec3) = (frame.x().into(), frame.y().into());
    let local = |w: Vec3| Point2::new(w.dot(x), w.dot(y));
    let (p, a, b) = (Point2::ORIGIN, local(fa), local(fb));
    let mid = match r.circle {
        Some((c, _)) => {
            let c2 = local(c);
            let (u, w) = (a - c2, b - c2);
            let turn = u.x * w.y - u.y * w.x;
            let sense = if turn > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Segment::arc(c2, a, b, sense)
        }
        None => Segment::line(a, b),
    };
    let segs = vec![Segment::line(p, a), mid, Segment::line(b, p)];
    let reg =
        Region::new(segs, Vec::new(), doc.resolution()).map_err(|e| CreaseError::Make(e.into()))?;
    let (lo, hi) = ts
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), t| {
            (lo.min(t[0].min(t[1])), hi.max(t[0].max(t[1])))
        });
    let pad = 1.0 + size;
    let span = Span::new(Length::from_mm(lo - pad), Length::from_mm(hi + pad));
    let prism = extrude(&reg, &frame, span, doc)
        .map_err(CreaseError::Make)?
        .body;
    let w = boolean(&prism, &slab, BooleanOp::Intersect, cx)
        .map_err(CreaseError::Boolean)?
        .body;
    let round = w
        .faces()
        .find(|f| on_round(r, f.surface(), doc.resolution().approx().mm()));
    let Some(round) = round else {
        return Err(CreaseError::NoRound);
    };
    let id = round.id();
    Ok(Ok((w, id)))
}

/// Whether `s` is `r`'s round: its cylinder, or its chord's plane.
fn on_round(r: &Round, s: &Surface, tol: f64) -> bool {
    let [fa, fb] = r.feet;
    match (s, r.circle) {
        (Surface::Cylinder(cy), Some((c, rad))) => {
            let axis: Vec3 = cy.frame().z().into();
            let off = cy.frame().origin() - (r.start + c);
            let across = off - r.dir * off.dot(r.dir);
            axis.cross(r.dir).length() <= 1e-9
                && across.length() <= tol
                && (cy.radius().mm() - rad).abs() <= tol
        }
        (Surface::Plane(p), None) => {
            let n: Vec3 = p.frame().z().into();
            let Some(want) = unit((fb - fa).cross(r.dir)) else {
                return false;
            };
            n.cross(want).length() <= 1e-9
                && (p.frame().origin() - (r.start + fa)).dot(want).abs() <= tol
        }
        _ => false,
    }
}

/// `rings` each turned to run counter-clockwise seen from outside the convex hull of
/// `corners`.
fn oriented(corners: &[Point3], rings: Vec<Vec<usize>>) -> Vec<Vec<usize>> {
    let n = corners.len().max(1) as f64;
    let centre = corners.iter().fold(Vec3::new(0.0, 0.0, 0.0), |acc, c| {
        acc + (*c - Point3::ORIGIN)
    }) / n;
    rings
        .into_iter()
        .map(|mut ring| {
            let pts: Vec<Point3> = ring
                .iter()
                .filter_map(|i| corners.get(*i).copied())
                .collect();
            let mut normal = Vec3::new(0.0, 0.0, 0.0);
            let mut mid = Vec3::new(0.0, 0.0, 0.0);
            for (i, a) in pts.iter().enumerate() {
                let b = pts.get((i + 1) % pts.len()).copied().unwrap_or(*a);
                normal += (*a - Point3::ORIGIN).cross(b - Point3::ORIGIN);
                mid += *a - Point3::ORIGIN;
            }
            let mid = mid / pts.len().max(1) as f64;
            if normal.dot(mid - centre) < 0.0 {
                ring.reverse();
            }
            ring
        })
        .collect()
}

/// The composed Booleans' changes as the blend's own: region `i`'s round face (operand
/// `i + 1`, `table[i]`) is made along its edge, the rest of each region is new, and the
/// regions' coincidences are dropped (the blend has no other operand).
fn own(mut c: Changes, table: &[(FaceId, EdgeId)]) -> Changes {
    let map = |o: &Origin| match *o {
        Origin::Operand(op, Entity::Face(f)) => op
            .index()
            .checked_sub(1)
            .and_then(|i| table.get(i))
            .filter(|(round, _)| *round == f)
            .map_or(Origin::Free, |(_, e)| Origin::Edge(*e)),
        Origin::Operand(..) => Origin::Free,
        o => o,
    };
    let fix = |os: &Origins| Origins::new(os.iter().map(map).collect());
    let taken = |t: &mut Vec<Origin>| {
        let mut out: Vec<Origin> = t.iter().map(map).collect();
        out.sort_unstable();
        out.dedup();
        *t = out;
    };
    for (_, os) in &mut c.faces.created {
        *os = fix(os);
    }
    for (_, os) in &mut c.edges.created {
        *os = fix(os);
    }
    for (_, os) in &mut c.vertices.created {
        *os = fix(os);
    }
    for m in &mut c.faces.merged {
        taken(&mut m.taken);
    }
    for m in &mut c.edges.merged {
        taken(&mut m.taken);
    }
    for m in &mut c.vertices.merged {
        taken(&mut m.taken);
    }
    c.faces.coincident.clear();
    c.edges.coincident.clear();
    c.vertices.coincident.clear();
    c
}
