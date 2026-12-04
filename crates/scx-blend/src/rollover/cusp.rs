// Written for solidcorex. Apache-2.0.
//! The corner Roll-over at a cusp (row `PF22`; the pin's #23442, `rollover::classify_cusp`
//! and ops' `roll_over` with `RollOverKind::Cusp`): a convex round `B1` running tangentially
//! into a concave round `B2`, their common plane face `T` narrowing to zero width at the
//! vertex (the pin's Mixed ring, [`crate::corner::mixed_rounds`]). The pin's Mixed corner is a
//! Coons fill, no rolling ball's surface, so the pin builds no corner there: it blends in two
//! passes, `B1` first.
//!
//! 1. Every asked edge but the cusps' `B2` is blended ([`crate::blend_with`]).
//! 2. What is left of each `B2` that is still a concave edge (a piece the first pass left
//!    smooth or convex has nothing to round: `B2`'s piece between the rails' crossing and the
//!    vertex) is grown into a tangent chain by the concave edges on the first pass's faces
//!    that run on from it (the pin's `concave_chain`): `B1`'s end arc on `B2`'s other face.
//! 3. That chain is blended at `B2`'s size and section, one plain pass: the cusp has no cliff,
//!    so nothing overflows (the pin's `RollOverStep::No` where the chain has no cliff end).
//!
//! Where a pass refuses, the chain's sizes differ, or a cusp is not found, the caller's
//! refusal stands (the pin's: a Roll-over that does not build leaves the first call's
//! refusal). A spent budget or a stop is answered as it is.
//!
//! The pin tags the asked edges (`Picked`) to find `B2`'s pieces after the first pass; here
//! the first pass's [`Changes`] name them: `B2` kept or a new edge with `B2` among its
//! origins.

use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, EdgeId, FaceId, Origin, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::consts::PARALLEL_ANGLE_RAD;
use scx_num::error::ErrorKind;
use scx_surface::Surface;

use crate::corner::{CornerEvent, CornerRoute};
use crate::plan::{Character, character};
use crate::{Bend, BlendAsk, BlendOptions, Blended, InsertError, Plan};

/// A cusp: the convex round `B1`'s edge and the concave round `B2`'s.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Cusp {
    pub(crate) convex: EdgeId,
    pub(crate) concave: EdgeId,
}

/// The cusps of `plan`'s corners the routed path refuses as a Mixed corner of rounds: a
/// corner routed [`CornerRoute::RailsCross`] (not of chamfers, which row `PF889` builds in turns) or
/// [`CornerEvent::Mixed`], where the pin's Mixed ring is found
/// ([`crate::corner::mixed_rounds`], the pin's `classify_cusp`). Work: that test's.
///
/// # Errors
///
/// A spent budget or a stop while the ring's faces are read.
pub(crate) fn cusps(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    routes: &[(VertexId, CornerRoute)],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Cusp>, InsertError> {
    let mut found = Vec::new();
    for corner in plan.corners() {
        let at = corner.vertex();
        let refused = routes.iter().any(|(v, r)| {
            *v == at
                && matches!(
                    r,
                    CornerRoute::RailsCross { .. } | CornerRoute::Built(CornerEvent::Mixed)
                )
        });
        // a corner with an edge beyond the seam (the end face split along a line through the
        // cusp, a boss's cylinder in two halves) is not rolled over: the pin takes such a
        // split out first by its cover test (#23441, not ported), and without that the first
        // pass leaves the convex round's end in an extra piece the second pass does not close.
        // Refused before either pass, by the corner's topology alone.
        if !refused || corner.others().len() > 1 {
            continue;
        }
        let Some([a, b]) =
            crate::corner::mixed_rounds(body, plan, asks, corner, tol, budget, stop)?
        else {
            continue;
        };
        let cusp = match (
            crate::corner::bend_of(plan, a),
            crate::corner::bend_of(plan, b),
        ) {
            (Some(Bend::Convex), Some(Bend::Concave)) => Cusp {
                convex: a,
                concave: b,
            },
            (Some(Bend::Concave), Some(Bend::Convex)) => Cusp {
                convex: b,
                concave: a,
            },
            _ => continue,
        };
        // the second pass traces `B1`'s end arc on `B2`'s other face against the first
        // pass's convex round; where that face is not a plane or a cylinder (a drafted boss's
        // cone) the round there is a net, which the trace does not read as a support
        // (`TraceError::Procedural`, research 75 §13.27). Refused before either pass, by the
        // faces' forms alone.
        let analytic = body.edge(cusp.concave).is_some_and(|e| {
            e.fins().all(|f| {
                body.face(f.face).is_some_and(|face| {
                    matches!(face.surface(), Surface::Plane(_) | Surface::Cylinder(_))
                })
            })
        });
        if !analytic {
            continue;
        }
        found.push(cusp);
    }
    Ok(found)
}

/// Whether `e` stands for an answer to pass on: a spent budget or a stop.
fn passes_on(e: &InsertError) -> bool {
    matches!(e.kind(), ErrorKind::Exhausted | ErrorKind::Cancelled)
}

/// What [`roll`] gives.
pub(crate) enum Rolled {
    /// The blended body.
    Built(Box<Blended>),
    /// It does not build, for the pass's refusal where a pass refused: the caller's refusal
    /// stands, with this as its reason.
    Refused(Option<Box<InsertError>>),
}

/// `body` with `asks` blended as the cusps' Roll-over (module docs). Each [`crate::MadeFace`] is named by the chain
/// and the ask of `plan` (the plan of `asks` on `body`): the second pass's by `B2`'s.
///
/// # Errors
///
/// A spent budget or a stop, in either pass or while the chain is read.
pub(crate) fn roll(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    cusps: &[Cusp],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Rolled, InsertError> {
    let concave: BTreeSet<EdgeId> = cusps.iter().map(|c| c.concave).collect();
    // the second pass's size and section: one, the concave rounds' (the pin refuses a
    // roll-over's concave rounds of different sizes)
    let mut second_ask: Option<(&crate::Size, scx_surface::blend::Section)> = None;
    for &e in &concave {
        let Some(a) = crate::corner::ask_of(plan, asks, e) else {
            return Ok(Rolled::Refused(None));
        };
        match second_ask {
            None => second_ask = Some((&a.size, a.section)),
            Some((s, sec)) if *s == a.size && sec == a.section => {}
            Some(_) => return Ok(Rolled::Refused(None)),
        }
    }
    let Some((size, section)) = second_ask else {
        return Ok(Rolled::Refused(None));
    };
    let lead: Vec<BlendAsk> = asks
        .iter()
        .map(|a| BlendAsk {
            edges: a
                .edges
                .iter()
                .copied()
                .filter(|e| !concave.contains(e))
                .collect(),
            ..a.clone()
        })
        .filter(|a| !a.edges.is_empty())
        .collect();
    let first = match crate::blend_with(body, &lead, opts, cx) {
        Ok(first) => first,
        Err(e) if passes_on(&e) => return Err(e),
        Err(e) => return Ok(Rolled::Refused(Some(Box::new(e)))),
    };
    let at = &first.done.body;
    let ball = size.radius().map_or(0.0, scx_num::Length::mm);
    // what is left of each B2, where it is still concave
    let mut remnants = Vec::new();
    for e in at.edges() {
        let id = e.id();
        let of_b2 = concave.contains(&id)
            || first.done.changes.edges.origins(id).is_some_and(|o| {
                o.iter()
                    .any(|x| matches!(x, Origin::Edge(b) if concave.contains(b)))
            });
        if of_b2 && is_concave(at, id, ball, budget, cx.stop)? {
            remnants.push(id);
        }
    }
    if remnants.is_empty() {
        return Ok(Rolled::Built(Box::new(renamed(first, plan))));
    }
    let faces: BTreeSet<FaceId> = first.made.iter().map(|m| m.face).collect();
    let chain = concave_chain(at, &remnants, &faces, ball, budget, cx.stop)?;
    let ask = BlendAsk {
        edges: chain,
        size: size.clone(),
        section,
    };
    let second = match crate::blend_with(at, core::slice::from_ref(&ask), opts, cx) {
        Ok(second) => second,
        Err(e) if passes_on(&e) => return Err(e),
        Err(e) => return Ok(Rolled::Refused(Some(Box::new(e)))),
    };
    let Blended {
        done: Done {
            body: out,
            changes: next,
            report,
        },
        made: second_made,
        fills: second_fills,
    } = second;
    let work = first.done.report.work + report.work;
    let changes: Changes = first.done.changes.then(next, &out, |o| o);
    let mut made = first.made;
    let named = cusps.first().map(|c| c.concave);
    made.extend(second_made.into_iter().map(|mut m| {
        if let Some(b2) = named {
            m.edge = b2;
        }
        m
    }));
    let mut fills = first.fills;
    fills.extend(second_fills);
    let both = Blended {
        done: Done::new(out.clone(), changes, crate::insert::reported(&out, work)),
        made,
        fills,
    };
    Ok(Rolled::Built(Box::new(renamed(both, plan))))
}

/// `b` with each made face named by the chain and the ask of `plan` that blend its edge.
fn renamed(mut b: Blended, plan: &Plan) -> Blended {
    for m in &mut b.made {
        if let Some((chain, c)) = plan
            .chains()
            .iter()
            .enumerate()
            .find(|(_, c)| c.chain().links().iter().any(|l| l.edge() == m.edge))
        {
            m.chain = chain;
            m.ask = c.ask();
        }
    }
    b.made.sort_by_key(|m| m.chain);
    b
}

/// Whether `e` is a concave sharp edge of `body`.
fn is_concave(
    body: &Brep,
    e: EdgeId,
    ball: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    match character(body, e, ball, budget, stop) {
        Ok(c) => Ok(c == Character::Sharp(Bend::Concave)),
        Err(crate::PlanError::Exhausted(x)) => Err(InsertError::Exhausted(x)),
        Err(crate::PlanError::Stopped) => Err(InsertError::Stopped),
        Err(_) => Ok(false),
    }
}

/// `remnants` grown by the concave edges on `first` (the first pass's faces) that run on
/// from the chain at one of its vertices, tangent there within the angle tolerance (the
/// pin's `concave_chain`, its `test_g1_continuity`, [`g1`]): `B1`'s end arcs on `B2`'s
/// other face.
fn concave_chain(
    body: &Brep,
    remnants: &[EdgeId],
    first: &BTreeSet<FaceId>,
    ball: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<EdgeId>, InsertError> {
    let mut chain = remnants.to_vec();
    let mut grew = true;
    while grew {
        grew = false;
        for at in chain.clone() {
            let Some(edge) = body.edge(at) else {
                continue;
            };
            for end in edge.ends() {
                let Some(v) = body.vertex(end) else {
                    continue;
                };
                for next in v.edges().map(scx_brep::Edge::id) {
                    if chain.contains(&next) {
                        continue;
                    }
                    let on_first = body
                        .edge(next)
                        .is_some_and(|n| n.fins().any(|f| first.contains(&f.face)));
                    if !on_first || !is_concave(body, next, ball, budget, stop)? {
                        continue;
                    }
                    if g1(body, at, next, end) {
                        chain.push(next);
                        grew = true;
                    }
                }
            }
        }
    }
    Ok(chain)
}

/// Whether edges `a` and `b` leave their shared vertex `v` along one line, in either sense,
/// within [`PARALLEL_ANGLE_RAD`] (the pin's `test_g1_continuity` at `ang_tol_deg`). Not
/// the chain's joint test, a comparison to rounding: `B1`'s end arc is the first pass's
/// traced round meeting `B2`'s other face, whose tangent there stands off `B2`'s by the
/// trace's accuracy (a sine of about 3e-4 on a peg placed off the axes, 1e-15 on one on
/// them).
fn g1(body: &Brep, a: EdgeId, b: EdgeId, v: VertexId) -> bool {
    let leave = |e: EdgeId| crate::runout::leaving(body, e, v);
    let (Some(p), Some(q)) = (leave(a), leave(b)) else {
        return false;
    };
    p.cross(q).length() <= scx_num::fmath::sin(PARALLEL_ANGLE_RAD)
}
