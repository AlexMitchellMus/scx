// Written for solidcorex. Apache-2.0.

//! A rolled rail with no face to end on (the pin's T-4583, `rolled_end_unbuilt` in
//! `session/tangent_rollover.rs` and `refuse_rolled_ends_unbuilt` in `fillet_executive/p3.rs`):
//! a convex round of several whose rail lies past its face all along its edge, over a smooth
//! far edge of that face, while its edge has an open end (a vertex no other asked edge has,
//! with a face beside the round's own two) where no end face meets the face beyond (shares an
//! edge with it; a face beyond at the vertex itself counts as met). Rolled onto the face
//! beyond or not, the round then has no face to end on there: the faces that cut its end off
//! do not reach the face its rail lies over. The pin refuses that up front, before the trace,
//! naming the largest radius whose rail does not lie past its face all along the edge, found
//! by bisection on the ball's radius ([`LIMIT_BISECTIONS`] steps of
//! [`crate::tangent_roll::off_whole_length`], the pin's `sides_wholly_off`).
//!
//! The pin asks this of a round of several that its closed form did not decide: one not apart
//! from the others (`round_apart`, [`apart`]), or apart on faces its closed form does not
//! decide. scx takes the closed form as deciding where the two faces are prismatic along one
//! direction ([`crate::tangent_roll::prismatic_direction`], the pin's
//! `tangent_rollover_supports`' lone-straight sections).

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::units::Length;
use scx_surface::blend::Section;

use crate::plan::{Bend, Character, character};
use crate::retried::Retried;
use crate::{BlendAsk, PlanError, Size};

/// The pin's `LIMIT_BISECTIONS`: the bisection steps on the ball's radius.
const LIMIT_BISECTIONS: usize = 40;

/// A round whose rolled rail has no face to end on: its edge, its radius, the face its rail
/// lies past all along, and the largest radius at which that rail does not.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Unbuilt {
    pub(crate) edge: EdgeId,
    pub(crate) own: f64,
    pub(crate) face: FaceId,
    pub(crate) limit: f64,
}

/// Each round of `asks` whose rolled rail has no face to end on (module docs), with its
/// limit; empty for a lone round. Only a round of a radius with a circular section is asked
/// (the pin's ball: not a chamfer, nor a law).
///
/// # Errors
///
/// The budget's and the stop's.
pub(crate) fn unbuilt(
    body: &Brep,
    asks: &[BlendAsk],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Vec<Unbuilt>>, PlanError> {
    let mut out = Retried::clean(Vec::new());
    let asked: Vec<(EdgeId, &BlendAsk)> = asks
        .iter()
        .flat_map(|a| a.edges.iter().map(move |&e| (e, a)))
        .collect();
    let edges: Vec<EdgeId> = asked.iter().map(|&(e, _)| e).collect();
    if edges.len() < 2 {
        return Ok(out);
    }
    let ends_of = |e: EdgeId| body.edge(e).map(|x| [x.start().id(), x.end().id()]);
    for ask in asks {
        let (Size::Radius(r), Section::Circle) = (&ask.size, ask.section) else {
            continue;
        };
        let own = r.mm();
        if own.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            continue;
        }
        for &e in &ask.edges {
            let shared = |v: VertexId| {
                edges
                    .iter()
                    .any(|&o| o != e && ends_of(o).is_some_and(|x| x.contains(&v)))
            };
            let found = edge_unbuilt(body, e, own, tolerance, &asked, &shared, budget, stop)?;
            if let Some(found) = found.owing(&mut out.retried) {
                out.value.push(found);
            }
        }
    }
    Ok(out)
}

/// [`unbuilt`] of edge `e` rounded `own`; `asked` is every asked edge with its ask, and
/// `shared` says which vertices another asked edge has.
#[allow(clippy::too_many_arguments)]
fn edge_unbuilt(
    body: &Brep,
    e: EdgeId,
    own: f64,
    tolerance: Length,
    asked: &[(EdgeId, &BlendAsk)],
    shared: &dyn Fn(VertexId) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<Option<Unbuilt>>, PlanError> {
    let none = Ok(Retried::clean(None));
    let Some(edge) = body.edge(e) else {
        return none;
    };
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let &[f0, f1] = faces.as_slice() else {
        return none;
    };
    let ends = [edge.start().id(), edge.end().id()];
    let mut retried: Option<Owed> = None;
    // apart, where the closed form decides: the pin does not ask (module docs). The faces are
    // read first: the apart test is the costlier
    let (Some(a), Some(b)) = (body.face(f0), body.face(f1)) else {
        return none;
    };
    if crate::tangent_roll::prismatic_direction(a.surface(), b.surface()).is_some()
        && apart(body, e, [f0, f1], own, asked, tolerance, budget, stop)?.owing(&mut retried)
    {
        return Ok(Retried {
            value: None,
            retried,
        });
    }
    // the open ends: a vertex no other asked edge has, with a face beside the round's own two
    let mut open: Vec<(Vec<FaceId>, Vec<FaceId>)> = Vec::new();
    for v in ends {
        if shared(v) {
            continue;
        }
        let at_v = faces_at(body, v);
        let end_faces: Vec<FaceId> = at_v
            .iter()
            .copied()
            .filter(|f| !faces.contains(f))
            .collect();
        if !end_faces.is_empty() {
            open.push((at_v, end_faces));
        }
    }
    if open.is_empty() {
        return Ok(Retried {
            value: None,
            retried,
        });
    }
    // the sides whose face has a smooth far edge onto a face that no end face meets, from the
    // topology and the far edges' tangency before any section is solved
    let mut sides_unbuilt = [false; 2];
    for (slot, &face) in sides_unbuilt.iter_mut().zip(&faces) {
        let Some(f) = body.face(face) else {
            continue;
        };
        let mut beyond: Vec<FaceId> = Vec::new();
        for x in f.uses().map(|u| u.edge().id()) {
            let Some(xe) = body.edge(x) else {
                continue;
            };
            // a collapsed edge is a point: no ball rolls over it (as `tangent_roll::decide`)
            if x == e || matches!(xe.shape(), EdgeShape::Collapsed) {
                continue;
            }
            let others: Vec<FaceId> = xe
                .fins()
                .map(|fin| fin.face)
                .filter(|g| *g != face)
                .collect();
            if others.is_empty() {
                continue;
            }
            // a tangency test that fails finds no smooth edge (the pin's `probe` of
            // `test_manifold_tangent_rollover`, its own swallow)
            let smooth =
                probe(character(body, x, own, budget, stop).map(|c| c == Character::Smooth))?;
            if !smooth.owing(&mut retried) {
                continue;
            }
            beyond.extend(others);
        }
        if beyond.is_empty() {
            continue;
        }
        for (at_v, end_faces) in &open {
            if beyond.iter().any(|g| at_v.contains(g)) {
                continue;
            }
            let meets = end_faces.iter().any(|&g| {
                body.face(g).is_some_and(|g| {
                    g.uses().any(|u| {
                        body.edge(u.edge().id())
                            .is_some_and(|x| x.fins().any(|fin| beyond.contains(&fin.face)))
                    })
                })
            });
            if !meets {
                *slot = true;
            }
        }
    }
    if !sides_unbuilt.contains(&true) {
        return Ok(Retried {
            value: None,
            retried,
        });
    }
    // a convex round only: a concave one whose contact runs off over a sharp cliff is the
    // cliff overflow's
    if character(body, e, own, budget, stop)? != Character::Sharp(Bend::Convex) {
        return Ok(Retried {
            value: None,
            retried,
        });
    }
    // the first such side whose rail lies past its face all along the edge
    let mut rail = None;
    for (&unbuilt, &face) in sides_unbuilt.iter().zip(&faces) {
        if unbuilt && off_probed(body, e, own, face, tolerance, budget, stop)?.owing(&mut retried) {
            rail = Some(face);
            break;
        }
    }
    let Some(face) = rail else {
        return Ok(Retried {
            value: None,
            retried,
        });
    };
    // the largest radius whose rail does not lie past that face all along (the pin's
    // bisection on the ball's radius)
    // perf: up to LIMIT_BISECTIONS middle sections and wholly-off reads, only for a round
    // refused here
    let (mut lo, mut hi) = (0.0_f64, own);
    for _ in 0..LIMIT_BISECTIONS {
        let mid = 0.5 * (lo + hi);
        if off_probed(body, e, mid, face, tolerance, budget, stop)?.owing(&mut retried) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    Ok(Retried {
        value: Some(Unbuilt {
            edge: e,
            own,
            face,
            limit: lo,
        }),
        retried,
    })
}

/// The pin's `round_apart`: whether the round on edge `e` (its faces `faces`, rounded `own`)
/// of a blend of several (`asked`: every asked edge with its ask) is apart from the others.
/// No other asked edge has a vertex on `e`, nor on a face beside it that has a smooth far
/// edge `T` (a side it may roll off). On a face beyond `T` (one it may roll onto) another
/// asked edge may have a vertex only where its round touches that face as a face of its
/// own, away from `T`: it has no vertex at `T`'s ends, where this round's rolled rail ends,
/// and its own closed-form decision ([`rolls_over`]) does not roll it over `T`. Nothing of
/// another round then lies at the round's ends or on the face it may roll off.
///
/// A tangency read that fails finds no smooth edge, as the pin's `probe` of
/// `test_manifold_tangent_rollover` (its own swallow, [`Owed::PinRetry`]). A collapsed edge
/// is a point that no ball rolls over, as in [`edge_unbuilt`].
///
/// # Errors
///
/// The budget's and the stop's.
#[allow(clippy::too_many_arguments)]
fn apart(
    body: &Brep,
    e: EdgeId,
    faces: [FaceId; 2],
    own: f64,
    asked: &[(EdgeId, &BlendAsk)],
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let ends_of = |x: EdgeId| body.edge(x).map(|x| [x.start().id(), x.end().id()]);
    let others: Vec<(EdgeId, &BlendAsk, [VertexId; 2])> = asked
        .iter()
        .filter(|&&(o, _)| o != e)
        .filter_map(|&(o, ask)| ends_of(o).map(|v| (o, ask, v)))
        .collect();
    let met = |on: &[VertexId]| {
        others
            .iter()
            .any(|(_, _, v)| v.iter().any(|v| on.contains(v)))
    };
    let Some(own_ends) = ends_of(e) else {
        return Ok(Retried::clean(false));
    };
    if met(&own_ends) {
        return Ok(Retried::clean(false));
    }
    let mut retried: Option<Owed> = None;
    let not_apart = |retried| {
        Ok(Retried {
            value: false,
            retried,
        })
    };
    for face in faces {
        let Some(f) = body.face(face) else {
            continue;
        };
        for x in f.uses().map(|u| u.edge().id()) {
            let Some(xe) = body.edge(x) else {
                continue;
            };
            if x == e || matches!(xe.shape(), EdgeShape::Collapsed) {
                continue;
            }
            let smooth =
                probe(character(body, x, own, budget, stop).map(|c| c == Character::Smooth))?;
            if !smooth.owing(&mut retried) {
                continue;
            }
            let t_ends = [xe.start().id(), xe.end().id()];
            let mut seen: Vec<FaceId> = Vec::new();
            for g in xe.fins().map(|fin| fin.face) {
                if seen.contains(&g) {
                    continue;
                }
                seen.push(g);
                let on_face = face_vertices(body, g);
                if g == face {
                    // the face it may roll off: no other round's vertex on it
                    if met(&on_face) {
                        return not_apart(retried);
                    }
                    continue;
                }
                // the face it may roll onto: another round there touches it as its own face,
                // away from T, and does not roll over T
                for &(o, ask, v) in &others {
                    if !v.iter().any(|v| on_face.contains(v)) {
                        continue;
                    }
                    if v.iter().any(|v| t_ends.contains(v))
                        || rolls_over(body, o, ask, x, tolerance, budget, stop)?.owing(&mut retried)
                    {
                        return not_apart(retried);
                    }
                }
            }
        }
    }
    Ok(Retried {
        value: true,
        retried,
    })
}

/// Whether the round `ask` on edge `o` rolls over the far edge `far` by its closed-form
/// decision (the pin's `decided` in `round_apart`, from `tangent_rollover_supports`): its
/// sides that roll over ([`crate::tangent_roll::decide`]) where its two faces are prismatic
/// along one direction; elsewhere, for a round [`crate::tangent_roll::decide`] does not roll
/// (a law's), and where the decision is refused, it is taken as a round that may roll
/// anywhere, as the pin takes a decision that is `None` or fails (a refused one is the pin's
/// own swallow, [`Owed::PinRetry`]).
///
/// # Errors
///
/// The budget's and the stop's.
fn rolls_over(
    body: &Brep,
    o: EdgeId,
    ask: &BlendAsk,
    far: EdgeId,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    let anywhere = Ok(Retried::clean(true));
    let rolls = matches!(ask.size, Size::Radius(_)) && ask.section == Section::Circle
        || matches!(ask.size, Size::Chamfer(_)) && ask.section == Section::Chord;
    if !rolls {
        return anywhere;
    }
    let Some(edge) = body.edge(o) else {
        return anywhere;
    };
    let faces: Vec<FaceId> = edge.fins().map(|f| f.face).collect();
    let &[a, b] = faces.as_slice() else {
        return anywhere;
    };
    let (Some(a), Some(b)) = (body.face(a), body.face(b)) else {
        return anywhere;
    };
    if crate::tangent_roll::prismatic_direction(a.surface(), b.surface()).is_none() {
        return anywhere;
    }
    match crate::tangent_roll::decide(body, o, &ask.size, ask.section, tolerance, budget, stop) {
        Ok(d) => Ok(Retried {
            value: d.rolled.iter().any(|r| r.far == far),
            retried: d.retried,
        }),
        Err(e @ (PlanError::Exhausted(_) | PlanError::Stopped)) => Err(e),
        Err(_) => Ok(Retried {
            value: true,
            retried: Some(Owed::PinRetry),
        }),
    }
}

/// The vertices of face `f`'s loops, each once.
fn face_vertices(body: &Brep, f: FaceId) -> Vec<VertexId> {
    let mut out: Vec<VertexId> = Vec::new();
    if let Some(face) = body.face(f) {
        for x in face.uses().filter_map(|u| body.edge(u.edge().id())) {
            for v in [x.start().id(), x.end().id()] {
                if !out.contains(&v) {
                    out.push(v);
                }
            }
        }
    }
    out
}

/// The faces around vertex `v`, each once.
fn faces_at(body: &Brep, v: VertexId) -> Vec<FaceId> {
    let mut out: Vec<FaceId> = Vec::new();
    if let Some(vertex) = body.vertex(v) {
        for f in vertex.edges().flat_map(|e| e.fins().map(|fin| fin.face)) {
            if !out.contains(&f) {
                out.push(f);
            }
        }
    }
    out
}

/// [`crate::tangent_roll::off_whole_length`] as the pin probes `sides_wholly_off`: a read that
/// fails finds the side not off ([`probe`]).
fn off_probed(
    body: &Brep,
    e: EdgeId,
    r: f64,
    face: FaceId,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Retried<bool>, PlanError> {
    match crate::tangent_roll::off_whole_length(body, e, r, face, tolerance, budget, stop) {
        Ok(off) => Ok(off),
        Err(e @ (PlanError::Exhausted(_) | PlanError::Stopped)) => Err(e),
        Err(_) => Ok(Retried {
            value: false,
            retried: Some(Owed::PinRetry),
        }),
    }
}

/// The pin's `probe`: a read that fails finds nothing (`false`, or `None`) and owes
/// [`Owed::PinRetry`] (the pin's own swallow); only the budget and the stop are passed on.
fn probe<T: Default>(read: Result<T, PlanError>) -> Result<Retried<T>, PlanError> {
    match read {
        Ok(value) => Ok(Retried::clean(value)),
        Err(e @ (PlanError::Exhausted(_) | PlanError::Stopped)) => Err(e),
        Err(_) => Ok(Retried {
            value: T::default(),
            retried: Some(Owed::PinRetry),
        }),
    }
}
