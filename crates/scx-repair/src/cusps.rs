// Written for solidcorex. Apache-2.0.
//! Curve cusps healed without growing an accuracy (PF2083, the pin's `heal::curve_cusps`,
//! #25636): an edge whose NURBS curve fails the curve check's radius test (test 14 of the
//! pin's `AssertValid`, [`ShapeTest::Radius`]) is mended by an exact edit of its curve, its
//! uses' pcurves following, each done only where the check's own questions pass on the
//! result.
//!
//! **Items:** each edge the shape tests ([`scx_check::shapes`]) prove to fail test 14, in
//! edge order, with every parameter they fail at (the pin reads each test 14 report of its
//! `AssertValid` list).
//!
//! **The edits**, in the pin's order, the first certified kept:
//!
//! 1. **Trim** (the pin's strategy 14.1): where the curve runs past the edge's interval, the
//!    curve cut to it ([`Curve::restrict`]): the same point set on the edge, and the check's
//!    reading of whole spans no longer reaches a failure outside it.
//! 2. **Reparametrize** (14.1b, `try_reparameterize_edge_cusp`): where the interval is
//!    shorter than half the edge's length (at least 1), the curve and every pcurve mapped by
//!    one affine change of parameter onto `[0, max(length, 1)]`: the radius test's tolerance
//!    is the control box over the parameter length (the pin's `bounded_scale`), so a
//!    compressed parameter fails it for a shape that is fine. The geometry is the same.
//! 3. **Split** (14.2, `try_split_3d_cusp_edge`): the edge cut at each failing parameter
//!    strictly inside it (moved onto a knot within `1e-7` of the interval's length, the
//!    pin's snap), each piece's curve and NURBS pcurves cut to the piece
//!    ([`Draft::split_edge`](scx_brep::Draft::split_edge), then [`Curve::restrict`]); the
//!    new vertices keep the edge's accuracy. The pin's further cut of a piece's sharp ends
//!    (`split_sharp_ends`) is not ported yet (81 §52), nor the refit (14.3), which come with
//!    PF2083's next slices.
//!
//! **Certified on the check's questions** (as RP1 and RP2, not the pin's `GAP_SHARE`): an
//! edit is kept only when the body with it finishes and, on the edges it touched:
//!
//! - the curve check proves every test passes ([`CuspCause::StillFails`]): no failure and
//!   nothing undecided;
//! - no trim fails a shape test that passed before (the pin's `prev_ok && !trim_ok`); after a
//!   split every trim of the pieces passes (the pin certifies each piece's trims);
//! - the gaps ([`scx_check::edge_gaps`]: each edge against its faces, uses, vertices and own
//!   extent) leave no more findings and no more undecided gaps than the edge had: none at all
//!   after a split, whose new vertices and pieces the pin certifies outright.
//!
//! No accuracy is written but a split's copies of the edge's own, so none grows (the pin's
//! `count_grown_tolerances` guard holds by construction).
//!
//! **Retries.** The edits are the pin's ladder: each is tried only after the ones before it
//! were refused on the same edge. That is the pin's own fallback, declared as
//! [`Owed::PinRetry`] (RD78): an edge mended by an edit past the first one asked of it owes
//! it, recorded on the edge. The pin's refit ladders (targets, bridges, spans) join it with
//! the refit.

use std::sync::Arc;

use scx_brep::op::{Cx, Done, Report, Skipped, settle};
use scx_brep::{Brep, Changes, Draft, EdgeId, EdgeShape, Entity, FaceId, UseGeom};
use scx_check::{Finding, Findings, Undecided};
use scx_curve::{Curve, Curve2, ParamShift, ShapeTest};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_nurbs::{KnotVector, NurbsCurve};

use crate::error::{CuspCause, RepairCause, RepairDefect, RepairError};
use crate::heal::OnItemFailure;

/// The pin's snap of a split parameter onto a knot: within this share of the interval's
/// length (`try_split_3d_cusp_edge`'s `1e-7 * (hi - lo)`).
const KNOT_SNAP: f64 = 1e-7;

/// One item: an edge whose curve fails test 14, at these parameters.
struct Cusp {
    edge: EdgeId,
    at: Vec<f64>,
}

/// The edits of the ladder, in the pin's order.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Edit {
    Trim,
    Reparametrize,
    Split,
}

/// The items of `found` (each edge failing test 14, its parameters in order).
fn items(found: &Findings) -> Vec<Cusp> {
    let mut out: Vec<Cusp> = Vec::new();
    for f in &found.list {
        let Finding::CurveShape {
            edge,
            test: ShapeTest::Radius,
            at,
        } = *f
        else {
            continue;
        };
        match out.iter_mut().find(|c| c.edge == edge) {
            Some(c) => c.at.push(at),
            None => out.push(Cusp { edge, at: vec![at] }),
        }
    }
    out.sort_by_key(|c| c.edge);
    for c in &mut out {
        c.at.sort_by(f64::total_cmp);
        c.at.dedup();
    }
    out
}

/// The edge's NURBS curve and interval in `body`.
fn nurbs_of(body: &Brep, e: EdgeId) -> Option<(Arc<NurbsCurve<3>>, Extent1d)> {
    match body.edge(e)?.shape() {
        EdgeShape::Curve {
            curve: Curve::Nurbs(c),
            interval,
        } => Some((Arc::clone(c), *interval)),
        _ => None,
    }
}

/// `100` scaled zeros of `t`, the pin's `100 * t.scaled_zero()` margin on an interval's end.
fn margin(t: f64) -> f64 {
    100.0 * scx_num::math::EFF_ZERO_PARAM * (1.0 + t.abs())
}

/// Edit 1: the curve cut to the interval, where it runs past it.
fn trim(d: &mut Draft, body: &Brep, e: EdgeId) -> Option<Vec<EdgeId>> {
    let (c, ivl) = nurbs_of(body, e)?;
    let nat = c.domain();
    if !(ivl.min() > nat.min() + margin(ivl.min()) || ivl.max() < nat.max() - margin(ivl.max())) {
        return None;
    }
    let cut = Curve::Nurbs(c).restrict(ivl).ok()?;
    let g = d.edge_mut(e)?;
    g.shape = EdgeShape::Curve {
        curve: cut,
        interval: ivl,
    };
    Some(vec![e])
}

/// `c` on the parameter `shift` maps to (its knots moved; the order of distinct knots kept).
fn shifted(c: &NurbsCurve<3>, shift: ParamShift) -> Option<NurbsCurve<3>> {
    let knots: Vec<f64> = c.knots().iter().map(|&t| shift.apply(t)).collect();
    let kept = c
        .knots()
        .windows(2)
        .zip(knots.windows(2))
        .all(|(a, b)| matches!((a, b), ([a0, a1], [b0, b1]) if (a0 < a1) == (b0 < b1)));
    if !kept {
        return None;
    }
    let kv = KnotVector::new(c.knot_vector().degree(), knots).ok()?;
    NurbsCurve::new(kv, c.points().to_vec(), c.weights().map(<[f64]>::to_vec)).ok()
}

/// Edit 2: the edge and its pcurves on `[0, max(length, 1)]`, where its interval is shorter
/// than half that.
fn reparametrize(d: &mut Draft, body: &Brep, e: EdgeId) -> Option<Vec<EdgeId>> {
    let (c, ivl) = nurbs_of(body, e)?;
    // The target is a choice of scale, not a certificate (the pin reads a five-point
    // approximate length): the bracket to the zone is plenty.
    let zone = body.resolution().zone().mm();
    let len = c.length_bracket(ivl, zone).ok()?;
    let len = 0.5 * (len.lower + len.upper);
    if !(len.is_finite() && len > 0.0) {
        return None;
    }
    let target = len.max(1.0);
    if ivl.length() >= 0.5 * target {
        return None;
    }
    // t' = (t - lo) / ((hi - lo) / target)
    let shift = ParamShift::try_affine(-ivl.min(), ivl.length() / target)?;
    let base = if c.domain() == ivl {
        c
    } else {
        match Curve::Nurbs(c).restrict(ivl).ok()? {
            Curve::Nurbs(n) => n,
            _ => return None,
        }
    };
    let curve = Curve::Nurbs(Arc::new(shifted(&base, shift)?));
    let interval = shift.extent(ivl)?;
    let edge = body.edge(e)?;
    let mut uses = Vec::new();
    for u in edge.uses() {
        let face = u.face().id();
        let UseGeom::Pcurve {
            curve: pc,
            interval: over,
        } = u.geom()
        else {
            continue;
        };
        uses.push((
            face,
            u.sense(),
            pc.reparametrized(shift)?,
            shift.extent(*over)?,
        ));
    }
    let g = d.edge_mut(e)?;
    g.shape = EdgeShape::Curve { curve, interval };
    for (face, sense, pc, over) in uses {
        d.edit_face(face, |f| {
            for l in &mut f.loops {
                for u in &mut l.uses {
                    if u.edge == e && u.sense == sense {
                        u.geom = UseGeom::Pcurve {
                            curve: pc.clone(),
                            interval: over,
                        };
                    }
                }
            }
        })?;
    }
    Some(vec![e])
}

/// The split parameters of `at` on `c` over `ivl`: strictly inside, each moved onto a knot
/// within the pin's snap, distinct, in order.
fn split_params(c: &NurbsCurve<3>, ivl: Extent1d, at: &[f64]) -> Vec<f64> {
    let (lo, hi) = (ivl.min(), ivl.max());
    let zero = scx_num::math::EFF_ZERO_PARAM * (1.0 + lo.abs().max(hi.abs()));
    let mut out: Vec<f64> = Vec::new();
    for &tf in at {
        if !(tf.is_finite() && tf > lo + zero && tf < hi - zero) {
            continue;
        }
        let p = c
            .knots()
            .iter()
            .copied()
            .find(|&k| k > lo + zero && k < hi - zero && (k - tf).abs() <= KNOT_SNAP * (hi - lo))
            .unwrap_or(tf);
        if !out.iter().any(|&x| (x - p).abs() <= zero) {
            out.push(p);
        }
    }
    out.sort_by(f64::total_cmp);
    out
}

/// Edit 3: the edge cut at its failing parameters, each piece's curve and NURBS pcurves cut
/// to the piece.
fn split(d: &mut Draft, body: &Brep, cusp: &Cusp) -> Option<Vec<EdgeId>> {
    let (c, ivl) = nurbs_of(body, cusp.edge)?;
    let params = split_params(&c, ivl, &cusp.at);
    if params.is_empty() {
        return None;
    }
    // Cut from the last parameter down, so the edge keeps the first piece and each cut is
    // inside the edge's current interval.
    let mut pieces = vec![cusp.edge];
    for &t in params.iter().rev() {
        let (_, new) = d.split_edge(cusp.edge, t).ok()?;
        pieces.push(new);
    }
    let curve = Curve::Nurbs(c);
    for &p in &pieces {
        let (interval, faces) = {
            let ed = d.edge(p)?;
            let Some(EdgeShape::Curve { interval, .. }) = ed.shape() else {
                return None;
            };
            let mut faces: Vec<FaceId> = ed.uses().flatten().map(|u| u.face().id()).collect();
            faces.sort_unstable();
            faces.dedup();
            (*interval, faces)
        };
        let cut = curve.restrict(interval).ok()?;
        let g = d.edge_mut(p)?;
        g.shape = EdgeShape::Curve {
            curve: cut,
            interval,
        };
        for face in faces {
            let mut ok = true;
            d.edit_face(face, |f| {
                for l in &mut f.loops {
                    for u in &mut l.uses {
                        if u.edge != p {
                            continue;
                        }
                        if let UseGeom::Pcurve {
                            curve: pc @ Curve2::Nurbs(_),
                            interval: over,
                        } = &mut u.geom
                        {
                            match pc.restrict(*over) {
                                Ok(cut) => *pc = cut,
                                Err(_) => ok = false,
                            }
                        }
                    }
                }
            })?;
            if !ok {
                return None;
            }
        }
    }
    Some(pieces)
}

/// The trim shape failures of `found` on `edges`, as `(face, edge)` pairs.
fn trim_faults(found: &Findings, edges: &[EdgeId]) -> Vec<(FaceId, EdgeId)> {
    let mut out: Vec<_> = found
        .list
        .iter()
        .filter_map(|f| match *f {
            Finding::TrimShape { face, edge, .. } if edges.contains(&edge) => Some((face, edge)),
            _ => None,
        })
        .collect();
    out.sort_unstable();
    out.dedup();
    out
}

/// What the edge read before any edit: its trims' shape failures and its gaps' counts.
struct Before {
    trims: Vec<(FaceId, EdgeId)>,
    gaps: (usize, usize),
}

/// Whether `trial`, the body with an edit of `edit` that touched `touched`, passes the
/// check's questions (module docs); the cause where it does not.
fn certify(
    trial: &Brep,
    cusp: &Cusp,
    edit: Edit,
    touched: &[EdgeId],
    before: &Before,
    cx: &mut Cx<'_>,
    work: &mut u64,
) -> Result<Result<(), CuspCause>, RepairError> {
    let shapes = scx_check::shapes(trial, touched, cx).map_err(checked)?;
    *work = work.saturating_add(shapes.spent.work);
    let curve_open = shapes
        .list
        .iter()
        .any(|f| matches!(f, Finding::CurveShape { .. }))
        || shapes
            .undecided
            .iter()
            .any(|u| matches!(u, Undecided::CurveShape { .. }));
    if curve_open {
        return Ok(Err(CuspCause::StillFails { edge: cusp.edge }));
    }
    let trims = trim_faults(&shapes, touched);
    let trims_ok = if edit == Edit::Split {
        trims.is_empty()
    } else {
        trims.iter().all(|t| before.trims.contains(t))
    };
    if !trims_ok {
        return Ok(Err(CuspCause::TrimFails { edge: cusp.edge }));
    }
    let gaps = scx_check::edge_gaps(trial, touched, cx).map_err(checked)?;
    *work = work.saturating_add(gaps.spent.work);
    let (n, u) = (gaps.list.len(), gaps.undecided.len());
    let gaps_ok = if edit == Edit::Split {
        n == 0 && u == 0
    } else {
        n <= before.gaps.0 && u <= before.gaps.1
    };
    if !gaps_ok {
        return Ok(Err(CuspCause::NotCertified { edge: cusp.edge }));
    }
    Ok(Ok(()))
}

fn checked(e: scx_check::CheckError) -> RepairError {
    match e {
        scx_check::CheckError::Exhausted { .. } => RepairError::Exhausted { item: 0, work: 0 },
        _ => RepairError::Cancelled,
    }
}

/// Every edge of `body` whose curve fails test 14 mended by the first certified exact edit
/// (see the [module](self)).
///
/// # Errors
///
/// - [`RepairCause::OtherDocument`] for a body finished under another resolution;
/// - the first edge's [`RepairCause::Cusps`] under [`OnItemFailure::Stop`], every one
///   under [`OnItemFailure::Collect`] ([`RepairError::Items`]); under
///   [`OnItemFailure::Skip`] none;
/// - [`RepairError::Exhausted`] when a check's budget runs out, [`RepairError::Cancelled`]
///   when `cx.stop` is set;
/// - [`RepairError::Defect`] when the draft of kept edits does not finish: a bug.
pub fn heal_cusps(
    body: &Brep,
    on_failure: OnItemFailure,
    cx: &mut Cx<'_>,
) -> Result<Done<CuspCause>, RepairError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(RepairError::Cause(RepairCause::OtherDocument));
    }
    cx.stop.check().map_err(|_| RepairError::Cancelled)?;
    let mark = cx.scratch.owed_mark();
    let found = scx_check::shapes(body, &[], cx).map_err(checked)?;
    let mut work = found.spent.work;
    let items = items(&found);
    let mut d = body.edit();
    let mut cur = body.clone();
    let mut mended = false;
    let mut failed: Vec<Skipped<CuspCause>> = Vec::new();
    for (item, cusp) in items.iter().enumerate() {
        cx.stop.check().map_err(|_| RepairError::Cancelled)?;
        let gaps = scx_check::edge_gaps(&cur, &[cusp.edge], cx).map_err(checked)?;
        work = work.saturating_add(gaps.spent.work);
        let before = Before {
            trims: trim_faults(&found, &[cusp.edge]),
            gaps: (gaps.list.len(), gaps.undecided.len()),
        };
        let mut cause = CuspCause::NotCertified { edge: cusp.edge };
        let mut asked = 0usize;
        let mut kept = None;
        // The pin's ladder (RD78): each edit only after the ones before it are refused.
        for edit in [Edit::Trim, Edit::Reparametrize, Edit::Split] {
            let mut trial = d.clone();
            let touched = match edit {
                Edit::Trim => trim(&mut trial, &cur, cusp.edge),
                Edit::Reparametrize => reparametrize(&mut trial, &cur, cusp.edge),
                Edit::Split => split(&mut trial, &cur, cusp),
            };
            let Some(touched) = touched else {
                continue;
            };
            asked += 1;
            let tb = match trial.clone().finish(cx.doc) {
                Ok((tb, _)) => tb,
                Err(u) => {
                    cause = CuspCause::Finish {
                        edge: cusp.edge,
                        cause: Box::new(u.cause),
                    };
                    continue;
                }
            };
            match certify(&tb, cusp, edit, &touched, &before, cx, &mut work)? {
                Ok(()) => {
                    kept = Some((trial, tb));
                    break;
                }
                Err(c) => cause = c,
            }
        }
        if let Some((trial, tb)) = kept {
            if asked > 1 {
                // an edit past the first one asked: the pin's fallback ran (RD78)
                cx.scratch
                    .owe(Owed::PinRetry, Some(Entity::Edge(cusp.edge)));
            }
            d = trial;
            cur = tb;
            mended = true;
            continue;
        }
        if on_failure == OnItemFailure::Stop {
            return Err(RepairError::Cause(RepairCause::Cusps(cause)));
        }
        failed.push(Skipped {
            item,
            round: 1,
            cause,
        });
    }
    if on_failure == OnItemFailure::Collect && !failed.is_empty() {
        return Err(RepairError::Items(
            failed
                .into_iter()
                .map(|s| Skipped {
                    item: s.item,
                    round: s.round,
                    cause: RepairCause::Cusps(s.cause),
                })
                .collect(),
        ));
    }
    if !mended {
        let report = Report::new(Vec::new(), failed, Vec::new(), work);
        return Ok(Done::new(body.clone(), Changes::default(), report));
    }
    let (mut out, changes) = d
        .finish(cx.doc)
        .map_err(|u| RepairError::Defect(RepairDefect::Finish(Box::new(u.cause))))?;
    let warnings = settle(&mut out, cx.scratch, mark);
    let report = Report::new(warnings, failed, Vec::new(), work);
    Ok(Done::new(out, changes, report))
}
