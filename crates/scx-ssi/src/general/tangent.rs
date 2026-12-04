// Written for solidcorex. Apache-2.0.
//! The pin's tangent curve pass (`tangent_curves::find_tangent_curves`, the SolidCraft
//! fork's `SmSurfaceIntersector::FindTangentCurves`), for a pair [`intersect`](super::intersect)
//! refuses at a valley: the curves along which the two surfaces touch.
//!
//! 1. The seeds are the survey's valleys, of whole pairs and inside them (the pin seeds from the node pairs its interior search
//!    skipped for parallel normals, and from the ends of its marched curves where the normals
//!    are within a degree: here the march runs after the pass, on what is left). A seed more
//!    than a hundredth of the model size from the other surface, or whose normals are more than
//!    10 degrees apart, is passed over; one on a curve found already too.
//! 2. Each is solved to a contact point ([`Tracer::solve_free`]) and probed for the directions
//!    the contact goes on in ([`Tracer::probe`]). One or two directions: a curve through it,
//!    marched both ways ([`Tracer::march`]) until it closes or reaches the rim.
//! 3. Each curve's spans are refined, up to 12 passes, until the cubic Hermite's middle is
//!    within half the coincidence of a contact solved on the plane across it, in space and on
//!    both surfaces.
//! 4. The rest of the pair is the survey's, away from the pieces the curves run through
//!    ([`Candidates::leave_found`](super::Candidates::leave_found)); a touch of it on a curve
//!    is that curve's (the pin drops the points along a tangent curve).
//!
//! There is no answer, and the refusal stands, where a valley is on no curve, where a curve
//! ends inside both extents, where tangent branches meet at a point (more than two
//! directions), where the rest refuses, and where a curve of the rest runs along a tangent one.
//! The pin's crossing branches through contact points where the surfaces touch with two
//! crossing curves (the tracer's crossing mode) are not ported: such a contact is a valley on
//! no curve. The answer is sampled and owes [`Owed::TangentTrace`].

pub(super) mod tracer;

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::math::EFF_ZERO_SQRT;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use self::tracer::{Contact, Tracer, near_poly, tangents, uv_velocity};
use super::loops::{CriticalKind, Loops, Survey};
use super::march::{Through, hermite_branch, span_length};
use super::rim_curves::{on_branch, runs_through};
use super::rims::Cut;
use super::traced::{Certificate, CurveBound, End, Ends, OnSurface, Rim, Traced};
use super::{key, surveyed};
use crate::error::SsiError;

/// A traced curve (the pin's `NewCurve` in its tangent mode).
struct Run {
    pts: Vec<Contact>,
    closed: bool,
    /// The second normal's orientation relative to the first along it.
    sign: f64,
}

/// Where `s[0]` over `e[0]` meets `s[1]` over `e[1]`, from the tangent curve pass first (module
/// docs). `None` where this gives no answer. Either order of the operands gives the same bits.
///
/// # Errors
///
/// [`SsiError::Budget`] when `budget` runs out, [`SsiError::Stopped`] when `stop` is set.
pub(super) fn trace(
    [a, b]: [&Surface; 2],
    [ae, be]: [&Extent2d; 2],
    acc: [Accuracy; 2],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Traced, Owed)>, SsiError> {
    let swap = key(b, be) < key(a, ae);
    let [acc_a, acc_b] = acc;
    let (s, e, acc) = if swap {
        ([b, a], [be, ae], [acc_b, acc_a])
    } else {
        ([a, b], [ae, be], acc)
    };
    match answer(s, e, acc, res, swap, budget, stop) {
        Ok(t) => Ok(Some((t, Owed::TangentTrace))),
        Err(Cut::Undecided) => Ok(None),
        Err(Cut::End(e)) => Err(e),
    }
}

/// Budget and stop pass; any other refusal is no answer here.
fn cut(e: SsiError) -> Cut {
    match e {
        SsiError::Budget(_) | SsiError::Stopped => Cut::End(e),
        _ => Cut::Undecided,
    }
}

/// The answer in the operands' order `s` (the caller's the other way round with `swap`).
fn answer(
    s: [&Surface; 2],
    e: [&Extent2d; 2],
    acc: [Accuracy; 2],
    res: Resolution,
    swap: bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Traced, Cut> {
    let ([a, b], [ae, be]) = (s, e);
    let mut survey = Survey::new(a, ae, b, be, acc, res, budget, stop).map_err(cut)?;
    // The valleys: the survey's whole-pair ones and those its plans found inside a pair.
    let mut valleys = survey.valleys(budget, stop).map_err(cut)?;
    for plan in survey.plans(budget, stop).map_err(cut)? {
        if let Loops::Critical { points, .. } = plan.loops {
            valleys.extend(
                points
                    .into_iter()
                    .filter(|c| matches!(c.kind, CriticalKind::Valley { .. })),
            );
        }
    }
    if valleys.is_empty() {
        return Err(Cut::Undecided);
    }
    let found = survey.candidates();
    let tol = found.tolerance();
    // The pin's model size: the smaller of the two surfaces' top boxes' diagonals.
    let size = match (found.piece_of_a(*ae), found.piece_of_b(*be)) {
        (Some(pa), Some(pb)) => pa.bbox.size().length().min(pb.bbox.size().length()),
        _ => return Err(Cut::Undecided),
    };
    if !(size > 0.0 && size.is_finite()) {
        return Err(Cut::Undecided);
    }
    let mut tr = Tracer::new(s, [*ae, *be], tol, size);
    let seeds: Vec<[f64; 4]> = valleys
        .iter()
        .map(|c| {
            let [p, q] = c.uv;
            [p.x, p.y, q.x, q.y]
        })
        .collect();
    let runs = runs(&mut tr, &seeds, tol, size, budget, stop)?;
    // Every valley is on a curve the pass traced.
    let reach = node_reach(tol, size);
    for c in &valleys {
        if !runs.iter().any(|r| near_poly(c.point, &r.pts, reach)) {
            return Err(Cut::Undecided);
        }
    }
    let mut out = Traced::default();
    for mut r in runs {
        tr.sign = r.sign;
        let Some(bound) = refine(&tr, &mut r, tol, budget, stop)? else {
            return Err(Cut::Undecided);
        };
        let length: f64 = r
            .pts
            .windows(2)
            .map(|w| match w {
                [p, q] => (q.p - p.p).length(),
                _ => 0.0,
            })
            .sum();
        // The pin's: a curve shorter than ten tolerances is none.
        if length < 10.0 * tol {
            continue;
        }
        out.branches.push(branch(&tr, &r, e, bound, swap)?);
    }
    // The rest: the survey's, away from the pieces the curves run through.
    let lines: Vec<(Curve, Extent1d)> = out
        .branches
        .iter()
        .filter_map(|b| {
            let (lo, hi) = b.curve.knot_vector().ends();
            Some((Curve::Nurbs(Arc::clone(&b.curve)), Extent1d::new(lo, hi)?))
        })
        .collect();
    if lines.len() != out.branches.len() {
        return Err(Cut::Undecided);
    }
    let met = |pair: &super::pieces::PiecePair, _flat: bool| {
        let at = pair.region();
        lines
            .iter()
            .any(|(c, over)| runs_through(c, *over, &at, tol))
    };
    survey
        .candidates_mut()
        .leave_found(&met, budget, stop)
        .map_err(cut)?;
    let rest = surveyed(a, ae, b, be, &survey, swap, budget, stop).map_err(cut)?;
    for r in &rest.branches {
        let (lo, hi) = r.curve.knot_vector().ends();
        let mid = Curve::Nurbs(Arc::clone(&r.curve)).point(0.5 * (lo + hi));
        if on_branch(mid, &out.branches, tol, budget, stop)? {
            return Err(Cut::Undecided);
        }
    }
    let mut touches = Vec::with_capacity(rest.touches.len());
    for t in rest.touches {
        if !on_branch(t.point, &out.branches, reach, budget, stop)? {
            touches.push(t);
        }
    }
    out.branches.extend(rest.branches);
    out.nodes = rest.nodes;
    out.touches = touches;
    out.coincident = rest.coincident;
    Ok(out)
}

/// How far apart two contact points may lie and be one contact, and a contact from a curve
/// and lie on it (the pin's `node_reach`, its `near_tol`): a hundred tolerances or `1e-4` of
/// the model size, the larger.
fn node_reach(tol: f64, size: f64) -> f64 {
    (100.0 * tol).max(1e-4 * size)
}

/// The curves traced from `seeds` (the seed loop of the pin's `find_tangent_curves`).
fn runs(
    tr: &mut Tracer<'_>,
    seeds: &[[f64; 4]],
    tol: f64,
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Run>, Cut> {
    let reach = node_reach(tol, size);
    let mut runs: Vec<Run> = Vec::new();
    let mut contacts: Vec<Point3> = Vec::new();
    for &x in seeds {
        budget.charge(1).map_err(|e| Cut::End(e.into()))?;
        stop.check().map_err(|e| Cut::End(e.into()))?;
        let [u, v, s, t] = x;
        let (ua, ub) = (Point2::new(u, v), Point2::new(s, t));
        let (Some(e1), Some(e2)) = (tr.eval(0, ua), tr.eval(1, ub)) else {
            continue;
        };
        // The pin's: a hundredth of the model size, normals within 10 degrees.
        if (e1.p - e2.p).length() > 0.01 * size {
            continue;
        }
        let cos = e1.n.dot(e2.n);
        if cos.abs() < fmath::cosd(10.0) {
            continue;
        }
        tr.sign = if cos < 0.0 { -1.0 } else { 1.0 };
        let mid = e1.p + (e2.p - e1.p) * 0.5;
        if runs.iter().any(|r| near_poly(mid, &r.pts, reach)) {
            continue;
        }
        let Some(p) = tr.solve_free(x) else {
            continue;
        };
        if runs.iter().any(|r| near_poly(p.p, &r.pts, reach))
            || contacts.iter().any(|&c| (c - p.p).length() < reach)
        {
            continue;
        }
        contacts.push(p.p);
        // `None`: the surfaces coincide about `p`, which is no tangent curve; seeds elsewhere
        // may still give one. No direction: a touch, or a contact crossing branches meet at
        // (the crossing mode, not ported).
        let Some(dirs) = tr.probe(&p) else {
            continue;
        };
        let (d0, d1) = match dirs.as_slice() {
            [] => continue,
            [d] => (*d, -*d),
            [d, e] => (*d, *e),
            // Tangent branches meeting at `p`: no node of this kind is answered.
            _ => return Err(Cut::Undecided),
        };
        let (fwd, closed) = tr.march(&p, d0, &p, budget, stop).map_err(Cut::End)?;
        let bwd = if closed {
            Vec::new()
        } else {
            tr.march(&p, d1, &p, budget, stop).map_err(Cut::End)?.0
        };
        let mut pts: Vec<Contact> = bwd.into_iter().rev().collect();
        pts.push(p);
        pts.extend(fwd);
        if pts.len() < 3 {
            continue;
        }
        runs.push(Run {
            pts,
            closed,
            sign: tr.sign,
        });
    }
    Ok(runs)
}

/// The middle of span `i` of `r` against the contact solved on the plane across it: the
/// contact and the largest distance from it of the cubic Hermite's middle, in space and on
/// each surface (the span the branch is built with: `span_length`'s parameter). `None` where
/// the span is not tested (shorter than ten tolerances, or no contact near its middle).
fn span_middle(
    tr: &Tracer<'_>,
    r: &Run,
    tan: &[Vec3],
    fd: &[[f64; 4]],
    i: usize,
    tol: f64,
) -> Option<(Contact, f64)> {
    let (a, b) = (r.pts.get(i)?, r.pts.get(i + 1)?);
    let (ta, tb) = (*tan.get(i)?, *tan.get(i + 1)?);
    let chord = (b.p - a.p).length();
    // The pin's: spans shorter than ten tolerances are not refined.
    if chord < 10.0 * tol {
        return None;
    }
    let h = span_length(a.p, ta, b.p, tb);
    let hm = a.p + (b.p - a.p) * 0.5 + (ta - tb) * (h / 8.0);
    let t = (b.p - a.p) * (1.0 / chord);
    let [a0, a1, a2, a3] = a.x;
    let [b0, b1, b2, b3] = b.x;
    let xg = [
        0.5 * (a0 + b0),
        0.5 * (a1 + b1),
        0.5 * (a2 + b2),
        0.5 * (a3 + b3),
    ];
    let q = tr.solve_on_plane(xg, hm, t)?;
    // The pin's: a contact more than a quarter of the span from the middle is not its.
    if (q.p - hm).length() > 0.25 * chord {
        return None;
    }
    let mut err = (q.p - hm).length();
    let (va, vb) = (
        uv_velocity(tr, &r.pts, tan, fd, i)?,
        uv_velocity(tr, &r.pts, tan, fd, i + 1)?,
    );
    let (ua, ub) = (a.uv(), b.uv());
    for k in 0..2 {
        let (Some(&p), Some(&q2), Some(&dp), Some(&dq)) =
            (ua.get(k), ub.get(k), va.get(k), vb.get(k))
        else {
            continue;
        };
        let um = p + (q2 - p) * 0.5 + (dp - dq) * (h / 8.0);
        if let Some(em) = tr.eval(k, um) {
            err = err.max((em.p - q.p).length());
        }
    }
    Some((q, err))
}

/// The pin's refinement of a curve's spans (up to 12 passes, 6000 points): a span whose
/// middle is more than half the tolerance from the contact there gets that contact as a
/// vertex. The largest distance of a tested middle, and of a vertex's two surface points, in
/// the last pass: what the curve is sampled to be within of both surfaces. `None` where
/// no curve is left.
fn refine(
    tr: &Tracer<'_>,
    r: &mut Run,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, Cut> {
    let mut worst = 0.0_f64;
    for pass in 0..=12 {
        stop.check().map_err(|e| Cut::End(e.into()))?;
        let Some((tan, fd)) = tangents(&r.pts, r.closed) else {
            return Ok(None);
        };
        // The 13th pass only measures what the 12th left.
        let split = pass < 12;
        let mut refined: Vec<Contact> = Vec::with_capacity(r.pts.len());
        let mut inserted = false;
        worst = 0.0;
        for i in 0..r.pts.len().saturating_sub(1) {
            budget.charge(1).map_err(|e| Cut::End(e.into()))?;
            let Some(&a) = r.pts.get(i) else { break };
            refined.push(a);
            let Some((q, err)) = span_middle(tr, r, &tan, &fd, i, tol) else {
                continue;
            };
            if err <= 0.5 * tol || !split || r.pts.len() + refined.len() > 6000 {
                worst = worst.max(err);
                continue;
            }
            refined.push(q);
            inserted = true;
        }
        if let Some(&last) = r.pts.last() {
            refined.push(last);
        }
        r.pts = refined;
        if !inserted {
            break;
        }
    }
    let gaps = r.pts.iter().fold(0.0_f64, |m, p| m.max(p.gap));
    Ok(Some(worst.max(gaps)))
}

/// Which extent's rim the point `x` is on, in the operands' order.
fn rim_at(tr_e: [&Extent2d; 2], c: &Contact) -> Option<Rim> {
    let on = |e: &Extent2d, uv| {
        e.is_point_on_boundary(uv, EFF_ZERO_SQRT * e.max_dimension())
            .0
    };
    let [ua, ub] = c.uv();
    match (on(tr_e[0], ua), on(tr_e[1], ub)) {
        (true, true) => Some(Rim::Both),
        (true, false) => Some(Rim::A),
        (false, true) => Some(Rim::B),
        (false, false) => None,
    }
}

/// A traced curve as a branch: the cubic Hermite through its points with their tangents and
/// uv velocities, sampled within `bound` of both surfaces.
fn branch(
    tr: &Tracer<'_>,
    r: &Run,
    e: [&Extent2d; 2],
    bound: f64,
    swap: bool,
) -> Result<super::traced::Branch, Cut> {
    let (tan, fd) = tangents(&r.pts, r.closed).ok_or(Cut::Undecided)?;
    let mut pts: Vec<Through> = Vec::with_capacity(r.pts.len());
    for (i, (c, &t)) in r.pts.iter().zip(&tan).enumerate() {
        let vel = uv_velocity(tr, &r.pts, &tan, &fd, i).ok_or(Cut::Undecided)?;
        pts.push((c.p, c.uv(), t, vel));
    }
    let ends = if r.closed {
        [End::Rim(Rim::Both); 2]
    } else {
        let (Some(first), Some(last)) = (r.pts.first(), r.pts.last()) else {
            return Err(Cut::Undecided);
        };
        let start = rim_at(e, first).ok_or(Cut::Undecided)?;
        let end = rim_at(e, last).ok_or(Cut::Undecided)?;
        [End::Rim(start), End::Rim(end)]
    };
    let within = Length::from_mm(bound);
    let certificate = Certificate {
        curve: CurveBound::ToSurfaces(within),
        on_surface: [OnSurface::Within(within); 2],
    };
    let b = hermite_branch(&pts, ends, r.closed, certificate, swap).map_err(cut)?;
    debug_assert_eq!(r.closed, b.ends == Ends::Closed);
    Ok(b)
}
