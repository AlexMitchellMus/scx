// Written for solidcorex. Apache-2.0.
//! The intersection of two NURBS patches one of whose sides lies along the other, or touches
//! it (row PF693): the pin's answer from `find_boundary_start_points_under` and
//! `find_interior_curves`, for a pair the survey refuses.
//!
//! 1. [`rims`] finds the stretches of the sides that lie along the other patch, and the points
//!    where a side meets it.
//! 2. Each such point is a touch, or the start of a curve ([`only_touches`]). Where there are
//!    starts alone, the curves are marched from them (the pin traces from its boundary start
//!    points before it searches the interior).
//! 3. The search of the rest is the survey's, over the parts of its pairs away from what is
//!    found ([`Candidates::leave_found`](super::Candidates::leave_found)). As in the pin it
//!    does not run after a stretch along which the surfaces coincide, unless a start is left.
//!
//! There is no answer, and the survey's refusal stands, when a side could not be decided, when
//! there is no stretch, touch or start, when a start is on no curve found, when a marched
//! curve runs along a stretch, and when the search of the rest refuses.
//!
//! Patches that share a region beside a stretch ([`region`](super::region)) have it in
//! [`Traced::coincident`], and the stretches round it are no curves.
//!
//! The answer is sampled, and owes `Owed::BoundaryCurve`, or `Owed::CoincidentPatches` with a
//! shared region: the stretches are ranges a search
//! gives, a stretch's kind is read at one point, a touch is told from a start by steps, and the
//! strip beside what is found is not searched.

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::math::EFF_ZERO_SQRT;
use scx_num::units::{Accuracy, Length, Resolution, coincident};
use scx_num::vector3d::Point3;
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{Aim, Surface, point_curve_gap};

use super::loops::{Seed, Site, Survey};
use super::march::march;
use super::net::{Net, up};
use super::pieces::PiecePair;
use super::region::Region;
use super::rim_point::only_touches;
use super::rims::{Cut, Kind, RimPoint, Stretch, StretchEnd, normal, on_stretch, ordered, rims};
use super::shared::{line_on, slope};
use super::traced::{
    Branch, Certificate, CurveBound, End, Ends, OnSurface, Rim, SharedRegion, Touch, Traced,
};
use super::{key, surveyed};
use crate::error::SsiError;

/// Where `s[0]` over `e[0]` meets `s[1]` over `e[1]`, from their sides first (module docs).
/// `None` where this gives no answer. Either order of the operands gives the same bits.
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
    // A closed-form surface is worked as its exact image over its extent, whose sides are
    // the iso curves the pin's surface gives as its boundary curves; the image's rounding is
    // added to what is found on it ([`widened`]).
    let images = [(a, ae), (b, be)].map(|(s, e)| image(s, e));
    let [a, b] = [(a, &images[0]), (b, &images[1])].map(|(s, i)| i.as_ref().map_or(s, |(n, _)| n));
    let swap = key(b, be) < key(a, ae);
    let order = usize::from(swap);
    let pair = Pair {
        s: ordered(order, [a, b]),
        e: ordered(order, [ae, be]),
        acc: ordered(order, acc),
        res,
        tol: coincident(res, acc[0], acc[1]).mm(),
        swap,
    };
    match pair.answer(budget, stop) {
        Ok((t, owed)) => Ok(Some((widened(t, images.map(|i| i.map(|(_, d)| d))), owed))),
        Err(Cut::Undecided) => Ok(None),
        Err(Cut::End(e)) => Err(e),
    }
}

/// A closed-form surface over `e` as its exact NURBS image in the same uv
/// ([`Surface::to_nurbs`]), with a bound of the distance between the image's point and the
/// surface's at every uv of `e` (the largest `delta` of [`Net::of`] over the image's spans);
/// `None` for a NURBS or procedural surface, and where either cannot be had.
fn image(s: &Surface, e: &Extent2d) -> Option<(Surface, f64)> {
    if matches!(s, Surface::Nurbs(_) | Surface::Procedural(_)) {
        return None;
    }
    let n = s.to_nurbs(e).ok()?;
    let cuts = |axis: ParamAxis| {
        let mut k: Vec<f64> = n.knots(axis).to_vec();
        k.dedup();
        k
    };
    let (us, vs) = (cuts(ParamAxis::U), cuts(ParamAxis::V));
    let mut delta = 0.0_f64;
    for u in us.windows(2) {
        for v in vs.windows(2) {
            let (&[u0, u1], &[v0, v1]) = (u, v) else {
                return None;
            };
            let span = Extent2d::from_bounds(u0, v0, u1, v1)?;
            delta = delta.max(Net::of(s, &span)?.delta);
        }
    }
    Some((Surface::Nurbs(Arc::new(n)), delta))
}

/// `t`, found on the closed forms' images, as it holds of the surfaces: each branch's curve bound,
/// and its pcurve's on a closed form, grown by that image's `delta` (in the caller's order).
fn widened(mut t: Traced, delta: [Option<f64>; 2]) -> Traced {
    let far = delta.iter().flatten().fold(0.0_f64, |m, d| m.max(*d));
    if far == 0.0 {
        return t;
    }
    let grow = |l: Length, d: f64| Length::from_mm(up(l.mm() + d));
    for b in &mut t.branches {
        let c = &mut b.certificate;
        c.curve = match c.curve {
            CurveBound::ToIntersection(l) => CurveBound::ToIntersection(grow(l, far)),
            CurveBound::ToSurfaces(l) => CurveBound::ToSurfaces(grow(l, far)),
        };
        for (on, d) in c.on_surface.iter_mut().zip(delta) {
            if let Some(d) = d {
                *on = OnSurface::Within(match *on {
                    OnSurface::Within(l) => grow(l, d),
                    OnSurface::Exact => Length::from_mm(up(d)),
                });
            }
        }
    }
    t
}

/// The two patches in the one order they are worked in; `swap` when it is not the caller's.
struct Pair<'s> {
    s: [&'s Surface; 2],
    e: [&'s Extent2d; 2],
    acc: [Accuracy; 2],
    res: Resolution,
    /// The pair's coincidence: a side within it of the other patch lies on it.
    tol: f64,
    swap: bool,
}

impl Pair<'_> {
    /// `pair`, given in this order, in the caller's, or the other way about.
    fn turned<T>(&self, pair: [T; 2]) -> [T; 2] {
        ordered(usize::from(self.swap), pair)
    }

    fn answer(&self, budget: &mut Budget, stop: &Stop) -> Result<(Traced, Owed), Cut> {
        let tol = self.tol;
        let mut found = rims(self.s, self.e, self.res, Length::from_mm(tol), budget, stop)
            .map_err(Cut::End)?
            .filter(|r| r.undecided.is_empty())
            .ok_or(Cut::Undecided)?;
        // Every stretch is left out of the search; those round a shared region are no curves.
        let beside = found.stretches.clone();
        let region = Region::of(self.s, self.e, &found.stretches, self.res, budget, stop)?;
        if let Some(r) = &region {
            found.stretches = r.others(found.stretches);
        }
        let (mut touches, mut starts) = (Vec::new(), Vec::new());
        for p in &found.points {
            if only_touches(self.s, self.e, p, tol, budget, stop)? {
                touches.push(self.touch(p));
            } else {
                starts.push(*p);
            }
        }
        // With starts alone the curves are marched from them first, as the pin traces from its
        // boundary start points before it searches the interior.
        let lone = region.is_none() && found.stretches.is_empty() && touches.is_empty();
        if lone && starts.is_empty() {
            return Err(Cut::Undecided);
        }
        let mut out = Traced::default();
        let ends_search = found.stretches.iter().any(|s| s.kind == Kind::Coincident);
        if region.is_some() || !ends_search || !starts.is_empty() {
            let from = if lone { starts.as_slice() } else { &[] };
            out = self.rest(
                &found.stretches,
                &touches,
                from,
                region.as_ref(),
                budget,
                stop,
            )?;
        }
        for b in &out.branches {
            let mid = b.curve_at_middle();
            if on_stretch(mid, &beside, tol, budget, stop)? {
                return Err(Cut::Undecided);
            }
        }
        for p in &starts {
            if !on_branch(p.point, &out.branches, tol, budget, stop)? {
                return Err(Cut::Undecided);
            }
        }
        let mut kept = Vec::new();
        for t in out.touches {
            if !on_stretch(t.point, &beside, tol, budget, stop)? {
                kept.push(t);
            }
        }
        for t in touches {
            let again = kept.iter().any(|k| (k.point - t.point).length() <= tol);
            if !again && !on_branch(t.point, &out.branches, tol, budget, stop)? {
                kept.push(t);
            }
        }
        out.touches = kept;
        for s in &found.stretches {
            out.branches.push(self.branch(s).ok_or(Cut::Undecided)?);
        }
        let Some(r) = region else {
            return Ok((out, Owed::BoundaryCurve));
        };
        let at = r.at.into_iter().map(|uv| self.turned(uv)).collect();
        out.coincident.push(SharedRegion::InBothFaces(at));
        Ok((out, Owed::CoincidentPatches))
    }

    /// The survey's answer over the parts of its pairs away from what is found, after the
    /// curves marched from `starts` (the pin's trace from its boundary start points), which
    /// are found too.
    fn rest(
        &self,
        stretches: &[Stretch],
        touches: &[Touch],
        starts: &[RimPoint],
        region: Option<&Region<'_>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Traced, Cut> {
        let ([a, b], [ae, be]) = (self.s, self.e);
        let tol = self.tol;
        let mut survey =
            Survey::new(a, ae, b, be, self.acc, self.res, budget, stop).map_err(Cut::End)?;
        let traced = self.marched(&survey, starts, budget, stop)?;
        let lines: Vec<(Curve, Extent1d)> = traced
            .branches
            .iter()
            .filter_map(|b| {
                let (lo, hi) = b.curve.knot_vector().ends();
                Some((Curve::Nurbs(Arc::clone(&b.curve)), Extent1d::new(lo, hi)?))
            })
            .collect();
        if lines.len() != traced.branches.len() {
            return Err(Cut::Undecided);
        }
        let met = |pair: &PiecePair, flat: bool| {
            let at = pair.region();
            touches.iter().any(|t| at.contains_point(t.point, tol))
                || stretches
                    .iter()
                    .any(|s| runs_through(&s.curve, s.over, &at, tol))
                || lines
                    .iter()
                    .any(|(c, over)| runs_through(c, *over, &at, tol))
                || region.is_some_and(|r| !flat || r.is_shared(pair))
        };
        survey
            .candidates_mut()
            .leave_found(&met, budget, stop)
            .map_err(Cut::End)?;
        let mut out =
            surveyed(a, ae, b, be, &survey, self.swap, budget, stop).map_err(|e| match e {
                SsiError::Budget(_) | SsiError::Stopped => Cut::End(e),
                _ => Cut::Undecided,
            })?;
        // A curve the search finds again beside one marched from a start is that curve.
        for b in &out.branches {
            if on_branch(b.curve_at_middle(), &traced.branches, tol, budget, stop)? {
                return Err(Cut::Undecided);
            }
        }
        out.branches.extend(traced.branches);
        out.nodes.extend(traced.nodes);
        Ok(out)
    }

    /// The curves marched from `starts` over the whole patches, by the survey's coincidence
    /// and resolution; nothing without starts.
    fn marched(
        &self,
        survey: &Survey<'_>,
        starts: &[RimPoint],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Traced, Cut> {
        if starts.is_empty() {
            return Ok(Traced::default());
        }
        let seeds: Vec<Seed> = starts
            .iter()
            .map(|p| {
                let (surface, side) = p.on;
                Seed::found(p.point, p.uv, Site::Edge { surface, side })
            })
            .collect();
        let found = survey.candidates();
        let m = march(
            self.s,
            self.e,
            &seeds,
            &[],
            found.tolerance(),
            found.floor(),
            self.swap,
            budget,
            stop,
        )
        .map_err(|e| match e {
            SsiError::Budget(_) | SsiError::Stopped => Cut::End(e),
            _ => Cut::Undecided,
        })?;
        Ok(Traced {
            branches: m.branches,
            nodes: m.nodes,
            ..Traced::default()
        })
    }

    /// A touch: midway between the side's point and the other surface's.
    fn touch(&self, p: &RimPoint) -> Touch {
        let [a, b] = self.s;
        let [ua, ub] = p.uv;
        let (pa, pb) = (a.point(ua), b.point(ub));
        Touch {
            point: pa + (pb - pa) * 0.5,
            uv: self.turned(p.uv),
        }
    }

    /// A stretch as a curve of the answer.
    fn branch(&self, s: &Stretch) -> Option<Branch> {
        let Curve::Nurbs(curve) = &s.curve else {
            return None;
        };
        let mut curve = curve.as_ref().clone();
        let [a, b] = self.s;
        let [pa, pb] = &s.pcurves;
        let mut reach = s.reach;
        let mut drawn = Vec::with_capacity(2);
        let sides = self.s.into_iter().zip(self.e).zip(&s.pcurves);
        for (((s, e), pc), reach) in sides.zip(&mut reach) {
            drawn.push(match pc {
                Curve2::Nurbs(c) => c.as_ref().clone(),
                Curve2::Line(l) => {
                    let Surface::Nurbs(n) = s else {
                        return None;
                    };
                    let size = n
                        .points()
                        .points()
                        .iter()
                        .flatten()
                        .fold(0.0_f64, |m, c| m.max(c.abs()));
                    let round = gamma(64) * (size + slope(n, e)? * e.max_dimension());
                    *reach = Length::from_mm(up(reach.mm() + up(round)));
                    line_on(curve.knot_vector(), |t| l.point(t))?
                }
                _ => return None,
            });
        }
        let mut ends = s.ends.map(|e| End::Rim(self.rim(s, &e)));
        let cross = s.kind == Kind::Crossing;
        if cross {
            // Along `n_a x n_b` in the caller's order.
            let t = s.over.mid();
            let (na, nb) = (normal(a, pa.point(t))?, normal(b, pb.point(t))?);
            let step = 1.0e-3 * s.over.length();
            let tangent = s.curve.point(t + step) - s.curve.point(t - step);
            if (tangent.dot(na.cross(nb)) < 0.0) != self.swap {
                curve = curve.reversed();
                drawn = drawn.iter().map(NurbsCurve::reversed).collect();
                ends.reverse();
            }
        }
        let drawn: [NurbsCurve<2>; 2] = drawn.try_into().ok()?;
        let [start, end] = ends;
        let far = reach[0].max(reach[1]);
        Some(Branch {
            curve: Arc::new(curve),
            pcurves: self.turned(drawn.map(|c| Curve2::Nurbs(Arc::new(c)))),
            ends: Ends::Open { start, end },
            certificate: Certificate {
                curve: if cross {
                    CurveBound::ToIntersection(far)
                } else {
                    CurveBound::ToSurfaces(far)
                },
                on_surface: self.turned(reach.map(OnSurface::Within)),
            },
        })
    }

    /// Whose extent a stretch's end leaves, in the caller's order: that of the patch whose
    /// side it is, and the other's where the end is on its boundary too.
    fn rim(&self, s: &Stretch, end: &StretchEnd) -> Rim {
        let on = self.e.iter().zip(end.uv).all(|(e, uv)| {
            e.is_point_on_boundary(uv, EFF_ZERO_SQRT * e.max_dimension())
                .0
        });
        if on {
            Rim::Both
        } else if (s.on.0 == 0) != self.swap {
            Rim::A
        } else {
            Rim::B
        }
    }
}

impl Branch {
    /// The 3D curve's point at the middle of its parameter.
    fn curve_at_middle(&self) -> Point3 {
        let (lo, hi) = self.curve.knot_vector().ends();
        Curve::Nurbs(Arc::clone(&self.curve)).point(0.5 * (lo + hi))
    }
}

/// Whether `p`, within `tol` of the intersection, is on one of `branches`: no farther than
/// `tol` and the branch's own bound together.
pub(super) fn on_branch(
    p: Point3,
    branches: &[Branch],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Cut> {
    for b in branches {
        let allowance = tol + b.certificate.curve.to_surfaces().mm();
        let (lo, hi) = b.curve.knot_vector().ends();
        let over = Extent1d::new(lo, hi).ok_or(Cut::Undecided)?;
        let aim = Aim::Decide {
            allowance,
            width: 1e-3 * tol,
        };
        let curve = Curve::Nurbs(Arc::clone(&b.curve));
        let gap = point_curve_gap(p, &curve, &over, aim, budget, stop)?;
        if gap.exceeds(allowance) == Some(false) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether `curve` over `over` comes within `tol` of `region`, by its boxes, halved until one
/// near it is no larger than the region.
pub(super) fn runs_through(curve: &Curve, over: Extent1d, region: &Extent3d, tol: f64) -> bool {
    let size = region.max_length().max(tol);
    let mut stack = vec![(over.min(), over.max())];
    while let Some((a, b)) = stack.pop() {
        let p = curve.enclose_over(a, b);
        let Some(bbox) = Extent3d::hull([
            Point3::new(p.x.lo, p.y.lo, p.z.lo),
            Point3::new(p.x.hi, p.y.hi, p.z.hi),
        ]) else {
            return true;
        };
        if bbox.are_disjoint(region, tol) {
            continue;
        }
        let m = 0.5 * (a + b);
        if bbox.max_length() <= size || !(a < m && m < b) {
            return true;
        }
        stack.extend([(m, b), (a, m)]);
    }
    false
}
