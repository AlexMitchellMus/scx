// Written for solidcorex. Apache-2.0.
//! A loft (row `PT37c`) or a network (row `PT37d`) held G1 or G2 against the faces beside its
//! first and last u-curve (the pin's `network::network_surface` with an `EndCondition` on a
//! u-curve, the face from `boundary_network`'s `CrossFace`).
//!
//! **The face's frame.** Along a held curve each point has the frame of the face beside it
//! (the pin's `end_frame` and `EdgeFaces::frame`): the edge of the chain nearest the point,
//! the point's foot on that edge's one face (an open edge: the pin refuses an edge between
//! two faces, "G1 and G2 need an open edge"), the face's normal `n` there, the curve's unit
//! tangent `t` in the tangent plane, and the direction out of the face across the edge,
//! `b = t_loop x n`, with `t_loop` the tangent in the sense the face's loop runs (loops run
//! counter-clockwise about the surface's natural normal).
//!
//! **The derivatives across.** The pin's natural condition: with `step` the chord from the
//! held curve to its neighbour at the same parameter (from the neighbour at the last curve)
//! and `gap` their distance in the parameter across, `a = |step| / gap` (negated at the last
//! curve, where the surface runs into the face) and `c = step . t / gap`, the first derivative
//! across is `S_v = a b + c t` and, for G2, the second `S_vv = n II(S_v)`, the face's second
//! fundamental form on `S_v`: the surface's normal curvature across the edge is the face's,
//! in the same direction. The tangent across must leave the face (`S_v . b` of the surface's
//! sign at every one of 33 samples), else the pin's "would turn back over its face".
//!
//! **The fit.** The curves are exact (homogeneous, on `[0, 1]`); the derivatives are not
//! polynomial in the curve's parameter, so they are fitted (the pin's `fit_direction`): a cubic
//! through their values at uniform breaks and the middles of the end spans, from 8 spans,
//! doubled until every quarter point is within `1e-4` of the derivative's largest size, and
//! [`PatchUnsupported::AcrossFit`] past 512. A homogeneous surface `H` whose weight does not
//! change across the edge, `H_v = (w S_v, 0)` (and `H_vv = (w S_vv, 0)`), has `S_v` (and
//! `S_vv`) across it, so the fits are of `w S_v` and `w S_vv` with zero weight, made
//! compatible with the curves and held at the skin's edges ([`Edge::Held`]). The result is
//! [`Basis::Sampled`] owing [`Owed::BoundaryContinuity`]: the continuity is the fit's at its
//! samples, not a bound.
//!
//! **Through cross curves** (a network, [`gordon_across`](super::gordon_across)). Where a
//! v-curve crosses a held curve its own derivative must leave the face tangent (`|D' . n| <=
//! sin(0.0175) |D'|`, else [`PatchRefusal::CrossNotTangent`]) and outward, and for G2 its
//! normal curvature `D'' . n / |D'|^2` must be the face's along its tangent's projection
//! within `0.02` of the larger of that and `1 / size` (`size` the diagonal of the network's
//! box; [`PatchRefusal::CrossCurvature`]); the pin's `derivatives_framed` checks. Its `a`,
//! `c` (and for G2 `kb = D'' . b`, `kt = D'' . t`) less the natural ones at the crossings are
//! interpolated along the held curve at its degree (`min(3, n - 1)`, averaged knots) and added
//! to the natural condition, so at each crossing the target is the v-curve's own derivative.
//! The pin then refits the v-curves to the targets; here every curve stays exact: the held
//! surface is `L1 + L2 - T` with `L1` the u-curves skinned with the targets held, `T` the
//! rows of crossings interpolated across `u` by the same operator as `L2` (and the targets'
//! values at the crossing parameters held), so `L2 - T` vanishes on the u-curves and the held
//! derivatives, and `L1 - T` on the v-curves. The fit breaks at the crossing parameters and at
//! the correction's and the curve's knots.
//!
//! | pin | scx |
//! |---|---|
//! | `network::EndCondition::natural` | [`loft_curves_across`] (`Held::targets`) whole |
//! | `network::EndCondition::derivatives_framed` | `Held::targets`, `crossing` whole |
//! | `network::EndCondition::scale` | `Held::scale` whole |
//! | `network::end_frame`, `boundary_network::EdgeFaces::frame` | `FaceAlong::frame` partial: the foot by [`Surface::invert`], `II` by [`Surface::normal_curvature`] |
//! | `network::fit_direction` | `fit_across` partial: no end derivatives |
//! | `network::network_surface` (u-curves only, conditioned) | [`loft_curves_across`] whole |
//! | `network::network_surface` (both families, conditioned) | `network_holds` and [`gordon_across`](super::gordon_across) partial: the curves kept exact, not refitted |

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{self, End, interpolate_on};
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;
use scx_nurbs_surface::fit::{Edge, SurfaceFitError, interpolate_rows};
use scx_surface::Surface;
use scx_surface::certificate::SpanBound;

use super::gordon::{CROSS_DEGREE, loft_curves_within, loft_face, loft_strands};
use super::{PatchError, PatchRefusal, PatchSide, PatchUnsupported, defect};
use crate::Made;
use crate::blend::EndOrder;

/// The faces a loft's first or last curve is held against: the edges of `body` it runs
/// along, each an open edge (one face), and the continuity held.
#[derive(Debug, Clone, Copy)]
pub struct AcrossFace<'a> {
    /// The body.
    pub body: &'a Brep,
    /// The edges the curve runs along (a chain).
    pub edges: &'a [EdgeId],
    /// The continuity: [`EndOrder::G1`] or [`EndOrder::G2`] ([`EndOrder::G0`] holds nothing).
    pub order: EndOrder,
}

/// A loft held against its end curves' faces: the face, each curve's proved bound and what
/// the continuity rests on.
#[derive(Debug, Clone, PartialEq)]
pub struct HeldLoftFaces {
    /// The face.
    pub face: FaceId,
    /// For each curve in the order given, the proved bound of its distance from the surface's
    /// iso-curve.
    pub curves: Vec<SpanBound>,
    /// `Some(Basis::Sampled { owed: Owed::BoundaryContinuity })` where a curve is held G1 or
    /// G2 (the fit's continuity); `None` for a loft holding nothing.
    pub basis: Option<Basis>,
}

/// Samples of each edge the nearest edge to a point is chosen by.
const EDGE_SAMPLES: usize = 16;
/// Samples the derivatives' sizes are taken at (the pin's `scale`).
const SCALE_SAMPLES: usize = 32;
/// The fit's first and most spans (the pin's `MIN_SPANS`, `MAX_SPANS`).
const MIN_SPANS: usize = 8;
const MAX_SPANS: usize = 512;
/// The fit's tolerance, of the derivative's largest size (the pin's `scale * 1e-4`).
const FIT_SHARE: f64 = 1e-4;

/// The loft through `sides` ([`super::loft_curves`]), its first curve held against `across[0]`
/// and its last against `across[1]` (the pin's `network_surface` with curves one way and an
/// `EndCondition` on the first and last). See the module docs.
///
/// # Errors
///
/// [`super::loft_curves`]'s; [`PatchRefusal::NotEdge`] for an edge not of the body or with no
/// curve, [`PatchRefusal::NotOpen`] for one that does not bound exactly one face,
/// [`PatchRefusal::OffFace`] where the face has no normal at a point of the curve or the curve
/// runs along it, [`PatchRefusal::TurnsBack`] where the tangent across would turn back over
/// the face; [`PatchUnsupported::AcrossOrder`] for [`EndOrder::G3`],
/// [`PatchUnsupported::AcrossFit`] where the derivatives cannot be fitted in 512 spans.
pub fn loft_curves_across(
    sides: &[PatchSide],
    across: [Option<AcrossFace<'_>>; 2],
    cx: &mut Cx<'_>,
) -> Result<Made<HeldLoftFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = loft_curves_across_within(sides, across, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`loft_curves_across`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn loft_curves_across_within(
    sides: &[PatchSide],
    across: [Option<AcrossFace<'_>>; 2],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<HeldLoftFaces>, PatchError> {
    let doc = cx.doc;
    let stop = cx.stop;
    let across = across.map(|a| a.filter(|a| a.order != EndOrder::G0));
    if across.iter().all(Option::is_none) {
        let m = loft_curves_within(sides, cx, budget)?;
        return Ok(Made {
            body: m.body,
            faces: HeldLoftFaces {
                face: m.faces.face,
                curves: m.faces.curves,
                basis: None,
            },
        });
    }
    if across.iter().flatten().any(|a| a.order == EndOrder::G3) {
        return Err(PatchError::Unsupported(PatchUnsupported::AcrossOrder));
    }
    let (strands, v_at) = loft_strands(sides, *doc)?;
    let m = strands.len();
    let mut curves: Vec<NurbsCurve<4>> = strands.iter().map(|s| s.work.clone()).collect();
    // For each held end: its order and the index of its first derivative curve in `curves`.
    let mut held: [Option<(usize, usize)>; 2] = [None, None];
    for ((end, a), slot) in across.iter().enumerate().zip(&mut held) {
        let Some(a) = a else { continue };
        stop.check().map_err(|_| PatchError::Stopped)?;
        let (k, nb) = if end == 0 { (0, 1) } else { (m - 1, m - 2) };
        let (Some(vk), Some(vn), Some(curve), Some(neighbour)) =
            (v_at.get(k), v_at.get(nb), strands.get(k), strands.get(nb))
        else {
            return Err(defect("a held curve"));
        };
        let gap = (vk - vn).abs().max(1e-12);
        let face = FaceAlong::new(a, k)?;
        let h = Held {
            curve: &curve.work,
            neighbour: &neighbour.work,
            end,
            gap,
            face,
            second: a.order == EndOrder::G2,
            fix: None,
        };
        let fits = fit_across(&h, &[0.0, 1.0], k, budget, stop)?;
        *slot = Some((fits.len(), curves.len()));
        curves.extend(fits);
    }
    let all = CompatibleCurves::from_curves(&curves).map_err(PatchError::Compatible)?;
    let (knots, points, _) = all.into_parts();
    let n = knots.point_count();
    let rows = CompatibleCurves::new(knots.clone(), m, line_span(&points, 0, m * n)?, None)
        .map_err(PatchError::Compatible)?;
    let (edges, extra) = held_edges(&points, n, held)?;
    let q = CROSS_DEGREE.min(m - 1 + extra);
    let [start, end] = &edges;
    let skin = interpolate_rows(&rows, &v_at, q, start, end).map_err(PatchError::Fit)?;
    let made = loft_face(&skin, &strands, &v_at, cx, budget, stop)?;
    Ok(Made {
        body: made.body,
        faces: HeldLoftFaces {
            face: made.faces.face,
            curves: made.faces.curves,
            basis: Some(Basis::Sampled {
                owed: Owed::BoundaryContinuity,
            }),
        },
    })
}

fn line_span(points: &[[f64; 4]], from: usize, to: usize) -> Result<Vec<[f64; 4]>, PatchError> {
    points
        .get(from..to)
        .map(<[_]>::to_vec)
        .ok_or(defect("the rows"))
}

/// The face beside a held curve: a few points of each edge, with the edge's face and the
/// tangent in the sense its loop runs.
struct FaceAlong<'a> {
    /// For each edge: its face's surface and its samples (point, loop tangent).
    edges: Vec<(&'a Surface, Vec<(Point3, Vec3)>)>,
    /// The held curve, for the refusals.
    curve: usize,
}

/// The face's frame at a point of a held curve.
struct Frame<'a> {
    n: Vec3,
    t: Vec3,
    b: Vec3,
    /// The face's surface and the point's foot on it.
    surface: &'a Surface,
    uv: Point2,
}

impl<'a> FaceAlong<'a> {
    fn new(a: &AcrossFace<'a>, curve: usize) -> Result<Self, PatchError> {
        if a.edges.is_empty() {
            return Err(PatchError::Refused(PatchRefusal::NotEdge { curve }));
        }
        let mut edges = Vec::with_capacity(a.edges.len());
        for &id in a.edges {
            let refuse = |r| PatchError::Refused(r);
            let edge = a
                .body
                .edge(id)
                .ok_or_else(|| refuse(PatchRefusal::NotEdge { curve }))?;
            let EdgeShape::Curve { curve: c, interval } = edge.shape() else {
                return Err(refuse(PatchRefusal::NotEdge { curve }));
            };
            let mut uses = edge.uses();
            let (Some(u), None) = (uses.next(), uses.next()) else {
                return Err(refuse(PatchRefusal::NotOpen { curve }));
            };
            let (lo, hi) = (interval.min(), interval.max());
            let samples = (0..=EDGE_SAMPLES)
                .map(|i| {
                    let t = lo + (hi - lo) * i as f64 / EDGE_SAMPLES as f64;
                    let jet = c.jet::<1>(t, Approach::Above);
                    let d = match u.sense() {
                        Sense::Forward => jet.d[0],
                        Sense::Reversed => -jet.d[0],
                    };
                    (jet.point, d)
                })
                .collect();
            edges.push((u.face().surface(), samples));
        }
        Ok(Self { edges, curve })
    }

    /// The frame at `p`, where the held curve runs along `tangent` (the pin's `end_frame`).
    fn frame(
        &self,
        p: Point3,
        tangent: Vec3,
        near: Option<Point2>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Frame<'a>, PatchError> {
        let off = PatchError::Refused(PatchRefusal::OffFace { curve: self.curve });
        let mut best: Option<(f64, &'a Surface, Vec3)> = None;
        for &(s, ref samples) in &self.edges {
            for &(q, d) in samples {
                let dist = q.distance(p);
                if best.is_none_or(|(b, _, _)| dist < b) {
                    best = Some((dist, s, d));
                }
            }
        }
        let (_, s, along) = best.ok_or(defect("an edge sample"))?;
        let uv = s.invert(p, near, None, budget, stop)?.into_foot().at;
        let n = s
            .normal(uv, [Approach::Above; 2])
            .ok_or_else(|| off.clone())?
            .as_vec();
        let t = (tangent - n * tangent.dot(n))
            .normalized()
            .ok_or_else(|| off.clone())?
            .as_vec();
        let lp = if t.dot(along) >= 0.0 { t } else { -t };
        let b = lp.cross(n).normalized().ok_or(off)?.as_vec();
        Ok(Frame {
            n,
            t,
            b,
            surface: s,
            uv,
        })
    }
}

/// The skin's held edges from the fitted derivative curves among `points` (`n` control points
/// a curve): for each end, its order and the index of its first derivative curve. Returns the
/// edges and the count of conditions they add.
pub(super) fn held_edges(
    points: &[[f64; 4]],
    n: usize,
    held: [Option<(usize, usize)>; 2],
) -> Result<([Edge<4>; 2], usize), PatchError> {
    let line = |i: usize| {
        points
            .get(i * n..(i + 1) * n)
            .ok_or(defect("a fitted curve"))
    };
    let mut edges = [Edge::Point, Edge::Point];
    let mut extra = 0;
    for (h, edge) in held.iter().zip(&mut edges) {
        let Some((orders, at)) = *h else { continue };
        let d1 = line(at)?;
        let ends: Vec<End<4>> = if orders == 2 {
            let d2 = line(at + 1)?;
            d1.iter()
                .zip(d2)
                .map(|(&d1, &d2)| End::Curvature { d1, d2 })
                .collect()
        } else {
            d1.iter().map(|&d1| End::Tangent { d1 }).collect()
        };
        extra += orders;
        *edge = Edge::Held(ends);
    }
    Ok((edges, extra))
}

/// A held curve: its neighbour across, the face and the order.
struct Held<'a, 'c> {
    /// The curve and its neighbour, homogeneous on `[0, 1]`.
    curve: &'c NurbsCurve<4>,
    neighbour: &'c NurbsCurve<4>,
    /// 0 for the first curve, 1 for the last.
    end: usize,
    /// The distance between the curve and its neighbour in the parameter across.
    gap: f64,
    face: FaceAlong<'a>,
    /// G2: the second derivative too.
    second: bool,
    /// On a network, the corrections through the cross curves (the pin's
    /// `EndCondition::corr`): `(da, dc, kb, kt, w', w'')` on `[0, 1]`, the interpolant across
    /// `u` of the cross curves' values less the natural ones, and of their weights' first and
    /// second derivatives. `None` on a loft.
    fix: Option<NurbsCurve<6>>,
}

/// The natural condition at a point of a held curve: the frame, the curve's point and weight,
/// and the parts `a` (out of the face) and `c` (along it) of the first derivative across.
struct Natural<'a> {
    f: Frame<'a>,
    p: Point3,
    w: f64,
    a: f64,
    c: f64,
}

impl<'a> Held<'a, '_> {
    /// The pin's `natural`: `a = |step| / gap` (negated at the last curve), `c = step . t / gap`.
    fn natural(
        &self,
        x: f64,
        near: &mut Option<Point2>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Natural<'a>, PatchError> {
        let [h, dh] = self
            .curve
            .derivs::<2>(x, Approach::Above)
            .map_err(PatchError::Compatible)?;
        let w = h[3];
        if !(w.is_finite() && w > 0.0) {
            return Err(defect("a curve's weight"));
        }
        let p = Point3::new(h[0] / w, h[1] / w, h[2] / w);
        let tangent = Vec3::new(
            dh[0] * w - h[0] * dh[3],
            dh[1] * w - h[1] * dh[3],
            dh[2] * w - h[2] * dh[3],
        );
        let f = self.face.frame(p, tangent, *near, budget, stop)?;
        *near = Some(f.uv);
        let q = point_of(self.neighbour, x)?;
        let (step, sign) = if self.end == 0 {
            (q - p, 1.0)
        } else {
            (p - q, -1.0)
        };
        let a = step.length() / self.gap * sign;
        let c = step.dot(f.t) / self.gap;
        Ok(Natural { f, p, w, a, c })
    }

    /// The homogeneous derivatives across at `x`, `(w S_v + P w', w')` and
    /// `(w S_vv + 2 w' S_v + P w'', w'')`, with the out-of-face part of `S_v` in the surface's
    /// sense (positive where the tangent leaves the face). `S_v = a b + c t` and, for G2,
    /// `S_vv = n II(S_v) + kb b + kt t` (zero for G1), `a`, `c` natural plus the corrections
    /// (the pin's `derivatives_framed`).
    fn targets(
        &self,
        x: f64,
        near: &mut Option<Point2>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<([[f64; 4]; 2], f64), PatchError> {
        let Natural { f, p, w, a, c } = self.natural(x, near, budget, stop)?;
        let [da, dc, kb, kt, dw, ddw] = match &self.fix {
            Some(fix) => fix
                .point(x, Approach::Above)
                .map_err(PatchError::Compatible)?,
            None => [0.0; 6],
        };
        let (a, c) = (a + da, c + dc);
        let d1 = f.b * a + f.t * c;
        let d2 = if self.second {
            let bend = f
                .surface
                .normal_curvature(f.uv, [Approach::Above; 2], d1)
                .ok_or(PatchError::Refused(PatchRefusal::OffFace {
                    curve: self.face.curve,
                }))?;
            f.n * (bend.along * d1.length_squared()) + f.b * kb + f.t * kt
        } else {
            Vec3::new(0.0, 0.0, 0.0)
        };
        let pv = p.to_vec();
        let h1 = d1 * w + pv * dw;
        let h2 = d2 * w + d1 * (2.0 * dw) + pv * ddw;
        let sign = if self.end == 0 { 1.0 } else { -1.0 };
        Ok(([[h1.x, h1.y, h1.z, dw], [h2.x, h2.y, h2.z, ddw]], a * sign))
    }

    /// The derivatives' largest sizes over 33 samples, refusing a tangent across that turns
    /// back over the face (the pin's `scale`).
    fn scale(&self, budget: &mut Budget, stop: &Stop) -> Result<[f64; 2], PatchError> {
        let mut big = [0.0_f64; 2];
        let mut near = None;
        for k in 0..=SCALE_SAMPLES {
            let x = k as f64 / SCALE_SAMPLES as f64;
            let ([d1, d2], out) = self.targets(x, &mut near, budget, stop)?;
            if out.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
                return Err(PatchError::Refused(PatchRefusal::TurnsBack {
                    curve: self.face.curve,
                }));
            }
            big = [big[0].max(norm(d1)), big[1].max(norm(d2))];
        }
        Ok([big[0].max(1e-9), big[1].max(big[0] * 1e-3).max(1e-9)])
    }
}

/// The length of a homogeneous vector.
fn norm(h: [f64; 4]) -> f64 {
    h.iter().map(|x| x * x).sum::<f64>().sqrt()
}

/// The point of the homogeneous curve `c` at `x`.
fn point_of(c: &NurbsCurve<4>, x: f64) -> Result<Point3, PatchError> {
    let h = c
        .point(x, Approach::Above)
        .map_err(PatchError::Compatible)?;
    let w = h[3];
    if !(w.is_finite() && w > 0.0) {
        return Err(defect("a curve's weight"));
    }
    Ok(Point3::new(h[0] / w, h[1] / w, h[2] / w))
}

/// The cubic fits of the homogeneous derivatives across along held curve `k` on `[0, 1]` (the
/// pin's `fit_direction` with no end derivatives): breaks at `base` (rising from 0 to 1) each
/// split into equal parts, through the values at the breaks and the middles of the end spans,
/// the parts doubled until each quarter point is within [`FIT_SHARE`] of the largest size,
/// [`PatchUnsupported::AcrossFit`] past [`MAX_SPANS`] spans.
fn fit_across(
    h: &Held<'_, '_>,
    base: &[f64],
    k: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<NurbsCurve<4>>, PatchError> {
    let scale = h.scale(budget, stop)?;
    let orders = if h.second { 2 } else { 1 };
    let intervals = base.len().saturating_sub(1).max(1);
    let mut parts = MIN_SPANS.div_ceil(intervals);
    loop {
        stop.check().map_err(|_| PatchError::Stopped)?;
        let mut breaks = Vec::with_capacity(intervals * parts + 1);
        for w in base.windows(2) {
            let [lo, hi] = w else { continue };
            for i in 0..parts {
                breaks.push(if i == 0 {
                    *lo
                } else {
                    lo + (hi - lo) * i as f64 / parts as f64
                });
            }
        }
        breaks.extend(base.last());
        let spans = breaks.len() - 1;
        let span = |i: usize| match (breaks.get(i), breaks.get(i + 1)) {
            (Some(&a), Some(&b)) => Ok((a, b)),
            _ => Err(defect("a span of the fit")),
        };
        let (first, last) = (span(0)?, span(spans - 1)?);
        let mut at = breaks.clone();
        at.insert(1, f64::midpoint(first.0, first.1));
        at.insert(at.len() - 1, f64::midpoint(last.0, last.1));
        let mut flat = vec![0.0; 4];
        flat.extend(breaks.iter().skip(1).take(spans - 1).copied());
        flat.extend([1.0; 4]);
        let kv = KnotVector::new(3, flat).map_err(PatchError::Compatible)?;
        let mut near = None;
        let mut data: [Vec<[f64; 4]>; 2] = [Vec::new(), Vec::new()];
        for &x in &at {
            let ([d1, d2], _) = h.targets(x, &mut near, budget, stop)?;
            data[0].push(d1);
            data[1].push(d2);
        }
        let mut fits = Vec::with_capacity(orders);
        for d in data.iter().take(orders) {
            let spline = interpolate_on(&kv, d, &at, &End::Point, &End::Point)
                .map_err(|_| PatchError::Unsupported(PatchUnsupported::AcrossFit { curve: k }))?;
            fits.push(
                spline
                    .into_curve()
                    .map_err(|_| defect("a fit across as a curve"))?,
            );
        }
        let mut within = true;
        let mut near = None;
        'check: for i in 0..spans {
            let (a, b) = span(i)?;
            for share in [0.25, 0.75] {
                let x = a + (b - a) * share;
                let (want, _) = h.targets(x, &mut near, budget, stop)?;
                for ((c, want), scale) in fits.iter().zip(want).zip(scale) {
                    let got = c
                        .point(x, Approach::Above)
                        .map_err(PatchError::Compatible)?;
                    let off = norm([
                        got[0] - want[0],
                        got[1] - want[1],
                        got[2] - want[2],
                        got[3] - want[3],
                    ]);
                    if off > scale * FIT_SHARE {
                        within = false;
                        break 'check;
                    }
                }
            }
        }
        if within {
            return Ok(fits);
        }
        if spans * 2 > MAX_SPANS {
            return Err(PatchError::Unsupported(PatchUnsupported::AcrossFit {
                curve: k,
            }));
        }
        parts *= 2;
    }
}

/// The angle (radians) within which a cross curve must leave a held face tangent, and its
/// tangent must leave the face (the pin's `TANGENT_TOL`).
const TANGENT_TOL: f64 = 0.0175;
/// The share of the face's normal curvature (or of `1 / size`, the larger) within which a
/// cross curve must follow it at a G2 edge (the pin's `CURVATURE_TOL`).
const CURVATURE_TOL: f64 = 0.02;

/// The held edges of a network (row `PT37d`, the pin's `network_surface` with an
/// `EndCondition` on the first or last u-curve and cross curves): `us` and `vs` the homogeneous
/// curves on `[0, 1]` that the surface is blended from, crossing at `u_at` and `v_at`, `size`
/// the network's size. For each held end, the fits of the homogeneous derivatives across it
/// (one for G1, two for G2), whose values at the crossings are the cross curves' own up to
/// their part along the face's normal (module docs of `gordon`, "Held"); `None` for an end not
/// held.
///
/// # Errors
///
/// As [`loft_curves_across`]'s held curves, the cross curves counted after the `us`:
/// [`PatchRefusal::CrossNotTangent`], [`PatchRefusal::TurnsBack`] and
/// [`PatchRefusal::CrossCurvature`] where a cross curve does not leave the face tangent, turns
/// back over it, or does not follow its curvature.
#[allow(clippy::too_many_arguments)]
pub(super) fn network_holds(
    us: &[NurbsCurve<4>],
    vs: &[NurbsCurve<4>],
    u_at: &[f64],
    v_at: &[f64],
    across: &[Option<AcrossFace<'_>>; 2],
    size: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Option<Vec<NurbsCurve<4>>>; 2], PatchError> {
    let m = us.len();
    let p = CROSS_DEGREE.min(vs.len().saturating_sub(1)).max(1);
    let mut out = [None, None];
    for ((end, a), slot) in across.iter().enumerate().zip(&mut out) {
        let Some(a) = a else { continue };
        stop.check().map_err(|_| PatchError::Stopped)?;
        let (k, nb) = if end == 0 { (0, 1) } else { (m - 1, m - 2) };
        let (Some(&vk), Some(&vn), Some(curve), Some(neighbour)) =
            (v_at.get(k), v_at.get(nb), us.get(k), us.get(nb))
        else {
            return Err(defect("a held curve"));
        };
        let mut h = Held {
            curve,
            neighbour,
            end,
            gap: (vk - vn).abs().max(1e-12),
            face: FaceAlong::new(a, k)?,
            second: a.order == EndOrder::G2,
            fix: None,
        };
        let side = if end == 0 {
            Approach::Above
        } else {
            Approach::Below
        };
        let mut near = None;
        let mut rows: Vec<[f64; 6]> = Vec::with_capacity(vs.len());
        for (l, (cross, &x)) in vs.iter().zip(u_at).enumerate() {
            let nat = h.natural(x, &mut near, budget, stop)?;
            let row = crossing(&h, &nat, cross, vk, side, m + l, size)?;
            rows.push(row);
        }
        let fix = fit::interpolate(&rows, u_at, p, &End::Point, &End::Point)
            .map_err(|cause| {
                PatchError::Fit(SurfaceFitError::Fit {
                    axis: ParamAxis::U,
                    cause,
                })
            })?
            .into_curve()
            .map_err(PatchError::Compatible)?;
        let mut base: Vec<f64> = [0.0, 1.0]
            .into_iter()
            .chain(u_at.iter().copied())
            .chain(inner_knots(fix.knot_vector()))
            .chain(inner_knots(curve.knot_vector()))
            .filter(|x| (0.0..=1.0).contains(x))
            .collect();
        base.sort_by(f64::total_cmp);
        base.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
        h.fix = Some(fix);
        *slot = Some(fit_across(&h, &base, k, budget, stop)?);
    }
    Ok(out)
}

/// The interior knots of `kv`.
fn inner_knots(kv: &KnotVector) -> impl Iterator<Item = f64> + '_ {
    let (lo, hi) = (kv.domain().min(), kv.domain().max());
    kv.knots()
        .iter()
        .copied()
        .filter(move |&t| t > lo && t < hi)
}

/// The corrections' data at one crossing (the pin's checks of a cross curve against the face):
/// the cross curve `cross` at its end `v` (`side`) leaves the face tangent, out of it, and for
/// G2 with the face's normal curvature; its `a`, `c` less the natural ones, its `kb`, `kt`, and
/// its weight's first and second derivatives.
fn crossing(
    h: &Held<'_, '_>,
    nat: &Natural<'_>,
    cross: &NurbsCurve<4>,
    v: f64,
    side: Approach,
    curve: usize,
    size: f64,
) -> Result<[f64; 6], PatchError> {
    let refuse = |r| PatchError::Refused(r);
    let [g, dg, ddg] = cross.derivs::<3>(v, side).map_err(PatchError::Compatible)?;
    let w = g[3];
    if !(w.is_finite() && w > 0.0) {
        return Err(defect("a cross curve's weight"));
    }
    let xyz = |h: [f64; 4]| Vec3::new(h[0], h[1], h[2]);
    let p = xyz(g) * (1.0 / w);
    let d1 = (xyz(dg) - p * dg[3]) * (1.0 / w);
    let d2 = (xyz(ddg) - d1 * (2.0 * dg[3]) - p * ddg[3]) * (1.0 / w);
    let f = &nat.f;
    let len = d1.length();
    if len.is_nan() || len <= 0.0 || d1.dot(f.n).abs() > scx_num::fmath::sin(TANGENT_TOL) * len {
        return Err(refuse(PatchRefusal::CrossNotTangent { curve }));
    }
    let a = d1.dot(f.b);
    let outward = if h.end == 0 { a } else { -a };
    if outward <= scx_num::fmath::sin(TANGENT_TOL) * len {
        return Err(refuse(PatchRefusal::TurnsBack { curve }));
    }
    let c = d1.dot(f.t);
    let (mut kb, mut kt) = (0.0, 0.0);
    if h.second {
        let along = f.b * a + f.t * c;
        let want = f
            .surface
            .normal_curvature(f.uv, [Approach::Above; 2], along)
            .ok_or_else(|| {
                refuse(PatchRefusal::OffFace {
                    curve: h.face.curve,
                })
            })?
            .along;
        let got = d2.dot(f.n) / (len * len);
        let scale = want.abs().max(1.0 / size.max(1e-9));
        let off = (got - want).abs();
        if off.is_nan() || off > CURVATURE_TOL * scale {
            return Err(refuse(PatchRefusal::CrossCurvature { curve }));
        }
        kb = d2.dot(f.b);
        kt = d2.dot(f.t);
    }
    Ok([a - nat.a, c - nat.c, kb, kt, dg[3], ddg[3]])
}
