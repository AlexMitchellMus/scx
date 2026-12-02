// Written for solidcorex. Apache-2.0.
//! A loft held G1 or G2 against the faces beside its first and last curve (row `PT37c`, the
//! pin's `network::network_surface` with an `EndCondition` on a u-curve, the face from
//! `boundary_network`'s `CrossFace`).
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
//! | pin | scx |
//! |---|---|
//! | `network::EndCondition::natural` | [`loft_curves_across`] (`Held::targets`) whole |
//! | `network::EndCondition::derivatives_framed` | `Held::targets` whole (no corrections: no cross curves) |
//! | `network::EndCondition::scale` | `Held::scale` whole |
//! | `network::end_frame`, `boundary_network::EdgeFaces::frame` | `FaceAlong::frame` partial: the foot by [`Surface::invert`], `II` by [`Surface::normal_curvature`] |
//! | `network::fit_direction` | `fit_across` partial: one interval (no cross curves), no end derivatives |
//! | `network::network_surface` (u-curves only, conditioned) | [`loft_curves_across`] partial: corrections through v-curves are not ported |

use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, interpolate_on};
use scx_nurbs::{Approach, CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::fit::{Edge, interpolate_rows};
use scx_surface::Surface;
use scx_surface::certificate::SpanBound;

use super::gordon::{CROSS_DEGREE, Strand, loft_face, loft_strands};
use super::{PatchError, PatchRefusal, PatchSide, PatchUnsupported, defect, loft_curves};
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
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Made<HeldLoftFaces>, PatchError> {
    let across = across.map(|a| a.filter(|a| a.order != EndOrder::G0));
    if across.iter().all(Option::is_none) {
        let m = loft_curves(sides, doc, budget, stop)?;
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
            curve,
            neighbour,
            end,
            gap,
            face,
            second: a.order == EndOrder::G2,
        };
        let fits = fit_across(&h, k, budget, stop)?;
        *slot = Some((fits.len(), curves.len()));
        curves.extend(fits);
    }
    let all = CompatibleCurves::from_curves(&curves).map_err(PatchError::Compatible)?;
    let (knots, points, _) = all.into_parts();
    let n = knots.point_count();
    let line = |i: usize| {
        points
            .get(i * n..(i + 1) * n)
            .ok_or(defect("a fitted curve"))
    };
    let rows = CompatibleCurves::new(knots.clone(), m, line_span(&points, 0, m * n)?, None)
        .map_err(PatchError::Compatible)?;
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
    let q = CROSS_DEGREE.min(m - 1 + extra);
    let [start, end] = &edges;
    let skin = interpolate_rows(&rows, &v_at, q, start, end).map_err(PatchError::Fit)?;
    let made = loft_face(&skin, &strands, &v_at, *doc, budget, stop)?;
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

/// A held curve: its neighbour across, the face and the order.
struct Held<'a, 's> {
    curve: &'s Strand,
    neighbour: &'s Strand,
    /// 0 for the first curve, 1 for the last.
    end: usize,
    /// The distance between the curve and its neighbour in the parameter across.
    gap: f64,
    face: FaceAlong<'a>,
    /// G2: the second derivative too.
    second: bool,
}

impl Held<'_, '_> {
    /// `w S_v` and `w S_vv` at `x` (zero for G1), with the frame's out direction's part of
    /// `S_v` in the surface's sense (positive where the tangent leaves the face). The pin's
    /// `natural` and `derivatives_framed`.
    fn targets(
        &self,
        x: f64,
        near: &mut Option<Point2>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<([Vec3; 2], f64), PatchError> {
        let [h, dh] = self
            .curve
            .work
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
        let q = self.neighbour.point(x)?;
        let (step, sign) = if self.end == 0 {
            (q - p, 1.0)
        } else {
            (p - q, -1.0)
        };
        let a = step.length() / self.gap * sign;
        let c = step.dot(f.t) / self.gap;
        let d1 = f.b * a + f.t * c;
        let d2 = if self.second {
            let bend = f
                .surface
                .normal_curvature(f.uv, [Approach::Above; 2], d1)
                .ok_or(PatchError::Refused(PatchRefusal::OffFace {
                    curve: self.face.curve,
                }))?;
            f.n * (bend.along * d1.length_squared())
        } else {
            Vec3::new(0.0, 0.0, 0.0)
        };
        Ok(([d1 * w, d2 * w], d1.dot(f.b) * sign))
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
            big = [big[0].max(d1.length()), big[1].max(d2.length())];
        }
        Ok([big[0].max(1e-9), big[1].max(big[0] * 1e-3).max(1e-9)])
    }
}

/// The cubic fits of `w S_v` (and `w S_vv`) along held curve `k`, zero weight, on `[0, 1]`
/// (the pin's `fit_direction` over one interval): through the values at uniform breaks and the
/// middles of the end spans, from [`MIN_SPANS`] spans doubled until each quarter point is
/// within [`FIT_SHARE`] of the largest size.
fn fit_across(
    h: &Held<'_, '_>,
    k: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<NurbsCurve<4>>, PatchError> {
    let scale = h.scale(budget, stop)?;
    let orders = if h.second { 2 } else { 1 };
    let mut spans = MIN_SPANS;
    loop {
        stop.check().map_err(|_| PatchError::Stopped)?;
        let breaks: Vec<f64> = (0..=spans).map(|i| i as f64 / spans as f64).collect();
        let at_break = |i: usize| i as f64 / spans as f64;
        let mid = |i: usize| f64::midpoint(at_break(i), at_break(i + 1));
        let mut at = breaks.clone();
        at.insert(1, mid(0));
        at.insert(at.len() - 1, mid(spans - 1));
        let mut flat = vec![0.0; 4];
        flat.extend(breaks.iter().skip(1).take(spans - 1).copied());
        flat.extend([1.0; 4]);
        let kv = KnotVector::new(3, flat).map_err(PatchError::Compatible)?;
        let mut near = None;
        let mut data: [Vec<[f64; 3]>; 2] = [Vec::new(), Vec::new()];
        for &x in &at {
            let ([d1, d2], _) = h.targets(x, &mut near, budget, stop)?;
            data[0].push(d1.to_array());
            data[1].push(d2.to_array());
        }
        let mut fits = Vec::with_capacity(orders);
        for d in data.iter().take(orders) {
            let spline = interpolate_on(&kv, d, &at, &End::Point, &End::Point)
                .map_err(|_| PatchError::Unsupported(PatchUnsupported::AcrossFit { curve: k }))?;
            let c = spline
                .into_curve()
                .map_err(|_| defect("a fit across as a curve"))?;
            fits.push(c);
        }
        let mut within = true;
        let mut near = None;
        'check: for i in 0..spans {
            for share in [0.25, 0.75] {
                let x = at_break(i) + (at_break(i + 1) - at_break(i)) * share;
                let (want, _) = h.targets(x, &mut near, budget, stop)?;
                for ((c, want), scale) in fits.iter().zip(want).zip(scale) {
                    let got = c
                        .point(x, Approach::Above)
                        .map_err(PatchError::Compatible)?;
                    let got = Vec3::new(got[0], got[1], got[2]);
                    if (got - want).length() > scale * FIT_SHARE {
                        within = false;
                        break 'check;
                    }
                }
            }
        }
        if within {
            return fits
                .into_iter()
                .map(|c| {
                    let pts: Vec<[f64; 4]> =
                        c.points().iter().map(|p| [p[0], p[1], p[2], 0.0]).collect();
                    NurbsCurve::new(c.knot_vector().clone(), pts, None)
                        .map_err(PatchError::Compatible)
                })
                .collect();
        }
        if spans * 2 > MAX_SPANS {
            return Err(PatchError::Unsupported(PatchUnsupported::AcrossFit {
                curve: k,
            }));
        }
        spans *= 2;
    }
}
