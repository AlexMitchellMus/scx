// Written for solidcorex. Apache-2.0.
//! The Gordon surface of a network of curves (research 75 `MK11b`; the pin's `nurbs::gordon`).
//!
//! **The network.** Two families of curves, the u-curves `C_k` and the v-curves `D_l`, each
//! given in order across the other, every u-curve crossing every v-curve exactly once within
//! the zone; the outer curves of each family cross the other family's curves at their ends,
//! so the patch is bounded by `C_0`, `C_(m-1)`, `D_0` and `D_(n-1)`. Each curve takes its exact
//! NURBS form, as a patch side does, and may run either way: it is turned so its crossings
//! rise.
//!
//! **The crossings** are found here by subdividing both curves' parameters under interval
//! enclosures of their points (`point_over` on [`Ivl`]): a pair of pieces whose boxes are
//! further apart than the zone holds no crossing and is dropped. A pair over which the
//! squared distance is proved strictly convex (its Hessian's enclosure, from `jet_over`,
//! positive definite) is kept whole: it has one closest pair, found by Gauss-Newton from
//! anywhere in it. The rest are halved until both boxes are within the zone, and those small
//! pieces are grouped into runs that touch on both curves, each run's closest pair found from
//! its closest piece. A closest pair further apart than the zone is a near miss; closest pairs
//! of one run joined by points all proved within the zone are one crossing. Every pair of
//! pieces is one unit of the budget.
//!
//! **Exact where the crossings allow.** The common parameters are the means of the curves'
//! own crossing parameters on `[0, 1]`, the ends exactly 0 and 1. Where every curve is within
//! the zone of its crossings at the common parameters, and the homogeneous weights at the
//! crossings agree up to one constant per curve (`a_k w_C = b_l w_D`, which leaves each curve
//! the same), the surface is `S = L1 + L2 - T` in homogeneous coordinates: `L1` the u-curves
//! skinned across `v` through the common `v` parameters, `L2` the v-curves skinned across `u`,
//! and `T` the tensor interpolant of the crossings, of the same cross degrees
//! (`min(3, count - 1)`) and averaged knots as the skins, so `L2 - T` vanishes on every
//! u-curve and `L1 - T` on every v-curve. A network of lines is the bilinear patch, quadrics
//! and arcs come back exactly.
//!
//! **Refitted otherwise.** Each curve is reparameterised by the monotone cubic (Fritsch and
//! Butland) from the common parameters to its own crossing parameters, sampled at `8` points
//! a span, the crossings at the common parameters exactly (each the middle of the two curves'
//! crossing points), and interpolated at its own degree as a polynomial curve; the points
//! double up to `64` a span until every given curve is proved within the zone.
//!
//! **Held** ([`gordon_across`], row `PT37d`). The first and last u-curve may be held G1 or
//! G2 against the face beside them (the pin's `network_surface` with an `EndCondition`, through
//! the cross curves: `across`). On the exact path `L1` skins the u-curves with the held
//! derivatives and `T` interpolates the rows of crossings across `u` with those derivatives'
//! values at the crossings held across `v`; `L2` is unchanged. The refit path holds them the
//! same way. The face is [`Basis::Sampled`] owing [`Owed::BoundaryContinuity`].
//!
//! **Certified.** Every given curve is bounded against the surface by
//! [`span_bound`](scx_surface::certificate::span_bound) (one shared
//! [`SpanCertificate`] a curve): between its crossings on the exact
//! path (the correspondence is exact there, the curve being the surface's iso-curve with its
//! parameter mapped affinely), between the refit's sample points otherwise (a monotone map is
//! not linear between crossings). A surface not proved within the zone after the most points
//! is [`PatchRefusal::PastTolerance`].

use scx_brep::Document;
use scx_brep::op::Cx;
use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::trig::Ranged;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::fit::{self, End};
use scx_nurbs::{Approach, CompatibleCurves, NurbsCurve};
use scx_nurbs_surface::fit::{Edge, SurfaceFitError, interpolate, interpolate_rows};
use scx_nurbs_surface::{CompatibleSurfaces, Net, NurbsSurface, ParamAxis};
use scx_surface::certificate::{Node, SpanBound, SpanCertificate};

use super::across::{AcrossFace, held_edges, network_holds};
use super::{
    H, PatchError, PatchRefusal, PatchSide, PatchUnsupported, defect, form_of, from_net, held,
    homogeneous, lift, project, target, unit, worse,
};
use crate::Made;
use crate::blend::EndOrder;
use crate::face::{Bound, face};
use scx_num::cert::{Basis, Owed};

/// The fewest curves of a Gordon family.
pub const MIN_CURVES: usize = 2;
/// The most curves of a Gordon family (the pin's limit).
pub const MAX_CURVES: usize = 64;

/// The highest cross degree.
pub(super) const CROSS_DEGREE: usize = 3;
/// The refit's first points a span.
const REFIT_FIRST: usize = 8;
/// The refit's most points a span.
const REFIT_MOST: usize = 64;
/// The most pieces one crossing search keeps before it calls the curves touching.
const MAX_LEAVES: usize = 4096;
/// The relative agreement of the weights' ratios on the exact path.
const WEIGHT_AGREEMENT: f64 = 1e-10;
/// The samples a curve's points are taken at for the network's size, less one.
const SIZE_SAMPLES: usize = 16;
/// The most Gauss-Newton steps of a closest pair.
const CLOSEST_STEPS: usize = 64;
/// The most halvings of one Gauss-Newton step.
const CLOSEST_HALVINGS: usize = 40;

/// How a Gordon surface was built.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GordonFit {
    /// From the curves' own forms: each is the surface's iso-curve.
    Exact,
    /// From the curves refitted through `points` samples a span between crossings.
    Refitted {
        /// The samples a span.
        points: usize,
    },
}

/// A Gordon surface's face and how far each given curve is from it.
#[derive(Debug, Clone, PartialEq)]
pub struct GordonFaces {
    /// The face.
    pub face: scx_brep::FaceId,
    /// For each u-curve in the order given, the proved bound of its distance from the
    /// surface's iso-curve.
    pub us: Vec<SpanBound>,
    /// For each v-curve, likewise.
    pub vs: Vec<SpanBound>,
    /// How the surface was built.
    pub fit: GordonFit,
}

/// The Gordon surface through the network of the u-curves `us` and the v-curves `vs` (module
/// docs of `gordon`): one face over the whole of a NURBS surface whose iso-curves at the
/// crossings are the curves, and for each curve the proved bound of its distance from the
/// surface.
///
/// The surface's `v = 0` side is `us[0]` and its `v = 1` side the last u-curve; its `u = 0`
/// side is `vs[0]`, its `u = 1` side the last v-curve. Each curve runs whichever way its
/// crossings rise.
///
/// # Errors
///
/// [`PatchError::Refused`] for a family of fewer than [`MIN_CURVES`] or more than
/// [`MAX_CURVES`] curves, a pair of curves not crossing exactly once within the zone (or
/// running together), crossings out of order, a curve running past an outer curve, a curve
/// whose ends meet or an interval not finite or past its curve, and a surface not proved
/// within the zone after the refit's most points ([`PatchRefusal::PastTolerance`]);
/// [`PatchError::Unsupported`] for a curve with no exact NURBS form, or rational curves whose
/// net's weights are not all positive; [`PatchError::Compatible`] where the forms cannot be
/// made compatible exactly; [`PatchError::Exhausted`] and [`PatchError::Stopped`] from the
/// crossing search and the certificates; [`PatchError::Make`] where the face's constructor
/// refuses. Per-curve refusals count the u-curves first, then the v-curves.
pub fn gordon(
    us: &[PatchSide],
    vs: &[PatchSide],
    cx: &mut Cx<'_>,
) -> Result<Made<GordonFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = gordon_within(us, vs, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`gordon`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn gordon_within(
    us: &[PatchSide],
    vs: &[PatchSide],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<GordonFaces>, PatchError> {
    let doc = cx.doc;
    let stop = cx.stop;
    let (net, accuracy) = network_of(us, vs, *doc, budget, stop)?;
    let (made, fit) = surface_face(&net, accuracy, None, cx, budget, stop)?;
    Ok(Made {
        body: made.body,
        faces: GordonFaces {
            face: made.faces.0,
            us: made.faces.1,
            vs: made.faces.2,
            fit,
        },
    })
}

/// A Gordon surface held against the faces beside its first and last u-curve: the face, each
/// curve's proved bound, how it was built and what the continuity rests on.
#[derive(Debug, Clone, PartialEq)]
pub struct HeldGordonFaces {
    /// The face.
    pub face: scx_brep::FaceId,
    /// For each u-curve in the order given, the proved bound of its distance from the
    /// surface's iso-curve.
    pub us: Vec<SpanBound>,
    /// For each v-curve, likewise.
    pub vs: Vec<SpanBound>,
    /// How the surface was built.
    pub fit: GordonFit,
    /// `Some(Basis::Sampled { owed: Owed::BoundaryContinuity })` where a curve is held G1 or
    /// G2 (the fit's continuity); `None` for a network holding nothing.
    pub basis: Option<Basis>,
}

/// The Gordon surface through the network of `us` and `vs` ([`gordon`]), its first u-curve
/// held G1 or G2 against the faces of `across[0]` and its last against `across[1]` (row
/// `PT37d`, the pin's `network_surface` with an `EndCondition` on a u-curve and cross curves).
/// See the module docs ("Held"). Hold the v-curves by swapping the families; the pin holds
/// one family only.
///
/// # Errors
///
/// [`gordon`]'s; [`super::loft_curves_across`]'s for the held curves; where a v-curve meets a
/// held curve, [`PatchRefusal::CrossNotTangent`], [`PatchRefusal::TurnsBack`] and
/// [`PatchRefusal::CrossCurvature`] (the v-curve counted after the u-curves).
pub fn gordon_across(
    us: &[PatchSide],
    vs: &[PatchSide],
    across: [Option<AcrossFace<'_>>; 2],
    cx: &mut Cx<'_>,
) -> Result<Made<HeldGordonFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = gordon_across_within(us, vs, across, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`gordon_across`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn gordon_across_within(
    us: &[PatchSide],
    vs: &[PatchSide],
    across: [Option<AcrossFace<'_>>; 2],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<HeldGordonFaces>, PatchError> {
    let doc = cx.doc;
    let stop = cx.stop;
    let across = across.map(|a| a.filter(|a| a.order != EndOrder::G0));
    if across.iter().flatten().any(|a| a.order == EndOrder::G3) {
        return Err(PatchError::Unsupported(PatchUnsupported::AcrossOrder));
    }
    let held = across.iter().any(Option::is_some);
    let (net, accuracy) = network_of(us, vs, *doc, budget, stop)?;
    let holds = Holds {
        across,
        size: net.size()?,
    };
    let (made, fit) = surface_face(&net, accuracy, held.then_some(&holds), cx, budget, stop)?;
    Ok(Made {
        body: made.body,
        faces: HeldGordonFaces {
            face: made.faces.0,
            us: made.faces.1,
            vs: made.faces.2,
            fit,
            basis: held.then_some(Basis::Sampled {
                owed: Owed::BoundaryContinuity,
            }),
        },
    })
}

/// What a held network holds: the faces beside its first and last u-curve and its size.
struct Holds<'a> {
    across: [Option<AcrossFace<'a>>; 2],
    size: f64,
}

/// The network of `us` and `vs` (sizes checked, forms taken, crossings found) and the accuracy
/// its curves are certified to.
fn network_of(
    us: &[PatchSide],
    vs: &[PatchSide],
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Network, Accuracy), PatchError> {
    let (m, n) = (us.len(), vs.len());
    let sizes = MIN_CURVES..=MAX_CURVES;
    if !(sizes.contains(&m) && sizes.contains(&n)) {
        return Err(PatchError::Refused(PatchRefusal::Curves { us: m, vs: n }));
    }
    let zone = doc.resolution().zone().mm();
    let accuracy = target(doc)?;
    let mut cu = Vec::with_capacity(m);
    for (k, s) in us.iter().enumerate() {
        cu.push(form_of(k, s, zone, false)?);
    }
    let mut dv = Vec::with_capacity(n);
    for (l, s) in vs.iter().enumerate() {
        dv.push(form_of(m + l, s, zone, false)?);
    }
    Ok((network(cu, dv, zone, budget, stop)?, accuracy))
}

/// The face of the network's surface, exact where the crossings allow and refitted otherwise,
/// held where `holds` says: the body, the face with the u-curves' and v-curves' bounds, and the
/// fit.
#[allow(clippy::type_complexity)]
fn surface_face(
    net: &Network,
    accuracy: Accuracy,
    holds: Option<&Holds<'_>>,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<
    (
        Made<(scx_brep::FaceId, Vec<SpanBound>, Vec<SpanBound>)>,
        GordonFit,
    ),
    PatchError,
> {
    let m = net.us.len();
    let zone = accuracy.length().mm();
    let exact_surface = match exact(net, zone)? {
        Some((us, vs, grid)) => Some(blend(
            &us, &vs, &grid, &net.u_at, &net.v_at, holds, budget, stop,
        )?),
        None => None,
    };
    let (surface, bounds, fit) = match exact_surface {
        Some(surface) => {
            let bounds = net.certify_exact(&surface, accuracy, budget, stop)?;
            if within(&bounds, zone) {
                (surface, bounds, GordonFit::Exact)
            } else {
                refit(net, accuracy, holds, budget, stop)?
            }
        }
        None => refit(net, accuracy, holds, budget, stop)?,
    };
    let vs_bounds = bounds
        .get(m..)
        .ok_or(defect("the v-curves' bounds"))?
        .to_vec();
    let us_bounds = bounds
        .get(..m)
        .ok_or(defect("the u-curves' bounds"))?
        .to_vec();
    let domain = surface.domain();
    let made = face(&held(surface), &Bound::Box(domain), cx)?;
    Ok((
        Made {
            body: made.body,
            faces: (made.faces, us_bounds, vs_bounds),
        },
        fit,
    ))
}

/// A skin through curves in one direction and the proved bound of each curve's distance from it.
#[derive(Debug, Clone, PartialEq)]
pub struct LoftCurvesFaces {
    /// The face.
    pub face: scx_brep::FaceId,
    /// For each curve in the order given, the proved bound of its distance from the surface's
    /// iso-curve.
    pub curves: Vec<SpanBound>,
}

/// Unit samples a curve's distance to its neighbour is averaged over.
const LOFT_SAMPLES: usize = 16;

/// The surface through the curves `sides` in one direction, in order (the pin's
/// `network_surface` with curves one way: `S = P_u`, Gordon's sum without the cross family).
/// Each curve takes its exact NURBS form on `[0, 1]`, turned if it runs against the one before
/// (its ends nearer the other way round); the parameters across are the running mean distance
/// between neighbours (chord length across, The NURBS Book §9.2.1), so the surface is the
/// curves skinned across `v` with its `v = 0` side the first curve and its `v = 1` side the
/// last, of degree `min(3, count - 1)`. The iso-curve at each curve's parameter is the curve
/// itself, in homogeneous coordinates, so each is on the surface exactly; its proved bound is
/// returned.
///
/// # Errors
///
/// [`PatchError::Refused`] for fewer than [`MIN_CURVES`] or more than [`MAX_CURVES`] curves, a
/// curve whose ends meet or an interval not finite, two neighbours whose mean distance is not
/// above the zone; [`PatchError::Unsupported`] for a curve with no exact form;
/// [`PatchError::Compatible`] where the forms cannot be made compatible; the certificates'.
pub fn loft_curves(
    sides: &[PatchSide],
    cx: &mut Cx<'_>,
) -> Result<Made<LoftCurvesFaces>, PatchError> {
    let mut budget = cx.budget();
    let made = loft_curves_within(sides, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`loft_curves`] under the caller's `budget`.
pub(super) fn loft_curves_within(
    sides: &[PatchSide],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<LoftCurvesFaces>, PatchError> {
    let doc = cx.doc;
    let stop = cx.stop;
    let (strands, v_at) = loft_strands(sides, *doc)?;
    let works: Vec<NurbsCurve<4>> = strands.iter().map(|s| s.work.clone()).collect();
    let rows = CompatibleCurves::from_curves(&works).map_err(PatchError::Compatible)?;
    let q = CROSS_DEGREE.min(strands.len() - 1);
    let skin =
        interpolate_rows(&rows, &v_at, q, &Edge::Point, &Edge::Point).map_err(PatchError::Fit)?;
    loft_face(&skin, &strands, &v_at, cx, budget, stop)
}

/// A loft's curves in their exact forms, each turned to run as the one before, and the
/// parameters across (the running mean distance between neighbours, over 1).
pub(super) fn loft_strands(
    sides: &[PatchSide],
    doc: Document,
) -> Result<(Vec<Strand>, Vec<f64>), PatchError> {
    let m = sides.len();
    if !(MIN_CURVES..=MAX_CURVES).contains(&m) {
        return Err(PatchError::Refused(PatchRefusal::Curves { us: m, vs: 0 }));
    }
    let zone = doc.resolution().zone().mm();
    let mut rails: Vec<NurbsCurve<3>> = Vec::with_capacity(m);
    for (k, side) in sides.iter().enumerate() {
        let mut form = form_of(k, side, zone, false)?;
        if let Some(before) = rails.last() {
            let [a0, a1] = super::ends(before)?;
            let [b0, b1] = super::ends(&form)?;
            if b0.distance(a0) + b1.distance(a1) > b1.distance(a0) + b0.distance(a1) {
                form = form.reversed();
            }
        }
        rails.push(form);
    }
    let strands: Vec<Strand> = rails
        .into_iter()
        .map(|rail| {
            let work = unit(&homogeneous(&rail)?)?;
            Ok(Strand {
                rail,
                work,
                own: vec![0.0, 1.0],
            })
        })
        .collect::<Result<_, PatchError>>()?;
    let mut v_at = vec![0.0];
    for w in strands.windows(2) {
        let [a, b] = w else {
            return Err(defect("a pair of curves"));
        };
        let mut sum = 0.0;
        for i in 0..=LOFT_SAMPLES {
            let s = i as f64 / LOFT_SAMPLES as f64;
            sum += a.point(s)?.distance(b.point(s)?);
        }
        let step = sum / (LOFT_SAMPLES + 1) as f64;
        if step.is_nan() || step <= zone {
            return Err(PatchError::Refused(PatchRefusal::Touching {
                u: v_at.len() - 1,
                v: v_at.len(),
            }));
        }
        v_at.push(v_at.last().copied().unwrap_or(0.0) + step);
    }
    let total = v_at.last().copied().unwrap_or(1.0);
    for v in &mut v_at {
        *v /= total;
    }
    if let Some(l) = v_at.last_mut() {
        *l = 1.0;
    }
    Ok((strands, v_at))
}

/// The face of a loft's skin (homogeneous, polynomial in four dimensions) and each curve's
/// proved bound from its iso-curve.
pub(super) fn loft_face(
    skin: &NurbsSurface<4>,
    strands: &[Strand],
    v_at: &[f64],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Made<LoftCurvesFaces>, PatchError> {
    let doc = *cx.doc;
    let accuracy = target(doc)?;
    let (nu, nv) = (skin.points().nrows(), skin.points().ncols());
    let surface = from_net(
        skin.knot_vector(ParamAxis::U).clone(),
        skin.knot_vector(ParamAxis::V).clone(),
        nu,
        nv,
        skin.points().points(),
    )?;
    let mut curves = Vec::with_capacity(strands.len());
    for (c, &v) in strands.iter().zip(v_at) {
        let nodes: Vec<(f64, f64)> = (0..=LOFT_NODES)
            .map(|i| i as f64 / LOFT_NODES as f64)
            .map(|x| (x, x))
            .collect();
        curves.push(bound(
            &surface,
            c,
            &nodes,
            |x| [x, v],
            accuracy,
            budget,
            stop,
        )?);
    }
    let domain = surface.domain();
    let made = face(&held(surface), &Bound::Box(domain), cx)?;
    Ok(Made {
        body: made.body,
        faces: LoftCurvesFaces {
            face: made.faces,
            curves,
        },
    })
}

/// Nodes a loft's curve is bounded between.
const LOFT_NODES: usize = 8;

/// One curve of the network, turned so its crossings rise.
pub(super) struct Strand {
    /// The given form, turned.
    rail: NurbsCurve<3>,
    /// Its homogeneous form on `[0, 1]`.
    pub(super) work: NurbsCurve<4>,
    /// Its own crossing parameters on `[0, 1]`, one for each curve of the other family, the
    /// ends exactly 0 and 1.
    own: Vec<f64>,
}

impl Strand {
    /// The rail's parameter at the unit parameter `s`.
    fn rail_at(&self, s: f64) -> f64 {
        let d = self.rail.domain();
        if s >= 1.0 {
            d.max()
        } else {
            d.min() + (d.max() - d.min()) * s
        }
    }

    /// The rail's point at the unit parameter `s`.
    pub(super) fn point(&self, s: f64) -> Result<Point3, PatchError> {
        super::at(&self.rail, self.rail_at(s))
    }
}

/// The network: both families turned, their crossings and common parameters.
struct Network {
    us: Vec<Strand>,
    vs: Vec<Strand>,
    /// The common parameters along `u`, one for each v-curve.
    u_at: Vec<f64>,
    /// The common parameters along `v`, one for each u-curve.
    v_at: Vec<f64>,
    /// The crossing points, `cross[k][l]` the middle of u-curve `k`'s and v-curve `l`'s
    /// points there.
    cross: Vec<Vec<Point3>>,
}

/// The network of the forms: crossings found, curves turned, ends checked (module docs).
fn network(
    cu: Vec<NurbsCurve<3>>,
    dv: Vec<NurbsCurve<3>>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Network, PatchError> {
    let (m, n) = (cu.len(), dv.len());
    // pairs[k][l]: the unit parameters on u-curve k and v-curve l.
    let mut pairs = vec![vec![(0.0, 0.0); n]; m];
    for (k, c) in cu.iter().enumerate() {
        for (l, d) in dv.iter().enumerate() {
            let found = crossings(c, d, zone, budget, stop)?
                .ok_or(PatchError::Refused(PatchRefusal::Touching { u: k, v: l }))?;
            let &[(s, t)] = found.as_slice() else {
                return Err(PatchError::Refused(PatchRefusal::Crossings {
                    u: k,
                    v: l,
                    count: found.len(),
                }));
            };
            let slot = pairs
                .get_mut(k)
                .and_then(|r| r.get_mut(l))
                .ok_or(defect("a crossing's slot"))?;
            *slot = (unit_of(c, s), unit_of(d, t));
        }
    }
    let mut us = Vec::with_capacity(m);
    for (k, c) in cu.into_iter().enumerate() {
        let own: Vec<f64> = pairs
            .get(k)
            .ok_or(defect("a u-curve's crossings"))?
            .iter()
            .map(|p| p.0)
            .collect();
        us.push(strand(c, own, k, zone)?);
    }
    let mut vs = Vec::with_capacity(n);
    for (l, d) in dv.into_iter().enumerate() {
        let own: Vec<f64> = pairs
            .iter()
            .map(|row| row.get(l).map(|p| p.1))
            .collect::<Option<_>>()
            .ok_or(defect("a v-curve's crossings"))?;
        vs.push(strand(d, own, m + l, zone)?);
    }
    let u_at = common(us.iter().map(|s| s.own.as_slice()), n)?;
    let v_at = common(vs.iter().map(|s| s.own.as_slice()), m)?;
    let mut cross = Vec::with_capacity(m);
    for c in &us {
        let mut row = Vec::with_capacity(n);
        for (l, d) in vs.iter().enumerate() {
            let k = cross.len();
            let (Some(&s), Some(&t)) = (c.own.get(l), d.own.get(k)) else {
                return Err(defect("a crossing's parameters"));
            };
            row.push(c.point(s)?.lerp(d.point(t)?, 0.5));
        }
        cross.push(row);
    }
    Ok(Network {
        us,
        vs,
        u_at,
        v_at,
        cross,
    })
}

/// The unit parameter of `c`'s parameter `t`.
fn unit_of(c: &NurbsCurve<3>, t: f64) -> f64 {
    let d = c.domain();
    ((t - d.min()) / (d.max() - d.min())).clamp(0.0, 1.0)
}

/// Curve `index`'s strand: turned so its crossings `own` rise (refused if they neither rise
/// nor fall), its outer crossings at its ends (refused past the zone) and set to 0 and 1.
fn strand(
    rail: NurbsCurve<3>,
    mut own: Vec<f64>,
    index: usize,
    zone: f64,
) -> Result<Strand, PatchError> {
    let rising = own.windows(2).all(|w| matches!(w, [a, b] if a < b));
    let falling = own.windows(2).all(|w| matches!(w, [a, b] if a > b));
    let rail = if rising {
        rail
    } else if falling {
        for s in &mut own {
            *s = 1.0 - *s;
        }
        rail.reversed()
    } else {
        return Err(PatchError::Refused(PatchRefusal::Order(index)));
    };
    let work = unit(&homogeneous(&rail)?)?;
    let mut out = Strand { rail, work, own };
    let (Some(&first), Some(&last)) = (out.own.first(), out.own.last()) else {
        return Err(defect("a curve without crossings"));
    };
    let [start, end] = super::ends(&out.rail)?;
    if out.point(first)?.distance(start) > zone || out.point(last)?.distance(end) > zone {
        return Err(PatchError::Refused(PatchRefusal::Overhang(index)));
    }
    if let Some(f) = out.own.first_mut() {
        *f = 0.0;
    }
    if let Some(l) = out.own.last_mut() {
        *l = 1.0;
    }
    Ok(out)
}

/// The means of the rows `own` (each of `count` rising parameters, the ends 0 and 1).
fn common<'a>(own: impl Iterator<Item = &'a [f64]>, count: usize) -> Result<Vec<f64>, PatchError> {
    let mut sum = vec![0.0; count];
    let mut rows = 0_usize;
    for row in own {
        if row.len() != count {
            return Err(defect("a row of crossings"));
        }
        for (s, x) in sum.iter_mut().zip(row) {
            *s += x;
        }
        rows += 1;
    }
    let mut at: Vec<f64> = sum.iter().map(|s| s / rows as f64).collect();
    if let Some(f) = at.first_mut() {
        *f = 0.0;
    }
    if let Some(l) = at.last_mut() {
        *l = 1.0;
    }
    if !at.windows(2).all(|w| matches!(w, [a, b] if a < b)) {
        return Err(defect("common parameters that do not rise"));
    }
    Ok(at)
}

/// An interval of a curve's parameter.
type Piece = (f64, f64);

/// A pair of pieces the search keeps: `convex` where the squared distance is proved convex
/// over it (one closest pair, found from anywhere in it), otherwise both pieces are within
/// the zone.
#[derive(Clone, Copy)]
struct Leaf {
    a: Piece,
    b: Piece,
    convex: bool,
}

/// The crossings of `a` and `b` within `zone`, as parameter pairs, or `None` past
/// [`MAX_LEAVES`] pieces (module docs).
fn crossings(
    a: &NurbsCurve<3>,
    b: &NurbsCurve<3>,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<(f64, f64)>>, PatchError> {
    let span = |c: &NurbsCurve<3>| (c.domain().min(), c.domain().max());
    let mut leaves = Vec::new();
    if !search(a, b, zone, (span(a), span(b)), &mut leaves, budget, stop)? {
        return Ok(None);
    }
    let mut out = Vec::new();
    for run in runs(&leaves) {
        // Candidates: one closest pair a convex leaf, one a run of small leaves.
        let mut found: Vec<(f64, f64, f64)> = Vec::new();
        let small: Vec<Leaf> = run.iter().copied().filter(|l| !l.convex).collect();
        for leaf in run.iter().filter(|l| l.convex) {
            found.extend(closest(a, b, &[*leaf])?);
        }
        for part in runs(&small) {
            found.extend(closest(a, b, &part)?);
        }
        found.retain(|x| x.2 <= zone);
        // Candidates joined by points all within the zone are one crossing.
        let mut group: Vec<usize> = (0..found.len()).collect();
        for i in 0..found.len() {
            for j in i + 1..found.len() {
                let (Some(&x), Some(&y)) = (found.get(i), found.get(j)) else {
                    continue;
                };
                if joined(a, b, x, y, zone) {
                    let (ri, rj) = (root(&group, i), root(&group, j));
                    if let Some(g) = group.get_mut(ri.max(rj)) {
                        *g = ri.min(rj);
                    }
                }
            }
        }
        for i in 0..found.len() {
            if root(&group, i) != i {
                continue;
            }
            let best = (0..found.len())
                .filter(|&j| root(&group, j) == i)
                .filter_map(|j| found.get(j).copied())
                .min_by(|x, y| x.2.total_cmp(&y.2));
            if let Some((s, t, _)) = best {
                out.push((s, t));
            }
        }
    }
    out.sort_by(|x, y| x.0.total_cmp(&y.0));
    Ok(Some(out))
}

/// Subdivides `start` (module docs): a pair of pieces further apart than the zone is
/// dropped, one whose squared distance is [`convex`] or whose pieces are both within the
/// zone is kept in `leaves`, the rest halved. `false` past [`MAX_LEAVES`].
fn search(
    a: &NurbsCurve<3>,
    b: &NurbsCurve<3>,
    zone: f64,
    start: (Piece, Piece),
    leaves: &mut Vec<Leaf>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PatchError> {
    let boxed = |c: &NurbsCurve<3>, i: Piece| c.point_over(Ivl::new(i.0, i.1), Approach::Above);
    let mut stack = vec![start];
    while let Some((ia, ib)) = stack.pop() {
        budget.charge(1).map_err(PatchError::Exhausted)?;
        stop.check().map_err(|_| PatchError::Stopped)?;
        let (ba, bb) = (boxed(a, ia), boxed(b, ib));
        let mut gap = 0.0_f64;
        for (x, y) in ba.iter().zip(&bb) {
            let g = (x.lo - y.hi).max(y.lo - x.hi).max(0.0);
            gap += g * g;
        }
        // NaN (an enclosure not finite) keeps the pair.
        if gap.sqrt() > zone {
            continue;
        }
        let diag = |bx: &[Ivl; 3]| {
            let s: f64 = bx.iter().map(|i| (i.hi - i.lo) * (i.hi - i.lo)).sum();
            s.sqrt()
        };
        let mid = |i: Piece| 0.5 * (i.0 + i.1);
        let splits = |i: Piece| {
            let h = mid(i);
            h > i.0 && h < i.1
        };
        let (da, db) = (diag(&ba), diag(&bb));
        let small_a = da <= zone || !splits(ia);
        let small_b = db <= zone || !splits(ib);
        let keep = if small_a && small_b {
            Some(false)
        } else if convex(a, b, ia, ib) {
            Some(true)
        } else {
            None
        };
        if let Some(convex) = keep {
            leaves.push(Leaf {
                a: ia,
                b: ib,
                convex,
            });
            if leaves.len() > MAX_LEAVES {
                return Ok(false);
            }
        } else if !small_a && (small_b || db <= da) {
            let h = mid(ia);
            stack.push(((h, ia.1), ib));
            stack.push(((ia.0, h), ib));
        } else {
            let h = mid(ib);
            stack.push((ia, (h, ib.1)));
            stack.push((ia, (ib.0, h)));
        }
    }
    Ok(true)
}

/// Whether `g(s, t) = |a(s) - b(t)|^2 / 2` is proved strictly convex over `ia x ib`: both
/// curves once continuously differentiable there (no inner knot of multiplicity at their
/// degree) and the enclosure of its Hessian
/// `[[a'.a' + a''.F, -a'.b'], [-a'.b', b'.b' - b''.F]]`, `F = a - b`, positive definite for
/// every matrix in it. Then `g` has one minimum over the pair, the points within any distance
/// of each other are a convex set, and descent from anywhere in it finds the minimum.
fn convex(a: &NurbsCurve<3>, b: &NurbsCurve<3>, ia: Piece, ib: Piece) -> bool {
    let smooth = |c: &NurbsCurve<3>, i: Piece| {
        c.knot_vector()
            .breakpoints()
            .all(|(k, count)| k <= i.0 || k >= i.1 || count < c.degree())
    };
    if !(smooth(a, ia) && smooth(b, ib)) {
        return false;
    }
    let (pa, [a1, a2]) = a.jet_over::<Ivl, 2>(Ivl::new(ia.0, ia.1), Approach::Above);
    let (pb, [b1, b2]) = b.jet_over::<Ivl, 2>(Ivl::new(ib.0, ib.1), Approach::Above);
    let dot = |x: &[Ivl; 3], y: &[Ivl; 3]| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
    let sq = |x: &[Ivl; 3]| x[0].sqr() + x[1].sqr() + x[2].sqr();
    let f = [pa[0] - pb[0], pa[1] - pb[1], pa[2] - pb[2]];
    let h11 = sq(&a1) + dot(&a2, &f);
    let h22 = sq(&b1) - dot(&b2, &f);
    let h12 = dot(&a1, &b1);
    if !(h11.lo > 0.0 && h22.lo > 0.0) {
        return false;
    }
    let det = Ivl::from(h11.lo) * Ivl::from(h22.lo) - h12.sqr();
    det.lo > 0.0
}

/// Whether every point between the candidates `x` and `y` (the box of their parameters) is
/// proved within `zone`: then they are one crossing.
fn joined(
    a: &NurbsCurve<3>,
    b: &NurbsCurve<3>,
    x: (f64, f64, f64),
    y: (f64, f64, f64),
    zone: f64,
) -> bool {
    let ivl = |p: f64, q: f64| Ivl::new(p.min(q), p.max(q));
    let pa = a.point_over(ivl(x.0, y.0), Approach::Above);
    let pb = b.point_over(ivl(x.1, y.1), Approach::Above);
    let far = (pa[0] - pb[0]).sqr() + (pa[1] - pb[1]).sqr() + (pa[2] - pb[2]).sqr();
    far.hi <= zone * zone
}

/// The runs of `leaves`: those touching on both curves, grouped.
fn runs(leaves: &[Leaf]) -> Vec<Vec<Leaf>> {
    let touch = |x: Piece, y: Piece| x.0 <= y.1 && y.0 <= x.1;
    let mut group: Vec<usize> = (0..leaves.len()).collect();
    for i in 0..leaves.len() {
        for j in i + 1..leaves.len() {
            let (Some(x), Some(y)) = (leaves.get(i), leaves.get(j)) else {
                continue;
            };
            if touch(x.a, y.a) && touch(x.b, y.b) {
                let (ri, rj) = (root(&group, i), root(&group, j));
                if let Some(g) = group.get_mut(ri.max(rj)) {
                    *g = ri.min(rj);
                }
            }
        }
    }
    let mut runs: Vec<(usize, Vec<Leaf>)> = Vec::new();
    for (i, &leaf) in leaves.iter().enumerate() {
        let r = root(&group, i);
        match runs.iter_mut().find(|(g, _)| *g == r) {
            Some((_, v)) => v.push(leaf),
            None => runs.push((r, vec![leaf])),
        }
    }
    runs.into_iter().map(|(_, v)| v).collect()
}

/// The root of `i`'s group.
fn root(group: &[usize], mut i: usize) -> usize {
    while let Some(&g) = group.get(i) {
        if g == i {
            break;
        }
        i = g;
    }
    i
}

/// The closest pair of points of `a` and `b` over a run of leaves: Gauss-Newton from the
/// leaf whose middles are closest, held within the run's box (a parameter at its end with
/// its step outward is held there and the other solved alone) and the step halved until the
/// distance falls; the parameters and the distance. Over one convex leaf this is its one
/// minimum.
fn closest(
    a: &NurbsCurve<3>,
    b: &NurbsCurve<3>,
    run: &[Leaf],
) -> Result<Option<(f64, f64, f64)>, PatchError> {
    let dist = |s: f64, t: f64| -> Result<f64, PatchError> {
        Ok(super::at(a, s)?.distance(super::at(b, t)?))
    };
    let mut best: Option<(f64, f64, f64)> = None;
    let (mut lo_a, mut hi_a, mut lo_b, mut hi_b) = (f64::MAX, f64::MIN, f64::MAX, f64::MIN);
    for leaf in run {
        let (ia, ib) = (leaf.a, leaf.b);
        lo_a = lo_a.min(ia.0);
        hi_a = hi_a.max(ia.1);
        lo_b = lo_b.min(ib.0);
        hi_b = hi_b.max(ib.1);
        let (s, t) = (0.5 * (ia.0 + ia.1), 0.5 * (ib.0 + ib.1));
        let d = dist(s, t)?;
        if best.is_none_or(|x| d < x.2) {
            best = Some((s, t, d));
        }
    }
    let Some((mut s, mut t, mut d)) = best else {
        return Ok(None);
    };
    for _ in 0..CLOSEST_STEPS {
        let (pa, [da]) = a
            .jet::<1>(s, Approach::Above)
            .map_err(PatchError::Compatible)?;
        let (pb, [db]) = b
            .jet::<1>(t, Approach::Above)
            .map_err(PatchError::Compatible)?;
        let r = [pa[0] - pb[0], pa[1] - pb[1], pa[2] - pb[2]];
        // J = [da, -db]; solve (J^T J) x = -J^T r.
        let dot = |x: &[f64; 3], y: &[f64; 3]| x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
        let (aa, ab, bb) = (dot(&da, &da), -dot(&da, &db), dot(&db, &db));
        let (ga, gb) = (dot(&da, &r), -dot(&db, &r));
        let det = aa * bb - ab * ab;
        if !(det.abs() > 0.0 && det.is_finite()) {
            break;
        }
        let (mut ds, mut dt) = (-(bb * ga - ab * gb) / det, -(aa * gb - ab * ga) / det);
        let held = |x: f64, step: f64, lo: f64, hi: f64| {
            (x <= lo && step < 0.0) || (x >= hi && step > 0.0)
        };
        match (held(s, ds, lo_a, hi_a), held(t, dt, lo_b, hi_b)) {
            (true, true) => break,
            (true, false) => (ds, dt) = (0.0, -gb / bb),
            (false, true) => (ds, dt) = (-ga / aa, 0.0),
            (false, false) => {}
        }
        let mut next = None;
        for _ in 0..CLOSEST_HALVINGS {
            let (ns, nt) = ((s + ds).clamp(lo_a, hi_a), (t + dt).clamp(lo_b, hi_b));
            let nd = dist(ns, nt)?;
            if nd < d {
                next = Some((ns, nt, nd));
                break;
            }
            (ds, dt) = (0.5 * ds, 0.5 * dt);
        }
        let Some(n) = next else {
            break;
        };
        (s, t, d) = n;
    }
    Ok(Some((s, t, d)))
}

/// The homogeneous curve `c` scaled by `f` (the same curve).
fn scaled(c: &NurbsCurve<4>, f: f64) -> Result<NurbsCurve<4>, PatchError> {
    if f == 1.0 {
        return Ok(c.clone());
    }
    let pts = c.points().iter().map(|p| p.map(|x| x * f)).collect();
    NurbsCurve::new(c.knot_vector().clone(), pts, None).map_err(PatchError::Compatible)
}

/// The homogeneous point of `c` at `s`.
fn at4(c: &NurbsCurve<4>, s: f64) -> Result<H, PatchError> {
    c.point(s, Approach::Above).map_err(PatchError::Compatible)
}

/// The curves of the exact surface where the crossings allow it (module docs): the u-curves
/// and v-curves scaled to agree in weight and the grid of crossings; `None` where they do not.
#[allow(clippy::type_complexity)]
fn exact(
    net: &Network,
    zone: f64,
) -> Result<Option<(Vec<NurbsCurve<4>>, Vec<NurbsCurve<4>>, Vec<H>)>, PatchError> {
    let (m, n) = (net.us.len(), net.vs.len());
    // wc[k][l], wd[k][l]: the weights at the common parameters.
    let mut wc = vec![vec![0.0; n]; m];
    let mut wd = vec![vec![0.0; n]; m];
    for (k, (c, &v)) in net.us.iter().zip(&net.v_at).enumerate() {
        for (l, (d, &u)) in net.vs.iter().zip(&net.u_at).enumerate() {
            let (hc, hd) = (at4(&c.work, u)?, at4(&d.work, v)?);
            if project(hc).distance(project(hd)) > zone {
                return Ok(None);
            }
            if let (Some(a), Some(b)) = (
                wc.get_mut(k).and_then(|r| r.get_mut(l)),
                wd.get_mut(k).and_then(|r| r.get_mut(l)),
            ) {
                *a = hc[3];
                *b = hd[3];
            }
        }
    }
    // a_k wc = b_l wd: a_0 = 1, b_l = wc[0][l] / wd[0][l], a_k = b_0 wd[k][0] / wc[k][0].
    let w = |t: &[Vec<f64>], k: usize, l: usize| t.get(k).and_then(|r| r.get(l)).copied();
    let mut b = Vec::with_capacity(n);
    for l in 0..n {
        let (Some(c), Some(d)) = (w(&wc, 0, l), w(&wd, 0, l)) else {
            return Err(defect("a crossing's weights"));
        };
        b.push(c / d);
    }
    let b0 = b.first().copied().ok_or(defect("a v-curve's scale"))?;
    let mut a = Vec::with_capacity(m);
    for k in 0..m {
        let (Some(c), Some(d)) = (w(&wc, k, 0), w(&wd, k, 0)) else {
            return Err(defect("a crossing's weights"));
        };
        a.push(b0 * d / c);
    }
    for (k, &ak) in a.iter().enumerate() {
        for (l, &bl) in b.iter().enumerate() {
            let (Some(c), Some(d)) = (w(&wc, k, l), w(&wd, k, l)) else {
                return Err(defect("a crossing's weights"));
            };
            let (x, y) = (ak * c, bl * d);
            if (x - y).abs() > WEIGHT_AGREEMENT * x.abs().max(y.abs()) {
                return Ok(None);
            }
        }
    }
    let mut us = Vec::with_capacity(m);
    let mut grid = Vec::with_capacity(m * n);
    for (c, &ak) in net.us.iter().zip(&a) {
        let c = scaled(&c.work, ak)?;
        for &u in &net.u_at {
            grid.push(at4(&c, u)?);
        }
        us.push(c);
    }
    let mut vs = Vec::with_capacity(n);
    for (d, &bl) in net.vs.iter().zip(&b) {
        vs.push(scaled(&d.work, bl)?);
    }
    Ok(Some((us, vs, grid)))
}

/// `S = L1 + L2 - T` of the homogeneous u-curves `us` and v-curves `vs` on `[0, 1]`, crossing
/// at `grid` (`grid[k n + l]` u-curve `k`'s crossing with v-curve `l`) at the common
/// parameters `u_at` and `v_at` (module docs), held where `holds` says ("Held").
#[allow(clippy::too_many_arguments)]
fn blend(
    us: &[NurbsCurve<4>],
    vs: &[NurbsCurve<4>],
    grid: &[H],
    u_at: &[f64],
    v_at: &[f64],
    holds: Option<&Holds<'_>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<NurbsSurface<3>, PatchError> {
    let (m, n) = (us.len(), vs.len());
    let p = CROSS_DEGREE.min(n - 1);
    let cols = CompatibleCurves::from_curves(vs).map_err(PatchError::Compatible)?;
    let l2 = interpolate_rows(&cols, u_at, p, &Edge::Point, &Edge::Point)
        .map_err(PatchError::Fit)?
        .swapped();
    let (l1, t) = if let Some(h) = holds {
        let fits = network_holds(us, vs, u_at, v_at, &h.across, h.size, budget, stop)?;
        held_skins(us, grid, &fits, u_at, v_at, p)?
    } else {
        let q = CROSS_DEGREE.min(m - 1);
        let rows = CompatibleCurves::from_curves(us).map_err(PatchError::Compatible)?;
        let l1 = interpolate_rows(&rows, v_at, q, &Edge::Point, &Edge::Point)
            .map_err(PatchError::Fit)?;
        // The tensor grid: row l along u, column k along v.
        let mut tensor = Vec::with_capacity(m * n);
        for l in 0..n {
            for k in 0..m {
                tensor.push(
                    *grid
                        .get(k * n + l)
                        .ok_or(defect("a crossing of the grid"))?,
                );
            }
        }
        let tensor = Net::new(n, m, tensor).map_err(PatchError::Surface)?;
        let t = interpolate(&tensor, u_at, v_at, (p, q)).map_err(PatchError::Fit)?;
        (l1, t)
    };
    let all = CompatibleSurfaces::from_surfaces(ParamAxis::U, &[l1, l2, t])
        .map_err(PatchError::Surface)?
        .into_surfaces();
    let all = CompatibleSurfaces::from_surfaces(ParamAxis::V, &all)
        .map_err(PatchError::Surface)?
        .into_surfaces();
    let [l1, l2, t] = all.as_slice() else {
        return Err(defect("three compatible surfaces"));
    };
    let (nets, size) = (
        [l1.points(), l2.points(), t.points()],
        (l1.points().nrows(), l1.points().ncols()),
    );
    if nets
        .iter()
        .any(|x| (x.nrows(), x.ncols()) != size || l1.is_rational())
    {
        return Err(defect("compatible nets of one size"));
    }
    let sum: Vec<H> = l1
        .points()
        .points()
        .iter()
        .zip(l2.points().points())
        .zip(t.points().points())
        .map(|((a, b), c)| {
            let mut h = *a;
            for ((o, y), z) in h.iter_mut().zip(b).zip(c) {
                *o += y - z;
            }
            h
        })
        .collect();
    from_net(
        l1.knot_vector(ParamAxis::U).clone(),
        l1.knot_vector(ParamAxis::V).clone(),
        size.0,
        size.1,
        &sum,
    )
}

/// The held `L1` and `T` ("Held" in the module docs): `L1` the u-curves skinned across `v`
/// with the derivative fits `fits` held at its first and last edge, `T` the rows `Pi_u` of the
/// grid skinned likewise with `Pi_u` of the fits' values at the crossings held, `Pi_u` the
/// interpolant across `u` of degree `p` that `L2` is made with. `T` is then the tensor
/// interpolant of `L1`'s data, so `L1 - T` vanishes on every v-curve.
fn held_skins(
    us: &[NurbsCurve<4>],
    grid: &[H],
    fits: &[Option<Vec<NurbsCurve<4>>>; 2],
    u_at: &[f64],
    v_at: &[f64],
    p: usize,
) -> Result<(NurbsSurface<4>, NurbsSurface<4>), PatchError> {
    let (m, n) = (us.len(), u_at.len());
    let extra: usize = fits.iter().flatten().map(Vec::len).sum();
    let q = CROSS_DEGREE.min(m - 1 + extra);
    // L1: the u-curves and the fits made compatible; held[end] = (orders, first fit's index).
    let mut curves = us.to_vec();
    let mut held = [None, None];
    for (f, slot) in fits.iter().zip(&mut held) {
        if let Some(f) = f {
            *slot = Some((f.len(), curves.len()));
            curves.extend(f.iter().cloned());
        }
    }
    let all = CompatibleCurves::from_curves(&curves).map_err(PatchError::Compatible)?;
    let (knots, points, _) = all.into_parts();
    let count = knots.point_count();
    let rows = CompatibleCurves::new(
        knots,
        m,
        points.get(..m * count).ok_or(defect("the rows"))?.to_vec(),
        None,
    )
    .map_err(PatchError::Compatible)?;
    let (edges, _) = held_edges(&points, count, held)?;
    let [start, end] = &edges;
    let l1 = interpolate_rows(&rows, v_at, q, start, end).map_err(PatchError::Fit)?;
    // T: Pi_u of each grid row and of each fit's values at the crossings.
    let ku = fit::averaging(u_at, p, 0, 0).map_err(|cause| {
        PatchError::Fit(SurfaceFitError::Fit {
            axis: ParamAxis::U,
            cause,
        })
    })?;
    let pi_u = |data: &[H]| {
        fit::interpolate_on(&ku, data, u_at, &End::Point, &End::Point)
            .map(|s| s.points().to_vec())
            .map_err(|cause| {
                PatchError::Fit(SurfaceFitError::Fit {
                    axis: ParamAxis::U,
                    cause,
                })
            })
    };
    let mut points = Vec::with_capacity((m + extra) * n);
    for k in 0..m {
        points.extend(pi_u(
            grid.get(k * n..(k + 1) * n).ok_or(defect("a grid row"))?,
        )?);
    }
    for f in fits.iter().flatten().flatten() {
        let at: Vec<H> = u_at.iter().map(|&u| at4(f, u)).collect::<Result<_, _>>()?;
        points.extend(pi_u(&at)?);
    }
    let count = ku.point_count();
    let t_rows = CompatibleCurves::new(
        ku,
        m,
        points
            .get(..m * count)
            .ok_or(defect("the rows of T"))?
            .to_vec(),
        None,
    )
    .map_err(PatchError::Compatible)?;
    let (t_edges, _) = held_edges(&points, count, held)?;
    let [start, end] = &t_edges;
    let t = interpolate_rows(&t_rows, v_at, q, start, end).map_err(PatchError::Fit)?;
    Ok((l1, t))
}

/// Whether every bound is within the zone.
fn within(bounds: &[SpanBound], zone: f64) -> bool {
    bounds
        .iter()
        .all(|b| matches!(b, SpanBound::Bounded(x) if x.mm() <= zone))
}

impl Network {
    /// The network's size: the diagonal of the box of its curves' points at 17 samples each
    /// (the pin's `size`, which `CURVATURE_TOL` is a share of for flat faces).
    fn size(&self) -> Result<f64, PatchError> {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for s in self.us.iter().chain(&self.vs) {
            for i in 0..=SIZE_SAMPLES {
                let p = s.point(i as f64 / SIZE_SAMPLES as f64)?.to_array();
                for ((l, h), x) in lo.iter_mut().zip(&mut hi).zip(p) {
                    *l = l.min(x);
                    *h = h.max(x);
                }
            }
        }
        Ok(lo
            .iter()
            .zip(&hi)
            .map(|(l, h)| (h - l) * (h - l))
            .sum::<f64>()
            .sqrt())
    }

    /// Each curve's bound on the exact surface, between its crossings: u-curves first.
    fn certify_exact(
        &self,
        surface: &NurbsSurface<3>,
        accuracy: Accuracy,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<SpanBound>, PatchError> {
        let mut out = Vec::with_capacity(self.us.len() + self.vs.len());
        for (c, &v) in self.us.iter().zip(&self.v_at) {
            let nodes: Vec<(f64, f64)> = self.u_at.iter().map(|&u| (u, u)).collect();
            out.push(bound(
                surface,
                c,
                &nodes,
                |x| [x, v],
                accuracy,
                budget,
                stop,
            )?);
        }
        for (d, &u) in self.vs.iter().zip(&self.u_at) {
            let nodes: Vec<(f64, f64)> = self.v_at.iter().map(|&v| (v, v)).collect();
            out.push(bound(
                surface,
                d,
                &nodes,
                |x| [u, x],
                accuracy,
                budget,
                stop,
            )?);
        }
        Ok(out)
    }
}

/// The proved bound of `strand`'s distance from `surface` over its nodes, each `(x, s)`: the
/// surface's parameter `x` along the curve (placed by `uv`) and the strand's unit parameter
/// `s`. Stops at the first piece past `accuracy` (its bound is returned).
fn bound(
    surface: &NurbsSurface<3>,
    strand: &Strand,
    nodes: &[(f64, f64)],
    uv: impl Fn(f64) -> [f64; 2],
    accuracy: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<SpanBound, PatchError> {
    let node = |(x, s): (f64, f64)| {
        let [u, v] = uv(x);
        Node {
            t: strand.rail_at(s),
            uv: Point2::new(u, v),
        }
    };
    let mut certificate = SpanCertificate::new(surface, &strand.rail);
    let mut out = SpanBound::Bounded(Length::from_mm(0.0));
    for w in nodes.windows(2) {
        let [a, b] = w else {
            return Err(defect("a pair of nodes"));
        };
        let got = certificate.bound(node(*a), node(*b), accuracy, budget, stop)?;
        out = worse(out, got);
        if !matches!(out, SpanBound::Bounded(x) if x.mm() <= accuracy.length().mm()) {
            break;
        }
    }
    Ok(out)
}

/// The refitted surface (module docs): the surface, the bounds (u-curves first) and the fit.
fn refit(
    net: &Network,
    accuracy: Accuracy,
    holds: Option<&Holds<'_>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(NurbsSurface<3>, Vec<SpanBound>, GordonFit), PatchError> {
    let zone = accuracy.length().mm();
    let mut reached = SpanBound::Unbounded;
    let mut per_span = REFIT_FIRST;
    while per_span <= REFIT_MOST {
        reached = SpanBound::Bounded(Length::from_mm(0.0));
        let u_sites = samples(&net.u_at, per_span);
        let v_sites = samples(&net.v_at, per_span);
        let mut us = Vec::with_capacity(net.us.len());
        for (k, c) in net.us.iter().enumerate() {
            let at_cross = |l: usize| net.cross.get(k).and_then(|r| r.get(l)).copied();
            us.push(refitted(
                c,
                &net.u_at,
                &u_sites,
                per_span,
                at_cross,
                ParamAxis::U,
            )?);
        }
        let mut vs = Vec::with_capacity(net.vs.len());
        for (l, d) in net.vs.iter().enumerate() {
            let at_cross = |k: usize| net.cross.get(k).and_then(|r| r.get(l)).copied();
            vs.push(refitted(
                d,
                &net.v_at,
                &v_sites,
                per_span,
                at_cross,
                ParamAxis::V,
            )?);
        }
        let mut grid = Vec::with_capacity(net.us.len() * net.vs.len());
        for row in &net.cross {
            grid.extend(row.iter().map(|&p| lift(p, 1.0)));
        }
        let surface = blend(&us, &vs, &grid, &net.u_at, &net.v_at, holds, budget, stop)?;
        let mut bounds = Vec::with_capacity(us.len() + vs.len());
        let mut ok = true;
        for (c, &v) in net.us.iter().zip(&net.v_at) {
            let nodes = mapped(&net.u_at, &c.own, &u_sites)?;
            let b = bound(&surface, c, &nodes, |x| [x, v], accuracy, budget, stop)?;
            reached = worse(reached, b);
            bounds.push(b);
            if !within(&[b], zone) {
                ok = false;
                break;
            }
        }
        if ok {
            for (d, &u) in net.vs.iter().zip(&net.u_at) {
                let nodes = mapped(&net.v_at, &d.own, &v_sites)?;
                let b = bound(&surface, d, &nodes, |x| [u, x], accuracy, budget, stop)?;
                reached = worse(reached, b);
                bounds.push(b);
                if !within(&[b], zone) {
                    ok = false;
                    break;
                }
            }
        }
        if ok {
            return Ok((surface, bounds, GordonFit::Refitted { points: per_span }));
        }
        per_span *= 2;
    }
    Err(PatchError::Refused(PatchRefusal::PastTolerance {
        bound: reached,
    }))
}

/// `per_span` even steps across each span of `at`, every `at` itself (exactly), the last
/// included.
fn samples(at: &[f64], per_span: usize) -> Vec<f64> {
    let mut out = Vec::with_capacity(at.len().saturating_sub(1) * per_span + 1);
    for w in at.windows(2) {
        if let [a, b] = w {
            for i in 0..per_span {
                let f = i as f64 / per_span as f64;
                out.push(if i == 0 { *a } else { a + (b - a) * f });
            }
        }
    }
    if let Some(&l) = at.last() {
        out.push(l);
    }
    out
}

/// The nodes `(x, phi(x))` at each site `x`: `phi` the monotone map from `at` to `own`.
fn mapped(at: &[f64], own: &[f64], sites: &[f64]) -> Result<Vec<(f64, f64)>, PatchError> {
    sites
        .iter()
        .map(|&x| monotone(at, own, x).map(|s| (x, s)))
        .collect()
}

/// The strand refitted (module docs): its points at its monotone map of each site, the
/// crossing points `at_cross(i)` at the common parameters, interpolated at its own degree;
/// homogeneous with unit weights.
fn refitted(
    strand: &Strand,
    at: &[f64],
    sites: &[f64],
    per_span: usize,
    at_cross: impl Fn(usize) -> Option<Point3>,
    axis: ParamAxis,
) -> Result<NurbsCurve<4>, PatchError> {
    let mut points = Vec::with_capacity(sites.len());
    for (i, &x) in sites.iter().enumerate() {
        let p = if i % per_span == 0 {
            at_cross(i / per_span).ok_or(defect("a crossing point"))?
        } else {
            strand.point(monotone(at, &strand.own, x)?)?
        };
        points.push(p.to_array());
    }
    let degree = strand.rail.degree().clamp(1, sites.len() - 1);
    let c = fit::interpolate(&points, sites, degree, &End::Point, &End::Point)
        .map_err(|cause| PatchError::Fit(SurfaceFitError::Fit { axis, cause }))?
        .into_curve()
        .map_err(PatchError::Compatible)?;
    homogeneous(&c)
}

/// The monotone cubic through `(xs[i], ys[i])` (both rising) at `t`: Hermite pieces with the
/// Fritsch-Butland slopes (F. N. Fritsch and J. Butland, "A method for constructing local
/// monotone piecewise cubic interpolants", SIAM J. Sci. Stat. Comput. 5 (1984)), the secant
/// at the ends; it rises and is C1. The points themselves exactly.
fn monotone(xs: &[f64], ys: &[f64], t: f64) -> Result<f64, PatchError> {
    let n = xs.len();
    if n < 2 || ys.len() != n {
        return Err(defect("a monotone map of fewer than two points"));
    }
    let i = xs.partition_point(|&x| x <= t).clamp(1, n - 1) - 1;
    let pt = |j: usize| match (xs.get(j), ys.get(j)) {
        (Some(&x), Some(&y)) => Ok((x, y)),
        _ => Err(defect("a monotone map's point")),
    };
    let secant = |j: usize| -> Result<(f64, f64), PatchError> {
        let ((x0, y0), (x1, y1)) = (pt(j)?, pt(j + 1)?);
        Ok((x1 - x0, (y1 - y0) / (x1 - x0)))
    };
    let slope = |j: usize| -> Result<f64, PatchError> {
        if j == 0 {
            return Ok(secant(0)?.1);
        }
        if j + 1 == n {
            return Ok(secant(j - 1)?.1);
        }
        let ((h0, d0), (h1, d1)) = (secant(j - 1)?, secant(j)?);
        if d0 * d1 <= 0.0 {
            return Ok(0.0);
        }
        Ok(3.0 * (h0 + h1) / ((2.0 * h1 + h0) / d0 + (h1 + 2.0 * h0) / d1))
    };
    let ((x0, y0), (x1, y1)) = (pt(i)?, pt(i + 1)?);
    if t == x0 {
        return Ok(y0);
    }
    if t == x1 {
        return Ok(y1);
    }
    let h = x1 - x0;
    let s = (t - x0) / h;
    let (m0, m1) = (slope(i)?, slope(i + 1)?);
    let (s2, s3) = (s * s, s * s * s);
    let y = (2.0 * s3 - 3.0 * s2 + 1.0) * y0
        + (s3 - 2.0 * s2 + s) * h * m0
        + (-2.0 * s3 + 3.0 * s2) * y1
        + (s3 - s2) * h * m1;
    Ok(y.clamp(y0.min(y1), y0.max(y1)))
}

#[cfg(test)]
mod tests {
    use scx_num::budget::{Budget, Stop};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::{crossings, monotone, samples};

    /// The Bezier curve of `points`.
    fn bezier(points: &[[f64; 3]]) -> NurbsCurve<3> {
        let p = points.len() - 1;
        let mut knots = vec![0.0; p + 1];
        knots.extend(vec![1.0; p + 1]);
        NurbsCurve::new(KnotVector::new(p, knots).unwrap(), points.to_vec(), None).unwrap()
    }

    #[test]
    fn crossing_lines_are_one_convex_pair() {
        let a = bezier(&[[0.0, 0.0, 0.0], [2.0, 1.0, 1.0]]);
        let b = bezier(&[[0.0, 1.0, 0.0], [2.0, 0.0, 1.0]]);
        let mut budget = Budget::unlimited();
        let got = crossings(&a, &b, 1e-6, &mut budget, &Stop::new())
            .unwrap()
            .unwrap();
        assert_eq!(budget.used(), 1);
        assert_eq!(got.len(), 1);
        assert!((got[0].0 - 0.5).abs() <= 1e-12 && (got[0].1 - 0.5).abs() <= 1e-12);
    }

    #[test]
    fn a_crossing_on_a_split_is_found_once() {
        // The parabola (2s - 1, (2s - 1)^2) is not convex against the line at the top level,
        // so the search halves both at 1/2, where they cross.
        let a = bezier(&[[-1.0, 1.0, 0.0], [0.0, -1.0, 0.0], [1.0, 1.0, 0.0]]);
        let b = bezier(&[[0.0, -1.0, 0.0], [0.0, 1.0, 0.0]]);
        let mut budget = Budget::unlimited();
        let got = crossings(&a, &b, 1e-6, &mut budget, &Stop::new())
            .unwrap()
            .unwrap();
        assert_eq!(got.len(), 1, "{got:?}");
        assert!((got[0].0 - 0.5).abs() <= 1e-9 && (got[0].1 - 0.5).abs() <= 1e-9);
        assert!(budget.used() < 100, "{}", budget.used());
    }

    #[test]
    fn overlapping_curves_run_past_the_leaves() {
        let a = bezier(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
        let b = bezier(&[[0.5, 0.0, 0.0], [1.5, 0.0, 0.0]]);
        let got = crossings(&a, &b, 1e-6, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(got.is_none());
    }

    #[test]
    fn the_monotone_map_goes_through_its_points_and_rises() {
        let xs = [0.0, 0.3, 0.5, 1.0];
        let ys = [0.0, 0.1, 0.7, 1.0];
        for (&x, &y) in xs.iter().zip(&ys) {
            assert_eq!(monotone(&xs, &ys, x).unwrap(), y);
        }
        let mut last = -1.0;
        for i in 0..=1000 {
            let y = monotone(&xs, &ys, f64::from(i) / 1000.0).unwrap();
            assert!(y >= last);
            last = y;
        }
    }

    #[test]
    fn samples_hold_the_common_parameters_exactly() {
        let at = [0.0, 0.3, 1.0];
        let s = samples(&at, 8);
        assert_eq!(s.len(), 17);
        assert_eq!(s[0], 0.0);
        assert_eq!(s[8], 0.3);
        assert_eq!(s[16], 1.0);
    }
}
