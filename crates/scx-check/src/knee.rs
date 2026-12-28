// Written for solidcorex. Apache-2.0.
//! A true knee (PF2147, ruled 12-08 option (B), as a proof): a radius reading of tests 13
//! (a UV trim, [`TrimFault::Sharp`](crate::TrimFault::Sharp)) or 14 (an edge's curve,
//! `ShapeTest::Radius`) below the pin's scale tolerance is passed over where the turn is the
//! definition's, not a fit's: where two surfaces cross nearly tangent, their true crossing
//! turns as tightly as `|k1 - k2| / sin(angle)` (a hyperbola's knee: a round ending on a
//! cylinder `1e-4` rad from tangent turns at about `minor * 1e-4`). The pin's tolerance
//! (`bounded_scale`, a ten-thousandth of the curve's size per parameter) cannot tell that knee
//! from noise; the edge's certificate and the surfaces' closed forms can.
//!
//! A reading at the edge's parameter `t` is a true knee only when all of these hold:
//!
//! 1. the edge's recorded accuracy `a` is [`Basis::Certified`] with
//!    [`Claim::CurveToIntersection`]: the edge is proved within `a` of the crossing of its
//!    faces' surfaces. Or it is [`Basis::Decided`] (a crossing a sampled decision traced
//!    under `Proofs::Sample`, such as a blend's rib cut, row PF3784): `a` is then the
//!    sampled march's own bound, not a proof, and the knee is read on it as on a certified
//!    one; the check lists the edge as unchecked
//!    ([`Findings::unchecked`](crate::Findings::unchecked)), so the body is not proved
//!    either way. Or it is [`Basis::Sampled`] owing [`Owed::TracedSpan`] (a crossing the
//!    Boolean's refit took by the pin's sampled span test, row PF3845, ruling 12-13): `a` is
//!    the branch's largest sampled deviation, read as a decided one's; a knee passed on it
//!    lists the edge as unchecked owing that proof ([`sampled_knees`]), never as checked;
//! 2. the edge has exactly two uses, on two faces, each with a pcurve, and the faces' points at
//!    `t` lie within `a` (plus the use's own recorded bound) of the edge's point there. A trim
//!    may run on past its edge's end, and its readings cover the whole trim, as the pin's do:
//!    a reading there is read on the same run-on, and only within the knee's own length
//!    `1 / k` of the edge's end;
//! 3. the crossing's curvature `k` there, from the two surfaces' normals and normal
//!    curvatures ([`scx_surface::meet_curvature`]), has `8 a k < 1`: the accuracy is far below
//!    the true radius;
//! 4. the reading's image radius `r` on the surface (the trim's image's at its reading; for
//!    the edge's curve, its least radius on the span holding the failure, [`least_radius`])
//!    agrees with it: `|1 / r - k| <= 8 a k^2`. This is the sag bound: a curve kept within
//!    `a` of another over an arc of the knee's own length `1 / k` differs from it in mean
//!    curvature by at most `8 a k^2`.
//!
//! Otherwise the reading stands, as before. A fit's kink on a certified intersection reads a
//! small radius where the true one is large, so `|1 / r - k|` is far above `8 a k^2` and it
//! still fails.
//!
//! **Basis.** Conditions 1 to 3 are the certificate and closed forms, rounding aside. The
//! comparison in 4 is read at the reading's one parameter, as the readings themselves are (the
//! trims' readings are sampled, owed `TrimShape`). Each pass is recorded as a [`Knee`] in
//! [`Findings::knees`](crate::Findings::knees).
//!
//! **Work.** Only a reading below the tolerance asks; the first condition is a field read, so
//! an edge that is not a certified intersection costs nothing more.

use scx_brep::{Brep, Drafting, Edge, EdgeId, EdgeShape, Entity, FaceId, Stage, Use, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::budget::Budget;
use scx_num::cert::{Basis, Claim, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_nurbs::Approach;
use scx_surface::{Surface, meet_curvature};

use crate::CheckError;

/// A radius reading passed over as the definition's own knee (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct Knee {
    /// The edge.
    pub edge: EdgeId,
    /// The face whose trim was read (test 13), `None` for the edge's curve (test 14).
    pub face: Option<FaceId>,
    /// The edge's parameter.
    pub at: f64,
    /// The image radius read there, mm.
    pub reading: f64,
    /// The true crossing's radius there, `1 / k`, mm.
    pub radius: f64,
}

/// Whether an edge recorded on `basis` is a crossing of its two faces whose knee [`true_knee`]
/// may pass over: a certified crossing, a decided one, or a traced span's. A constructor that
/// would cut such a knee off as its own edge (row PF4052) leaves it to the check where
/// [`knees_pass`].
pub fn reads_knees(basis: &Basis) -> bool {
    // of several debts the leading one speaks
    match basis.lead() {
        Basis::Certified(cert) => cert.claim == Claim::CurveToIntersection,
        Basis::Decided { .. }
        | Basis::Sampled {
            owed: Owed::TracedSpan,
        } => true,
        Basis::Measured
        | Basis::Unproven(_)
        | Basis::Stated
        | Basis::Sampled { .. }
        | Basis::Deferred { .. }
        | Basis::Several(_) => false,
    }
}

/// The true crossing's radius at `t` where a reading of image radius `reading` there is the
/// definition's knee (module docs); `None` where it is not: where `edge` is not a certified
/// crossing of its two faces, the accuracy is not far below the true radius, or the reading
/// disagrees with it.
#[must_use]
pub fn true_knee(edge: Edge<'_>, t: f64, reading: f64) -> Option<f64> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    Crossing {
        accuracy: edge.accuracy()?,
        curve,
        interval: *interval,
        uses: edge.uses().map(on_face).collect::<Option<_>>()?,
    }
    .true_knee(t, reading)
}

/// A use's face and pcurve, and its own recorded bound; `None` without a pcurve.
fn on_face<S: Stage>(u: Use<'_, S>) -> Option<(FaceId, &Surface, &Curve2, f64)> {
    let UseGeom::Pcurve { curve, .. } = u.geom() else {
        return None;
    };
    let bound = u.bound().map_or(0.0, |b| b.acc.length().mm());
    Some((u.face().id(), u.face().surface(), curve, bound))
}

/// Whether every reading of the edge's curve and pcurves below the check's radius tolerance is a
/// true knee ([`true_knee`]), so that the check passes `edge` whole: `edge` a crossing of a draft
/// with its faces written. For a constructor that cuts a bend off as an edge of its own (row
/// PF4052) where the check would not pass it: a crossing known to no better than an eighth of its
/// bend's radius is not one the check can tell from a fit's (row PF10355). `false` for an edge
/// that is no NURBS curve with NURBS pcurves on two faces. Read at the check's places, and only
/// where a reading is below its tolerance.
///
/// # Errors
///
/// [`CheckError::Exhausted`]: the budget, charged a unit for each reading.
pub fn knees_pass(edge: Edge<'_, Drafting<'_>>, budget: &mut Budget) -> Result<bool, CheckError> {
    let (Some(accuracy), Some(EdgeShape::Curve { curve, interval })) =
        (edge.accuracy(), edge.shape())
    else {
        return Ok(false);
    };
    let Some(uses) = (edge.uses())
        .map(|u| u.and_then(on_face))
        .collect::<Option<Vec<_>>>()
    else {
        return Ok(false);
    };
    let Curve::Nurbs(c) = curve else {
        return Ok(false);
    };
    let mut trims = Vec::with_capacity(uses.len());
    for &(_, surface, trim, _) in &uses {
        let Curve2::Nurbs(trim) = trim else {
            return Ok(false);
        };
        trims.push((surface, &**trim));
    }
    let crossing = Crossing {
        accuracy,
        curve,
        interval: *interval,
        uses,
    };
    // the curve's own, read as test 14's failure is: where the span turns tightest
    for t in crate::trims::sharp_places(c, &[], budget)? {
        let passed = least_radius(curve, t).and_then(|(r, at)| crossing.true_knee(at, r));
        if passed.is_none() {
            return Ok(false);
        }
    }
    // each pcurve's, at the reading itself, as test 13's
    for (surface, trim) in trims {
        let passes = |t: f64, side: Approach| {
            (trim.derivs::<3>(t, side).ok())
                .and_then(|[uv, d1, d2]| image_radius(surface, uv, d1, d2))
                .is_some_and(|r| crossing.true_knee(t, r).is_some())
        };
        if !crate::trims::sharp_pass(trim, surface, passes, budget)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// An edge as [`true_knee`] reads it: its record, its curve, and its faces with their pcurves and
/// recorded bounds.
struct Crossing<'a> {
    accuracy: &'a Recorded,
    curve: &'a Curve,
    interval: Extent1d,
    uses: Vec<(FaceId, &'a Surface, &'a Curve2, f64)>,
}

impl Crossing<'_> {
    /// [`true_knee`].
    fn true_knee(&self, t: f64, reading: f64) -> Option<f64> {
        let Self {
            accuracy: acc,
            curve,
            interval,
            ..
        } = self;
        if !reads_knees(&acc.basis) {
            return None;
        }
        let a = acc.acc.length().mm();
        // a trim may run on past its edge's end, and the trims' readings cover the whole trim (as
        // the pin's); past the end the feet are read on the same run-on (below)
        let p = curve.point(t);
        let mut feet = Vec::with_capacity(2);
        for &(face, surface, trim, bound) in &self.uses {
            let uv = trim.point(t);
            // a NaN distance is refused too
            let off = surface.point(uv).distance(p);
            if !matches!(
                off.partial_cmp(&(a + bound)),
                Some(core::cmp::Ordering::Less | core::cmp::Ordering::Equal)
            ) {
                return None;
            }
            feet.push((face, surface, uv));
        }
        let [(fa, sa, ua), (fb, sb, ub)] = feet[..] else {
            return None;
        };
        if fa == fb {
            return None;
        }
        let k = meet_curvature(sa, ua, sb, ub, [Approach::Below; 2])?;
        // past the edge's end, only within the knee's own length of it: the same knee run on
        let near = (interval.min()..=interval.max()).contains(&t)
            || curve
                .point(t.clamp(interval.min(), interval.max()))
                .distance(p)
                <= 1.0 / k;
        let agrees = near && 8.0 * a * k < 1.0 && (1.0 / reading - k).abs() <= 8.0 * a * k * k;
        agrees.then(|| 1.0 / k)
    }
}

/// The radius of curvature of the image of the UV trim's point and derivatives `uv`, `d1`, `d2`
/// on `surface`, mm (infinite where it does not turn).
pub(crate) fn image_radius(
    surface: &Surface,
    uv: [f64; 2],
    d1: [f64; 2],
    d2: [f64; 2],
) -> Option<f64> {
    let jet = surface.jet::<2>(
        scx_num::vector2d::Point2::new(uv[0], uv[1]),
        [Approach::Below; 2],
    );
    let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    let (suu, suv, svv) = (jet.get(2, 0)?, jet.get(1, 1)?, jet.get(0, 2)?);
    let c1 = su * d1[0] + sv * d1[1];
    let c2 = suu * (d1[0] * d1[0])
        + suv * (2.0 * d1[0] * d1[1])
        + svv * (d1[1] * d1[1])
        + su * d2[0]
        + sv * d2[1];
    Some(radius3(c1, c2))
}

/// `|c'|^3 / |c' x c''|`.
pub(crate) fn radius3(c1: scx_num::vector3d::Vec3, c2: scx_num::vector3d::Vec3) -> f64 {
    let cross = c1.cross(c2).length();
    let speed = c1.length();
    if cross > 0.0 {
        speed * speed * speed / cross
    } else {
        f64::INFINITY
    }
}

/// The least radius of curvature of `curve` read on the span holding `t` (between the distinct
/// knots about it): at `t`, at each end and at [`SAMPLES`](crate::trims::SAMPLES) points
/// inside, each from its span's side; with its parameter. A test 14 failure's parameter is
/// where the radius crosses the tolerance, the edge of the stretch below it, so the knee is
/// read where the span turns tightest, sampled as the trims' readings are.
pub(crate) fn least_radius(curve: &Curve, t: f64) -> Option<(f64, f64)> {
    let Curve::Nurbs(c) = curve else {
        return None;
    };
    let dom = c.domain();
    let lo = c
        .knots()
        .iter()
        .copied()
        .filter(|&k| k <= t)
        .fold(dom.min(), f64::max);
    let hi = c
        .knots()
        .iter()
        .copied()
        .filter(|&k| k > t)
        .fold(dom.max(), f64::min);
    let v = |d: [f64; 3]| scx_num::vector3d::Vec3::new(d[0], d[1], d[2]);
    let n = crate::trims::SAMPLES + 1;
    let at = |s: f64, side: Approach| -> Option<(f64, f64)> {
        let [_, d1, d2] = c.derivs::<3>(s, side).ok()?;
        Some((radius3(v(d1), v(d2)), s))
    };
    let mut least = at(t, Approach::Above)?;
    for j in 0..=n {
        // usize to f64: a sample count, exact
        #[allow(clippy::cast_precision_loss)]
        let s = lo + (hi - lo) * (j as f64 / n as f64);
        let side = if j == n {
            Approach::Below
        } else {
            Approach::Above
        };
        if let Some(r) = at(s, side)
            && r.0 < least.0
        {
            least = r;
        }
    }
    Some(least)
}

/// The edges among `knees` whose record is [`Basis::Sampled`] owing [`Owed::TracedSpan`],
/// each with that proof: a knee passed on a sampled record (condition 1) leaves the edge
/// unchecked ([`Findings::unchecked`](crate::Findings::unchecked)), its debt in sight.
#[must_use]
pub(crate) fn sampled_knees(body: &Brep, knees: &[Knee]) -> Vec<(Entity, Owed)> {
    let mut out: Vec<(Entity, Owed)> = knees
        .iter()
        .filter_map(|k| {
            let rec = body.edge(k.edge)?.accuracy()?;
            matches!(
                rec.basis.lead(),
                Basis::Sampled {
                    owed: Owed::TracedSpan
                }
            )
            .then_some((Entity::Edge(k.edge), Owed::TracedSpan))
        })
        .collect();
    out.sort();
    out.dedup();
    out
}
