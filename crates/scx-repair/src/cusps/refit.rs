// Written for solidcorex. Apache-2.0.
//! The refit of a cusp edge's curve (PF2083 slice 2, the pin's strategy 14.3,
//! `try_refit_3d_cusp_edge`): candidate curves over the edge's interval, in the pin's order,
//! each handed to the caller, which installs it and keeps the first the check certifies.
//!
//! 1. **Refit within a distance** (non-rational curves only, as the pin): the certified
//!    refit ([`fit_within_most`], the pin's `refit_within` capped at [`REFIT_MOST`] control
//!    points) at a quarter, two fifths and a tenth of the edge's tolerance
//!    ([`REFIT_TARGETS`]), kept as a candidate where its certified bound is within half the
//!    tolerance ([`SHIFT_SHARE`], the pin's `allowed_shift`).
//! 2. **G1 bridges** (`try_bridge_3d_cusp_hooks`): for each failing parameter strictly
//!    inside, a hook near the start (the failing point within [`HOOK_REACH`] tolerances of
//!    the start point) is replaced by a cubic Bezier from the start to a point past it, the
//!    rest kept exactly; likewise near the end; and an interior cusp's span `[tf - h, tf + h]`
//!    by a bridge between its ends, with the pin's steps ([`HOOK_STEPS`], [`CUSP_HALVES`]).
//!    The bridge leaves (reaches) the kept curve along its tangent there, the free end along
//!    the reflected tangent (`build_g1_cubic_bridge`), and is kept as a candidate only where
//!    the replaced span and the bridge are within the tolerance of each other both ways (a
//!    certified one-sided Hausdorff distance each way, [`curve_curve_gap`], where the pin
//!    subdivides interval boxes) and the kept spans are within half of it of the source at the
//!    same parameters ([`deviation::distance_within`]).
//! 3. **Least squares** (the pin's fallback): the clamped cubic through the curve's end
//!    points closest to [`LSQ_SAMPLES`] `+ 1` even samples of it, on [`LSQ_SPANS`] even
//!    spans ([`least_squares`], the pin's `approx_knots`), kept as a candidate where its
//!    certified same-parameter distance from the curve ([`deviation::distance`]) is within
//!    half the tolerance.
//!
//! The candidates are the pin's; whether one is kept is not the pin's `GAP_SHARE` face-gap
//! acceptance but the check's own questions on the body with it (the module above). The
//! pin's constants are ported as named: they choose candidates, they certify nothing.

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_nurbs::fit::{End, FitAim, FitError, fit_within_most, least_squares};
use scx_nurbs::{Approach, KnotVector, NurbsCurve, deviation};
use scx_surface::{Aim, GapError, Short, curve_curve_gap};

use crate::error::RepairError;

/// The share of the edge's tolerance a refit may move the curve by (the pin's `GAP_SHARE`,
/// `try_refit_3d_cusp_edge`'s `allowed_shift`).
pub(super) const SHIFT_SHARE: f64 = 0.5;

/// The refit's aims, as shares of the edge's tolerance, in the pin's order.
pub(super) const REFIT_TARGETS: [f64; 3] = [0.25, 0.4, 0.1];

/// The refit's cap on control points (the pin's `refit_within(.., 128)`).
pub(super) const REFIT_MOST: usize = 128;

/// A failing point within this many tolerances of an end point is a hook at that end.
pub(super) const HOOK_REACH: f64 = 1.5;

/// How far past (before) the failing parameter a hook's bridge ends, as shares of the
/// interval, in the pin's order.
pub(super) const HOOK_STEPS: [f64; 9] = [0.005, 0.01, 0.02, 0.025, 0.03, 0.04, 0.06, 0.10, 0.16];

/// The half widths of an interior cusp's bridged span, as shares of the interval.
pub(super) const CUSP_HALVES: [f64; 4] = [0.015, 0.03, 0.06, 0.10];

/// The least-squares fit's sample steps (one more sample than this).
pub(super) const LSQ_SAMPLES: usize = 64;

/// The least-squares fit's span counts, in the pin's order.
pub(super) const LSQ_SPANS: [usize; 3] = [8, 16, 32];

type P3 = [f64; 3];

fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn norm(a: P3) -> f64 {
    dot(a, a).sqrt()
}

fn scaled(a: P3, s: f64) -> P3 {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn plus(a: P3, b: P3) -> P3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// The pin's `EFF_ZERO_PARAM` scaled to the interval.
fn param_zero(t0: f64, t1: f64) -> f64 {
    scx_num::math::EFF_ZERO_PARAM * (1.0 + t0.abs().max(t1.abs()))
}

/// The budget's and the stop's ends of a search, as the heal's errors; `None` for any other
/// failure (the candidate is then not made).
fn ended_fit(e: &FitError) -> Option<RepairError> {
    match e {
        FitError::Exhausted(_) => Some(RepairError::Exhausted { item: 0, work: 0 }),
        FitError::Stopped(_) => Some(RepairError::Cancelled),
        _ => None,
    }
}

fn ended_gap(e: &GapError) -> Option<RepairError> {
    match e {
        GapError::Undecided {
            why: Short::Exhausted(_),
            ..
        } => Some(RepairError::Exhausted { item: 0, work: 0 }),
        GapError::Undecided {
            why: Short::Stopped,
            ..
        } => Some(RepairError::Cancelled),
        _ => None,
    }
}

/// Each candidate for `src` (the edge's curve over its interval, which is its domain) of
/// tolerance `tol` failing at `at`, handed to `accept` in the pin's order until it answers
/// `true` (module docs); whether one was.
///
/// # Errors
///
/// [`RepairError::Exhausted`] and [`RepairError::Cancelled`] of the fits and distances;
/// `accept`'s own.
pub(super) fn refits(
    src: &NurbsCurve<3>,
    tol: f64,
    at: &[f64],
    budget: &mut Budget,
    stop: &Stop,
    accept: &mut dyn FnMut(NurbsCurve<3>) -> Result<bool, RepairError>,
) -> Result<bool, RepairError> {
    let allowed = SHIFT_SHARE * tol;
    // 1. The refit within a distance.
    if !src.is_rational() {
        for share in REFIT_TARGETS {
            let target = share * tol;
            if !(target.is_finite() && target > 0.0) {
                continue;
            }
            let aim = FitAim {
                within: target,
                degree: 3,
                start: None,
                end: None,
            };
            match fit_within_most(src, &aim, REFIT_MOST, budget, stop) {
                Ok(fit) if fit.bound.is_finite() && fit.bound <= allowed => {
                    if accept(fit.curve)? {
                        return Ok(true);
                    }
                }
                Ok(_) => {}
                Err(e) => {
                    if let Some(end) = ended_fit(&e) {
                        return Err(end);
                    }
                }
            }
        }
    }
    // 2. The bridges.
    if bridges(src, tol, at, budget, stop, accept)? {
        return Ok(true);
    }
    // 3. The least-squares fits.
    for spans in LSQ_SPANS {
        let Some(cand) = least_squares_fit(src, spans) else {
            continue;
        };
        let Ok(shift) = deviation::distance(src, &cand) else {
            continue;
        };
        if shift.is_finite() && shift <= allowed && accept(cand)? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The clamped cubic on `spans` even spans of `src`'s domain closest to its even samples,
/// through its end points (the pin's `fit_clamped_cubic`).
pub(super) fn least_squares_fit(src: &NurbsCurve<3>, spans: usize) -> Option<NurbsCurve<3>> {
    const DEGREE: usize = 3;
    let dom = src.domain();
    let (t0, t1) = (dom.min(), dom.max());
    if spans == 0 || LSQ_SAMPLES + 1 < spans + DEGREE {
        return None;
    }
    let mut t = Vec::with_capacity(LSQ_SAMPLES + 1);
    let mut data = Vec::with_capacity(LSQ_SAMPLES + 1);
    for i in 0..=LSQ_SAMPLES {
        let u = if i == LSQ_SAMPLES {
            t1
        } else {
            t0 + (t1 - t0) * (i as f64) / (LSQ_SAMPLES as f64)
        };
        data.push(src.point(u, Approach::Above).ok()?);
        t.push(u);
    }
    let mut knots = vec![t0; DEGREE + 1];
    for j in 1..spans {
        knots.push(t0 + (t1 - t0) * (j as f64) / (spans as f64));
    }
    knots.extend([t1; DEGREE + 1]);
    let kv = KnotVector::new(DEGREE, knots).ok()?;
    least_squares(&kv, &data, &t, &End::Point, &End::Point)
        .ok()?
        .into_curve()
        .ok()
}

/// `src`'s point and unit tangent at `t`, from `side`.
fn point_and_tangent(src: &NurbsCurve<3>, t: f64, side: Approach) -> Option<(P3, P3)> {
    let [p, d] = src.derivs::<2>(t, side).ok()?;
    let len = norm(d);
    (len.is_finite() && len > 0.0).then(|| (p, scaled(d, 1.0 / len)))
}

/// The clamped cubic Bezier over `[ta, tb]` from `pa` to `pb`, leaving along `tan_a` and
/// reaching along `tan_b`, a missing one the other reflected in the chord (or the chord) (the
/// pin's `build_g1_cubic_bridge`, its arms a third of the chord).
pub(super) fn g1_bridge(
    [ta, tb]: [f64; 2],
    pa: P3,
    pb: P3,
    tan_a: Option<P3>,
    tan_b: Option<P3>,
) -> Option<NurbsCurve<3>> {
    if !(ta.is_finite() && tb.is_finite() && tb > ta) {
        return None;
    }
    let chord = sub(pb, pa);
    let len = norm(chord);
    if !(len.is_finite() && len > scx_num::math::EFF_ZERO) {
        return None;
    }
    let hat = scaled(chord, 1.0 / len);
    let reflect = |t: P3| -> P3 {
        let r = sub(scaled(hat, 2.0 * dot(hat, t)), t);
        let n = norm(r);
        // the pin's 0.1: a reflection that does not run along the chord is the chord
        if dot(r, hat) > 0.1 && n > 0.0 {
            scaled(r, 1.0 / n)
        } else {
            hat
        }
    };
    let ha = match (tan_a, tan_b) {
        (Some(t), _) => t,
        (None, Some(t)) => reflect(t),
        (None, None) => hat,
    };
    let hb = match (tan_b, tan_a) {
        (Some(t), _) => t,
        (None, Some(t)) => reflect(t),
        (None, None) => hat,
    };
    let arm = len / 3.0;
    let points = vec![pa, plus(pa, scaled(ha, arm)), sub(pb, scaled(hb, arm)), pb];
    let kv = KnotVector::new(3, vec![ta, ta, ta, ta, tb, tb, tb, tb]).ok()?;
    NurbsCurve::new(kv, points, None).ok()
}

/// `pieces` joined end to end (each starting where the one before ends, exactly).
fn joined(pieces: &[NurbsCurve<3>]) -> Option<NurbsCurve<3>> {
    let (first, rest) = pieces.split_first()?;
    let mut out = first.clone();
    for p in rest {
        out = out.joined(p, 0.0).ok()?;
    }
    Some(out)
}

fn range(a: f64, b: f64) -> Option<Extent1d> {
    Extent1d::new(a, b)
}

/// Whether `cand` is within `limit` of `src` both ways over `[ta, tb]` (certified one-sided
/// distances) and within half of it at the same parameters outside (the pin's
/// `bridge_geometry_within`).
fn bridge_within(
    src: &NurbsCurve<3>,
    cand: &NurbsCurve<3>,
    [ta, tb]: [f64; 2],
    limit: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, RepairError> {
    let dom = src.domain();
    let (t0, t1) = (dom.min(), dom.max());
    let zero = param_zero(t0, t1);
    for (a, b) in [(t0, ta), (tb, t1)] {
        if b - a <= zero {
            continue;
        }
        match deviation::distance_within(src, cand, [a, b]) {
            Ok(s) if s.is_finite() && s <= SHIFT_SHARE * limit => {}
            _ => return Ok(false),
        }
    }
    let Some(over) = range(ta, tb) else {
        return Ok(false);
    };
    let (s, c) = (
        Curve::Nurbs(std::sync::Arc::new(src.clone())),
        Curve::Nurbs(std::sync::Arc::new(cand.clone())),
    );
    for (x, y) in [(&s, &c), (&c, &s)] {
        match curve_curve_gap(x, &over, y, &over, Aim::near(limit), budget, stop) {
            Ok(b) if b.exceeds(limit) == Some(false) => {}
            Ok(_) => return Ok(false),
            Err(e) => match ended_gap(&e) {
                Some(end) => return Err(end),
                None => return Ok(false),
            },
        }
    }
    Ok(true)
}

/// The bridges of step 2 (module docs), each handed to `accept` once its geometry is within
/// the tolerance; whether one was kept.
fn bridges(
    src: &NurbsCurve<3>,
    tol: f64,
    at: &[f64],
    budget: &mut Budget,
    stop: &Stop,
    accept: &mut dyn FnMut(NurbsCurve<3>) -> Result<bool, RepairError>,
) -> Result<bool, RepairError> {
    let dom = src.domain();
    let (t0, t1) = (dom.min(), dom.max());
    let span = t1 - t0;
    if !(span.is_finite() && span > scx_num::math::EFF_ZERO_PARAM) {
        return Ok(false);
    }
    let (Some(&p0), Some(&p1)) = (src.points().first(), src.points().last()) else {
        return Ok(false);
    };
    let zero = param_zero(t0, t1);
    let head = |ta: f64| range(t0, ta).and_then(|r| src.trimmed(r).ok());
    let tail = |tb: f64| range(tb, t1).and_then(|r| src.trimmed(r).ok());
    for &tf in at {
        if !(tf.is_finite() && tf > t0 + zero && tf < t1 - zero) {
            continue;
        }
        let Ok(pf) = src.point(tf, Approach::Above) else {
            continue;
        };
        // 1. A hook near the start: bridge [t0, tb], keep [tb, t1].
        if norm(sub(pf, p0)) <= HOOK_REACH * tol {
            for step in HOOK_STEPS {
                let tb = tf + step * span;
                if tb >= t1 - zero {
                    continue;
                }
                let (Some(rest), Some((_, tan_b))) =
                    (tail(tb), point_and_tangent(src, tb, Approach::Above))
                else {
                    continue;
                };
                let Some(&pb) = rest.points().first() else {
                    continue;
                };
                let chord = sub(pb, p0);
                if norm(chord) <= scx_num::math::EFF_ZERO || dot(chord, tan_b) <= 0.0 {
                    continue;
                }
                let Some(bridge) = g1_bridge([t0, tb], p0, pb, None, Some(tan_b)) else {
                    continue;
                };
                let Some(cand) = joined(&[bridge, rest]) else {
                    continue;
                };
                if bridge_within(src, &cand, [t0, tb], tol, budget, stop)? && accept(cand)? {
                    return Ok(true);
                }
            }
        }
        // 2. A hook near the end: keep [t0, ta], bridge [ta, t1].
        if norm(sub(pf, p1)) <= HOOK_REACH * tol {
            for step in HOOK_STEPS {
                let ta = tf - step * span;
                if ta <= t0 + zero {
                    continue;
                }
                let (Some(kept), Some((_, tan_a))) =
                    (head(ta), point_and_tangent(src, ta, Approach::Below))
                else {
                    continue;
                };
                let Some(&pa) = kept.points().last() else {
                    continue;
                };
                let chord = sub(p1, pa);
                if norm(chord) <= scx_num::math::EFF_ZERO || dot(chord, tan_a) <= 0.0 {
                    continue;
                }
                let Some(bridge) = g1_bridge([ta, t1], pa, p1, Some(tan_a), None) else {
                    continue;
                };
                let Some(cand) = joined(&[kept, bridge]) else {
                    continue;
                };
                if bridge_within(src, &cand, [ta, t1], tol, budget, stop)? && accept(cand)? {
                    return Ok(true);
                }
            }
        }
        // 3. An interior cusp: keep [t0, ta] and [tb, t1], bridge [ta, tb].
        for half in CUSP_HALVES {
            let (ta, tb) = (tf - half * span, tf + half * span);
            if ta <= t0 + zero || tb >= t1 - zero {
                continue;
            }
            let (Some(kept), Some(rest)) = (head(ta), tail(tb)) else {
                continue;
            };
            let (Some((_, tan_a)), Some((_, tan_b))) = (
                point_and_tangent(src, ta, Approach::Below),
                point_and_tangent(src, tb, Approach::Above),
            ) else {
                continue;
            };
            let (Some(&pa), Some(&pb)) = (kept.points().last(), rest.points().first()) else {
                continue;
            };
            let chord = sub(pb, pa);
            if dot(chord, tan_a) <= 0.0 || dot(chord, tan_b) <= 0.0 {
                continue;
            }
            let Some(bridge) = g1_bridge([ta, tb], pa, pb, Some(tan_a), Some(tan_b)) else {
                continue;
            };
            let Some(cand) = joined(&[kept, bridge, rest]) else {
                continue;
            };
            if bridge_within(src, &cand, [ta, tb], tol, budget, stop)? && accept(cand)? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    fn close(a: P3, b: P3) -> bool {
        norm(sub(a, b)) < 1e-12
    }

    /// The pin's `reparam_and_g1_bridge_preserve_endpoints_and_tangents` (its bridge half;
    /// the reparametrization is slice 1's): the bridge over `[0.8, 1]` runs from `(0.8, 0, 0)`
    /// to `(1, 0.02, 0)`, leaving along `x`, and arrives along that tangent reflected in the
    /// chord.
    #[test]
    fn a_g1_bridge_keeps_its_ends_and_tangents() {
        let (pa, pb) = ([0.8, 0.0, 0.0], [1.0, 0.02, 0.0]);
        let b = g1_bridge([0.8, 1.0], pa, pb, Some([1.0, 0.0, 0.0]), None).unwrap();
        assert!(close(b.point(0.8, Approach::Above).unwrap(), pa));
        assert!(close(b.point(1.0, Approach::Below).unwrap(), pb));
        let (_, ta) = point_and_tangent(&b, 0.8, Approach::Above).unwrap();
        assert!(close(ta, [1.0, 0.0, 0.0]), "{ta:?}");
        // the chord's direction `c`; the reflection of `x` in it is `2 (c . x) c - x`
        let c = scaled(sub(pb, pa), 1.0 / norm(sub(pb, pa)));
        let want = sub(scaled(c, 2.0 * c[0]), [1.0, 0.0, 0.0]);
        let (_, tb) = point_and_tangent(&b, 1.0, Approach::Below).unwrap();
        assert!(close(tb, scaled(want, 1.0 / norm(want))), "{tb:?} {want:?}");
        // no bridge over an empty interval or between one point
        assert!(g1_bridge([1.0, 1.0], pa, pb, None, None).is_none());
        assert!(g1_bridge([0.8, 1.0], pa, pa, None, None).is_none());
    }

    /// A cubic lies in every space of clamped cubics on even spans of its domain, so the
    /// least-squares fit on 8, 16 and 32 spans reproduces it (to rounding).
    #[test]
    fn the_least_squares_fit_reproduces_a_cubic() {
        let kv = KnotVector::new(3, vec![0., 0., 0., 0., 2., 2., 2., 2.]).unwrap();
        let src = NurbsCurve::new(
            kv,
            vec![[0., 0., 0.], [1., 2., 0.], [3., -1., 1.], [4., 0., 0.]],
            None,
        )
        .unwrap();
        for spans in LSQ_SPANS {
            let fit = least_squares_fit(&src, spans).unwrap();
            assert_eq!(fit.domain(), src.domain());
            for k in 0..=40 {
                let t = 2.0 * f64::from(k) / 40.0;
                let (p, q) = (
                    fit.point(t, Approach::Above).unwrap(),
                    src.point(t, Approach::Above).unwrap(),
                );
                assert!(norm(sub(p, q)) < 1e-9, "{spans} {t}: {p:?} {q:?}");
            }
        }
    }
}
