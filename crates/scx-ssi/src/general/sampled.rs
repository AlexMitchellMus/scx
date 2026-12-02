// Written for solidcorex. Apache-2.0.
//! The pin's sampled span test and the Hermite refit of a loose traced branch (row `BO40`,
//! moved here from the Boolean for `PT16b` so the local replace takes the same test): a
//! branch whose certificate is looser than the caller's bar is re-traced by Hermite cubic
//! spans and judged by the pin's `test_span_accuracy`. A sampled test, not a bound: a
//! caller that takes the result records it Sampled (`Owed::TracedSpan`).

use std::sync::Arc;

use scx_algo::krawczyk::solve4;
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::Surface;

use crate::error::SsiError;

/// A loose branch as the pin's intersector would emit it: re-traced by Hermite cubic spans
/// whose ends are points of the intersection (the pin marches Hermite cubics, so its curves
/// have few spans where the certified march's chords, at a sag within half the bar, have
/// thousands). The branch only guides: each span end is its point solved onto both surfaces
/// ([`onto`]), and each span is kept where the pin's span test passes on it, else halved
/// ([`hermite_spans`]); the whole is then judged by [`sampled_deviation`]. `None` where the
/// spans do not pass ([`MAX_HERMITE_SPANS`] reached, a span that cannot be halved or an end
/// that does not solve) or the test fails: the branch is then refused as before.
pub fn refit(
    curve: &NurbsCurve<3>,
    pcurves: &[Curve2; 2],
    surfaces: [&Surface; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(NurbsCurve<3>, [Curve2; 2], f64)>, SsiError> {
    // The refit spends at most a share of what the call has left, charged to it after: a
    // branch too costly to refit stays refused, and the call keeps the rest to build with.
    // A refit that runs out records the batch it was charging past its share; the call is
    // charged the share at most.
    let share = budget.remaining() / REFIT_BUDGET_SHARE;
    let mut own = Budget::new(share);
    let out = refit_within(curve, pcurves, surfaces, tol, &mut own, stop);
    budget.charge(own.used().min(share))?;
    out
}

/// [`refit`] within the budget it is given.
fn refit_within(
    curve: &NurbsCurve<3>,
    pcurves: &[Curve2; 2],
    surfaces: [&Surface; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(NurbsCurve<3>, [Curve2; 2], f64)>, SsiError> {
    let [Curve2::Nurbs(na), Curve2::Nurbs(nb)] = pcurves else {
        return Ok(None);
    };
    let uv: [&NurbsCurve<2>; 2] = [na, nb];
    let Some(spans) = hermite_spans(curve, uv, surfaces, tol, budget, stop)? else {
        return Ok(None);
    };
    let (Some(c3), Some(pa), Some(pb)) = (
        chain(&spans, |s| s.space),
        chain(&spans, |s| s.uv.0),
        chain(&spans, |s| s.uv.1),
    ) else {
        return Ok(None);
    };
    let pcurves = [pa, pb].map(|p| Curve2::Nurbs(Arc::new(p)));
    Ok(sampled_deviation(&c3, &pcurves, surfaces, tol).map(|dev| (c3, pcurves, dev)))
}

/// The share of the call's remaining budget a refit may spend, as its divisor ([`refit`]).
const REFIT_BUDGET_SHARE: u64 = 4;

/// The most Hermite spans a refit makes: [`scx_nurbs::fit::MAX_CONTROL_POINTS`] control
/// points of the chain.
const MAX_HERMITE_SPANS: usize = scx_nurbs::fit::MAX_CONTROL_POINTS / 3;

/// One end of a Hermite span: the point and the first derivative of the curve and of each
/// pcurve at a parameter.
#[derive(Clone, Copy)]
struct Jet<const D: usize> {
    at: [f64; D],
    d1: [f64; D],
}

/// A span's end on the curve and its two pcurves.
#[derive(Clone, Copy)]
struct Ends3 {
    t: f64,
    space: Jet<3>,
    uv: (Jet<2>, Jet<2>),
}

/// A Hermite span's Bezier points on the curve and its two pcurves, over `[from, to]`.
#[derive(Clone, Copy)]
struct Span3 {
    from: f64,
    to: f64,
    space: [[f64; 3]; 4],
    uv: ([[f64; 2]; 4], [[f64; 2]; 4]),
}

/// The jet of `c` at `t`, on the side `side` picks.
fn jet<const D: usize>(c: &NurbsCurve<D>, t: f64, side: Approach) -> Option<Jet<D>> {
    let [at, d1] = c.derivs::<2>(t, side).ok()?;
    Some(Jet { at, d1 })
}

/// The ends at `t`, each curve on the side `side` picks.
fn ends_at(
    curve: &NurbsCurve<3>,
    uv: [&NurbsCurve<2>; 2],
    t: f64,
    side: Approach,
) -> Option<Ends3> {
    let [a, b] = uv;
    Some(Ends3 {
        t,
        space: jet(curve, t, side)?,
        uv: (jet(a, t, side)?, jet(b, t, side)?),
    })
}

/// The branch's ends at `t` solved onto the intersection of `surfaces`, as the pin's
/// `SurfaceLocalSurfaceIntersect` solves each traced point: Newton on the four unknowns of
/// both pcurves' points, `S_A(u, v) = S_B(s, t)` and the middle of the two on the plane
/// through the branch's point across its tangent, from the pcurves' points (at most
/// [`ONTO_STEPS`] steps, while each step is at most half the last after the first two). The
/// point is the middle of the two surface points; the curve's derivative is along
/// `n_A x n_B`, on the branch's side and of its speed, and each pcurve's is the uv velocity
/// on its surface that gives it. `None` where Newton does not settle within a sixteenth of
/// `tol` (beside a pole, where a surface's chart is singular and the uv steps do not
/// contract): there the pin's step fails too, and the branch stays refused.
fn onto(e: Ends3, surfaces: [&Surface; 2], tol: f64) -> Option<Ends3> {
    let v3 = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    let x0 = Point3::new(e.space.at[0], e.space.at[1], e.space.at[2]);
    let n = Vec3::from(v3(e.space.d1).normalized()?);
    let mut uv = [e.uv.0.at, e.uv.1.at].map(|[u, v]| Point2::new(u, v));
    let partials = |s: &Surface, q: Point2| {
        let j = s.jet::<1>(q, [Approach::Above; 2]);
        Some((s.point(q), j.get(1, 0)?, j.get(0, 1)?))
    };
    let mut last = f64::INFINITY;
    let mut settled = None;
    for step in 0..ONTO_STEPS {
        let (pa, au, av) = partials(surfaces[0], uv[0])?;
        let (pb, bu, bv) = partials(surfaces[1], uv[1])?;
        let d = pa - pb;
        let m = pa + (pb - pa) * 0.5;
        let plane = (m - x0).dot(n);
        if d.length() <= tol / 16.0 && plane.abs() <= tol / 16.0 {
            settled = Some((m, [(au, av), (bu, bv)]));
        }
        let a = [
            [au.x, av.x, -bu.x, -bv.x],
            [au.y, av.y, -bu.y, -bv.y],
            [au.z, av.z, -bu.z, -bv.z],
            [
                0.5 * au.dot(n),
                0.5 * av.dot(n),
                0.5 * bu.dot(n),
                0.5 * bv.dot(n),
            ],
        ];
        let Ok([du, dv, ds, dt]) = solve4(&a, &[-d.x, -d.y, -d.z, -plane]) else {
            break;
        };
        let size = du.abs().max(dv.abs()).max(ds.abs()).max(dt.abs());
        if !size.is_finite() || (step >= 2 && size > 0.5 * last) {
            break;
        }
        let scale = uv[0]
            .x
            .abs()
            .max(uv[0].y.abs())
            .max(uv[1].x.abs())
            .max(uv[1].y.abs())
            + 1.0;
        if size <= 4.0 * f64::EPSILON * scale {
            break;
        }
        last = size;
        uv = [
            Point2::new(uv[0].x + du, uv[0].y + dv),
            Point2::new(uv[1].x + ds, uv[1].y + dt),
        ];
        settled = None;
    }
    let (m, [(au, av), (bu, bv)]) = settled?;
    let along = Vec3::from(au.cross(av).cross(bu.cross(bv)).normalized()?);
    let speed = v3(e.space.d1).length();
    let t = if along.dot(n) < 0.0 { -along } else { along } * speed;
    let velocity = |su: Vec3, sv: Vec3| {
        let (a, b, c) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let det = a * c - b * b;
        let (ru, rv) = (su.dot(t), sv.dot(t));
        (det > 0.0 && det.is_finite()).then(|| [(c * ru - b * rv) / det, (a * rv - b * ru) / det])
    };
    Some(Ends3 {
        t: e.t,
        space: Jet {
            at: [m.x, m.y, m.z],
            d1: [t.x, t.y, t.z],
        },
        uv: (
            Jet {
                at: uv[0].to_array(),
                d1: velocity(au, av)?,
            },
            Jet {
                at: uv[1].to_array(),
                d1: velocity(bu, bv)?,
            },
        ),
    })
}

/// The most Newton steps [`onto`] takes.
const ONTO_STEPS: usize = 16;

/// The cubic Hermite span from `a` to `b` over a parameter step `h`, as Bezier points.
fn hermite<const D: usize>(a: &Jet<D>, b: &Jet<D>, h: f64) -> [[f64; D]; 4] {
    let off = |p: [f64; D], d: [f64; D], k: f64| {
        let mut o = p;
        for (x, v) in o.iter_mut().zip(d) {
            *x += v * k;
        }
        o
    };
    [
        a.at,
        off(a.at, a.d1, h / 3.0),
        off(b.at, b.d1, -h / 3.0),
        b.at,
    ]
}

/// The cubic Bezier `p` at `s` in `[0, 1]`.
fn bezier3<const D: usize>(p: &[[f64; D]; 4], s: f64) -> [f64; D] {
    let r = 1.0 - s;
    let w = [r * r * r, 3.0 * r * r * s, 3.0 * r * s * s, s * s * s];
    let mut out = [0.0; D];
    for (q, wi) in p.iter().zip(w) {
        for (o, x) in out.iter_mut().zip(q) {
            *o += wi * x;
        }
    }
    out
}

/// The pin's march of Hermite spans (`sm_TraceCurve` with `TestSpanAccuracy`) over the
/// branch's parameter, with the branch as its predictor: each span a Hermite cubic of the
/// curve and its two pcurves through their ends solved onto the intersection ([`onto`]),
/// tested at [`SPAN_SAMPLES`] points (the pcurves' surface points within `tol` of each
/// other and of the curve's point, the pin's test, and the sample's first-order deviation
/// within `tol`, the test the whole is judged by), and halved at its middle parameter
/// where the test fails. The spans in order; `None` where more than [`MAX_HERMITE_SPANS`]
/// are needed, a failing span's middle is not inside it, an end does not solve, or the
/// refit's budget share runs out. The pin passes a span shorter than `1/1500` of the
/// interval untested; here every span is tested, and the span count and budget bound the
/// work instead.
fn hermite_spans(
    curve: &NurbsCurve<3>,
    uv: [&NurbsCurve<2>; 2],
    surfaces: [&Surface; 2],
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Span3>>, SsiError> {
    let d = curve.domain();
    let (lo, hi) = (d.min(), d.max());
    let solved =
        |t: f64, side: Approach| ends_at(curve, uv, t, side).and_then(|e| onto(e, surfaces, tol));
    let Some(mut last) = solved(lo, Approach::Above) else {
        return Ok(None);
    };
    let Some(end) = solved(hi, Approach::Below) else {
        return Ok(None);
    };
    // The span ends still ahead, the nearest last (the pin's stack).
    let mut ahead = vec![end];
    let mut out = Vec::new();
    while let Some(&next) = ahead.last() {
        stop.check().map_err(|_| SsiError::Stopped)?;
        // Out of the refit's share: not refitted (the call keeps the rest).
        if budget.charge(1).is_err() {
            return Ok(None);
        }
        let h = next.t - last.t;
        let span = Span3 {
            from: last.t,
            to: next.t,
            space: hermite(&last.space, &next.space, h),
            uv: (
                hermite(&last.uv.0, &next.uv.0, h),
                hermite(&last.uv.1, &next.uv.1, h),
            ),
        };
        // The pin's test (the surface points within `tol` of each other and of the curve's
        // point) and the first-order solve [`sampled_deviation`] judges the whole by: a span
        // the pin's test alone passes could fail the whole (row `PT16b`), so it is halved, as
        // is one with a sample the solve cannot place.
        let within = (1..=SPAN_SAMPLES).all(|i| {
            let s = f64::from(i) / f64::from(SPAN_SAMPLES + 1);
            let [x, y, z] = bezier3(&span.space, s);
            let [ua, va] = bezier3(&span.uv.0, s);
            let [ub, vb] = bezier3(&span.uv.1, s);
            let uv = [Point2::new(ua, va), Point2::new(ub, vb)];
            let apart = surfaces[0].point(uv[0]).distance(surfaces[1].point(uv[1]));
            apart <= tol
                && sample_deviation(Point3::new(x, y, z), uv, surfaces).is_some_and(|d| d <= tol)
        });
        if within {
            out.push(span);
            last = next;
            ahead.pop();
            continue;
        }
        let mid = last.t + h / 2.0;
        if out.len() + ahead.len() >= MAX_HERMITE_SPANS || mid <= last.t || mid >= next.t {
            return Ok(None);
        }
        let Some(m) = solved(mid, Approach::Above) else {
            return Ok(None);
        };
        ahead.push(m);
    }
    Ok(Some(out))
}

/// The C1 cubic through the spans' Bezier points that `pick` takes, each span between its
/// own two knots (each inner break a triple knot), on the branch's parameter.
fn chain<const D: usize>(
    spans: &[Span3],
    pick: impl Fn(&Span3) -> [[f64; D]; 4],
) -> Option<NurbsCurve<D>> {
    let (first, rest) = spans.split_first()?;
    let mut knots = vec![first.from; 4];
    let mut points = pick(first).to_vec();
    for s in rest {
        knots.extend([s.from; 3]);
        points.extend(pick(s).into_iter().skip(1));
    }
    let last = rest.last().unwrap_or(first);
    knots.extend([last.to; 4]);
    let kv = KnotVector::new(3, knots).ok()?;
    NurbsCurve::new(kv, points, None).ok()
}

/// How many points of each span the sampled span test checks: the pin's `NUM_TEST_POINTS`.
const SPAN_SAMPLES: u32 = 5;

/// Normals closer to parallel than this (the squared sine of their angle) leave the
/// sampled span test no plane pair to solve: the branch stays refused.
const SAMPLED_PARALLEL: f64 = 1e-12;

/// The pin's sampled span test (`intersect::surface_intersector::test_span_accuracy`,
/// ported for BO40): on each knot span of `curve`, [`SPAN_SAMPLES`] interior points, each
/// the curve's point `p` and each pcurve's point `S_i(uv_i(t))` on its surface. The
/// intersection near `p` is solved to first order on the plane across the curve (the two
/// tangent planes at the surface points and the plane through `p` across `n_a x n_b`, as
/// the pin's local point solve does by Newton); the deviation at the sample is the largest
/// of `p`'s distance from that point and from both surface points. The branch's deviation,
/// where every sample is within `tol`; `None` where one is not, where a pcurve is not on
/// the curve's parameter, or where the normals are parallel (a tangent contact the solve
/// cannot place). A sampled test, not a bound: the result is Sampled (`Owed::TracedSpan`).
pub fn sampled_deviation(
    curve: &NurbsCurve<3>,
    pcurves: &[Curve2; 2],
    surfaces: [&Surface; 2],
    tol: f64,
) -> Option<f64> {
    let d = curve.domain();
    if pcurves
        .iter()
        .any(|p| !matches!(p.domain(), ParamDomain::Bounded(pd) if pd == d))
    {
        return None;
    }
    let mut breaks: Vec<f64> = curve
        .knots()
        .iter()
        .copied()
        .filter(|&k| k >= d.min() && k <= d.max())
        .collect();
    breaks.dedup();
    let mut worst = 0.0_f64;
    for w in breaks.windows(2) {
        let &[k0, k1] = w else { continue };
        for i in 1..=SPAN_SAMPLES {
            let t = k0 + (k1 - k0) * f64::from(i) / f64::from(SPAN_SAMPLES + 1);
            let [x, y, z] = curve.point(t, Approach::Above).ok()?;
            let dev = sample_deviation(
                Point3::new(x, y, z),
                [pcurves[0].point(t), pcurves[1].point(t)],
                surfaces,
            )?;
            if dev > tol {
                return None;
            }
            worst = worst.max(dev);
        }
    }
    Some(worst)
}

/// One sample of [`sampled_deviation`]: the curve's point `p` and each pcurve's point `uv`
/// on its surface. The intersection near `p` solved to first order (the two tangent planes
/// and the plane through `p` across `n_a x n_b`); the largest of `p`'s distance from that
/// point and from both surface points. `None` where a normal is undefined, the normals are
/// parallel ([`SAMPLED_PARALLEL`]) or the deviation is not a number.
fn sample_deviation(p: Point3, uv: [Point2; 2], surfaces: [&Surface; 2]) -> Option<f64> {
    let mut on = [(Point3::ORIGIN, Vec3::ZERO); 2];
    for (o, (uv, s)) in on.iter_mut().zip(uv.into_iter().zip(surfaces)) {
        let n = s.normal(uv, [Approach::Above; 2])?;
        *o = (s.point(uv), Vec3::from(n));
    }
    let [(sa, na), (sb, nb)] = on;
    let along = na.cross(nb);
    let den = along.dot(along);
    if den <= SAMPLED_PARALLEL {
        return None;
    }
    let delta = (nb.cross(along) * na.dot(sa - p) + along.cross(na) * nb.dot(sb - p)) / den;
    let dev = delta.length().max(sa.distance(p)).max(sb.distance(p));
    (!dev.is_nan()).then_some(dev)
}
