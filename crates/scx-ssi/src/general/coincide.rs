// Written for solidcorex. Apache-2.0.
//! A patch that lies on the field side's surface over its whole extent and is not affine in
//! that surface's uv (row PF686; the pin's `patches::coincide::boundary`). The field path
//! takes a coincident piece whole as a polygon only where the field side's uv is affine in
//! the piece's ([`field`](super::field)'s `overlap`); a patch with a curved side that
//! overlaps the extent with width has no polygon, and was refused.
//!
//! **Lying on the surface is proved.** Every Bézier cell of the patch over its extent is within
//! the coincidence of the field side's implicit form (`|g| < coincident W^k`, the bound the
//! field path takes a coincident piece by), so the whole patch is on that surface and the two
//! share every place inside both faces: [`SharedRegion::InBothFaces`], as two NURBS patches
//! that share a region are answered (row PF694). Where any cell is not proved within it, the
//! pair keeps its refusal.
//!
//! **The points beside the region.** The pin works out the region's outline: each patch's
//! sides where they lie inside the other, joined into loops. Here the outline is the faces'
//! own edges, and the answer names a point of each side that bounds the region: for each of
//! the patch's sides, the middle of the first run of its samples whose feet on the field side
//! lie inside that extent; for each side of the field side's extent, the first place a line
//! of a lattice over the patch leaves the extent across it, bisected. Only feet on the field
//! side are sought (its closed form), never a foot on the patch. They place the region for
//! the readers that ask at points (the faces' sense, the guard), and decide nothing else.
//! Inside is by more than the slack of a part of no width in that surface's uv (the
//! coincidence over the bound of its first partials, the rule `beside` reads a touch by), so a
//! patch that reaches no further into the other extent claims no region. Where no side has
//! such a run, the extents share no part a sample finds, and the pair keeps its refusal.

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::field::{bounds, slack, within};
use super::implicit::Implicit;
use super::net::Net;
use super::pieces::breaks;
use crate::error::SsiError;

/// The samples along a side: the ends and the points between them.
const SAMPLES: u32 = 32;

/// The halvings that place a lattice line's exit from the other extent.
const BISECT: u32 = 40;

/// The points beside the region the patch on surface `ns` over `ne` shares with the field
/// side `fs` over `fe`, each given on `ns` and on `fs`; `None` where the patch is not proved
/// to lie on `fs` (`form` its implicit form) or no side has a run inside the other extent.
///
/// # Errors
///
/// [`SsiError::Budget`] and [`SsiError::Stopped`]: one unit per cell and per sample.
pub(super) fn region(
    [ns, fs]: [&Surface; 2],
    [ne, fe]: [&Extent2d; 2],
    form: &Implicit,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<[Point2; 2]>>, SsiError> {
    if !lies_on(ns, ne, form, tol, budget, stop)? {
        return Ok(None);
    }
    // Inside by more than the slack of a part of no width, in each surface's uv: a patch that
    // reaches no further into the other is a touch, which is no region.
    let (Some(fe_in), Some(ne_in)) = (
        shrunk(fe, slack(fs, fe, tol)),
        shrunk(ne, slack(ns, ne, tol)),
    ) else {
        return Ok(None);
    };
    let mut at = Vec::new();
    for side in sides(ne) {
        budget.charge(u64::from(SAMPLES) + 1)?;
        stop.check()?;
        let mid = middle_inside(side, |q| {
            let foot = foot_on([ns, fs], fe, q, budget, stop)?;
            fe_in.contains_point(foot, 0.0).then_some([q, foot])
        });
        at.extend(mid);
    }
    // The other extent's sides inside the patch: where a line of the patch's lattice, inside
    // it by its slack, leaves that extent (bisected), the first for each side. Only the field
    // side's feet are sought, which its closed form gives.
    let mut beside: [Option<[Point2; 2]>; 4] = [None; 4];
    for [a, b] in lattice(&ne_in) {
        budget.charge(u64::from(SAMPLES) + 1)?;
        stop.check()?;
        let mut inside = |t: f64| {
            let q = a + (b - a) * t;
            foot_on([ns, fs], fe, q, budget, stop).map(|f| (fe_in.contains_point(f, 0.0), q, f))
        };
        let mut last: Option<(f64, bool)> = None;
        for i in 0..=SAMPLES {
            let t = f64::from(i) / f64::from(SAMPLES);
            let Some((now, ..)) = inside(t) else {
                last = None;
                continue;
            };
            if let Some((t0, was)) = last
                && was != now
            {
                // The ends of the step on each side; the inner one is kept.
                let (mut lo, mut hi) = if was { (t0, t) } else { (t, t0) };
                for _ in 0..BISECT {
                    let mid = 0.5 * (lo + hi);
                    match inside(mid) {
                        Some((true, ..)) => lo = mid,
                        Some((false, ..)) => hi = mid,
                        None => break,
                    }
                }
                if let Some((true, q, f)) = inside(lo)
                    && let Some(slot) = beside.get_mut(nearest_side(&fe_in, f))
                    && slot.is_none()
                {
                    *slot = Some([q, f]);
                }
            }
            last = Some((t, now));
        }
    }
    at.extend(beside.into_iter().flatten());
    Ok((!at.is_empty()).then_some(at))
}

/// The foot on `fs` of `ns` at `q`, a period at a time into `fe`.
fn foot_on(
    [ns, fs]: [&Surface; 2],
    fe: &Extent2d,
    q: Point2,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Point2> {
    let foot = fs
        .invert(ns.point(q), None, None, budget, stop)
        .ok()?
        .into_foot()
        .at;
    Some(into(fs, fe, foot))
}

/// The lines of a lattice over `e`, `SAMPLES + 1` each way, each as its two ends.
fn lattice(e: &Extent2d) -> Vec<[Point2; 2]> {
    let (lo, hi) = (e.min(), e.max());
    (0..=SAMPLES)
        .flat_map(|i| {
            let s = f64::from(i) / f64::from(SAMPLES);
            let (x, y) = (lo.x + (hi.x - lo.x) * s, lo.y + (hi.y - lo.y) * s);
            [
                [Point2::new(x, lo.y), Point2::new(x, hi.y)],
                [Point2::new(lo.x, y), Point2::new(hi.x, y)],
            ]
        })
        .collect()
}

/// Which side of `e` (as [`sides`] orders them) `q` lies nearest.
fn nearest_side(e: &Extent2d, q: Point2) -> usize {
    let d = [
        q.y - e.y_min(),
        e.x_max() - q.x,
        e.y_max() - q.y,
        q.x - e.x_min(),
    ];
    let mut k = 0;
    for (i, x) in d.iter().enumerate() {
        if x.abs() < d.get(k).map_or(f64::INFINITY, |y: &f64| y.abs()) {
            k = i;
        }
    }
    k
}

/// Whether every Bézier cell of `ns` over `ne` is proved within the coincidence of `form`.
fn lies_on(
    ns: &Surface,
    ne: &Extent2d,
    form: &Implicit,
    tol: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, SsiError> {
    let Ok(n) = ns.to_nurbs(ne) else {
        return Ok(false);
    };
    let us = breaks(&n, ParamAxis::U, ne.x_min(), ne.x_max());
    let vs = breaks(&n, ParamAxis::V, ne.y_min(), ne.y_max());
    for u in us.windows(2) {
        for v in vs.windows(2) {
            budget.charge(1)?;
            stop.check()?;
            let (&[u0, u1], &[v0, v1]) = (u, v) else {
                return Ok(false);
            };
            let on = Extent2d::from_bounds(u0, v0, u1, v1).and_then(|uv| {
                let net = Net::of(ns, &uv)?;
                let g = form.field(&net)?;
                let wk = net.weight_power(form.degree())?;
                let b = bounds(form, &ns.box_over(uv)?, &net, tol)?;
                Some(within(&g, &wk, b.coincident))
            });
            if on != Some(true) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// `e` with each side moved in by `r`; `None` where nothing is left.
fn shrunk(e: &Extent2d, r: f64) -> Option<Extent2d> {
    Extent2d::from_bounds(e.x_min() + r, e.y_min() + r, e.x_max() - r, e.y_max() - r)
}

/// The four sides of `e`, each as its two ends.
fn sides(e: &Extent2d) -> [[Point2; 2]; 4] {
    let (lo, hi) = (e.min(), e.max());
    let (lh, hl) = (Point2::new(lo.x, hi.y), Point2::new(hi.x, lo.y));
    [[lo, hl], [hl, hi], [hi, lh], [lh, lo]]
}

/// The middle sample of the first run of samples along `side` that `inside` keeps.
fn middle_inside(
    [a, b]: [Point2; 2],
    mut inside: impl FnMut(Point2) -> Option<[Point2; 2]>,
) -> Option<[Point2; 2]> {
    let mut run = Vec::new();
    for i in 0..=SAMPLES {
        let t = f64::from(i) / f64::from(SAMPLES);
        let q = a + (b - a) * t;
        match inside(q) {
            Some(x) => run.push(x),
            None if !run.is_empty() => break,
            None => {}
        }
    }
    run.get(run.len() / 2).copied()
}

/// `uv` on `s`, a period at a time into `e` along each periodic direction where that brings
/// it in.
fn into(s: &Surface, e: &Extent2d, uv: Point2) -> Point2 {
    let d = s.domain();
    let fix = |x: f64, lo: f64, hi: f64, p: Option<f64>| match p {
        Some(p) if x < lo => x + p * ((lo - x) / p).ceil(),
        Some(p) if x > hi => x - p * ((x - hi) / p).ceil(),
        _ => x,
    };
    Point2::new(
        fix(uv.x, e.x_min(), e.x_max(), d.u.period()),
        fix(uv.y, e.y_min(), e.y_max(), d.v.period()),
    )
}
