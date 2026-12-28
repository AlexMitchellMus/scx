// Written for solidcorex. Apache-2.0.
//! The straight walls of screw grooves and threads (row `PF10904`, #742): which faces they are,
//! whether the two faces of an edge cross there though the middle of the edge says nothing, and a
//! wall's speeds from its definition.
//!
//! What is read here is as long as the thread is: a pcurve's spans, a screw's stations. Each read
//! is counted by a search of the sorted knots, charged whole before its first span is read, and
//! made at most [`READ`] spans at a time with the caller's stop polled before each part. A curve or
//! a surface whose spans are not counted here (a pcurve through a chart's inverse, a net, a blend,
//! a screw of a spline) is not read at all: the edge keeps the answer it had.

use scx_curve::Curve2;
use scx_curve::arcs::Arcs;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_surface::{Definition, Generator, Motion, Screw, Surface, Sweep};

use super::Halt;
use super::band::{self, AxisSpeeds};

/// The most spans one read takes between two polls of the stop.
const READ: usize = 64;

/// The units a span of a wall costs [`speeds`]: its net's span and its definition's, along each
/// of three axes.
const SPEED_UNITS: u64 = 6;

/// The most breaks an arc's cutter keeps: over more it reads one turn, [`TURN`] arcs.
const BREAKS: usize = 8;
/// The arcs of a turn.
const TURN: usize = 4;

/// A screw sweep and its screw.
fn screw_sweep(surface: &Surface) -> Option<(&Sweep, &Screw)> {
    let Surface::Procedural(p) = surface else {
        return None;
    };
    let Definition::Sweep(sweep) = p.definition() else {
        return None;
    };
    let Motion::Screw(screw) = sweep.motion() else {
        return None;
    };
    Some((sweep, screw))
}

/// Choose the extra band and fold checks for a straight groove wall in a plane
/// through the screw axis: a flank, or a floor or crest that runs along the axis.
/// Read from the ends of the stretch the sweep carries: each lies within the zone
/// of the plane through the axis and the end further from it. (The common normal
/// of the two lines says nothing of a wall along the axis: it is rounding there.)
/// This is only a choice of proof, never a claim of coincidence. A twisted
/// section's skew sides and a coil's curved profile keep their usual checks.
pub(super) fn is_meridian(surface: &Surface, zone: f64) -> bool {
    let Some((sweep, screw)) = screw_sweep(surface) else {
        return false;
    };
    let Generator::Line { origin, direction } = sweep.generator() else {
        return false;
    };
    let (axis, range) = (screw.axis().as_vec(), sweep.range());
    let [p, q] =
        [range.min(), range.max()].map(|t| axis.cross(origin + direction * t - screw.origin()));
    p.cross(q).length() <= zone * p.length().max(q.length())
}

/// The `cuts`, ascending, strictly between `lo` and `hi`.
fn inside(cuts: &[f64], lo: f64, hi: f64) -> &[f64] {
    let (from, to) = (
        cuts.partition_point(|&t| t <= lo),
        cuts.partition_point(|&t| t < hi),
    );
    // none where `lo` and `hi` are one cut
    cuts.get(from..to).unwrap_or(&[])
}

/// `units` charged, `stop` polled first.
fn pay(units: u64, budget: &mut Budget, stop: &Stop) -> Result<(), Halt> {
    stop.check().map_err(|_| Halt::Cancelled)?;
    budget.charge(units).map_err(|_| Halt::Exhausted)
}

/// `read` over `[lo, hi]` in stretches of at most [`READ`] spans between the `cuts` inside it,
/// joined; `stop` is polled before each. `None` where a stretch has none.
fn in_reads<T>(
    (lo, hi): (f64, f64),
    cuts: &[f64],
    stop: &Stop,
    mut read: impl FnMut(f64, f64) -> Option<T>,
    join: impl Fn(T, T) -> T,
) -> Result<Option<T>, Halt> {
    let ends = cuts.iter().copied().skip(READ - 1).step_by(READ);
    let (mut from, mut out) = (lo, None);
    for to in ends.chain([hi]) {
        stop.check().map_err(|_| Halt::Cancelled)?;
        let Some(r) = read(from, to) else {
            return Ok(None);
        };
        out = Some(match out {
            Some(o) => join(o, r),
            None => r,
        });
        from = to;
    }
    Ok(out)
}

/// A pcurve's knots; none for a closed form. `None` for a curve through a chart's inverse, whose
/// curve in space may have any number of spans.
fn knots(curve: &Curve2) -> Option<&[f64]> {
    match curve {
        Curve2::Nurbs(n) => Some(n.knots()),
        Curve2::OnChart(_) => None,
        _ => Some(&[]),
    }
}

/// Where the read of a surface's normal is cut across `u`, and the arcs of its section across `v`.
/// An analytic kind has no cuts: its box is at most [`BREAKS`] arcs each way, one read. `None` for
/// any other surface but a screw of a line or a conic.
fn normal_cuts(surface: &Surface) -> Option<(&[f64], Option<Arcs>)> {
    match surface {
        Surface::Nurbs(_) => None,
        Surface::Procedural(p) => {
            let (sweep, screw) = screw_sweep(surface)?;
            let counted = matches!(
                sweep.generator(),
                Generator::Line { .. } | Generator::Conic { .. }
            );
            let [_, arcs] = p.near_arcs();
            counted.then_some((screw.stations(), arcs))
        }
        _ => Some((&[], None)),
    }
}

/// One face's use of an edge: its pcurve, the stretch of it, the face's surface.
pub(super) type Use<'s> = (&'s Curve2, Extent1d, &'s Surface);

/// An edge of a screw cut can have no readable middle tangent at a seam (#742).
/// Over both complete pcurves, bound the sine between the surface normals from
/// below. This rules out a tangency only: the pair still has to pass the search.
///
/// `Ok(false)` where it is not shown, and before anything is read or charged where either use has
/// no count of its spans (module doc). `budget` pays a unit a span of either pcurve, then a unit a
/// span (and arc of the section) either normal is enclosed on, each before the reads.
pub(super) fn transverse_screw_edge(
    uses: [Use<'_>; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, Halt> {
    let [Some(x), Some(y)] = uses.map(|(curve, over, surface)| {
        let knots = inside(knots(curve)?, over.min(), over.max());
        Some((curve, over, surface, knots, normal_cuts(surface)?))
    }) else {
        return Ok(false);
    };
    let sides = [x, y];
    let spans = sides.iter().map(|s| 1 + s.3.len() as u64).sum();
    pay(spans, budget, stop)?;
    let mut parts = Vec::with_capacity(2);
    for (curve, over, surface, knots, (cuts, arcs)) in sides {
        let read = in_reads(
            (over.min(), over.max()),
            knots,
            stop,
            |a, b| Some(curve.point_over(Ivl::new(a, b))),
            |a: Point2<Ivl>, b| Point2::new(a.x.hull(b.x), a.y.hull(b.y)),
        )?;
        let Some(uv) = read.and_then(|p| Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi))
        else {
            return Ok(false);
        };
        let breaks = match arcs.map(|a| a.breaks(uv.min().y, uv.max().y)) {
            Some(None) => return Ok(false),
            Some(Some(breaks)) => breaks.len(),
            None => 0,
        };
        let arcs = if breaks > BREAKS { TURN } else { 1 + breaks };
        parts.push((surface, uv, inside(cuts, uv.min().x, uv.max().x), arcs));
    }
    let units = parts
        .iter()
        .map(|p| (1 + p.2.len() as u64).saturating_mul(p.3 as u64))
        .fold(0, u64::saturating_add);
    pay(units, budget, stop)?;
    let mut normals = Vec::with_capacity(2);
    for (surface, uv, cuts, _) in parts {
        let read = in_reads(
            (uv.min().x, uv.max().x),
            cuts,
            stop,
            |a, b| surface.normal_over(Extent2d::from_bounds(a, uv.min().y, b, uv.max().y)?),
            |a: Vec3<Ivl>, b| Vec3::new(a.x.hull(b.x), a.y.hull(b.y), a.z.hull(b.z)),
        )?;
        let Some(normal) = read else {
            return Ok(false);
        };
        normals.push(normal);
    }
    let [x, y] = normals[..] else {
        return Ok(false);
    };
    let product = x.norm() * y.norm();
    Ok(product.is_finite() && x.cross(y).norm().lo > (Ivl::from(crate::TIED) * product).hi)
}

/// [`band::axis_speeds`] of a wall [`is_meridian`] tells, over `uv`, from its definition:
/// [`SPEED_UNITS`] a span charged first, then read [`READ`] spans at a time, the largest of the
/// parts'. `None` for any other surface.
pub(super) fn speeds(
    surface: &Surface,
    uv: Extent2d,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<AxisSpeeds>, Halt> {
    let Some((sweep, screw)) = screw_sweep(surface) else {
        return Ok(None);
    };
    if !matches!(sweep.generator(), Generator::Line { .. }) {
        return Ok(None);
    }
    let (lo, hi) = (uv.min().x, uv.max().x);
    let cuts = inside(screw.stations(), lo, hi);
    let spans = 1 + cuts.len() as u64;
    pay(spans.saturating_mul(SPEED_UNITS), budget, stop)?;
    in_reads(
        (lo, hi),
        cuts,
        stop,
        |a, b| {
            band::axis_speeds(
                surface,
                Extent2d::from_bounds(a, uv.min().y, b, uv.max().y)?,
            )
        },
        |mut most: AxisSpeeds, part| {
            for (m, p) in most.iter_mut().flatten().zip(part.iter().flatten()) {
                *m = m.max(*p);
            }
            most
        },
    )
}

#[cfg(test)]
mod tests;
