// Written for solidcorex. Apache-2.0.
//! A slit thinner than the resolution that the result would pinch shut along a line (row PF12231).
//!
//! A bent wall may run along a plane face of the other operand, nearer than the resolution, and then
//! go through it. Where the two are not read as one place there, the result keeps both, a slit
//! apart. If they also meet along a line inside that slit (the wall's own seam, imprinted on the
//! plane face it lies along), both faces go on past the line on either side: the result touches
//! itself in the middle of a gap that is nothing, and between that line and the next one the two
//! faces are one surface to the resolution. That is no body of this resolution, and is refused.
//!
//! Asked of the draft the shells are made from: a strip that the steps before them close (a wafer, a
//! lens, a crumb) is no slit of the result. And only at an edge that was pinched before contact lines
//! were cut into the faces they end in: a line cut so has two uses of each face too, and is a touch.
//!
//! Only a piece with straight edges is read: its corners span it, so the wall's height over their
//! feet is its height over the piece. A piece with a curved edge is left as it is.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{EdgeId, EdgeShape, Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use super::Kept;
use crate::classify::{bent_gap, step};
use crate::error::{BooleanError, BooleanRefusal, NurbsSite};
use crate::geom::{Operands, Side};
use crate::imprint::Imprint;

/// A kept piece at an edge: the piece, its side and its operand's face.
type At = (FaceId, Side, FaceId);

/// The kept uses at each edge.
fn uses_at(m: &Imprint, kept: &BTreeMap<FaceId, Kept>) -> BTreeMap<EdgeId, Vec<At>> {
    let mut at: BTreeMap<EdgeId, Vec<At>> = BTreeMap::new();
    for (&f, k) in kept {
        let Some(face) = m.draft.face(f) else {
            continue;
        };
        for u in face.uses() {
            at.entry(u.record().edge)
                .or_default()
                .push((f, k.side, k.of));
        }
    }
    at
}

/// Whether the face `of` of `side` goes on past the edge with these uses.
fn passes(uses: &[At], side: Side, of: FaceId) -> bool {
    uses.iter().filter(|u| (u.1, u.2) == (side, of)).count() >= 2
}

/// The edges at which a face of each operand goes on past the other's.
// perf: one pass over the kept faces' uses, not charged.
pub(super) fn pinched(m: &Imprint, kept: &BTreeMap<FaceId, Kept>) -> BTreeSet<EdgeId> {
    let both = |uses: &[At]| {
        [Side::A, Side::B].into_iter().all(|s| {
            uses.iter()
                .any(|&(_, side, of)| side == s && passes(uses, side, of))
        })
    };
    uses_at(m, kept)
        .into_iter()
        .filter(|(_, u)| u.len() >= 4 && both(u))
        .map(|(e, _)| e)
        .collect()
}

/// Refuses a kept piece of a plane face that the other operand's bent wall runs along within the
/// pair's coincidence, all of the way from an edge at which both faces go on past each other to another
/// edge the two have in common.
///
/// # Errors
///
/// [`BooleanRefusal::ThinnerThanResolution`] naming the two faces.
// perf: nothing where no edge is pinched; else one pass over the kept uses, not charged, and a foot on the wall for each corner of a piece at an edge
// with two kept pieces of each operand, and the wall's height over it.
pub(super) fn refuse_pinched(
    ops: Operands<'_>,
    m: &Imprint,
    kept: &BTreeMap<FaceId, Kept>,
    pinched: &BTreeSet<EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    if pinched.is_empty() {
        return Ok(());
    }
    let at = uses_at(m, kept);
    let still = at
        .iter()
        .filter(|(e, u)| pinched.contains(e) && u.len() >= 4);
    for (_, uses) in still {
        for &(piece, side, of) in uses {
            let Some(plane) = ops.of(side).face(of) else {
                continue;
            };
            let Surface::Plane(flat) = plane.surface() else {
                continue;
            };
            if !passes(uses, side, of) {
                continue;
            }
            for &(_, there, wall) in uses {
                if there == side || !passes(uses, there, wall) {
                    continue;
                }
                let Some(bent) = ops.of(there).face(wall) else {
                    continue;
                };
                if matches!(bent.surface(), Surface::Plane(_)) {
                    continue;
                }
                let Some(p) = m.draft.face(piece) else {
                    continue;
                };
                let shared = p.uses().filter(|u| {
                    at.get(&u.record().edge)
                        .is_some_and(|v| v.iter().any(|x| (x.1, x.2) == (there, wall)))
                });
                if shared.count() < 2 {
                    continue;
                }
                // the corners span the piece only where nothing of its border runs out past them
                let reach = ops.coincidence(plane.accuracy(), bent.accuracy());
                if !p
                    .uses()
                    .all(|u| u.edge().is_some_and(|e| matches!(e.shape(), Some(EdgeShape::Curve { curve, interval }) if curve.line_within(*interval, reach).is_some())))
                {
                    continue;
                }
                let corners: Vec<Point3> = p
                    .uses()
                    .filter_map(scx_brep::Use::start)
                    .map(scx_brep::Vertex::point)
                    .collect();
                let Some(over) = spanned(bent, there, &corners, budget, stop)? else {
                    continue;
                };
                step(budget, stop)?;
                if bent_gap(bent.surface(), over, flat, reach).is_some() {
                    let faces = match side {
                        Side::A => [of, wall],
                        Side::B => [wall, of],
                    };
                    return Err(BooleanError::Refused(
                        BooleanRefusal::ThinnerThanResolution { faces },
                    ));
                }
            }
        }
    }
    Ok(())
}

/// The box of the feet of `corners` on `wall`, each on the turn of a closed wall nearest the foot of
/// their middle. `None` where there is no corner.
fn spanned(
    wall: Face<'_>,
    side: Side,
    corners: &[Point3],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, BooleanError> {
    let s = wall.surface();
    let mut foot = |p: Point3| {
        s.invert(p, None, wall.uv_box().as_ref(), budget, stop)
            .map(|f| f.foot().at)
            .map_err(|e| {
                BooleanError::of_surface(e, side.operand(), wall.id(), NurbsSite::SurfaceFoot)
            })
    };
    let Some(&first) = corners.first() else {
        return Ok(None);
    };
    #[expect(clippy::cast_precision_loss, reason = "a face's corners")]
    let share = 1.0 / corners.len() as f64;
    let mean = corners
        .iter()
        .fold(Vec3::ZERO, |sum, &p| sum + (p - first) * share);
    let mid = foot(first + mean)?;
    let d = s.domain();
    let near = |d: ParamDomain, x: f64, to: f64| match d {
        ParamDomain::Periodic { period, .. } => x + period * ((to - x) / period).round(),
        _ => x,
    };
    let (mut lo, mut hi) = (mid, mid);
    for &p in corners {
        let q = foot(p)?;
        let q = Point2::new(near(d.u, q.x, mid.x), near(d.v, q.y, mid.y));
        lo = Point2::new(lo.x.min(q.x), lo.y.min(q.y));
        hi = Point2::new(hi.x.max(q.x), hi.y.max(q.y));
    }
    Ok(Extent2d::from_bounds(lo.x, lo.y, hi.x, hi.y))
}
