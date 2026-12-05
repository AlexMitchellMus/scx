// Written for solidcorex. Apache-2.0.
//! A lens (the pin's `offset_executive/empty_lens.rs`, which deletes such a face and mates its
//! neighbours across it): a gap whose one cycle runs over two neighbours `N1` and `N2`, the
//! cut a face takes off the rim between them (a flat across a cylinder's top edge).
//!
//! **The closure.** Each junction carries one spoke on `N1 ∩ N2`, two edges of one closed
//! curve the lens cut short (the rest of the rim, split at the seam's vertex). The first
//! runs on along the curve to the second's junction and merges into it. `N1` and `N2` then
//! meet along the curve alone. Each spoke keeps its own curve, which lies
//! on both neighbours exactly; only the foot of the far junction on it is computed.
//!
//! **Not built.** One spoke at both junctions, a lens across a neighbour's seam (a vertex
//! inside a run), spokes on two curves or on a curve with no period:
//! [`DeleteUnsupported::NeighbourCount`] with a count of two, as before. The pin then mates
//! the neighbours by their section across the lens; that is owed.

use scx_brep::{EdgeShape, FaceId};
use scx_num::extent1d::Extent1d;
use scx_num::extent3d::Extent3d;
use scx_num::units::Length;
use std::collections::{BTreeMap, BTreeSet};

use super::{DeleteUnsupported, Plan, Run, collapse_reach, growth, nth, shared_ok};
use crate::error::{LocalDefect, LocalError};
use crate::replace::{Work, absent, is_analytic};

/// Plans the closure of a two-run cycle (module docs); `None` where it is not a lens whose
/// two spokes lie on one closed curve.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    given: (&BTreeMap<FaceId, Length>, bool),
    plan: &mut Plan,
) -> Result<Option<Extent3d>, LocalError> {
    let body = work.body;
    let gone: BTreeSet<FaceId> = faces.iter().copied().collect();
    let [r0, r1] = runs else { return Ok(None) };
    if r0.face == r1.face {
        return Err(DeleteUnsupported::RepeatedNeighbour { face: r0.face }.into());
    }
    for r in runs {
        let s = body
            .face(r.face)
            .ok_or_else(|| absent(r.face.into()))?
            .surface();
        if !is_analytic(s) {
            return Err(DeleteUnsupported::Surface { face: r.face }.into());
        }
        // No vertex inside a run.
        if r.bounds.len() != 1 {
            return Ok(None);
        }
    }
    // The spoke at each junction: one edge off the gap, between the two neighbours.
    let mut spokes = Vec::with_capacity(2);
    for v in [r0.junction, r1.junction] {
        let vx = body.vertex(v).ok_or_else(|| absent(v.into()))?;
        let off: Vec<_> = vx
            .edges()
            .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
            .map(scx_brep::Edge::id)
            .collect();
        let [s] = off[..] else { return Ok(None) };
        let fins = work.fins(s)?;
        if !(fins == [r0.face, r1.face] || fins == [r1.face, r0.face])
            || !shared_ok(body, plan, s, v)?
        {
            return Ok(None);
        }
        spokes.push((s, v));
    }
    let [(sa, ja), (sb, jb)] = spokes[..] else {
        return Ok(None);
    };
    let shape = |e| -> Result<_, LocalError> {
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = &edge.geometry().shape else {
            return Ok(None);
        };
        Ok(Some((curve, *interval, edge.start().id(), edge.end().id())))
    };
    let Some((curve, old, start, end)) = shape(sa)? else {
        return Ok(None);
    };
    let Some(per) = curve.domain().period() else {
        return Ok(None);
    };
    // The first runs on along the curve to the second's junction, and merges into it.
    if sa == sb {
        return Ok(None);
    }
    let Some((other, ..)) = shape(sb)? else {
        return Ok(None);
    };
    if other != curve {
        return Ok(None);
    }
    // The far junction's foot taken within a period of the near end, beyond it.
    let p = body.vertex(jb).ok_or_else(|| absent(jb.into()))?.point();
    let t = work.foot_on(curve, p)?.foot().at;
    let new = if ja == start {
        let t = t - ((t - old.min()) / per).ceil() * per;
        Extent1d::new(t, old.max())
    } else if ja == end {
        let t = t + ((old.max() - t) / per).ceil() * per;
        Extent1d::new(old.min(), t)
    } else {
        None
    }
    .ok_or(LocalDefect::Boundary)?;
    if new.max() - new.min() >= per {
        return Ok(None);
    }
    let mut patch: Option<Extent3d> = None;
    let mut grown = Vec::new();
    for (lo, hi, part) in growth(work, curve, new, old)? {
        patch = Some(patch.map_or(part, |p| p.union(part)));
        grown.push((sa, curve.clone(), lo, hi));
    }
    let patch = patch.ok_or(LocalDefect::NoBox)?;
    collapse_reach(work, faces, runs, &grown, None, given.0)?;
    plan.merges.insert(ja, jb);
    plan.spokes.insert(sa, (curve.clone(), new));
    for r in runs {
        plan.touched.insert(r.face);
        let b = nth(&r.bounds, 0)?;
        plan.edits
            .entry((r.face, b.lp))
            .or_default()
            .out
            .insert(b.pos);
    }
    Ok(Some(patch))
}
