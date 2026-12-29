// Written for solidcorex. Apache-2.0.
//! Three runs closing at one point `T` with two junctions kept (row `PF11985`): one corner of a
//! bolt's head chamfered by a cone. The cone's circle on the top touches each side in one point,
//! where the next corner's chamfer starts, so the junctions there have two edges off the gap; the
//! third one's is the upright edge between the two sides.
//!
//! The spoke runs on to `T` on the third face, the flat top, which every run's surface holds, and
//! each kept junction takes a new edge to `T` on the section of its own two runs' surfaces: the
//! kept corner ([`super::kept_corner`]) at both. The top so gets its corner back whether or not the
//! other corners stay chamfered.

use super::{
    Candidate, Curve, Cut, EdgeId, LocalDefect, LocalError, NewEdge, Point3, Run, VertexId, Work,
    extend, kept_edge, nth,
};
use std::collections::BTreeMap;

/// The closure of `runs` on their one spoke, at the junction of the run `spoke_at` names; `None`
/// where no such `T` or no arc to it is found.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    runs: &[Run],
    spokes: &[(EdgeId, Curve)],
    spoke_at: &[usize],
    corners: &[Point3; 8],
    prior: &BTreeMap<VertexId, Point3>,
) -> Result<Option<Candidate>, LocalError> {
    let (&[at], [spoke]) = (spoke_at, spokes) else {
        return Err(LocalDefect::Boundary.into());
    };
    let [q, far] = [(at + 1) % 3, (at + 2) % 3];
    let keep = nth(runs, at)?.junction;
    let jn = work.body.vertex(keep).ok_or(LocalDefect::Boundary)?.point();
    let across = work.surface_of(nth(runs, far)?.face)?.clone();
    let Some(t) = work.hit(&spoke.1, &across, jn, corners)? else {
        return Ok(None);
    };
    for r in runs {
        let s = work.surface_of(r.face)?.clone();
        if work.foot(&s, t)?.1 > work.tol {
            return Ok(None);
        }
    }
    // The run between the kept junctions takes the edge from the first to `T`, then the other
    // one's back from it, so they are in that order.
    let mut edges = Vec::with_capacity(2);
    for i in [q, far] {
        let (ra, rb) = (nth(runs, i)?, nth(runs, (i + 1) % 3)?);
        let Some((curve, ivl)) = kept_edge(work, ra, rb, t, corners)? else {
            return Ok(None);
        };
        let last = ra
            .bounds
            .len()
            .checked_sub(1)
            .ok_or(LocalDefect::Boundary)?;
        edges.push(NewEdge {
            curve,
            cuts: vec![Cut {
                ivl,
                ends: [ra.junction, keep],
                at: [0, last],
            }],
            runs: [(i + 1) % 3, i],
        });
    }
    let moved = BTreeMap::from([(keep, t)]);
    let Some(spokes) = extend(work, spokes, &moved, prior)? else {
        return Ok(None);
    };
    Ok(Some(Candidate {
        survivor: BTreeMap::from([(keep, keep)]),
        places: moved,
        spokes,
        edges,
    }))
}
