// Written for solidcorex. Apache-2.0.
//! A pole of a support that a closed edge's band takes with it while the face goes on past the band
//! (row `PF12538`, #3225): a bore through a ball on a slant, its rim rounded over the ball's pole.
//!
//! A pole is a place in the face's parameters only. The rim stands beside it, a hole in the face; the
//! rail stands on its other side, so it runs once round the axis, and the pole and the start of the
//! face's seam are in the strip. The seam is not moved. Where it starts at the rim and runs to the pole
//! inside the strip, it goes with the pole ([`super::seam_exit`]). Where it only passes the rim by, the
//! rail crosses it: there it ends, and what is left of it in the strip goes with the pole
//! ([`scx_brep::seam::cut_across_holes`]). That cut is asked for here, on the draft: a loop once round
//! the axis beside the loop that has the seam is no face to finish with.
//!
//! Which faces are asked is read from the joints of the loops, no more: a loop with neither a seam nor a
//! pole's line in it that misses closing by a whole turn, on a face that has a pole's line in another.
//! What goes and what stays is the cut's to decide, from the crossings.
//!
//! A face with both its poles in one strip, and nothing else on it, is [`crate::pole_in_band`]'s: no
//! seam is left on it at all.

use scx_brep::{Brep, Draft, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord};
use scx_num::budget::{Budget, Stop};

use super::{InsertError, ring, uv_ends};

/// The faces of `draft` that the blend wrote and left a loop once round a pole's axis on, apart from
/// the loop of a pole (module docs).
///
/// # Errors
///
/// The budget's and the stop's: a unit for each use of a face written with two loops or more on a
/// surface that closes.
pub(super) fn faces(
    body: &Brep,
    draft: &Draft,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, InsertError> {
    let mut out = Vec::new();
    for f in draft.faces() {
        let rec = f.record();
        // a face the blend did not write is the body's own record
        let was = body.face(f.id()).map(scx_brep::Face::record);
        let domain = rec.surface.domain();
        if was.is_some_and(|was| core::ptr::eq(was, rec))
            || rec.loops.len() < 2
            || (domain.u.period(), domain.v.period()) == (None, None)
        {
            continue;
        }
        ring::pay(rec.loops.iter().map(|l| l.uses.len()).sum(), budget, stop)?;
        let line = |u: &EdgeUse| {
            (draft.edge(u.edge)).is_some_and(|e| matches!(e.shape(), Some(EdgeShape::Collapsed)))
        };
        let poled = |l: &&LoopRecord| l.uses.iter().any(line);
        if rec.loops.iter().any(|l| poled(&l))
            && (rec.loops.iter().filter(|l| !poled(l))).any(|l| goes_round(rec, l))
        {
            out.push(f.id());
        }
    }
    Ok(out)
}

/// Whether the loop `l` of `rec` misses closing by whole turns, all its joints together: its
/// pcurves run once round. Not where a joint is a quarter turn or more from a whole number of
/// them, which no loop's is, or an end has no place in the chart.
fn goes_round(rec: &FaceRecord, l: &LoopRecord) -> bool {
    let domain = rec.surface.domain();
    let turns = |d: f64, period: Option<f64>| period.map_or(0.0, |p| d / p);
    let mut round = [0.0; 2];
    for (u, next) in l.uses.iter().zip(l.uses.iter().cycle().skip(1)) {
        let (Some([_, from]), Some([to, _])) = (uv_ends(u), uv_ends(next)) else {
            return false;
        };
        let by = [
            turns(from.x - to.x, domain.u.period()),
            turns(from.y - to.y, domain.v.period()),
        ];
        for (sum, by) in round.iter_mut().zip(by) {
            if (by - by.round()).abs() >= 0.25 {
                return false;
            }
            *sum += by.round();
        }
    }
    round != [0.0; 2]
}
