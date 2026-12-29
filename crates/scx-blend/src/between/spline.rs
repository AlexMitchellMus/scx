// Written for solidcorex. Apache-2.0.
//! A pair of spline walls. Read cylindrical copies with the straight construction,
//! including its handling of a seam on a contact. For two curved profiles the offsets
//! in a section give the centres. Each contact runs along an entire ruling, so its
//! distance can be bounded without interpolating between sampled stations.

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, FaceId};
use scx_num::budget::{Budget, Exhausted};
use scx_surface::Surface;

use super::{Asked, BetweenAsk, BetweenError, Filled};
use crate::flat;

mod profile;

pub(super) fn fill(
    body: &Brep,
    sides: &[Vec<FaceId>; 2],
    gap: &[Asked],
    asks: &[BetweenAsk],
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Filled, BetweenError> {
    let before = budget.used();
    let straight = cylinders(body, sides, budget, cx);
    cx.scratch
        .note_charged(budget.used().saturating_sub(before));
    if let Some((on, changes)) = straight? {
        // Every asked face now has a cylinder. The rewrite kept their ids.
        let mut done = super::fill_as_asked(&on, sides, gap, asks, budget, cx)?;
        done.changes = changes.then(done.changes, &done.body, |o| o);
        return Ok(done);
    }
    // A law is a height along two cylinders.
    if let Some(a) = gap.iter().find(|a| a.from.is_some()) {
        return Err(BetweenError::SizeKind { ask: a.ask });
    }
    let before = budget.used();
    let done = profile::fill(body, sides, gap, asks, budget, cx);
    cx.scratch
        .note_charged(budget.used().saturating_sub(before));
    done
}

/// Put only proved cylinders and the planar ends across their edges on their
/// analytic surfaces. A NURBS twin can have nets on the plate and caps too.
fn cylinders(
    body: &Brep,
    sides: &[Vec<FaceId>; 2],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<(Brep, scx_brep::Changes)>, BetweenError> {
    let asked: BTreeSet<_> = sides.iter().flatten().copied().collect();
    let mut ends = BTreeSet::new();
    let mut with = Vec::new();
    let mut read = |face| {
        cx.stop.check()?;
        budget.charge(1).map_err(BetweenError::Exhausted)?;
        let s = flat::straight_surface(body, face, budget, cx).map_err(|why| match why {
            flat::Halt::Exhausted(e) => BetweenError::Exhausted(e),
            flat::Halt::Stopped => BetweenError::Stopped,
        })?;
        cx.stop.check()?;
        // An edge check can also decline a replacement on a spent budget.
        budget.charge(0).map_err(BetweenError::Exhausted)?;
        Ok::<_, BetweenError>(s)
    };
    for &face in &asked {
        let Some(s @ Surface::Cylinder(_)) = read(face)? else {
            return Ok(None);
        };
        with.push((face, s));
        for u in body.face(face).ok_or(BetweenError::NoFace { face })?.uses() {
            ends.extend(u.edge().fins().map(|fin| fin.face));
        }
    }
    for &face in ends.difference(&asked) {
        if let Some(s @ Surface::Plane(_)) = read(face)? {
            with.push((face, s));
        }
    }
    match flat::put_on_under(body, &with, budget, cx) {
        Ok(done) => Ok(Some(done)),
        Err(scx_local::LocalError::Stopped) => Err(BetweenError::Stopped),
        Err(_) if budget.used() >= budget.limit() => Err(BetweenError::Exhausted(Exhausted {
            limit: budget.limit(),
        })),
        Err(_) => Err(BetweenError::Definition),
    }
}
