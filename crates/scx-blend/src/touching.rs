// Written for solidcorex. Apache-2.0.
//! A lead-in asked by the circle it touches ([`Size::Touches`]).
//!
//! A lead-in's middle lies on the middle of the circular round of a radius `R`, whatever its length
//! `L`, and its rails are the feet of a larger ball, of radius `(1 + 0.91 L) R`
//! ([`LeadIn::ball`](scx_surface::blend::LeadIn::ball)). The two are in one ratio at every angle
//! between the faces, so the ask is read as that ball's once, where a blend begins, and all of the
//! blend is that of a ball ([`Size::Radius`]). What it answers is put back in the terms asked: a size
//! a refusal names is the circle's ([`Read::refused`]).
//!
//! **Beside which faces.** That the middle is the circle's holds where both faces' sections square to
//! the edge are straight. Beside a face that bends across the round the feet's tangents meet away from
//! the edge, by more the larger the ball, and the section, drawn to where they meet, misses the
//! circle: on a flat along a bar of radius 12 a lead-in of 1 on a circle of 1.5 by a tenth of that
//! circle, and on one of 3 it *added* to the bar. So a lead-in of any size is built only where the
//! sections are straight at one angle all along the edge ([`beside_straight`]), and refused by name
//! elsewhere ([`SizeError::LeadInBesideBend`]).

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_surface::blend::{Fullness, Measure, Section, Size as DefSize};

use crate::by_radius::Read;
use crate::insert::InsertError;
use crate::{BlendAsk, Plan, PlanError, Size, SizeError, Trace, TraceError};

/// The circle `ask` names for its edges, with the first of them; `None` for another size, and for an
/// ask of no edge, which is the plan's to refuse.
fn circle(ask: &BlendAsk) -> Option<(Length, EdgeId)> {
    match (&ask.size, ask.edges.first()) {
        (Size::Touches(circle), Some(&edge)) => Some((*circle, edge)),
        _ => None,
    }
}

/// `asks` with each circle touched read as the ball whose feet the rails are; `None` where no ask
/// names one for an edge, so that the asks read are never read again.
///
/// # Errors
///
/// [`SizeError::NotPositive`], and [`SizeError::TouchesNeedsLeadIn`] for a section that is no
/// lead-in, on the ask's first edge.
pub(crate) fn read(asks: &[BlendAsk]) -> Result<Option<Read>, PlanError> {
    if !asks.iter().any(|a| circle(a).is_some()) {
        return Ok(None);
    }
    let (mut sizes, mut others) = (BTreeMap::new(), BTreeSet::new());
    let mut out = Vec::with_capacity(asks.len());
    for ask in asks {
        let mut ask = ask.clone();
        if let Some((circle, edge)) = circle(&ask) {
            let ball = Size::ball_touching(circle, ask.section).map_err(|cause| of(edge, cause))?;
            sizes.extend(ask.edges.iter().map(|&e| (e, [circle.mm(), ball.mm()])));
            ask.size = Size::Radius(ball);
        } else {
            others.extend(ask.edges.iter().copied());
        }
        out.push(ask);
    }
    Ok(Some(Read::in_ratio(out, sizes, others)))
}

/// `asks` with each circle touched read as its ball, for what is read of a corner of a plan already
/// made ([`crate::classify`], the setbacks and the hole): there the sizes are the balls'. One that
/// can't be read has no plan, and stays as it is.
pub(crate) fn as_balls(asks: &[BlendAsk]) -> Cow<'_, [BlendAsk]> {
    match read(asks) {
        Ok(Some(read)) => Cow::Owned(read.asks),
        Ok(None) | Err(_) => Cow::Borrowed(asks),
    }
}

/// Refuses a lead-in of `plan` that runs, on an edge or rolled on past one, beside a face whose
/// section square to the edge is not proved straight, at one angle with the other's (module docs).
///
/// perf: for a lead-in only, two normals a run and one recognition for each NURBS face beside one.
///
/// # Errors
///
/// [`SizeError::LeadInBesideBend`] at the first such edge, and the budget's and the stop's.
pub(crate) fn beside_straight(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), PlanError> {
    for planned in plan.chains() {
        let lead_in = |section| {
            matches!(
                section,
                Section::Smooth {
                    fullness: Fullness::LeadIn(_),
                    ..
                }
            )
        };
        if !asks.get(planned.ask()).is_some_and(|a| lead_in(a.section)) {
            continue;
        }
        let traced = planned.trace().map_or(&[][..], Trace::runs);
        let runs = traced.iter().chain(planned.rolled());
        let runs = runs.map(|r| (r.lead(), r.faces(), size_of(r.blend().size())));
        match crate::by_radius::first_bent(body, runs, budget, stop) {
            Ok(None) => {}
            Ok(Some(edge)) => return Err(of(edge, SizeError::LeadInBesideBend { edge })),
            Err(InsertError::Exhausted(e)) => return Err(PlanError::Exhausted(e)),
            Err(_) => return Err(PlanError::Stopped),
        }
    }
    Ok(())
}

/// The one size, as asked, that is no smaller than the definition's `size` anywhere along an edge.
fn size_of(size: &DefSize) -> Size {
    match size {
        DefSize::ChordWidth(w) => Size::ChordWidth(*w),
        DefSize::Law(law) if law.measure() == Measure::ChordWidth => {
            Size::ChordWidth(size.length())
        }
        _ => Size::Radius(size.farthest()),
    }
}

/// The refusal of the size asked at `edge`.
fn of(edge: EdgeId, cause: SizeError) -> PlanError {
    PlanError::Read {
        edge,
        cause: TraceError::Size { edge, cause },
    }
}

#[cfg(test)]
mod tests;
