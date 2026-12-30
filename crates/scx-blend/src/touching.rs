// Written for solidcorex. Apache-2.0.
//! A lead-in asked by the circle it touches ([`Size::Touches`]).
//!
//! A lead-in's middle lies on the middle of the circular round of a radius `R`, whatever its length
//! `L`, and its rails are the feet of a larger ball, of radius `(1 + 0.91 L) R`
//! ([`LeadIn::ball`](scx_surface::blend::LeadIn::ball)). The two are in one ratio at every angle
//! between the faces, so the ask is read as that ball's once, where a blend begins, and all of the
//! blend is that of a ball ([`Size::Radius`]). What it answers is put back in the terms asked: a size
//! a refusal names is the circle's ([`Read::refused`]).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::EdgeId;

use crate::by_radius::Read;
use crate::{BlendAsk, PlanError, Size, SizeError, TraceError};

/// `asks` with each circle touched read as the ball whose feet the rails are; `None` where no ask
/// names one.
///
/// # Errors
///
/// [`SizeError::NotPositive`], and [`SizeError::TouchesNeedsLeadIn`] for a section that is no
/// lead-in, on the ask's first edge.
pub(crate) fn read(asks: &[BlendAsk]) -> Result<Option<Read>, PlanError> {
    if !asks.iter().any(|a| matches!(a.size, Size::Touches(_))) {
        return Ok(None);
    }
    let (mut sizes, mut others) = (BTreeMap::new(), BTreeSet::new());
    let mut out = Vec::with_capacity(asks.len());
    for ask in asks {
        let mut ask = ask.clone();
        // an ask of no edge is the plan's to refuse
        if let (Size::Touches(circle), Some(&edge)) = (&ask.size, ask.edges.first()) {
            let ball =
                Size::ball_touching(*circle, ask.section).map_err(|cause| of(edge, cause))?;
            sizes.extend(ask.edges.iter().map(|&e| (e, [circle.mm(), ball.mm()])));
            ask.size = Size::Radius(ball);
        } else {
            others.extend(ask.edges.iter().copied());
        }
        out.push(ask);
    }
    Ok(Some(Read::in_ratio(out, sizes, others)))
}

/// The refusal of the size asked at `edge`.
fn of(edge: EdgeId, cause: SizeError) -> PlanError {
    PlanError::Read {
        edge,
        cause: TraceError::Size { edge, cause },
    }
}
