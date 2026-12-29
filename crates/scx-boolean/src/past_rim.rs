// Written for solidcorex. Apache-2.0.
//! An edge that leaves the face it lies on over a rim and runs on, within coincidence, along the
//! face beyond the rim to a touch of it (PF8744): a longer boss's seam on the shorter one's wall,
//! over a curvature-continuous foot. The foot leaves the wall so slowly that the touch the
//! edge-face test finds is a point inside the foot, 0.025 past the rim, and nothing names the
//! crossing of the rim itself. [`Places::touch_past`] finds that touch and
//! [`runs_on`] proves the way to it.

use std::collections::BTreeMap;

use scx_brep::{EdgeId, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::contact::{Contact, On, Scanned, Span};
use crate::error::BooleanError;
use crate::geom::Side;

/// The entries read between two looks at the stop.
const BLOCK: usize = 64;

/// The contacts and spans of stage 2 by the edge they are of: read once, for the ends of spans that
/// need them.
#[derive(Debug, Default)]
pub(crate) struct Places {
    /// Each edge's contacts inside it: the parameter, and the contact's place among stage 2's,
    /// in rising order.
    contacts: BTreeMap<(Side, EdgeId), Vec<(f64, usize)>>,
    /// Each edge's spans on each face, but those only sampled ([`Span::ranged`]).
    spans: BTreeMap<(Side, EdgeId, FaceId), Vec<Extent1d>>,
}

impl Places {
    /// Those of stage 2's `contacts` and `spans`.
    ///
    /// # Errors
    ///
    /// [`BooleanError`] where the reading exhausts `budget` or `stop` is set.
    // perf: one pass over the contacts and spans, charged as [`Scanned`], and a sort of each edge's
    // contacts; the stop is read every 64 entries.
    pub(crate) fn of<'f>(
        contacts: impl IntoIterator<Item = &'f Contact>,
        spans: impl IntoIterator<Item = &'f Span>,
        scanned: &mut Scanned,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BooleanError> {
        let mut out = Self::default();
        for (k, c) in contacts.into_iter().enumerate() {
            if k % BLOCK == 0 {
                stop.check()?;
            }
            scanned.pass(1, budget)?;
            for (side, m) in [Side::A, Side::B].into_iter().zip(c.members) {
                if let On::Edge { edge, t } = m.on {
                    let own = out.contacts.entry((side, edge)).or_default();
                    own.push((t, k));
                }
            }
        }
        for (k, s) in spans.into_iter().enumerate() {
            if k % BLOCK == 0 {
                stop.check()?;
            }
            scanned.pass(1, budget)?;
            if !s.ranged {
                let own = out.spans.entry((s.side, s.edge, s.face)).or_default();
                own.push(s.t);
            }
        }
        for places in out.contacts.values_mut() {
            stop.check()?;
            // the sort's comparisons, no more than the entries times the bits of their number
            let bits = usize::BITS - places.len().leading_zeros();
            scanned.pass(places.len().saturating_mul(bits as usize), budget)?;
            places.sort_by(|x, y| x.0.total_cmp(&y.0));
        }
        Ok(out)
    }

    /// Whether `side`'s edge along `curve` lies on `face` at its parameter `t`: a span holds it, or
    /// ends within `reach` of its point `at`.
    pub(crate) fn lies(
        &self,
        (side, edge, face): (Side, EdgeId, FaceId),
        (curve, t, at): (&Curve, f64, Point3),
        reach: f64,
        scanned: &mut Scanned,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, BooleanError> {
        let own = self.spans.get(&(side, edge, face));
        for block in own.map_or(&[][..], Vec::as_slice).chunks(BLOCK) {
            stop.check()?;
            scanned.pass(block.len(), budget)?;
            if block.iter().any(|x| {
                (x.min() <= t && t <= x.max())
                    || [x.min(), x.max()]
                        .into_iter()
                        .any(|x| curve.point(x).distance(at) <= reach)
            }) {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// The touch the edge of `s` comes to on `face` past the end of `s` at `end`: its next place
    /// on the way out of the span, whatever it is of, where that is a touch inside `face`. A touch
    /// on the span's own side of `end` is none, however near, and nor is one with another place
    /// before it. Its parameter, and its place in `contacts`.
    ///
    /// The parameters are the edge's own: at a span read whole periods from the edge's interval,
    /// and across a closed edge's vertex, no touch is found.
    pub(crate) fn touch_past(
        &self,
        contacts: &[Contact],
        s: &Span,
        end: f64,
        face: FaceId,
    ) -> Option<(f64, usize)> {
        let places = self.contacts.get(&(s.side, s.edge))?;
        let (first, last) = (s.t.min(), s.t.max());
        let next = if first < last && end == last {
            places.get(places.partition_point(|x| x.0 <= end))
        } else if first < last && end == first {
            let before = places.partition_point(|x| x.0 < end);
            places.get(before.checked_sub(1)?)
        } else {
            None
        };
        let &(t, k) = next?;
        let c = contacts.get(k)?;
        let theirs = match s.side {
            Side::A => c.members[1].on,
            Side::B => c.members[0].on,
        };
        let touches = c.tangent && matches!(theirs, On::Face { face: f, .. } if f == face);
        touches.then_some((t, k))
    }
}

/// Whether `curve` is proved within `reach` of `surface` all the way from its parameter `end` to `t`.
/// A search that ends without an answer is no proof.
///
/// # Errors
///
/// [`BooleanError::Cancelled`] and [`BooleanError::Exhausted`].
pub(crate) fn runs_on(
    curve: &Curve,
    [end, t]: [f64; 2],
    surface: &Surface,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, BooleanError> {
    let Some(way) = Extent1d::new(end.min(t), end.max(t)) else {
        return Ok(false);
    };
    crate::returning::proved(curve, way, surface, reach, budget, stop)
}

#[cfg(test)]
#[path = "past_rim_tests.rs"]
mod tests;
