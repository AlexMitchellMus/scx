// Written for solidcorex. Apache-2.0.
//! The driver: candidate members per family, each clipped, then its spans drawn continuous
//! or expanded through the dash cycles (the pin's `line_family::generate`).

use scx_num::budget::{Budget, Stop};
use scx_num::fmath;

use super::clip::{Clipped, Frame, Prepared};
use super::phase::{Dyadic, Param};
use super::{Cap, Caps, Dash, HatchError, LineFamily, MAX_FAMILIES, Mark, Progress, Tally};
use crate::region::Region;

type Result<T> = core::result::Result<T, HatchError>;

// Leave representable integer neighbours for the range padding and the cycle ends.
const MAX_INDEX: f64 = 4_503_599_627_370_496.0;
const MAX_EXACT_INDEX: i128 = 1i128 << 52;

/// Every family's members over `region`, clipped, dashed and in order: see the
/// [module](super) for the method and the order.
///
/// # Errors
///
/// [`HatchError`]: more than [`MAX_FAMILIES`] families; a boundary the clip does not take
/// here, or beyond [`super::MAX_LENGTH`]; a contact, an index or a step the certified
/// arithmetic cannot settle; a cap in `caps` or the `budget` running out; the `stop` raised.
/// No partial result is given.
pub fn clip(
    families: &[LineFamily],
    region: &Region,
    caps: &Caps,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Mark>> {
    if families.len() > MAX_FAMILIES {
        return Err(HatchError::TooManyFamilies {
            count: families.len(),
        });
    }
    let mut t = Tally::new(*caps, budget, stop);
    let t = &mut t;
    let prepared = Prepared::new(region, t)?;
    let mut marks = Vec::new();
    for family in families {
        t.work(1)?;
        let (sin, cos) = fmath::sin_cos(family.angle());
        let frame = Frame::new(family.origin(), [cos, sin])?;
        let (low, high) = prepared.normal_bounds(&frame, t)?;
        let a = finite(low / family.across())?;
        let b = finite(high / family.across())?;
        // Take the neighbouring indices too, when the projection or the division rounds onto
        // an integer: candidates, not promises, and charged whether inside or not.
        let lines = IndexRange::new(a.min(b).floor() - 1.0, a.max(b).ceil() + 1.0)?;
        t.count(Cap::CandidateLines, lines.count()?)?;
        let cycle = Cycle::new(family.dashes(), t)?;
        let spacing = Dyadic::from_f64(family.across(), t)?;
        let mut previous = None;
        for k in lines.start..=lines.end {
            t.poll()?;
            t.work(1)?;
            let offset = spacing.mul_index(k, t)?.param(t)?;
            let rounded = offset.nearest();
            if let Some(previous) = previous {
                let advances = if family.across() > 0.0 {
                    rounded > previous
                } else {
                    rounded < previous
                };
                if !advances {
                    return Err(HatchError::Progress(Progress::Spacing));
                }
            }
            previous = Some(rounded);
            let clipped = prepared.clip(&frame, offset, t)?;
            if clipped.spans().is_empty() {
                continue;
            }
            let phase = if cycle.entries.is_empty() {
                Dyadic::ZERO
            } else {
                Dyadic::from_f64(family.along(), t)?.mul_index(k, t)?
            };
            let member = Member {
                clipped: &clipped,
                frame: &frame,
                offset: rounded,
                phase,
            };
            for (i, span) in clipped.spans().iter().enumerate() {
                t.work(1)?;
                if !span.start.is_finite() || !span.end.is_finite() || span.start >= span.end {
                    return Err(HatchError::Undecided);
                }
                if cycle.entries.is_empty() {
                    push_line(&frame, rounded, span.start, span.end, t, &mut marks)?;
                } else {
                    cycle.expand(&member, i, t, &mut marks)?;
                }
            }
        }
    }
    Ok(marks)
}

struct IndexRange {
    start: i64,
    end: i64,
}

impl IndexRange {
    fn new(start: f64, end: f64) -> Result<Self> {
        if !start.is_finite()
            || !end.is_finite()
            || start.abs() > MAX_INDEX
            || end.abs() > MAX_INDEX
            || start > end
        {
            return Err(HatchError::Index);
        }
        // The callers give floors and ceilings, and the checked range lies inside the
        // integers exact in both i64 and f64.
        #[allow(clippy::cast_possible_truncation)]
        Ok(Self {
            start: start as i64,
            end: end as i64,
        })
    }

    fn count(&self) -> Result<usize> {
        let count = self
            .end
            .checked_sub(self.start)
            .and_then(|n| n.checked_add(1))
            .ok_or(HatchError::Index)?;
        usize::try_from(count).map_err(|_| HatchError::Index)
    }

    fn from_exact(start: i128, end: i128) -> Result<Self> {
        if !(-MAX_EXACT_INDEX..=MAX_EXACT_INDEX).contains(&start)
            || !(-MAX_EXACT_INDEX..=MAX_EXACT_INDEX).contains(&end)
            || start > end
        {
            return Err(HatchError::Index);
        }
        Ok(Self {
            start: i64::try_from(start).map_err(|_| HatchError::Index)?,
            end: i64::try_from(end).map_err(|_| HatchError::Index)?,
        })
    }
}

struct Entry {
    start: Dyadic,
    end: Dyadic,
    dash: Dash,
}

struct Cycle {
    entries: Vec<Entry>,
    period: Dyadic,
}

struct Member<'a> {
    clipped: &'a Clipped,
    frame: &'a Frame,
    offset: f64,
    phase: Dyadic,
}

impl Cycle {
    fn new(dashes: &[Dash], t: &mut Tally<'_>) -> Result<Self> {
        let mut entries = Vec::with_capacity(dashes.len());
        let mut period = Dyadic::ZERO;
        t.work(2)?;
        for &dash in dashes {
            t.work(1)?;
            let end = period.add(Dyadic::from_f64(dash.length(), t)?, t)?;
            if dash != Dash::Dot && end == period {
                return Err(HatchError::Progress(Progress::DashInCycle));
            }
            entries.push(Entry {
                start: period,
                end,
                dash,
            });
            period = end;
        }
        // LineFamily::new refused an all-dot sequence, so a nonempty one has a period.
        if !entries.is_empty() && !period.is_positive() {
            return Err(HatchError::Progress(Progress::DashInCycle));
        }
        Ok(Self { entries, period })
    }

    fn expand(
        &self,
        member: &Member<'_>,
        span: usize,
        t: &mut Tally<'_>,
        marks: &mut Vec<Mark>,
    ) -> Result<()> {
        let (low, high) = member.clipped.window(span, t)?;
        let first = Dyadic::from_f64(low, t)?
            .sub(member.phase, t)?
            .floor_ratio(self.period, t)?;
        let last = Dyadic::from_f64(high, t)?
            .sub(member.phase, t)?
            .floor_ratio(self.period, t)?;
        // The floor is exact, before the padding and the index check; the window is the
        // contacts' enclosures, never the rounded span.
        let first = first.checked_sub(1).ok_or(HatchError::Index)?;
        let last = last.checked_add(1).ok_or(HatchError::Index)?;
        let cycles = IndexRange::from_exact(first, last)?;
        let visits = cycles
            .count()?
            .checked_mul(self.entries.len())
            .ok_or(HatchError::Index)?;
        // Every visit is charged up front, gaps and cycles outside the span included. A
        // cycle also owns a trailing dot coincident with the next cycle's start.
        t.count(Cap::DashSteps, visits)?;
        for j in cycles.start..=cycles.end {
            t.work(1)?;
            let base = member.phase.add(self.period.mul_index(j, t)?, t)?;
            let next = j.checked_add(1).ok_or(HatchError::Index)?;
            // The checked successor is an end, not another cycle.
            let next_base = member.phase.add(self.period.mul_index(next, t)?, t)?;
            if next_base.param(t)?.nearest() <= base.param(t)?.nearest() {
                return Err(HatchError::Progress(Progress::Cycle));
            }
            for entry in &self.entries {
                t.work(1)?;
                let start = self.position(entry.start, base, next_base, t)?;
                if entry.dash == Dash::Dot {
                    // The whole enclosure proves the dot strictly inside one span before its
                    // one rounded parameter becomes a point.
                    if let Some(at) = member.clipped.dot(span, start, t)? {
                        let at = member.frame.point(member.offset, at)?;
                        t.count(Cap::Marks, 1)?;
                        marks.push(Mark::Dot { at });
                    }
                } else {
                    let end = self.position(entry.end, base, next_base, t)?;
                    if end.nearest() <= start.nearest() {
                        return Err(HatchError::Progress(Progress::Dash));
                    }
                    if let Dash::Draw(_) = entry.dash
                        && let Some(s) = member.clipped.dash(span, start, end, t)?
                    {
                        push_line(member.frame, member.offset, s.start, s.end, t, marks)?;
                    }
                }
            }
        }
        Ok(())
    }

    fn position(
        &self,
        prefix: Dyadic,
        base: Dyadic,
        next_base: Dyadic,
        t: &mut Tally<'_>,
    ) -> Result<Param> {
        // The cycle's end is the next one's start, so a last and a first dot coincide exactly.
        let at = if prefix == self.period {
            next_base
        } else {
            base.add(prefix, t)?
        };
        at.param(t)
    }
}

fn push_line(
    frame: &Frame,
    offset: f64,
    start: f64,
    end: f64,
    t: &mut Tally<'_>,
    marks: &mut Vec<Mark>,
) -> Result<()> {
    let a = frame.point(offset, start)?;
    let b = frame.point(offset, end)?;
    let [ux, uy] = frame.tangent();
    let progress = (b.x - a.x) * ux + (b.y - a.y) * uy;
    if a == b || !progress.is_finite() || progress <= 0.0 {
        return Err(HatchError::Progress(Progress::Stroke));
    }
    t.count(Cap::Marks, 1)?;
    marks.push(Mark::Line { a, b });
    Ok(())
}

fn finite(value: f64) -> Result<f64> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(HatchError::Undecided)
    }
}
