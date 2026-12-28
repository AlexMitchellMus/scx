// Written for solidcorex. Apache-2.0.
//! A retained thread wall's radial graph and its inverse at a cylinder's radius: the pin's
//! `section_order` (`surface::procedural_sweep::section_order`, `Affine`, `Flank`,
//! `Flank::graph_derivative`, `Flank::inverse`, `Flank::inverse_cell`), the part the fixed
//! meridian between two flank pieces reads ([`super::meridian`]).
//!
//! At a fixed offset a regular meridian section is a graph of its radius: its rate along the
//! line parameter keeps one sign. A covering of the line's interval by cells on each of which
//! the enclosed radius rate keeps that sign and the oriented area is positive proves it, and
//! the hull of those rates bounds the derivative everywhere. Two strict endpoint signs of
//! `radius - target` then prove exactly one root, which interval Newton contracts.
//!
//! Deviations: the pin carries the family of offsets an operation passes through (`Affine`
//! rates); the meridian reads one offset, so the family is the point `0` and the rates are
//! kept only as the pin's data. The pin's caps: 4096 cells and depth 32 for the graph, 48
//! Newton steps. The height and its rates the pin's band and corner readers take from
//! `Inverse` are not kept here (no reader); see the ledger.

use scx_num::budget::{Budget, Stop};
use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

use super::section::LineSection;

/// A value moving linearly through an operation's family parameter (the pin's `Affine`).
#[derive(Clone, Copy, Debug)]
pub(crate) struct Affine {
    /// Enclosure of the original value.
    pub(crate) origin: Ivl,
    /// Enclosure of its rate through the family.
    pub(crate) rate: Ivl,
}

impl Affine {
    /// A value that does not move.
    pub(crate) fn fixed(value: Ivl) -> Self {
        Self {
            origin: value,
            rate: Ivl::from(0.0),
        }
    }

    /// The value over the family interval `t` (the pin's `Affine::at`).
    pub(crate) fn at(self, t: Ivl) -> Ivl {
        self.origin + self.rate * t
    }
}

/// A retained thread wall and its displacement (the pin's `Flank`).
pub(crate) struct Flank<'a> {
    /// The offset section defining the wall.
    pub(crate) section: &'a LineSection,
    /// The original radial coordinate, `radius.origin + radius.rate * t` along the line.
    pub(crate) radius: Affine,
    /// The signed offset through the family.
    pub(crate) distance: Affine,
    /// The shared radial reference.
    pub(crate) radial: Vec3,
    /// The operation's stop, checked in each budgeted search.
    pub(crate) stop: &'a Stop,
}

/// The hull of the radius rates and of the height-by-radius slopes over a proved covering.
struct GraphDerivative {
    radius: Ivl,
}

/// The pin's refusals here (its `bad`), and the stop.
pub(crate) const STOPPED: &str = "stopped";
/// The caller's budget ran out.
pub(crate) const SPENT: &str = "exhausted";

/// Pays for one cell or step of a search before it is read; the stop is looked at first.
fn pay(budget: &mut Budget, stop: &Stop) -> Result<(), &'static str> {
    stop.check().map_err(|_| STOPPED)?;
    budget.charge(1).map_err(|_| SPENT)
}

impl Flank<'_> {
    /// The graph's derivative, proved on a covering of `source` (the pin's
    /// `graph_derivative`): one wide interval may lose the normal's dependencies, so an
    /// undecided cell is halved, up to the pin's 4096 cells and depth 32.
    fn graph_derivative(
        &self,
        source: Ivl,
        family: Ivl,
        budget: &mut Budget,
    ) -> Result<GraphDerivative, &'static str> {
        let increasing = self.radius.rate.lo > 0.0;
        if !increasing && self.radius.rate.hi >= 0.0 {
            return Err("thread source radial direction is unresolved");
        }
        let mut pending = vec![(source, 0_u32)];
        let mut cells = 4096_usize;
        let mut result: Option<Ivl> = None;
        while let Some((cell, depth)) = pending.pop() {
            pay(budget, self.stop)?;
            cells = cells
                .checked_sub(1)
                .ok_or("thread graph certificate budget exceeded")?;
            let value = self.section.family_bounds(
                cell.lo,
                cell.hi,
                self.radial,
                self.distance.at(family),
            )?;
            if let Some(value) = value.filter(|v| {
                v.oriented_area.lo > 0.0
                    && if increasing {
                        v.section.radius_rate.lo > 0.0
                    } else {
                        v.section.radius_rate.hi < 0.0
                    }
            }) {
                let rate = value.section.radius_rate;
                result = Some(result.map_or(rate, |r| r.hull(rate)));
                continue;
            }
            let mid = cell.mid();
            if depth >= 32 || !(cell.lo < mid && mid < cell.hi) {
                return Err("thread radial graph or regularity is not proved");
            }
            pending.push((Ivl::new(mid, cell.hi), depth + 1));
            pending.push((Ivl::new(cell.lo, mid), depth + 1));
        }
        result
            .map(|radius| GraphDerivative { radius })
            .ok_or("thread graph has no source interval")
    }

    /// The line parameter where the section's radius is `radius`, enclosed, within `x` (the
    /// pin's `inverse`). A unit of `budget` for each cell and step, before it is read.
    ///
    /// # Errors
    ///
    /// No unique regular crossing is isolated, or the graph is not proved; [`STOPPED`] and
    /// [`SPENT`].
    pub(crate) fn inverse(
        &self,
        x: Ivl,
        radius: Affine,
        family: Ivl,
        budget: &mut Budget,
    ) -> Result<Ivl, &'static str> {
        self.inverse_cell(x, radius, family, budget)?
            .ok_or("thread radial inverse chart is unresolved")
    }

    /// [`Self::inverse`], `None` where the ends do not bracket the radius (the pin's
    /// `inverse_cell`): strict end signs and a rate of one sign prove one root for every
    /// family member, and interval Newton (at most 48 steps) contracts it.
    fn inverse_cell(
        &self,
        mut x: Ivl,
        radius: Affine,
        family: Ivl,
        budget: &mut Budget,
    ) -> Result<Option<Ivl>, &'static str> {
        let enclose = |source: Ivl| {
            self.section
                .family_bounds(source.lo, source.hi, self.radial, self.distance.at(family))
        };
        let derivative = self.graph_derivative(x, family, budget)?;
        let increasing = derivative.radius.lo > 0.0;
        let target = radius.at(family);
        let (Some(left), Some(right)) = (enclose(Ivl::from(x.lo))?, enclose(Ivl::from(x.hi))?)
        else {
            return Ok(None);
        };
        let (left, right) = (left.section.radius, right.section.radius);
        let brackets = if increasing {
            left.hi < target.lo && right.lo > target.hi
        } else {
            right.hi < target.lo && left.lo > target.hi
        };
        if !brackets {
            return Ok(None);
        }
        for _ in 0..48 {
            pay(budget, self.stop)?;
            let mid = x.mid();
            let Some(at) = enclose(Ivl::from(mid))? else {
                return Ok(None);
            };
            let next = Ivl::from(mid) - (at.section.radius - target) / derivative.radius;
            let next = Ivl::new(x.lo.max(next.lo), x.hi.min(next.hi));
            if next.lo > next.hi {
                return Err("thread radial inverse lost its proved root");
            }
            if next == x {
                break;
            }
            x = next;
        }
        let Some(value) = enclose(x)? else {
            return Ok(None);
        };
        // both enclosures hold the derivative at the root; the global bound keeps its sign
        let (lo, hi) = (
            value.section.radius_rate.lo.max(derivative.radius.lo),
            value.section.radius_rate.hi.min(derivative.radius.hi),
        );
        if lo > hi {
            return Err("thread radial derivative enclosures disagree");
        }
        Ok(Some(x))
    }
}
