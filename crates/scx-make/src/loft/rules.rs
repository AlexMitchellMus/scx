// Written for solidcorex. Apache-2.0.
// The options are the pin's at commit 42939542c5 (`longest` of `sweep/loft_sections/runs.rs`), gathered in one
// value. Upstream record: Upstream: none (not in SMLib).

//! The rules a loft can be made by ([`LoftRules`]).

/// How much two lengths may differ, against their size, and count as equal (the pin's `SAME_LENGTH`): well
/// above the rounding of a length, so that rounding never decides.
const SAME_LENGTH: f64 = 1e-9;

/// The rules a loft is made by where more than one gives a sound body: each is a choice of its
/// caller and says nothing of the sections. With none asked for a loft is as it was before this
/// kernel had the choice, bit for bit.
///
/// A design that keeps its shape stores the ones it was made with.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[non_exhaustive]
#[allow(clippy::struct_excessive_bools)] // each a rule of its own, asked for alone
pub struct LoftRules {
    /// Where an open section has fewer curves than another its longest one is cut in half. Whether
    /// two whose lengths differ by less than one part in 1e9 count as equally long, the last of them
    /// then being cut.
    ///
    /// **A new loft should ask for it.** Without it (the default, which keeps the lofts made before)
    /// the last bit of the two lengths says which is cut. The two halves of a line are such a pair,
    /// so a line met by three curves is cut into quarter, quarter, half or half, quarter, quarter as
    /// its ends round, and a sketch moved by a millionth of the resolution can come out as the other
    /// surface.
    ///
    /// Closed sections are never cut in half: it changes nothing there.
    pub steady_halves: bool,
    /// Whether the sections are spaced along the loft by the distances between their weighted
    /// control points, `(w x, w y, w z, w)`, in place of the points themselves.
    ///
    /// The two differ where the control points' weights change from one section to the next, as those
    /// of an arc do that turns by another angle there; sections all of lines, or all of whole circles,
    /// are spaced the same either way. Where they differ the weighted distances depend on where the
    /// origin is: the same sections moved give another surface between them. For designs saved with a
    /// loft spaced so; a new loft has no use for it. Along rails every wire of the loft is
    /// spaced so, in place of by its way along the rails.
    pub weighted_spacing: bool,
    /// Whether each control point of a square end ([`LoftEnd::Square`](super::LoftEnd::Square))
    /// leaves by its own distance to the next section, in place of all by their mean.
    ///
    /// A circle's control points lie off it by different amounts, so between two circles that are not
    /// alike the walls then bulge unevenly round them. For designs saved with a loft left so. It
    /// changes nothing at a free end, a leave, or an end with a draft.
    pub own_end_speeds: bool,
    /// Whether a station of a loft along three rails or more may lean: moved to its rails it
    /// keeps what their points stand off its plane, in place of being fitted within its plane and
    /// carried to them.
    ///
    /// For designs saved with a loft fitted so. It changes nothing along one or two rails.
    pub leaning_stations: bool,
}

impl LoftRules {
    /// None asked for.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            steady_halves: false,
            weighted_spacing: false,
            own_end_speeds: false,
            leaning_stations: false,
        }
    }

    /// With [`Self::steady_halves`] as given.
    #[must_use]
    pub const fn with_steady_halves(self, steady_halves: bool) -> Self {
        Self {
            steady_halves,
            ..self
        }
    }

    /// With [`Self::weighted_spacing`] as given.
    #[must_use]
    pub const fn with_weighted_spacing(self, weighted_spacing: bool) -> Self {
        Self {
            weighted_spacing,
            ..self
        }
    }

    /// With [`Self::own_end_speeds`] as given.
    #[must_use]
    pub const fn with_own_end_speeds(self, own_end_speeds: bool) -> Self {
        Self {
            own_end_speeds,
            ..self
        }
    }

    /// With [`Self::leaning_stations`] as given.
    #[must_use]
    pub const fn with_leaning_stations(self, leaning_stations: bool) -> Self {
        Self {
            leaning_stations,
            ..self
        }
    }

    /// Which of `lengths` is the longest one, the last of equal ones, equal as
    /// [`Self::steady_halves`] says: `None` for no lengths.
    pub(super) fn longest(self, lengths: impl Iterator<Item = f64> + Clone) -> Option<usize> {
        let most = lengths.clone().max_by(f64::total_cmp)?;
        let least = if self.steady_halves {
            most * (1.0 - SAME_LENGTH)
        } else {
            most
        };
        lengths
            .enumerate()
            .filter(|(_, l)| l.total_cmp(&least).is_ge())
            .last()
            .map(|(i, _)| i)
    }
}
