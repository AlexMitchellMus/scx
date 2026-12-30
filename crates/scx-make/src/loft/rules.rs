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
}

impl LoftRules {
    /// None asked for.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            steady_halves: false,
        }
    }

    /// With [`Self::steady_halves`] as given.
    #[must_use]
    pub const fn with_steady_halves(self, steady_halves: bool) -> Self {
        Self { steady_halves }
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
