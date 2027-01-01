// Written for solidcorex. Apache-2.0.
//! The debts that speak of a pair of faces, each listed at both of them ([`crate::Findings::unchecked`]): with one
//! of them open the pair isn't clear, whatever else a check says of it (issue #2468).
//!
//! This is the one list of them. The crossing test files its debts as a [`PairDebt`] and as nothing else, and no
//! match here has a wildcard, so a new one has to take its place before it can be filed.

use scx_num::cert::Owed;

use crate::findings::PAIRS_OWED;

/// A debt about a pair of faces.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum PairDebt {
    /// Nobody asked the pair, or its question was left open in a check that samples.
    Unasked,
    /// The faces touch along tangent curves, and may meet beside them (row PF7402).
    BesideTangent,
    /// A side of a face may run through the thin lens of a ring and a rod (row PF5039).
    RingRodSide,
}

impl PairDebt {
    /// The kind it is listed under.
    pub(crate) fn owed(self) -> Option<Owed> {
        match self {
            Self::Unasked => PAIRS_OWED.deferred(),
            Self::BesideTangent => Some(Owed::BesideTangent),
            Self::RingRodSide => Some(Owed::RingRodSide),
        }
    }

    /// The next of the list, which [`PairDebt::Unasked`] begins.
    const fn next(self) -> Option<Self> {
        match self {
            Self::Unasked => Some(Self::BesideTangent),
            Self::BesideTangent => Some(Self::RingRodSide),
            Self::RingRodSide => None,
        }
    }

    /// The debt about a pair that `owed` at a face is, if it is one.
    pub(crate) fn of(owed: Owed) -> Option<Self> {
        core::iter::successors(Some(Self::Unasked), |d| d.next()).find(|d| d.owed() == Some(owed))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_list_has_every_debt_about_a_pair() {
        let listed = Owed::ALL.iter().filter(|&&o| PairDebt::of(o).is_some());
        let mut listed: Vec<_> = listed.copied().collect();
        let mut want = [Owed::CrossPairs, Owed::BesideTangent, Owed::RingRodSide];
        listed.sort();
        want.sort();
        assert_eq!(listed, want);
    }
}
