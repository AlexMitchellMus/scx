// Written for solidcorex. Apache-2.0.
//! The sheet's rule values: the bend rule's K-factor and the roll's neutral K.

use scx_num::units::Length;

use crate::joint::Bend;
use crate::refusal::RuleRefusal;
use crate::surface::Material;

/// The bend rule: where the neutral surface of a bend lies through the thickness, as a fraction
/// `k` of it from the inside of the bend. From 0 to 1, by construction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BendRule {
    k: f64,
}

impl BendRule {
    /// The rule with K-factor `k`: from 0 to 1 (0 and 1 included). A NaN, a negative or a K
    /// above 1 puts the neutral surface off the sheet, or nowhere.
    ///
    /// # Errors
    /// [`RuleRefusal::KFactor`] for a `k` outside 0 to 1.
    pub fn new(k: f64) -> Result<Self, RuleRefusal> {
        if (0.0..=1.0).contains(&k) {
            Ok(Self { k })
        } else {
            Err(RuleRefusal::KFactor)
        }
    }

    /// The K-factor.
    #[must_use]
    pub const fn k(self) -> f64 {
        self.k
    }

    /// The flat width of `bend`'s zone: the length of its neutral arc, `θ (R + K T)`.
    #[must_use]
    pub fn allowance(self, bend: &Bend, thickness: Length) -> Length {
        Length::from_mm(bend.angle * (bend.radius.mm() + self.k * thickness.mm()))
    }
}

/// Where a roll's or a cone's neutral surface lies, as a K-factor: the K every roll and rolled
/// cone is developed at, in place of the sheet's [`BendRule`] (research 78 Q9).
///
/// A roll is formed, not braked, so the rule's K (its press brake's) is not a roll's. DIN 6935
/// puts the neutral fibre `k·T/2` from the inside, `k = 0.65 + 0.5·lg(R/T)` up to 1, which it
/// reaches at `R/T = 10^0.7` (about 5). From there on the fibre lies at `T/2`, the default.
/// The pin fixed this in a constant (`ROLL_K = 0.5`); here it is stated on the sheet, and the
/// default leaves every result unchanged.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RollNeutral {
    k: f64,
}

impl RollNeutral {
    /// A roll's K-factor `k`, from 0 to 1.
    ///
    /// # Errors
    /// [`RuleRefusal::RollK`] for a `k` outside 0 to 1.
    pub fn new(k: f64) -> Result<Self, RuleRefusal> {
        if (0.0..=1.0).contains(&k) {
            Ok(Self { k })
        } else {
            Err(RuleRefusal::RollK)
        }
    }

    /// The roll's K-factor.
    #[must_use]
    pub const fn k(self) -> f64 {
        self.k
    }

    /// How far the neutral surface lies from the panel's surface, measured outward from the
    /// axis: `+K·T` for material [`Material::Outside`] (the surface is the roll's inside),
    /// `-(1-K)·T` for [`Material::Inside`] (the surface is the roll's outside). A cylinder's
    /// neutral radius is its radius plus this; a cone's rulings shift by this over
    /// `tan(half angle)`.
    #[must_use]
    pub fn neutral_offset(self, material: Material, thickness: Length) -> Length {
        match material {
            Material::Outside => thickness * self.k,
            Material::Inside => thickness * -(1.0 - self.k),
        }
    }
}

impl Default for RollNeutral {
    /// Mid-thickness, K = 0.5: the pin's `ROLL_K`.
    fn default() -> Self {
        Self { k: 0.5 }
    }
}
