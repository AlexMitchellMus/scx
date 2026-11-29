// Derived from solidcore `solidcore/crates/solidcore/src/teeth/involute.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (none at the pin; its first module-doc paragraph, verbatim): Involute splines:
// the teeth of the shaft and the tooth spaces of its hub.
// Changes: `Internal` is `HubSpaces` and its worked-out `Formed` is the public `HubForm`,
// made once by `HubSpaces::form`. The pressure angle is in radians on the open quarter turn
// and the teeth count from one; the length caps (`MAX_LENGTH`) and the teeth cap are gone,
// the geometric refusals deciding, and a size beyond the doubles is `Overflow`. The roll's
// `max(0.0)` is gone: the radii it takes are at or above the base circle by the checks before
// it. `hub_for` (the hub numbers from a shaft and a fit) is TE3's.
//! [`HubSpaces`]: the numbers of a hub's (broached) involute spaces, and [`HubForm`], the
//! space worked out from them in closed form.

use core::f64::consts::PI;

use scx_num::fmath;

use crate::error::{Quantity, TeethError, TeethRefusal, above, refused, within};
use crate::piece::HubFlank;
use crate::rack::{Base, base, extent, finite};
use crate::series::roll_angle;

/// The spaces of a hub that fits a splined shaft: involute flanks inward from the tips of its
/// teeth (the minor radius) to rounds at its roots (the major radius).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HubSpaces {
    /// The module. Above 0.
    pub module: f64,
    /// How many teeth: at least 1.
    pub teeth: u32,
    /// The pressure angle in radians, as [`InvoluteRack::pressure_angle`](crate::InvoluteRack).
    pub pressure_angle: f64,
    /// The width of a space as an arc on the pitch circle. Above 0.
    pub space_width: f64,
    /// The radius of the tips of the teeth (they point inward). Not below the base circle.
    pub minor_radius: f64,
    /// The radius of the roots.
    pub major_radius: f64,
    /// The radius of the rounds at the root corners (0 for sharp corners).
    pub fillet_radius: f64,
}

/// A hub's space worked out: its circles and the upper flank. The lower flank is the mirror
/// in the x axis, the space centred on it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HubForm {
    base: Base,
    half_at_base: f64,
    minor: f64,
    major: f64,
    rho: f64,
    half_at_minor: f64,
    roll_minor: f64,
    roll_round: f64,
    centre_radius: f64,
    centre_angle: f64,
    flank: HubFlank,
}

impl HubSpaces {
    /// The space these numbers describe.
    ///
    /// # Errors
    /// [`TeethError::Refused`] naming the number out of range or the geometric cause:
    /// [`TeethRefusal::SpacesAsWideAsPitch`], [`TeethRefusal::TipsBelowBase`],
    /// [`TeethRefusal::RootsInsideRound`], [`TeethRefusal::SpacesMeetAtTips`],
    /// [`TeethRefusal::RootRoundsOverlap`] or [`TeethRefusal::Overflow`].
    pub fn form(&self) -> Result<HubForm, TeethError> {
        let b = base(self.module, self.teeth, self.pressure_angle)?;
        let space = above(Quantity::SpaceWidth, self.space_width, 0.0, f64::MAX)?;
        let minor = within(Quantity::MinorRadius, self.minor_radius, 0.0, f64::MAX)?;
        let major = within(Quantity::MajorRadius, self.major_radius, 0.0, f64::MAX)?;
        let rho = within(Quantity::FilletRadius, self.fillet_radius, 0.0, f64::MAX)?;
        if space >= b.pitch {
            return Err(refused(TeethRefusal::SpacesAsWideAsPitch));
        }
        if minor < b.rb {
            return Err(refused(TeethRefusal::TipsBelowBase));
        }
        let centre_radius = major - rho;
        if centre_radius <= minor {
            return Err(refused(TeethRefusal::RootsInsideRound));
        }
        let half_at_base = space / (2.0 * b.r) + b.inv;
        // At or above the base circle by the two checks above.
        let roll_of = |radius: f64| (radius * radius - b.rb * b.rb).sqrt();
        let (roll_minor, roll_centre) = (roll_of(minor), roll_of(centre_radius));
        let half_at_minor = half_at_base - roll_angle(roll_minor / b.rb);
        finite(&[half_at_base, roll_minor, roll_centre, half_at_minor])?;
        if half_at_minor >= PI / b.z {
            return Err(refused(TeethRefusal::SpacesMeetAtTips));
        }
        // The round's centre is on the involute beside the flank at the round's radius, inside
        // the space: the same involute turned back by the radius over the base radius.
        let centre_angle = half_at_base - rho / b.rb - roll_angle(roll_centre / b.rb);
        finite(&[centre_angle])?;
        if centre_angle < 0.0 {
            return Err(refused(TeethRefusal::RootRoundsOverlap));
        }
        let roll_round = roll_centre + rho;
        let domain = extent(roll_minor, roll_round, TeethRefusal::RootsInsideRound)?;
        Ok(HubForm {
            base: b,
            half_at_base,
            minor,
            major,
            rho,
            half_at_minor,
            roll_minor,
            roll_round,
            centre_radius,
            centre_angle,
            flank: HubFlank::new(b.rb, half_at_base, domain),
        })
    }
}

impl HubForm {
    /// The pitch radius, `m z / 2`.
    #[must_use]
    pub const fn pitch_radius(&self) -> f64 {
        self.base.r
    }

    /// The base radius, `m z cos a / 2`.
    #[must_use]
    pub const fn base_radius(&self) -> f64 {
        self.base.rb
    }

    /// The radius of the tips of the teeth.
    #[must_use]
    pub const fn minor_radius(&self) -> f64 {
        self.minor
    }

    /// The radius of the roots.
    #[must_use]
    pub const fn major_radius(&self) -> f64 {
        self.major
    }

    /// The radius of the root rounds.
    #[must_use]
    pub const fn fillet_radius(&self) -> f64 {
        self.rho
    }

    /// Half the angle a space would span on the base circle: `space/(2r) + inv a`.
    #[must_use]
    pub const fn half_at_base(&self) -> f64 {
        self.half_at_base
    }

    /// Half the angle a space spans at the tips of the teeth.
    #[must_use]
    pub const fn half_at_minor(&self) -> f64 {
        self.half_at_minor
    }

    /// The radius where the flank ends and the root round begins, `sqrt(rb^2 + L^2)` at the
    /// length unwound there.
    #[must_use]
    pub fn form_radius(&self) -> f64 {
        fmath::hypot(self.base.rb, self.roll_round)
    }

    /// The lengths unwound from the base circle where the flank starts (the tips) and ends
    /// (the round).
    #[must_use]
    pub const fn rolls(&self) -> (f64, f64) {
        (self.roll_minor, self.roll_round)
    }

    /// A root round's centre: its distance from the axis and its angle from the middle of
    /// the space.
    #[must_use]
    pub const fn round_centre(&self) -> (f64, f64) {
        (self.centre_radius, self.centre_angle)
    }

    /// The upper flank, by the length unwound from the base circle.
    #[must_use]
    pub const fn flank(&self) -> HubFlank {
        self.flank
    }
}
