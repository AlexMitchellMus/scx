// Written for solidcorex. Apache-2.0.
//! The editable inputs of a gear, before its tooth outline is worked out.
//!
//! The record has no list and no count that sizes one: reading it takes no memory by what it
//! says. A field added later goes with a new [`scx_record::FORMAT_VERSION`], and records of the
//! versions before it (37 is the first with a gear) are read without it, by
//! [`Source::version`].

use scx_record::{ReadCause, ReadError, Record, Sink, Source, Tag, WriteError, tags};
use scx_teeth::InvoluteRack;

use crate::params::{Feature, Params};
use crate::toothed::Fill;

#[cfg(test)]
mod tests;

tags! {
    /// Which tooth outline to make from the rack, independently of the fill.
    #[non_exhaustive]
    pub enum GearForm: "gear_form" {
        /// Teeth pointing outwards, made by [`InvoluteRack::cut`].
        External = 0, "external";
        /// Teeth pointing inwards, made by [`InvoluteRack::internal`].
        Internal = 1, "internal";
    }
}

tags! {
    /// Which radius follows the tag. A solid wheel has none.
    enum FillKind: "gear_fill" {
        Solid = 0, "solid";
        Bored = 1, "bored";
        Around = 2, "around";
    }
}

/// The inputs for rebuilding a [`crate::Gear`]. The application supplies the frame,
/// including the direction of the first tooth, each time it builds the gear.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct GearParams {
    /// The eight values as supplied: `module` and `thinning` in mm, `teeth` as a count,
    /// `pressure_angle` in radians, and `addendum`, `dedendum`, `shift` and `tip_round`
    /// in multiples of the module.
    pub rack: InvoluteRack,
    /// Whether to make external or internal teeth.
    pub form: GearForm,
    /// Material inside the outline with an optional bore, or outside it up to a rim.
    /// Both radii are in mm. A missing bore stays `None`.
    pub fill: Fill,
    /// The face width along the gear axis, in mm.
    pub width: f64,
    /// The maximum distance of each cubic span from the exact flank, in mm.
    pub within: f64,
}

impl GearParams {
    /// Keep the inputs as given. [`crate::Canonical`] saves finite numbers even when
    /// [`Self::build`] would refuse the rack or a size at the document's resolution.
    #[must_use]
    pub const fn new(
        rack: InvoluteRack,
        form: GearForm,
        fill: Fill,
        width: f64,
        within: f64,
    ) -> Self {
        Self {
            rack,
            form,
            fill,
            width,
            within,
        }
    }
}

impl Params for GearParams {
    const FEATURE: Feature = Feature::Gear;
}

impl Record for GearParams {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        let rack = &self.rack;
        w.f64(rack.module)?;
        w.u32(rack.teeth);
        w.f64(rack.pressure_angle)?;
        w.f64(rack.addendum)?;
        w.f64(rack.dedendum)?;
        w.f64(rack.shift)?;
        w.f64(rack.tip_round)?;
        w.f64(rack.thinning)?;
        w.tag(self.form);
        let (kind, radius) = match self.fill {
            Fill::Within { bore: None } => (FillKind::Solid, 0.0),
            Fill::Within { bore: Some(r) } => (FillKind::Bored, r),
            Fill::Around { outer } => (FillKind::Around, outer),
        };
        w.tag(kind);
        w.f64(radius)?;
        w.f64(self.width)?;
        w.f64(self.within)
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let rack = InvoluteRack {
            module: r.f64()?,
            teeth: r.u32()?,
            pressure_angle: r.f64()?,
            addendum: r.f64()?,
            dedendum: r.f64()?,
            shift: r.f64()?,
            tip_round: r.f64()?,
            thinning: r.f64()?,
        };
        let form = r.tag()?;
        let fill = match r.tag()? {
            FillKind::Solid => {
                // Only +0.0 spells an unused radius. Even -0.0 would lose a bit on save.
                let at = r.at();
                if r.f64()?.to_bits() != 0 {
                    return Err(ReadError::new(
                        at,
                        ReadCause::NonCanonical {
                            record: FillKind::RECORD,
                        },
                    ));
                }
                Fill::Within { bore: None }
            }
            FillKind::Bored => Fill::Within {
                bore: Some(r.f64()?),
            },
            FillKind::Around => Fill::Around { outer: r.f64()? },
        };
        Ok(Self::new(rack, form, fill, r.f64()?, r.f64()?))
    }
}
