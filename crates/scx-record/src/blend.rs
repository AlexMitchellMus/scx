// Written for solidcorex. Apache-2.0.
//! The blend definition's record (research 80, BL20): [`Blend`] written as its data and read
//! back through [`Blend::new`], so a stored round is the round that was built, to the bit.
//!
//! The record is the two supports, the spine, the size and the section, in that order.
//! A support is its surface, its side and its rail. Nothing derived is stored: the exact
//! class ([`Blend::exact`]), the offset and the stations are all computed from the
//! definition, so none can disagree with it.
//!
//! The surfaces and rails are the geometry records ([`Surface`], [`Curve2`], [`Curve`]); a
//! support whose surface has no record (a procedural one, until it has) refuses to write with
//! [`WriteCause::NoRecord`], and writes nothing it could not read.

use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::Length;
use scx_surface::Surface;
use scx_surface::blend::{Blend, Fullness, Rho, Section, Side, Size, SmoothOrder, Support};

use crate::error::{ReadCause, ReadError, WriteError};
use crate::geom::Record;
use crate::tag::tags;
use crate::wire::{Sink, Source};

tags! {
    /// A [`Side`] on the wire.
    pub(crate) enum SideTag: "blend_side" {
        Front = 0, "front";
        Back = 1, "back";
    }
}

tags! {
    /// A [`Size`]'s kind.
    pub(crate) enum SizeTag: "blend_size" {
        Constant = 0, "constant";
        ChordWidth = 1, "chord_width";
    }
}

tags! {
    /// A [`Section`]'s kind.
    pub(crate) enum SectionTag: "blend_section" {
        Chord = 0, "chord";
        Circle = 1, "circle";
        Smooth = 2, "smooth";
        Conic = 3, "conic";
    }
}

tags! {
    /// A [`SmoothOrder`] on the wire.
    pub(crate) enum OrderTag: "smooth_order" {
        G2 = 0, "g2";
        G3 = 1, "g3";
        G4 = 2, "g4";
    }
}

tags! {
    /// A [`Fullness`] on the wire.
    pub(crate) enum FullnessTag: "fullness" {
        EqualArea = 0, "equal_area";
    }
}

fn no_record<S: Sink>(w: &S, record: &'static str) -> WriteError {
    WriteError::new(w.at(), crate::error::WriteCause::NoRecord { record })
}

/// The surface, the side's tag, then the rail.
impl Record for Support {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        self.surface().put(w)?;
        w.tag(match self.side() {
            Side::Front => SideTag::Front,
            Side::Back => SideTag::Back,
        });
        self.rail().put(w)
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let surface = Surface::take(r)?;
        let side = match r.tag()? {
            SideTag::Front => Side::Front,
            SideTag::Back => Side::Back,
        };
        let rail = Curve2::take(r)?;
        Ok(Self::new(Arc::new(surface), side, rail))
    }
}

/// The size's tag and its length in millimetres.
impl Record for Size {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        match *self {
            Self::Constant(l) => {
                w.tag(SizeTag::Constant);
                w.f64(l.mm())
            }
            Self::ChordWidth(l) => {
                w.tag(SizeTag::ChordWidth);
                w.f64(l.mm())
            }
            #[allow(unreachable_patterns)]
            _ => Err(no_record(w, "blend_size")),
        }
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let kind: SizeTag = r.tag()?;
        let l = Length::from_mm(r.f64()?);
        Ok(match kind {
            SizeTag::Constant => Self::Constant(l),
            SizeTag::ChordWidth => Self::ChordWidth(l),
        })
    }
}

/// The section's tag, then a Gⁿ section's order and fullness or a conic's `rho`.
impl Record for Section {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        match *self {
            Self::Chord => {
                w.tag(SectionTag::Chord);
                Ok(())
            }
            Self::Circle => {
                w.tag(SectionTag::Circle);
                Ok(())
            }
            Self::Smooth { order, fullness } => {
                w.tag(SectionTag::Smooth);
                w.tag(match order {
                    SmoothOrder::G2 => OrderTag::G2,
                    SmoothOrder::G3 => OrderTag::G3,
                    SmoothOrder::G4 => OrderTag::G4,
                });
                match fullness {
                    Fullness::EqualArea => w.tag(FullnessTag::EqualArea),
                    #[allow(unreachable_patterns)]
                    _ => return Err(no_record(w, "fullness")),
                }
                Ok(())
            }
            Self::Conic(rho) => {
                w.tag(SectionTag::Conic);
                w.f64(rho.get())
            }
            #[allow(unreachable_patterns)]
            _ => Err(no_record(w, "blend_section")),
        }
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let kind: SectionTag = r.tag()?;
        Ok(match kind {
            SectionTag::Chord => Self::Chord,
            SectionTag::Circle => Self::Circle,
            SectionTag::Smooth => {
                let order = match r.tag()? {
                    OrderTag::G2 => SmoothOrder::G2,
                    OrderTag::G3 => SmoothOrder::G3,
                    OrderTag::G4 => SmoothOrder::G4,
                };
                let fullness = match r.tag()? {
                    FullnessTag::EqualArea => Fullness::EqualArea,
                };
                Self::Smooth { order, fullness }
            }
            SectionTag::Conic => {
                let at = r.at();
                let rho = r.f64()?;
                Rho::new(rho)
                    .map(Self::Conic)
                    .map_err(|e| ReadError::new(at, ReadCause::Section(Box::new(e))))?
            }
        })
    }
}

/// The two supports, the spine, the size and the section; read back through
/// [`Blend::new`], whose refusal is the cause ([`ReadCause::Blend`]).
impl Record for Blend {
    fn put<S: Sink>(&self, w: &mut S) -> Result<(), WriteError> {
        let [a, b] = self.supports();
        a.put(w)?;
        b.put(w)?;
        self.spine().put(w)?;
        self.size().put(w)?;
        self.section().put(w)
    }

    fn take<R: Source>(r: &mut R) -> Result<Self, ReadError> {
        let a = Support::take(r)?;
        let b = Support::take(r)?;
        let spine = Curve::take(r)?;
        let at = r.at();
        let size = Size::take(r)?;
        let section = Section::take(r)?;
        Self::new([a, b], spine, size, section)
            .map_err(|e| ReadError::new(at, ReadCause::Blend(Box::new(e))))
    }
}
