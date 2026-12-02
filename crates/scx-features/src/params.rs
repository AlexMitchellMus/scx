// Written for solidcorex. Apache-2.0.
//! [`Params`] as canonical records (R24), and the [`Feature`] tag.

use core::fmt;

use scx_num::error::ErrorKind;
use scx_record::{Magic, ReadError, Reader, Record, Sink, Source, Tag, WriteError, Writer};

use crate::error::Caused;

/// The magic of a feature's parameter record: `SCXF`.
#[allow(clippy::unwrap_used)] // Four ASCII letters: checked when the constant is evaluated.
pub const MAGIC: Magic = Magic::new(*b"SCXF").unwrap();

/// A feature, by name: the tag on every parameter record and the feature of every step.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[non_exhaustive]
pub enum Feature {
    /// Extrude or extend up to the next body (`FE2`).
    ToNext,
    /// A splined shaft or hub (`FE4`).
    ShaftSpline,
    /// Emboss, wrapped or radial (`FE5`).
    Emboss,
    /// A hole: simple, counterbored or countersunk (`FE6a`).
    Hole,
    /// A pocket (`FE6a`).
    Pocket,
    /// An extruded cut (`FE6a`).
    ExtrudeCut,
    /// A pattern of an instance (`FE6b`).
    Pattern,
    /// A gear body (`FE6c`).
    Gear,
    /// A spline body (`FE6c`).
    SplineBody,
    /// A band of a rim face raised (`PT27`).
    Lip,
    /// NURBS faces faired (PT31).
    Fair,
    /// A hole bounded by picked edges patched (PT32).
    Fill,
    /// Pocket corners relieved for a square tab (PT1200, `scx-joint-features`).
    Dogbone,
    /// Fingers cut where two plates cross (PT1201, `scx-joint-features`).
    FingerJoint,
}

impl Feature {
    /// The feature's stable name: lowercase letters, digits and `_`.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::ToNext => "to_next",
            Self::ShaftSpline => "shaft_spline",
            Self::Emboss => "emboss",
            Self::Hole => "hole",
            Self::Pocket => "pocket",
            Self::ExtrudeCut => "extrude_cut",
            Self::Pattern => "pattern",
            Self::Gear => "gear",
            Self::SplineBody => "spline_body",
            Self::Lip => "lip",
            Self::Fair => "fair",
            Self::Fill => "fill",
            Self::Dogbone => "dogbone",
            Self::FingerJoint => "finger_joint",
        }
    }

    const ALL: [Self; 14] = [
        Self::ToNext,
        Self::ShaftSpline,
        Self::Emboss,
        Self::Hole,
        Self::Pocket,
        Self::ExtrudeCut,
        Self::Pattern,
        Self::Gear,
        Self::SplineBody,
        Self::Lip,
        Self::Fair,
        Self::Fill,
        Self::Dogbone,
        Self::FingerJoint,
    ];
}

impl Tag for Feature {
    const RECORD: &'static str = "feature";

    fn code(self) -> u8 {
        match self {
            Self::ToNext => 0,
            Self::ShaftSpline => 1,
            Self::Emboss => 2,
            Self::Hole => 3,
            Self::Pocket => 4,
            Self::ExtrudeCut => 5,
            Self::Pattern => 6,
            Self::Gear => 7,
            Self::SplineBody => 8,
            Self::Lip => 9,
            Self::Fair => 10,
            Self::Fill => 11,
            Self::Dogbone => 12,
            Self::FingerJoint => 13,
        }
    }

    fn from_code(code: u8) -> Option<Self> {
        Self::ALL.into_iter().find(|f| f.code() == code)
    }

    fn name(self) -> &'static str {
        Self::name(self)
    }

    fn from_name(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|f| Self::name(*f) == name)
    }
}

/// A feature's parameters: a [`Record`] of plain values (numbers, tags, ids, lists), each of
/// which writes one way (R24). A feature's parameter type implements this and nothing else
/// about it is the crate's concern.
pub trait Params: Record {
    /// The feature these parameters belong to.
    const FEATURE: Feature;
}

/// Why parameters did not encode or decode.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ParamError {
    /// A value cannot be written (a NaN, an infinity, a list over `u32::MAX`).
    Write(WriteError),
    /// The bytes are not a canonical record of these parameters.
    Read(ReadError),
    /// The record is another feature's.
    Feature {
        /// The feature the bytes name.
        found: Feature,
        /// The feature asked for.
        expected: Feature,
    },
}

impl Caused for ParamError {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Write(e) => e.kind(),
            Self::Read(e) => e.kind(),
            Self::Feature { .. } => ErrorKind::Refused,
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Write(e) => e.name(),
            Self::Read(e) => e.name(),
            Self::Feature { .. } => "wrong_feature",
        }
    }
}

impl ParamError {
    /// What the caller can do about it.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        Caused::kind(self)
    }

    /// The cause's stable name.
    #[must_use]
    pub fn name(&self) -> &'static str {
        Caused::name(self)
    }
}

impl fmt::Display for ParamError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Write(e) => write!(f, "parameters not written: {e}"),
            Self::Read(e) => write!(f, "parameters not read: {e}"),
            Self::Feature { found, expected } => write!(
                f,
                "parameters of {} given to {}",
                found.name(),
                expected.name()
            ),
        }
    }
}

impl std::error::Error for ParamError {}

/// A feature's parameters in their one canonical spelling: the [`MAGIC`] header, the
/// feature's tag, then the record. Equal parameters give equal bytes (so `Canonical` is a
/// map key); every byte string that decodes encodes back to itself.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Canonical {
    bytes: Vec<u8>,
}

impl Canonical {
    /// The canonical record of `params`.
    ///
    /// # Errors
    ///
    /// [`ParamError::Write`] when a value cannot be written.
    pub fn of<P: Params>(params: &P) -> Result<Self, ParamError> {
        let mut w = Writer::new();
        w.header(MAGIC);
        w.tag(P::FEATURE);
        params.put(&mut w).map_err(ParamError::Write)?;
        Ok(Self { bytes: w.finish() })
    }

    /// The bytes.
    #[must_use]
    pub fn bytes(&self) -> &[u8] {
        &self.bytes
    }

    /// The feature the record names, if the header and tag are intact.
    ///
    /// # Errors
    ///
    /// [`ParamError::Read`] for a bad header, version or tag.
    pub fn feature(bytes: &[u8]) -> Result<Feature, ParamError> {
        let mut r = Reader::new(bytes);
        r.header(MAGIC).map_err(ParamError::Read)?;
        r.tag::<Feature>().map_err(ParamError::Read)
    }

    /// The parameters of `bytes`: exactly one record of `P`, no bytes left over.
    ///
    /// # Errors
    ///
    /// [`ParamError::Read`] for anything that is not the canonical bytes of a `P`,
    /// [`ParamError::Feature`] for another feature's record.
    pub fn decode<P: Params>(bytes: &[u8]) -> Result<P, ParamError> {
        let mut r = Reader::new(bytes);
        r.header(MAGIC).map_err(ParamError::Read)?;
        let found = r.tag::<Feature>().map_err(ParamError::Read)?;
        if found != P::FEATURE {
            return Err(ParamError::Feature {
                found,
                expected: P::FEATURE,
            });
        }
        let params = P::take(&mut r).map_err(ParamError::Read)?;
        r.finish().map_err(ParamError::Read)?;
        Ok(params)
    }
}
