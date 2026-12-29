// Written for solidcorex. Apache-2.0.
//! Fabrication features: the cuts that let parts made separately fit together. This crate
//! is the home of the fabrication family (FC1). Tab and slot and other joints land here
//! later.
//!
//! - [`dogbone`] relieves a pocket's inside corners, so that a square tab seats in a slot
//!   cut by a round tool (PT1200).
//! - [`finger_joint`] cuts meshing fingers where two plates cross (PT1201).
//!
//! The crate depends on core crates only:
//! - A feature checks its parameters and computes where its tools go. It then cuts them
//!   in one n-ary Boolean.
//! - It returns a [`Fabricated`], which holds the `scx_check::Proved` body (from
//!   `contract_since`), its `Changes` and its report.
//! - Each feature has its own typed error. It implements `Display` and
//!   `kind() -> ErrorKind`, and names the [`Stage`] it stopped at.
//! - Parameters are `scx_record::Record`s. The crate owns their header ([`MAGIC`]) and tag
//!   ([`Kind`]); [`encode`] and [`decode`] give the one canonical spelling.
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `solidcore::dogbone`, `solidcore_ops::dogbone` | [`dogbone`] (module `dogbone`) |
//! | `solidcore::finger_joint`, `solidcore_ops::finger_joint` | [`finger_joint`] (module `finger_joint`) |

#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

use core::fmt;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes};
use scx_check::{Contacts, ContractError, Proved, contract_since};
use scx_num::error::ErrorKind;
use scx_record::{Magic, ReadError, Reader, Record, Sink, Source, WriteError, Writer, tags};

mod dogbone;
mod finger_joint;
mod slopes;

pub use dogbone::{
    AXIS_TOLERANCE, Corner, Dogbone, DogboneCause, DogboneError, DogboneSkip, MAX_PICKS, MAX_SIZE,
    Pick, Side, Style, Why, dogbone,
};
pub use finger_joint::{
    FingerCause, FingerError, FingerJoint, Jointed, MAX_FINGERS, Plate, finger_joint,
};

/// Where a fabrication feature stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Stage {
    /// Checking the parameters against the body.
    Params,
    /// Finding where the tools go.
    Select,
    /// Making the tools.
    Make,
    /// Cutting them.
    Boolean,
    /// Proving the result.
    Contract,
}

impl Stage {
    /// The stage's stable name.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Params => "params",
            Self::Select => "select",
            Self::Make => "make",
            Self::Boolean => "boolean",
            Self::Contract => "contract",
        }
    }
}

impl fmt::Display for Stage {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// A fabrication feature's proved body: the result, what changed, and the report.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct Fabricated<I> {
    /// The body, proved to keep the contract.
    pub body: Proved,
    /// What became of the input's faces, edges and vertices.
    pub changes: Changes,
    /// Warnings, skipped items and work.
    pub report: Report<I>,
}

/// `done` proved against `base` (the input it was made from).
fn prove<I>(base: &Brep, done: Done<I>, cx: &mut Cx<'_>) -> Result<Fabricated<I>, ContractError> {
    let Done {
        body,
        changes,
        report,
    } = done;
    let body = contract_since(&body, base, cx, Contacts::Refused)?;
    Ok(Fabricated {
        body,
        changes,
        report,
    })
}

/// The header of every fabrication parameter record.
#[allow(clippy::unwrap_used)] // Four ASCII letters: checked when the constant is evaluated.
pub const MAGIC: Magic = Magic::new(*b"SCFB").unwrap();

tags! {
    /// A fabrication feature, by name: the tag after [`MAGIC`] in its parameter record.
    pub enum Kind: "fabrication" {
        /// [`Dogbone`].
        Dogbone = 0, "dogbone";
        /// [`FingerJoint`].
        FingerJoint = 1, "finger_joint";
    }
}

/// A fabrication feature's parameters.
pub trait Parameters: Record {
    /// The feature they belong to.
    const KIND: Kind;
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
    Kind {
        /// The feature the bytes name.
        found: Kind,
        /// The feature asked for.
        expected: Kind,
    },
}

impl ParamError {
    /// What the caller can do about it.
    #[must_use]
    pub fn kind(&self) -> ErrorKind {
        match self {
            Self::Write(e) => e.kind(),
            Self::Read(e) => e.kind(),
            Self::Kind { .. } => ErrorKind::Refused,
        }
    }
}

impl fmt::Display for ParamError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Write(e) => write!(f, "parameters not written: {e}"),
            Self::Read(e) => write!(f, "parameters not read: {e}"),
            Self::Kind { found, expected } => write!(
                f,
                "parameters of {} given to {}",
                scx_record::Tag::name(*found),
                scx_record::Tag::name(*expected)
            ),
        }
    }
}

impl std::error::Error for ParamError {}

/// The canonical bytes of `params`: [`MAGIC`], the feature's [`Kind`], then the record.
/// Equal parameters give equal bytes.
///
/// # Errors
///
/// [`ParamError::Write`] when a value cannot be written.
pub fn encode<P: Parameters>(params: &P) -> Result<Vec<u8>, ParamError> {
    let mut w = Writer::new();
    w.header(MAGIC);
    w.tag(P::KIND);
    params.put(&mut w).map_err(ParamError::Write)?;
    Ok(w.finish())
}

/// The parameters of `bytes`: exactly one record of `P`, no bytes left over.
///
/// # Errors
///
/// [`ParamError::Read`] for anything that is not the canonical bytes of a `P`,
/// [`ParamError::Kind`] for another feature's record.
pub fn decode<P: Parameters>(bytes: &[u8]) -> Result<P, ParamError> {
    let mut r = Reader::new(bytes);
    r.header(MAGIC).map_err(ParamError::Read)?;
    let found = r.tag::<Kind>().map_err(ParamError::Read)?;
    if found != P::KIND {
        return Err(ParamError::Kind {
            found,
            expected: P::KIND,
        });
    }
    let params = P::take(&mut r).map_err(ParamError::Read)?;
    r.finish().map_err(ParamError::Read)?;
    Ok(params)
}

impl scx_brep::Located for ParamError {
    fn loci(&self) -> Vec<scx_brep::Locus> {
        match self {
            Self::Read(c0) => c0.loci(),
            Self::Write(..) | Self::Kind { .. } => Vec::new(),
        }
    }
}
