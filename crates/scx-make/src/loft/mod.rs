// Written for solidcorex. Apache-2.0.
//! Lofts through planar sections (research 75 §4): the pairing of their vertices ([`pair`],
//! task MK9), the loft itself ([`loft`]) and the loft held to rails by stations certified on
//! every span ([`loft_guided`], task MK10). `MK10b`'s rail maps are [`Guides`].

mod build;
mod error;
mod guide;
mod nurbs;
mod pair;
mod section;

pub use build::{Loft, LoftCertificate, LoftEnd, LoftFaces, RailSpan, loft};
pub use error::{End, LoftDefect, LoftError, LoftRefusal};
pub use guide::{Guides, MAX_WIRES, RailNode, Wire, WireAt, loft_guided};
pub use pair::{
    Alignment, Event, MAX_CELLS, Optimality, PairError, PairRefusal, Pairing, align, align_banded,
    pair,
};
pub use section::Section;
