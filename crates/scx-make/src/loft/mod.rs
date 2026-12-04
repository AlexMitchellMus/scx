// Written for solidcorex. Apache-2.0.
//! Lofts through planar sections (research 75 §4): the pairing of their vertices ([`pair`],
//! task MK9), the loft itself ([`loft`]) and the loft held to rails by stations certified on
//! every span ([`loft_guided`], task MK10), with its rails' maps ([`loft_rails`] for one rail
//! or more, [`sweep_two_rails`] for a profile along two; task `MK10b`).

mod build;
mod error;
mod flat;
mod free;
mod grid;
mod guide;
mod hull;
mod nurbs;
mod pair;
mod rails;
mod section;
mod sheet;
mod slab;
mod space;
mod spiral;
mod two_rails;
mod warp;

pub use build::{Loft, LoftCertificate, LoftEnd, LoftFaces, RailSpan, loft, loft_to_point};
pub use error::{End, LoftDefect, LoftError, LoftRefusal};
pub use guide::{Guides, MAX_WIRES, RailNode, Wire, WireAt, loft_guided};
pub use hull::{ApexFaces, HullFaces, loft_hull, loft_hull_to_point};
pub use pair::{
    Alignment, Event, MAX_CELLS, Optimality, PairError, PairRefusal, Pairing, align, align_banded,
    pair,
};
pub use rails::{MAX_RAILS, loft_rails, loft_rails_to_point};
pub use section::Section;
pub use sheet::{LoftSheet, MAX_SECTION_CURVES, SectionCurve, SheetFace, loft_open, loft_sheet};
pub use space::{CurveSection, loft_rails_space};
pub use spiral::{Spiral, loft_spirals};
pub use two_rails::{RailSheet, sweep_two_rails};
