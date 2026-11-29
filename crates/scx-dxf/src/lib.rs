// Written for solidcorex (docs/research/79-layer4-sketch-teeth-dxf.md §4, DX1).
//! solidcorex layer 4: reading DXF. This first part is the lexical and section structure of
//! the format, with no entities yet (DX2 maps them to geometry).
//!
//! A DXF file is a sequence of *groups*: an integer group code and a value whose type the
//! code fixes (text, integer or real). The ASCII form writes each as two lines; the binary
//! form writes a code and a typed value in bytes. [`Tokens`] reads either, giving each
//! [`Group`] with its text borrowed from the input (nothing is copied or allocated per
//! group). [`Reader`] adds the file's section structure: `SECTION`, a name, groups, `ENDSEC`,
//! and `EOF`.
//!
//! Writing is [`write_dxf`] (research 79 DX4): planar paths to R12 and R2000 entities through
//! `scx-planar`'s certified conversion, every real spelled as the shortest decimal that reads
//! back to the same bits ([`spell_real`]).
//!
//! - Every call takes the [`Budget`](scx_num::budget::Budget) and
//!   [`Stop`](scx_num::budget::Stop) it works under; a group costs one unit and one more per
//!   64 bytes it spans.
//! - Nothing here panics on any input: a file that is not DXF is a [`DxfError`] with a typed
//!   cause and the line it was found on.
//! - The result depends only on the bytes: the same input gives the same groups or the same
//!   error.
//!
//! The group-code types are those of Autodesk's published DXF reference (the "Group Code
//! Value Types" table); the binary layout is the reference's "Binary DXF" section.

mod error;
mod number;
mod reader;
mod tokens;
mod write;

pub use error::{DxfCause, DxfError, Malformed, Unsupported};
pub use number::{MIN_ELLIPSE_RATIO, dxf_encoding, spell_real};
pub use reader::{Item, Reader};
pub use tokens::{Format, Group, Tokens, Value, ValueKind, value_kind};
pub use write::{
    EntityCounts, FreeForm, FreeFormKind, PathJoin, Version, WriteCause, WriteOptions,
    WriteRefusal, WrittenDxf, write_dxf, write_shapes,
};
