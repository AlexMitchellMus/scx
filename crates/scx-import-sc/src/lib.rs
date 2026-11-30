// Written for solidcorex. Apache-2.0.
//! solidcorex step-11 helper: opening the bodies solidcore saved (research 86 §7), without the
//! pin.
//!
//! solidcore saves a body as the file `SCBREP05`: an eight-byte magic, then one bounded, tagged
//! binary value tree in the shape of a JSON value (null, flags, integers, floats by their bits,
//! text, arrays, objects). [`native`] reads that tree ([`decode_value`]), checking every cap
//! before anything is allocated and refusing with a typed [`DecodeCause`]. The record the tree
//! holds is mapped by hand to plain data by [`record`] ([`open`], [`Saved`]); the body is built
//! from it by a later step (86 IS2, IS3).
//!
//! The reader is canonical: every tree has one spelling, the one solidcore's writer gives it
//! (object keys in ascending byte order, a non-negative integer as unsigned), and any other is
//! refused. So re-writing a decoded tree gives back the bytes it came from.
//!
//! The standard library only (86 R20): no serde, no JSON crate.

pub mod build;
pub mod native;
pub mod record;

pub use native::{DecodeCause, DecodeError, Limits, MAGIC, Object, Value, decode_value};
pub use record::{OpenError, RecordCause, RecordError, Saved, open};
