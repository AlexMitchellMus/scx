// Written for solidcorex. Apache-2.0.
//! Drawing features (research 89): the 2-D geometry under a drawing's hatches, breaks and
//! centre marks, on `scx-planar`'s validated regions.
//!
//! - [`line_family`]: families of parallel dashed lines clipped to a polygon or circular
//!   region with certified contacts, the geometry under a hatch pattern (research 88 PT23);
//! - [`paper_gaps`]: a paper stroke cut around crossings and boxes, extended past its ends and
//!   crossed through a circle's centre, the geometry under a drawing's breaks and centre marks
//!   (research 86 IN1).

pub mod line_family;
pub mod paper_gaps;
