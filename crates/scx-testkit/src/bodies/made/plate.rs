// Written for solidcorex. Apache-2.0.
//! The plate: a rectangle extruded along the frame's z axis with round holes through it.

use scx_brep::Document;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

use super::error::MakeError;
use super::{ExtrudeFaces, Made, Span, extrude};

/// A hole: its centre in the frame's `x, y` plane and its radius.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Hole {
    /// The centre.
    pub centre: [f64; 2],
    /// The radius.
    pub radius: f64,
}

/// The plate `[0, size x] x [0, size y]` of thickness `thickness` along `frame`'s z axis, a
/// round hole through it for each of `holes`. `walls[1 + k]` of the result is hole `k`'s wall
/// (one face each), `walls[0]` the four sides.
///
/// # Errors
///
/// As [`extrude`]; the region is refused when a hole leaves the rectangle or meets another.
pub fn plate(
    frame: &Frame,
    size: [f64; 2],
    thickness: Length,
    holes: &[Hole],
    doc: &Document,
) -> Result<Made<ExtrudeFaces>, MakeError> {
    let at = |x: f64, y: f64| Point2::new(x, y);
    let corners = [
        at(0.0, 0.0),
        at(size[0], 0.0),
        at(size[0], size[1]),
        at(0.0, size[1]),
    ];
    let outer = corners
        .iter()
        .zip(corners.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(a, b))
        .collect();
    let holes = holes
        .iter()
        .map(|h| {
            vec![Segment::Circle {
                centre: at(h.centre[0], h.centre[1]),
                radius: h.radius,
                sense: Sense::Reversed,
            }]
        })
        .collect();
    let region = Region::new(outer, holes, doc.resolution())?;
    extrude(
        &region,
        frame,
        Span::new(Length::from_mm(0.0), thickness),
        doc,
    )
}
