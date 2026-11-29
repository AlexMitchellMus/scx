// Written for solidcorex. Apache-2.0.
//! The recipes' parts as bodies, and frames for many placed ones.

use scx_brep::{Brep, Document};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

use super::error::{Defect, MakeError};
use super::{Span, block, cone, cylinder, extrude, sphere, torus};
use crate::profile::Seg;
use crate::recipe::{Part, Shape};

/// A recipe's frame as the library's.
///
/// # Errors
///
/// [`Defect::PlaneFrame`] when the testkit's frame has no right-handed library frame.
pub fn frame_of(f: &crate::analytic::Frame) -> Result<Frame, MakeError> {
    Frame::new(
        Point3::new(f.origin[0], f.origin[1], f.origin[2]),
        Vec3::new(f.z[0], f.z[1], f.z[2]),
        Vec3::new(f.x[0], f.x[1], f.x[2]),
    )
    .ok_or(MakeError::Defect(Defect::PlaneFrame))
}

fn segment(s: &Seg) -> Segment {
    let at = |p: [f64; 2]| Point2::new(p[0], p[1]);
    match *s {
        Seg::Line { start, end } => Segment::line(at(start), at(end)),
        Seg::Arc {
            centre,
            start,
            end,
            ccw,
        } => {
            let sense = if ccw { Sense::Forward } else { Sense::Reversed };
            if start == end {
                let radius = fmath::hypot(start[0] - centre[0], start[1] - centre[1]);
                Segment::Circle {
                    centre: at(centre),
                    radius,
                    sense,
                }
            } else {
                Segment::arc(at(centre), at(start), at(end), sense)
            }
        }
    }
}

/// The body of a recipe's `part`, through the constructors, in `doc`.
///
/// # Errors
///
/// The constructor's.
pub fn part(part: &Part, doc: &Document) -> Result<Brep, MakeError> {
    let f = frame_of(&part.frame)?;
    let mm = Length::from_mm;
    Ok(match &part.shape {
        Shape::Block { size } => block(&f, size.map(mm), doc)?.body,
        Shape::Cylinder { radius, height } => cylinder(&f, mm(*radius), mm(*height), doc)?.body,
        Shape::Cone { radii, height } => cone(&f, radii.map(mm), mm(*height), doc)?.body,
        Shape::Sphere { radius } => sphere(&f, mm(*radius), doc)?.body,
        Shape::Torus { major, minor } => torus(&f, mm(*major), mm(*minor), doc)?.body,
        Shape::Extrusion {
            outer,
            holes,
            height,
        } => {
            let region = Region::new(
                outer.iter().map(segment).collect(),
                holes
                    .iter()
                    .map(|h| h.iter().map(segment).collect())
                    .collect(),
                doc.resolution(),
            )?;
            extrude(&region, &f, Span::new(mm(0.0), mm(*height)), doc)?.body
        }
    })
}

/// `nx * ny` frames in a grid `pitch` apart on the world's `z = 0`, the first at the origin,
/// along `x` fastest, each turned about `z` by a quarter turn for each step of its index (so
/// no two neighbours share a placement's rotation).
///
/// # Errors
///
/// [`Defect::PlaneFrame`] when the pitch is not finite.
pub fn grid(nx: usize, ny: usize, pitch: f64) -> Result<Vec<Frame>, MakeError> {
    (0..nx * ny)
        .map(|k| {
            let (i, j) = (k % nx, k / nx);
            let x = if k % 4 < 2 {
                Vec3::new(1.0, 0.0, 0.0)
            } else {
                Vec3::new(0.0, 1.0, 0.0)
            };
            let origin = Point3::new(i as f64 * pitch, j as f64 * pitch, 0.0);
            Frame::new(origin, Vec3::new(0.0, 0.0, 1.0), x)
                .ok_or(MakeError::Defect(Defect::PlaneFrame))
        })
        .collect()
}
