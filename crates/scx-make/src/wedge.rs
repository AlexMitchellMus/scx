// Written for solidcorex. Apache-2.0.
//! The wedge: a block whose face on the frame's `y = size y` is narrowed (or flared) to the
//! spans `top_x` along x and `top_z` along z (the pin's `create_wedge`, ops `make_wedge`, PR
//! #27239). It is a prismatoid of six plane faces, or five where one span collapses and the
//! top becomes an edge.
//!
//! The corners are the block's: the base on `y = 0` is `[0, size x] x [0, size z]`, and the
//! top on `y = size y` is `top_x x top_z`, each measured from the frame's origin along its
//! axes. A span past `[0, size]` flares that side outward. The faces are the block's six
//! rings with coincident corners merged, so a collapsed span drops the top face instead of
//! carrying an edge of no length; the body is then built by [`polyhedron`], which proves each
//! ring flat and the whole closed and outward.
//!
//! **Refused**: a size not finite and above the resolution ([`Refusal::Size`]); spans that
//! are not finite and ordered, both collapsed (an apex, which is a pyramid), or wider than
//! nothing but not wider than the resolution (a top edge no longer than the body's own
//! accuracy) ([`Refusal::WedgeTop`]). The pin collapses a span only when its ends are equal,
//! and builds a span narrower than its stitch tolerance with an edge that short; here such
//! a span is named instead.

use scx_brep::op::Cx;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;

use crate::Made;
use crate::error::{self, Dimension, MakeError, Refusal};
use crate::polyhedron::polyhedron;
use scx_brep::FaceId;

/// The faces of a [`wedge`] by role.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct WedgeFaces {
    /// The face on the frame's `y = 0`, normal `-y`.
    pub base: FaceId,
    /// The narrowed face on `y = size y`, normal `+y`; `None` where a span collapses and the
    /// top is an edge.
    pub top: Option<FaceId>,
    /// The sides from the base's edges on `z = 0`, `z = size z`, `x = 0` and `x = size x`, in
    /// that order (each tilted towards the top's matching edge).
    pub sides: [FaceId; 4],
}

/// The six rings by corner index, counter-clockwise seen from outside: base, top, then the
/// sides on `z = 0`, `z = size z`, `x = 0`, `x = size x` (the pin's `face_corners`, each run
/// the other way: the pin's stitch orients the faces after, [`polyhedron`] takes them
/// outward as given). Corners
/// 0..4 are the base `(0,0)`, `(dx,0)`, `(dx,dz)`, `(0,dz)` in (x, z); 4..8 the top's
/// `(x0,z0)`, `(x1,z0)`, `(x1,z1)`, `(x0,z1)`.
const RINGS: [[usize; 4]; 6] = [
    [1, 2, 3, 0],
    [7, 6, 5, 4],
    [4, 5, 1, 0],
    [6, 7, 3, 2],
    [3, 7, 4, 0],
    [5, 6, 2, 1],
];

/// The wedge at `frame`: the block `[0, size x] x [0, size y] x [0, size z]` with its face on
/// `y = size y` spanning `top_x` along x and `top_z` along z (`[low, high]`, from the frame's
/// origin), as the [module](self) says.
///
/// # Errors
///
/// [`Refusal::Size`] for a size that is not finite and above the document's resolution;
/// [`Refusal::WedgeTop`] for spans that are not finite and ordered, both collapsed, or
/// narrower than the resolution without being collapsed; [`MakeError::Defect`] if the body
/// is refused by `finish`; [`MakeError::Full`] if a table runs out of ids.
pub fn wedge(
    frame: &Frame,
    size: [Length; 3],
    top_x: [Length; 2],
    top_z: [Length; 2],
    cx: &mut Cx<'_>,
) -> Result<Made<WedgeFaces>, MakeError> {
    cx.stop.check()?;
    let zone = cx.doc.resolution().zone();
    let [dx, dy, dz] = [
        error::size(Dimension::X, size[0], zone)?,
        error::size(Dimension::Y, size[1], zone)?,
        error::size(Dimension::Z, size[2], zone)?,
    ];
    let ([x0, x1], [z0, z1]) = (top_x.map(Length::mm), top_z.map(Length::mm));
    let refuse = || {
        MakeError::Refused(Refusal::WedgeTop {
            x: [x0, x1],
            z: [z0, z1],
        })
    };
    // A span: collapsed (ends equal), or wider than the resolution; anything else refused.
    let collapsed = |lo: f64, hi: f64| -> Result<bool, MakeError> {
        if !(lo.is_finite() && hi.is_finite() && lo <= hi) {
            return Err(refuse());
        }
        if lo == hi {
            return Ok(true);
        }
        if hi - lo <= zone.mm() {
            return Err(refuse());
        }
        Ok(false)
    };
    let (cx_, cz_) = (collapsed(x0, x1)?, collapsed(z0, z1)?);
    if cx_ && cz_ {
        return Err(refuse());
    }
    // The eight corners in (x, y, z) from the origin, then each merged with an equal one
    // before it: only the top's, and only across a collapsed span.
    let local = [
        [0.0, 0.0, 0.0],
        [dx, 0.0, 0.0],
        [dx, 0.0, dz],
        [0.0, 0.0, dz],
        [x0, dy, z0],
        [x1, dy, z0],
        [x1, dy, z1],
        [x0, dy, z1],
    ];
    let mut corners: Vec<Point3> = Vec::with_capacity(8);
    let mut seen: Vec<[f64; 3]> = Vec::with_capacity(8);
    let mut index = [0usize; 8];
    for (slot, c) in index.iter_mut().zip(local) {
        *slot = if let Some(i) = seen.iter().position(|s| *s == c) {
            i
        } else {
            seen.push(c);
            corners
                .push(frame.origin() + (*frame.x() * c[0] + *frame.y() * c[1] + *frame.z() * c[2]));
            seen.len() - 1
        };
    }
    // Each ring with merged corners dropped where they repeat; a ring of fewer than three
    // (the top across a collapsed span) is no face.
    let mut rings: Vec<Vec<usize>> = Vec::with_capacity(6);
    let mut role: Vec<usize> = Vec::with_capacity(6);
    for (r, ring) in RINGS.iter().enumerate() {
        let mut out: Vec<usize> = Vec::with_capacity(4);
        for &i in ring {
            let c = index
                .get(i)
                .copied()
                .ok_or(MakeError::Defect(error::Defect::Interval))?;
            if out.last() != Some(&c) {
                out.push(c);
            }
        }
        while out.len() > 1 && out.first() == out.last() {
            out.pop();
        }
        if out.len() >= 3 {
            rings.push(out);
            role.push(r);
        }
    }
    let made = polyhedron(&corners, &rings, cx)?;
    let face = |r: usize| {
        role.iter()
            .position(|&x| x == r)
            .and_then(|i| made.faces.faces.get(i).copied())
    };
    let need = |r: usize| face(r).ok_or(MakeError::Defect(error::Defect::Interval));
    let faces = WedgeFaces {
        base: need(0)?,
        top: face(1),
        sides: [need(2)?, need(3)?, need(4)?, need(5)?],
    };
    Ok(Made {
        body: made.body,
        faces,
    })
}
