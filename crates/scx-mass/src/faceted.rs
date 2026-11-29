// Written for solidcorex. Apache-2.0.
//! [`faceted_volume`]: the volume of a body whose faces are all planes bounded by straight
//! edges, as the polygons' closed-form sum, with no integration (the pin's
//! `solidcore-ops` `faceted_volume`, #18458).
//!
//! By the divergence theorem the volume is a sum over the faces of `x · n dA / 3`. Over a
//! flat polygon that is exact as a fan of tetrahedra from the origin: six times the volume
//! is the sum of `det(p0, pi, pi+1)` over each loop's fan, the outer loop counter-clockwise
//! about the face's normal and the holes clockwise (scx-brep's loop order), each face
//! signed as [`volume`](crate::volume) signs it: `+1` with the solid behind its normal,
//! `-1` in front, `0` between two solids or two voids.
//!
//! The sum is formed exactly ([`scx_num::exact_sum::TripleProducts`]) from the vertices'
//! coordinates as stored, and the result is that exact volume rounded once: within one unit
//! in the last place, wherever the body lies and however its terms cancel.

use scx_brep::{Brep, EdgeShape, Face, FaceSide};
use scx_curve::Curve;
use scx_num::exact_sum::TripleProducts;
use scx_surface::Surface;

use crate::error::{MassError, MassRefusal};

/// The volume the solid regions of `body` enclose, when every face is a plane bounded by
/// straight edges: the exact polygonal sum, rounded once (see the module).
///
/// A finished body's faces bound its solid regions closed, so no closure check is made.
///
/// # Errors
///
/// [`MassRefusal::NotFaceted`] naming the first face, in id order, that is not a plane or
/// has a use whose edge is not a line (a curve, or a collapsed edge).
pub fn faceted_volume(body: &Brep) -> Result<f64, MassError> {
    for f in body.faces() {
        if !flat(f) {
            return Err(MassError::Refused(MassRefusal::NotFaceted { face: f.id() }));
        }
    }
    let mut sum = TripleProducts::new();
    for f in body.faces() {
        let sign = i8::from(solid(f, FaceSide::Back)) - i8::from(solid(f, FaceSide::Front));
        if sign == 0 {
            continue;
        }
        for lp in f.loops() {
            let mut corners = lp.uses().map(|u| u.start().point());
            let Some(p0) = corners.next() else {
                continue;
            };
            let Some(mut prev) = corners.next() else {
                continue;
            };
            for p in corners {
                if sign > 0 {
                    sum.add(p0, prev, p);
                } else {
                    sum.sub(p0, prev, p);
                }
                prev = p;
            }
        }
    }
    Ok(sum.divided_by(6.0))
}

/// Whether `f` is a plane whose every use runs along a line.
fn flat(f: Face<'_>) -> bool {
    matches!(f.surface(), Surface::Plane(_))
        && f.uses().all(|u| {
            matches!(
                u.edge().shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        })
}

/// Whether the region on `side` of `face` is solid.
fn solid(face: Face<'_>, side: FaceSide) -> bool {
    face.shell(side).region().is_solid()
}
