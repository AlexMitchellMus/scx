// Written for solidcorex. Apache-2.0.
//! How a member's cut end is made (research 86 §4, task FR2): the reach of the end's plane
//! from the section's corners, and from it what the end needs.
//!
//! The section's cap at the path's end is square to the path. A plane through a corner of
//! the cap lies `rho` beyond it along the tangent (`rho` negative: behind it, inside the
//! member). The four corners of the section's box give `rho` at each; the section's own
//! outline lies inside the box, so the box bounds the reach. Three cases follow:
//!
//! - every `rho` the same (the plane is square to the path, within the resolution): the cap
//!   is moved to the plane and lands in it exactly (no Boolean). A straight member's line
//!   is moved either way; a bent member's path is run on for a plane beyond the cap, and a
//!   plane behind it is a cut. A plane at the cap changes nothing.
//! - the `rho` differ (a slanted plane, every mitre): the path is run on past the farthest
//!   corner and the body is cut in the plane.
//! - a plane behind every corner: a cut, nothing to run on.
//!
//! All the cuts of a member are one Boolean: one subtraction of one half-space tool per cut
//! end, the tools unioned first by [`boolean_all`](scx_boolean::boolean_all).

use scx_brep::Brep;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

use crate::cope::Fit;
use crate::error::{FramesError, Which};
use crate::member::Cut;

/// A plane meets a member when its normal leans at least this far (the cosine) from square to
/// the member's path: a plane closer to running along the member does not cut it.
pub const MIN_CROSSING: f64 = 1e-6;

/// Farthest (mm) an end's plane may be from the section it cuts.
pub const MAX_REACH: f64 = 1e6;

/// Shortest (mm) a straight member may be along any line through its section.
pub const MIN_LENGTH: f64 = 1e-6;

/// The section's box in its own coordinates: low and high corner. Arcs and circles count as
/// their circles' boxes, which bound them, so the box may be larger than the outline but
/// never smaller.
pub(crate) fn section_box(region: &Region) -> (Point2, Point2) {
    let mut lo = Point2::new(f64::INFINITY, f64::INFINITY);
    let mut hi = Point2::new(f64::NEG_INFINITY, f64::NEG_INFINITY);
    let mut add = |p: Point2, pad: f64| {
        lo = Point2::new(lo.x.min(p.x - pad), lo.y.min(p.y - pad));
        hi = Point2::new(hi.x.max(p.x + pad), hi.y.max(p.y + pad));
    };
    for seg in region.outer().segments() {
        match *seg {
            Segment::Arc { centre, start, .. } => add(centre, centre.distance(start)),
            Segment::Circle { centre, radius, .. } => add(centre, radius),
            _ => {
                add(seg.start(), 0.0);
                add(seg.end(), 0.0);
            }
        }
    }
    (lo, hi)
}

/// The box's corners in one order, in the section's coordinates.
pub(crate) fn corners(lo: Point2, hi: Point2) -> [Point2; 4] {
    [lo, Point2::new(hi.x, lo.y), hi, Point2::new(lo.x, hi.y)]
}

/// How far beyond the cap at an end (outward: along travel at the path's end, against it at
/// the start) `cut`'s plane is at each corner of the section's box, `frame` being the
/// section's frame there with `z` along travel.
///
/// # Errors
///
/// [`FramesError::CutAlong`] for a plane that leans less than [`MIN_CROSSING`] from the
/// tangent; [`FramesError::TooFar`] for a reach that is not finite or above [`MAX_REACH`].
pub(crate) fn reach(
    frame: &Frame,
    (lo, hi): (Point2, Point2),
    cut: &Cut,
    which: Which,
) -> Result<[f64; 4], FramesError> {
    let (n, z) = (cut.normal.as_vec(), frame.z().as_vec());
    let cos = n.dot(z);
    if !(cos.abs() >= MIN_CROSSING) {
        return Err(FramesError::CutAlong { end: which });
    }
    let sign = match which {
        Which::Start => -1.0,
        Which::End => 1.0,
    };
    let mut out = [0.0; 4];
    for (r, c) in out.iter_mut().zip(corners(lo, hi)) {
        let at = frame.origin() + frame.x().as_vec() * c.x + frame.y().as_vec() * c.y;
        let ahead = n.dot(cut.at - at) / cos;
        *r = sign * ahead;
        if !(r.is_finite() && r.abs() <= MAX_REACH) {
            return Err(FramesError::TooFar { end: which });
        }
    }
    Ok(out)
}

/// What an end needs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Plan {
    /// Nothing: the cap is in the plane, or the end is square.
    Keep,
    /// Move the cap to the plane: outward by this much (mm), or inward when it is negative. A
    /// straight member's line is moved; a bent member's path is run on (inward moves are cuts).
    Move(f64),
    /// Run the path on by `ext` (zero for none) and cut in the plane.
    Cut { ext: f64 },
}

impl Plan {
    /// How far the path is run on past its end.
    pub(crate) const fn ext(self) -> f64 {
        match self {
            Self::Keep => 0.0,
            Self::Move(e) | Self::Cut { ext: e } => e,
        }
    }
}

/// What an end with these reaches needs. `zone` is the resolution (mm) and `diag` the box's
/// diagonal (mm), which sets how far past the farthest corner a slanted end is run on, so the
/// plane never meets a vertex of the extended cap.
pub(crate) fn plan(rho: &[f64; 4], zone: f64, diag: f64) -> Plan {
    let (lo, hi) = rho
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &r| {
            (l.min(r), h.max(r))
        });
    if hi - lo > zone {
        Plan::Cut {
            ext: if hi > 0.0 {
                hi + 0.5 * diag + zone
            } else {
                0.0
            },
        }
    } else if lo.abs() <= zone {
        Plan::Keep
    } else {
        Plan::Move(lo)
    }
}

/// The faces of `body` lying in `cut`'s plane (within `zone`, and square to it): an end's cap
/// or its cut face.
pub(crate) fn faces_in(body: &Brep, cut: &Cut, zone: f64) -> Vec<scx_brep::FaceId> {
    use scx_surface::Surface;
    body.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let (o, z) = (p.frame().origin(), p.frame().z().as_vec());
                let n = cut.normal.as_vec();
                n.cross(z).length() <= 1e-9 && n.dot(o - cut.at).abs() <= zone
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// The faces of `body` on the outside cylinders of a cope's mates (axis through the fit's
/// start and along its axis, radius equal, within `zone`): a coped end's cut faces.
pub(crate) fn faces_on(body: &Brep, fits: &[Fit], zone: f64) -> Vec<scx_brep::FaceId> {
    use scx_surface::Surface;
    body.faces()
        .filter(|f| match f.surface() {
            Surface::Cylinder(c) => fits.iter().any(|fit| {
                let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
                let m = fit.axis.as_vec();
                let off = o - fit.origin;
                m.cross(z).length() <= 1e-9
                    && (off - m * off.dot(m)).length() <= zone
                    && (c.radius().mm() - fit.radius).abs() <= zone
            }),
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect()
}
