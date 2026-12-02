// Written for solidcorex. Apache-2.0.
//! [`project_onto_face`]: sketch curves projected along a direction onto the face of a body,
//! each image cut to the face (research 88 PT41; the pin's `app/point_path.rs::project_onto_face`,
//! SMLib's parallel projection `CreateParallelProjectionCurves` on one record face).
//!
//! The pin hands each curve to SMLib, which projects it within `1e-6` of the body's size and
//! gives the pieces that stay on the face, each a B-spline on its interval. Here the image is
//! the closed form `scx_surface::project_curve` gives (a plane's affine image; a line's rulings
//! on a cylinder or cone), as the curve itself with the part of it on the face as an interval:
//!
//! - **The face** is the one holding `face_at` (the foot of the point on its surface inside its
//!   loops), as in the pin.
//! - **The image** is cut to the face by sampling its inside test ([`SAMPLES`] a piece) and
//!   bisecting each change to `1e-12` of the piece's extent. That is Sampled, owing
//!   [`Owed::ProjectionTrim`]: a stretch of the image shorter than a sample step that leaves and
//!   re-enters the face is not seen.
//! - **No fitter.** A pair with no closed form (a circle on a cylinder, any curve on a sphere or a
//!   NURBS face) is `scx_surface::ProjectError::NeedsFitter`, named: the pin's answer is a
//!   fitted B-spline and scx's fitter is a later step.
//!
//! | pin | here |
//! |---|---|
//! | `point_path::project_onto_face` | [`project_onto_face`] |
//! | `smlib_sweeps::project_onto_face`, `project_curves`, `directed::project_along` | `scx_surface::project_curve` and the face cut above |
//! | `Error::Argument` for a direction of no length, > 4096 curves, none | [`ProjectCause::Input`] |
//! | `Error::Empty` when nothing lands | [`ProjectCause::Empty`] |

use std::sync::Arc;

use scx_brep::{Brep, FaceId, UvSide};
use scx_curve::{Circle, Curve, Line};
use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;
use scx_surface::{Inversion, ProjectError};

use crate::error::Caused;

/// Samples of an image's inside test per piece.
pub const SAMPLES: usize = 256;
/// Most curves one projection takes (the pin's).
pub const MAX_CURVES: usize = 4096;

/// One piece of an image on the face: the curve and the interval of it on the face.
#[derive(Debug, Clone, PartialEq)]
pub struct OnFace {
    /// The curve.
    pub curve: Curve,
    /// The interval of it that lies on the face.
    pub interval: Extent1d,
}

/// The pieces of the projection that lie on the face.
#[derive(Debug, Clone, PartialEq)]
pub struct Projection {
    /// The face the point picked.
    pub face: FaceId,
    /// The pieces, in the order of the curves and along each.
    pub pieces: Vec<OnFace>,
    /// `Some(Sampled ProjectionTrim)`: where the image meets the face's boundary was found by
    /// sampling.
    pub basis: Option<Basis>,
}

/// Why a projection was refused.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum ProjectCause {
    /// A point or direction not finite, a direction of no length, no curve or over 4096.
    Input,
    /// No face of the body holds the point.
    NoFace,
    /// A sketch segment that is no line, arc, circle or cubic (an ellipse).
    Segment,
    /// The curve of a segment could not be made.
    Curve,
    /// The closed-form projection refused (including the named missing fitter).
    Project(ProjectError),
    /// Nothing of the image lands on the face.
    Empty,
}

impl Caused for ProjectCause {
    fn kind(&self) -> ErrorKind {
        match self {
            Self::Input | Self::NoFace | Self::Empty | Self::Curve => ErrorKind::Refused,
            Self::Segment => ErrorKind::Unsupported,
            Self::Project(e) => e.kind(),
        }
    }

    fn name(&self) -> &'static str {
        match self {
            Self::Input => "input",
            Self::NoFace => "no_face",
            Self::Segment => "segment",
            Self::Curve => "curve",
            Self::Project(e) => e.name(),
            Self::Empty => "empty",
        }
    }
}

/// A sketch segment of `frame`'s plane as its curve and the extent to project: a line over
/// `[0, 1]`, an arc as its circle from the counter-clockwise end over its sweep, a circle over
/// `[0, 2 pi]`, a cubic as its Bezier NURBS over `[0, 1]`.
fn curve_of(frame: &Frame, s: &Segment) -> Result<(Curve, Extent1d), ProjectCause> {
    let w = |p: scx_num::vector2d::Point2| {
        frame.origin() + frame.x().as_vec() * p.x + frame.y().as_vec() * p.y
    };
    let n = frame.z().as_vec();
    let unit = Extent1d::new(0.0, 1.0).ok_or(ProjectCause::Curve)?;
    let circle = |centre: Point3,
                  from: Vec3,
                  r: f64,
                  sweep: f64|
     -> Result<(Curve, Extent1d), ProjectCause> {
        let f = Frame::new(centre, n, from).ok_or(ProjectCause::Curve)?;
        let c =
            Circle::new(f, Length::from_mm(r), Sense::Forward).map_err(|_| ProjectCause::Curve)?;
        Ok((
            Curve::Circle(c),
            Extent1d::new(0.0, sweep).ok_or(ProjectCause::Curve)?,
        ))
    };
    match *s {
        Segment::Line { start, end } => Ok((
            Curve::Line(Line::through(w(start), w(end)).map_err(|_| ProjectCause::Curve)?),
            unit,
        )),
        Segment::Circle { centre, radius, .. } => circle(
            w(centre),
            frame.x().as_vec(),
            radius,
            core::f64::consts::TAU,
        ),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            // Counter-clockwise from its first end: the start for a forward arc, the end for a
            // reversed one (the image runs the other way, as the extrude's rims do).
            let (first, last) = if sense == Sense::Forward {
                (start, end)
            } else {
                (end, start)
            };
            let (u, v) = (first - centre, last - centre);
            let mut sweep = fmath::atan2(u.x * v.y - u.y * v.x, u.x * v.x + u.y * v.y);
            if sweep <= 0.0 {
                sweep += core::f64::consts::TAU;
            }
            let from = frame.x().as_vec() * u.x + frame.y().as_vec() * u.y;
            circle(w(centre), from, 0.5 * (u.length() + v.length()), sweep)
        }
        Segment::Cubic { start, c1, c2, end } => {
            let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0])
                .map_err(|_| ProjectCause::Curve)?;
            let pts = [start, c1, c2, end].map(|p| {
                let q = w(p);
                [q.x, q.y, q.z]
            });
            let c =
                NurbsCurve::<3>::new(knots, pts.to_vec(), None).map_err(|_| ProjectCause::Curve)?;
            Ok((Curve::Nurbs(Arc::new(c)), unit))
        }
        _ => Err(ProjectCause::Segment),
    }
}

/// The curves `segs` of `frame`'s plane projected along `direction` (from them toward the face)
/// onto the face of `body` holding `face_at`, each image cut to the face (see the
/// [module](self)).
///
/// # Errors
///
/// [`ProjectCause`]: input out of range, no face at the point, a segment kind that is not
/// taken, the projection's refusals (a pair with no closed form among them) and
/// [`Empty`](ProjectCause::Empty) when nothing lands on the face.
pub fn project_onto_face(
    body: &Brep,
    face_at: Point3,
    frame: &Frame,
    segs: &[Segment],
    direction: Vec3,
    res: Resolution,
) -> Result<Projection, ProjectCause> {
    let along = direction
        .normalized()
        .filter(|_| direction.length() > 1e-12)
        .ok_or(ProjectCause::Input)?;
    if !(face_at.is_finite() && direction.is_finite()) || segs.is_empty() || segs.len() > MAX_CURVES
    {
        return Err(ProjectCause::Input);
    }
    let size = body
        .bounding_box()
        .map_or(0.0, |b| (b.max() - b.min()).length())
        .max(1e-9);
    let mut budget = scx_num::budget::Budget::unlimited();
    let stop = scx_num::budget::Stop::new();
    let uv_of = |f: &scx_brep::Face<'_>, p: Point3, budget: &mut scx_num::budget::Budget| {
        let domain = f.uv_box();
        match f.surface().invert(p, None, domain.as_ref(), budget, &stop) {
            Ok(Inversion::Inside(foot) | Inversion::Outside(foot)) => Some(foot),
            Err(_) => None,
        }
    };
    // The face the point is on: the nearest whose region holds the foot.
    let mut best: Option<(f64, FaceId)> = None;
    for f in body.faces() {
        let Some(foot) = uv_of(&f, face_at, &mut budget) else {
            continue;
        };
        let d = foot.point.distance(face_at);
        if d <= size * 1e-3 + 1e-6
            && f.contains_uv(foot.at) == Some(UvSide::Inside)
            && best.is_none_or(|(bd, _)| d < bd)
        {
            best = Some((d, f.id()));
        }
    }
    let (_, face_id) = best.ok_or(ProjectCause::NoFace)?;
    let face = body.face(face_id).ok_or(ProjectCause::NoFace)?;
    let surface = face.surface().clone();
    let mut pieces = Vec::new();
    for s in segs {
        let (curve, extent) = curve_of(frame, s)?;
        for img in scx_surface::project_curve(&curve, extent, &surface, along, res)
            .map_err(ProjectCause::Project)?
        {
            let on_face = |t: f64, budget: &mut scx_num::budget::Budget| {
                let p = img.curve.point(t);
                uv_of(&face, p, budget)
                    .is_some_and(|foot| face.contains_uv(foot.at) != Some(UvSide::Outside))
            };
            let (a, b) = (img.extent.min(), img.extent.max());
            let at = |i: usize| a + (b - a) * (i as f64 / SAMPLES as f64);
            let flags: Vec<bool> = (0..=SAMPLES).map(|i| on_face(at(i), &mut budget)).collect();
            // The runs of inside samples, each end moved to the change between its sample and the
            // outside one beside it.
            let mut i = 0;
            while i <= SAMPLES {
                if !flags[i] {
                    i += 1;
                    continue;
                }
                let mut j = i;
                while j < SAMPLES && flags[j + 1] {
                    j += 1;
                }
                let bisect = |mut yes: f64, mut no: f64, budget: &mut scx_num::budget::Budget| {
                    for _ in 0..60 {
                        let m = 0.5 * (yes + no);
                        if on_face(m, budget) {
                            yes = m;
                        } else {
                            no = m;
                        }
                    }
                    yes
                };
                let lo = if i == 0 {
                    a
                } else {
                    bisect(at(i), at(i - 1), &mut budget)
                };
                let hi = if j == SAMPLES {
                    b
                } else {
                    bisect(at(j), at(j + 1), &mut budget)
                };
                if let Some(interval) = Extent1d::new(lo, hi).filter(|e| e.max() - e.min() > 0.0) {
                    pieces.push(OnFace {
                        curve: img.curve.clone(),
                        interval,
                    });
                }
                i = j + 1;
            }
        }
    }
    if pieces.is_empty() {
        return Err(ProjectCause::Empty);
    }
    Ok(Projection {
        face: face_id,
        pieces,
        basis: Some(Basis::Sampled {
            owed: Owed::ProjectionTrim,
        }),
    })
}
