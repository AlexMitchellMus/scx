// Written for solidcorex. Apache-2.0.
//! A curve projected onto a body along a direction (row `IN4`, the pin's
//! `topology::api_projection::project_curve_onto_brep`): each face's surface takes the
//! curve's image ([`scx_surface::project_curve`], exact for the kinds it answers), and the
//! image is cut to the face.
//!
//! | pin | here |
//! |---|---|
//! | `project_curve_onto_brep(k, brep, curve, dir, out)` | [`project_curve_onto_body`]; a missing body or curve cannot be written |
//! | `NoProjectedCurves` when nothing lands | an empty answer |
//! | `brep::create_parallel_projection_curves(subset_faces)` | the face loop over all faces or `faces` |
//! | `surface.create_parallel_projection_curves` over the face's uv domain | [`scx_surface::project_curve`] onto the face's surface |
//! | `face2::create_curves_by_trimming`: `classify_curve` at 20 steps, keep `Face`/`Edge` runs, skip degenerate ones | the trim below, Sampled [`Owed::ProjectTrim`] |
//!
//! The trim reads the image at [`STEPS`] even steps of each piece, places each point against
//! the face (its foot on the surface within coincidence and inside or near its loops, as
//! [`face_uv`](crate::face_uv) reads it), bisects each change of side until the two points
//! are within coincidence, and keeps the runs whose middle is on the face. A run shorter than
//! a step that enters and leaves between two samples is not seen: that is the proof owed.

use scx_brep::{Brep, Entity, Face, FaceId, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::UnitVec3;
use scx_surface::{ProjectError, Projected, project_curve};

use crate::error::{BodyqDefect, BodyqError, BodyqRefusal, BodyqUnsupported};
use crate::geom::{coincidence, face_foot};

/// The even steps each image piece is read at before its changes of side are bisected: the
/// pin's `create_curves_by_trimming` classifies at 20.
pub const STEPS: usize = 20;

/// The bisection's last step: a change of side is placed within coincidence well before
/// this many halvings of a step.
const HALVINGS: usize = 64;

/// One run of a curve's image on one face.
#[derive(Debug, Clone, PartialEq)]
pub struct OnFace {
    /// The face the run lies on.
    pub face: FaceId,
    /// The image's curve on the face's surface.
    pub curve: Curve,
    /// The run, on [`Self::curve`]'s parameter.
    pub extent: Extent1d,
    /// The part of the source curve's extent this run is the image of; `None` where the
    /// surface keeps only the ends of the whole image (a cylinder's arc,
    /// [`Projected::kept`]).
    pub from: Option<Extent1d>,
    /// The image is exact; where the run starts and ends is Sampled.
    pub basis: Basis,
}

/// `curve` over `extent` projected along `along` onto the body's faces, or onto `faces` only,
/// and cut to each face: the runs of the image on the faces, by face and then along the
/// image. Nothing lands when the answer is empty. Faces whose surface the direction runs
/// along, whose image is a point or a segment, or whose axis the curve lies on take no image
/// and give no run ([`ProjectError::Along`], [`Flattened`](ProjectError::Flattened),
/// [`OnAxis`](ProjectError::OnAxis)). Every run is Sampled, owing [`Owed::ProjectTrim`].
///
/// Work is one unit for each point placed against a face; `stop` is checked before each
/// face and each piece.
///
/// # Errors
///
/// - Refused: a face in `faces` the body does not have.
/// - Unsupported: a face whose surface has no closed form for the curve
///   ([`BodyqUnsupported::NeedsFitter`]), or a NURBS face the inversion does not take.
/// - Defect: an image the curve kinds could not build, or a face whose loops cannot place a
///   point of it.
/// - Exhausted or Cancelled.
pub fn project_curve_onto_body(
    body: &Brep,
    faces: Option<&[FaceId]>,
    curve: &Curve,
    extent: Extent1d,
    along: UnitVec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<OnFace>, BodyqError> {
    let ids: Vec<FaceId> = match faces {
        Some(ids) => {
            let mut ids = ids.to_vec();
            ids.sort_unstable();
            ids.dedup();
            ids
        }
        None => body.faces().map(Face::id).collect(),
    };
    let mut out = Vec::new();
    for id in ids {
        stop.check()?;
        let face = body
            .face(id)
            .ok_or(BodyqError::Refused(BodyqRefusal::NoEntity {
                entity: Entity::Face(id),
            }))?;
        let pieces = match project_curve(curve, extent, face.surface(), along, body.resolution()) {
            Ok(p) => p,
            Err(ProjectError::Along | ProjectError::Flattened | ProjectError::OnAxis) => continue,
            Err(ProjectError::NeedsFitter { curve, surface }) => {
                return Err(BodyqError::Unsupported(BodyqUnsupported::NeedsFitter {
                    face: id,
                    curve,
                    surface,
                }));
            }
            Err(_) => return Err(BodyqError::Defect(BodyqDefect::Surface { face: id })),
        };
        for piece in pieces {
            stop.check()?;
            trim(body, face, &piece, budget, stop, &mut out)?;
        }
    }
    Ok(out)
}

/// The runs of `piece` on `face`, pushed to `out` in order along the image.
fn trim(
    body: &Brep,
    face: Face<'_>,
    piece: &Projected,
    budget: &mut Budget,
    stop: &Stop,
    out: &mut Vec<OnFace>,
) -> Result<(), BodyqError> {
    let near = coincidence(body, face.accuracy());
    let on = |t: f64, budget: &mut Budget| -> Result<bool, BodyqError> {
        let p = piece.curve.point(t);
        let foot = face_foot(face, p, budget, stop)?;
        if foot.distance > near {
            return Ok(false);
        }
        match foot.side {
            Some(UvSide::Inside | UvSide::Near) => Ok(true),
            Some(UvSide::Outside) => Ok(false),
            None => Err(BodyqError::Defect(BodyqDefect::NoUvSide {
                face: face.id(),
            })),
        }
    };
    let (lo, hi) = (piece.extent.min(), piece.extent.max());
    #[allow(clippy::cast_precision_loss)] // STEPS is 20.
    let at = |i: usize| -> f64 {
        if i == STEPS {
            hi
        } else {
            lo + (hi - lo) * (i as f64 / STEPS as f64)
        }
    };
    // The cuts: the ends and each change of side, bisected to coincidence.
    let mut cuts = vec![lo];
    let mut was = on(lo, budget)?;
    for i in 1..=STEPS {
        let t = at(i);
        let now = on(t, budget)?;
        if now != was {
            let (mut a, mut b) = (at(i - 1), t);
            for _ in 0..HALVINGS {
                if piece.curve.point(a).distance(piece.curve.point(b)) <= near {
                    break;
                }
                let m = 0.5 * (a + b);
                if on(m, budget)? == was {
                    a = m;
                } else {
                    b = m;
                }
            }
            cuts.push(0.5 * (a + b));
        }
        was = now;
    }
    cuts.push(hi);
    let mut runs: Vec<(f64, f64)> = Vec::new();
    for w in cuts.windows(2) {
        let &[a, b] = w else { continue };
        // Degenerate: the run's ends and middle within coincidence (a closed image's ends
        // meet, so its middle is read too).
        let (pa, pm, pb) = (
            piece.curve.point(a),
            piece.curve.point(0.5 * (a + b)),
            piece.curve.point(b),
        );
        if b <= a || (pa.distance(pb) <= near && pa.distance(pm) <= near) {
            continue;
        }
        if !on(0.5 * (a + b), budget)? {
            continue;
        }
        match runs.last_mut() {
            Some(last) if last.1 == a => last.1 = b,
            _ => runs.push((a, b)),
        }
    }
    for (a, b) in runs {
        let Some(extent) = Extent1d::new(a, b) else {
            continue;
        };
        let from = piece.kept.and_then(|k| {
            let back = |t: f64| t * k.stretch() - k.by();
            Extent1d::new(back(a), back(b))
        });
        out.push(OnFace {
            face: face.id(),
            curve: piece.curve.clone(),
            extent,
            from,
            basis: Basis::Sampled {
                owed: Owed::ProjectTrim,
            },
        });
    }
    Ok(())
}
