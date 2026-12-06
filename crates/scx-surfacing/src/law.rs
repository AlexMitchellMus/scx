// Written for solidcorex. Apache-2.0.
//! The law extension of a sheet's boundary edges (row `KC-23`; SolidCraft's kernel
//! `surface_extend`, its `ExtendMode::Law` by a distance, the logic Surface > Extend ran on the
//! pin): a strip built from the picked edges' own curves, never from the source surface's
//! parameter box, so a trimmed edge extends too. Each ruling leaves its edge square to it at
//! `angle` to the surface (0: tangent to it; positive turns toward the side the face's normal
//! points to), `distance` long: the ruled strip of [`ruled_strip_close`] on the chain of the
//! picked edges, at the ruled angle `pi/2 - angle` from the face's normal
//! ([`scx_surface::ruled_strip::ruling_angle`]), its free far curves following the rulings'
//! ends within [`scx_surface::ruled_strip::far_tolerance`] of the body's size and the length.
//! On a straight edge of a plane the strip is a plane; on an arc whose rulings keep their angle
//! to its axis a plane ring, a cylinder or a cone; elsewhere the ruled surface to a fitted far
//! curve (Sampled, [`scx_num::cert::Owed::RuledFarCurve`]). The strip is then stitched to the
//! sheet along the picked edges ([`scx_stitch::stitch`]): the sheet's faces are kept as they
//! are, and a strip that does not join along every picked edge is refused.
//!
//! | SolidCraft kernel at the pin (`surface_extend.rs`) | here |
//! |---|---|
//! | `extend_surface`'s law arm by a distance, `law` | [`law_extend`] (whole) |
//! | `picked_edges`' refusals (an edge between two faces, an edge of a hole) | [`law_extend`] by edge ids (the pick by points is app level) |
//! | `law_rulings` | [`Rulings::Angle`] with the ruled angle, mitred (whole) |
//! | `law_strip` | [`ruled_strip_close`] with `far_tolerance` (whole); the pin's message rewording of a chain refusal is app level |
//! | `sewn_to` (SMLib `sheet_of`, the face and edge counts) | [`scx_stitch::stitch`] with [`Want::Sheets`] and the same counts (whole) |
//! | `law_up_to`, `law_up_to_body`, `keeps_far_edge`, `noted`, `kept_refusal`, `reached_body` | not yet: the up-to limits |
//!
//! The pin's body size (the diagonal of its vertices' box, 1 where that is empty) is kept for
//! the far tolerance.

use core::fmt;

use scx_brep::op::{Cx, Done, Report, settle};
use scx_brep::{Brep, EdgeId};
use scx_num::extent3d::Extent3d;
use scx_stitch::{NoItems, StitchError, Want, stitch};
use scx_surface::ruled_strip::{far_tolerance, ruling_angle};

use crate::ruled::{RuledStrip, Rulings, StripError, ruled_strip_close};

/// The farthest a law extension reaches (mm; the pin's `extend_surface` distance check).
const MAX_DISTANCE: f64 = 1e6;

/// What a law extension refuses, as data.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum LawRefusal {
    /// The distance is not finite, positive and at most [`MAX_DISTANCE`].
    Distance(f64),
    /// The angle is not finite or lies past
    /// [`ANGLE_LIMIT`](scx_surface::ruled_strip::ANGLE_LIMIT) either way: at a right angle the
    /// strip would stand along the surface's normal, no extension of it.
    Angle(f64),
    /// No edge is picked.
    NoEdges,
    /// The edge does not lie on the sheet's boundary: it lies between two faces (or none).
    NotBoundary(EdgeId),
    /// The edge bounds a hole: the pin does not extend those (untrim takes holes away).
    HoleEdge(EdgeId),
    /// The strip did not join the sheet along every picked edge.
    NotSewn,
}

/// Why a law extension was not made.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum LawError {
    /// The input is wrong.
    Refused(LawRefusal),
    /// The strip was not made.
    Strip(StripError),
    /// The strip did not stitch to the sheet.
    Stitch(StitchError),
}

impl fmt::Display for LawRefusal {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Distance(d) => write!(
                f,
                "the law extension's distance {d} is not finite, positive and at most {MAX_DISTANCE}"
            ),
            Self::Angle(a) => write!(
                f,
                "the law extension's angle {a} does not lie strictly between -90 and 90 degrees"
            ),
            Self::NoEdges => f.write_str("pick the edges to extend"),
            Self::NotBoundary(_) => f.write_str(
                "an edge between two faces can't be extended: pick edges on the surface's boundary",
            ),
            Self::HoleEdge(_) => f.write_str(
                "not supported yet: extending an edge of a hole (untrim takes holes away)",
            ),
            Self::NotSewn => {
                f.write_str("the extension can't be sewn to the surface along the picked edges")
            }
        }
    }
}

impl fmt::Display for LawError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(r) => write!(f, "law extension refused: {r}"),
            Self::Strip(e) => write!(f, "law extension's strip: {e}"),
            Self::Stitch(e) => write!(f, "law extension's sew: {e}"),
        }
    }
}

impl core::error::Error for LawError {}

impl From<StripError> for LawError {
    fn from(e: StripError) -> Self {
        Self::Strip(e)
    }
}

impl From<StitchError> for LawError {
    fn from(e: StitchError) -> Self {
        Self::Stitch(e)
    }
}

const fn refused<T>(r: LawRefusal) -> Result<T, LawError> {
    Err(LawError::Refused(r))
}

/// The pin's body size: the diagonal of the box of its vertices, 1 where that is empty or not
/// finite.
fn size_of(body: &Brep) -> f64 {
    let d = Extent3d::hull(body.vertices().map(scx_brep::Vertex::point))
        .map_or(0.0, |b| (b.max() - b.min()).length());
    if d.is_finite() && d > 0.0 { d } else { 1.0 }
}

/// The sheet `body` with its boundary `edges` (one chain) extended by the law strip at `angle`
/// (radians, strictly within a right angle either way; 0 tangent to the surface) reaching
/// `distance` (the pin's `extend_surface` in `ExtendMode::Law` by a distance; the
/// [module](self) says how). The result is one sheet: `body`'s faces kept (operand 0 of the
/// changes), the strip's faces made from the edges they stand on (operand 1).
///
/// # Errors
///
/// - [`LawRefusal`] for a distance or angle out of range, no edges, an edge between two faces
///   or of a hole, and a strip that does not join along every edge.
/// - [`LawError::Strip`] as [`ruled_strip_close`] refuses (a fold, far curves straying, the
///   chain).
/// - [`LawError::Stitch`] as [`stitch`] refuses.
pub fn law_extend(
    body: &Brep,
    edges: &[EdgeId],
    angle: f64,
    distance: f64,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, LawError> {
    if !(distance.is_finite() && distance > 0.0 && distance <= MAX_DISTANCE) {
        return refused(LawRefusal::Distance(distance));
    }
    let Ok(ruled) = ruling_angle(angle) else {
        return refused(LawRefusal::Angle(angle));
    };
    if edges.is_empty() {
        return refused(LawRefusal::NoEdges);
    }
    for &e in edges {
        let edge = body
            .edge(e)
            .ok_or(LawError::Refused(LawRefusal::NotBoundary(e)))?;
        let [fin] = edge.fins().collect::<Vec<_>>()[..] else {
            return refused(LawRefusal::NotBoundary(e));
        };
        // A face's outer loop is its first.
        let outer = body.face(fin.face).and_then(|f| {
            f.record()
                .loops
                .first()
                .map(|l| l.uses.iter().any(|u| u.edge == e))
        });
        if outer != Some(true) {
            return refused(LawRefusal::HoleEdge(e));
        }
    }
    let mark = cx.scratch.owed_mark();
    let r = RuledStrip::new(
        distance,
        Rulings::Angle {
            angle: ruled,
            reference: None,
        },
    );
    let strip = ruled_strip_close(body, edges, &r, far_tolerance(size_of(body), distance), cx)?;
    let strip = strip.done.body;
    let mut done = stitch(&[body, &strip], Want::Sheets, cx)?.done;
    let faces = body.faces().len() + strip.faces().len();
    let joined = done.body.edges().len() + edges.len() == body.edges().len() + strip.edges().len();
    if done.body.faces().len() != faces || !joined {
        return refused(LawRefusal::NotSewn);
    }
    let mut warnings = settle(&mut done.body, cx.scratch, mark);
    if !warnings.is_empty() {
        warnings.extend(core::mem::take(&mut done.report.warnings));
        warnings.sort();
        warnings.dedup();
        let rep = core::mem::replace(&mut done.report, Report::empty(0));
        done.report = Report::new(warnings, rep.skipped, rep.raised, rep.work);
    }
    Ok(done)
}
