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
//! | `law_up_to` (up to a plane, a face's surface or sketch curves' sweep) | [`law_up_to`] with a [`Tool`] (whole); turning the face or the sketch curves into a tool is app level |
//! | `keeps_far_edge` (sampled points of a far edge near the cut) | [`law_up_to`]'s far-edge check by the trim's lineage: a piece of a far edge still in the cut (exact, no samples) |
//! | `law_up_to_body`, `noted`, `kept_refusal`, `reached_body` | not yet: the up-to-a-body limit |
//!
//! The pin's body size (the diagonal of its vertices' box, 1 where that is empty) is kept for
//! the far tolerance.

use core::fmt;

use std::collections::BTreeSet;

use scx_boolean::{BooleanError, Tool, trim_by};
use scx_brep::op::{Cx, Done, OwedMark, Report, settle};
use scx_brep::{Brep, EdgeId, Origin, VertexId};
use scx_make::{MakeError, Refusal};
use scx_num::cert::Owed;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;
use scx_planar::{Degenerate, PlanarError};
use scx_stitch::{NoItems, StitchError, Want, stitch};
use scx_surface::ruled_strip::{Reach, far_tolerance, ruling_angle, up_to_target};

use crate::ruled::{RuledStrip, Rulings, StripError, StripRefusal, ruled_strip_close};

/// The farthest a law extension reaches (mm; the pin's `extend_surface` distance check).
const MAX_DISTANCE: f64 = 1e6;

/// How many body sizes a strip up to a target is first built long (the pin's `REACH` in
/// `surface_extend.rs`): a target farther than that is not reached.
pub const REACH: f64 = 50.0;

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
    /// Up to a target: the target never reaches the strip, wholly or in part (the piece kept
    /// still holds part of the strip's far edge).
    Missed,
    /// Up to a target: the strip folds over itself (or its corners cut a strip away) before it
    /// reaches the target, or so near that it can't be built.
    FoldsBefore,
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
    /// The strip was not trimmed by the target, other than by missing it.
    Trim(BooleanError),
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
            Self::Missed => f.write_str(
                "the extension never reaches the target it extends up to (all along the edges)",
            ),
            Self::FoldsBefore => f.write_str(
                "the strip would fold over itself before it reaches the target: use a smaller angle",
            ),
        }
    }
}

impl fmt::Display for LawError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Refused(r) => write!(f, "law extension refused: {r}"),
            Self::Strip(e) => write!(f, "law extension's strip: {e}"),
            Self::Stitch(e) => write!(f, "law extension's sew: {e}"),
            Self::Trim(e) => write!(f, "law extension's cut at the target: {e}"),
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
    let ruled = picked(body, edges, angle)?;
    let mark = cx.scratch.owed_mark();
    let strip = strip(body, edges, ruled, distance, cx)?;
    sewn_to(body, &strip, edges.len(), mark, cx)
}

/// The ruled angle of a law extension at `angle`, once `edges` are checked as the pin's
/// `picked_edges` checks them (some edge, each on the sheet's boundary and not of a hole).
fn picked(body: &Brep, edges: &[EdgeId], angle: f64) -> Result<f64, LawError> {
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
    Ok(ruled)
}

/// The law strip alone off `edges` at the ruled angle `ruled`, `length` long (the pin's
/// `law_strip`).
fn strip(
    body: &Brep,
    edges: &[EdgeId],
    ruled: f64,
    length: f64,
    cx: &mut Cx<'_>,
) -> Result<Brep, LawError> {
    let r = RuledStrip::new(
        length,
        Rulings::Angle {
            angle: ruled,
            reference: None,
        },
    );
    let tol = far_tolerance(size_of(body), length);
    Ok(ruled_strip_close(body, edges, &r, tol, cx)?.done.body)
}

/// `strip` stitched to `body` along the `count` edges it stands on (the pin's `sewn_to`), the
/// notes owed since `mark` settled on the result.
fn sewn_to(
    body: &Brep,
    strip: &Brep,
    count: usize,
    mark: OwedMark,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, LawError> {
    let mut done = stitch(&[body, strip], Want::Sheets, cx)?.done;
    let faces = body.faces().len() + strip.faces().len();
    let joined = done.body.edges().len() + count == body.edges().len() + strip.edges().len();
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

/// Whether a strip refusal is one of a strip that folds over itself, or whose corners cut a
/// strip away (the pin's `folds` in `law_up_to`): a shorter strip may not. A planar strip
/// whose far edge has shrunk to a point (its face's profile refused with a segment too
/// short) is one built so near its fold that it can't be: the pin's length search takes any
/// strip that fails in its bisection as folded, and [`up_to_target`] asks the caller to name
/// that failure here.
const fn folds(e: &LawError) -> bool {
    matches!(
        e,
        LawError::Strip(
            StripError::Refused(StripRefusal::Folds { .. } | StripRefusal::CutAway { .. })
                | StripError::Make(MakeError::Refused(Refusal::Profile(
                    PlanarError::Degenerate {
                        why: Degenerate::Short,
                        ..
                    }
                )))
        )
    )
}

/// The sheet `body` with its boundary `edges` (one chain) extended by the law strip at `angle`
/// up to `tool`: a plane, a face's surface (over its whole domain) or a sheet such as sketch
/// curves swept along their normal (the pin's `extend_surface` in `ExtendMode::Law` up to a
/// `SplitTool`, its `law_up_to`). The strip is built [`REACH`] body sizes long, trimmed by the
/// tool keeping the piece on the edges (each edge's middle picks it), and stitched to `body`
/// as [`law_extend`] stitches it; `body` itself is never cut.
///
/// A strip the tool misses, wholly or in part (a piece of the strip's far edge is still in
/// the piece kept), is refused [`LawRefusal::Missed`]. Where the long strip folds over itself
/// (or its corners cut a strip away) a shorter one is built by the pin's length search
/// ([`up_to_target`]): only a target the strip reaches before it folds is taken, else
/// [`LawRefusal::FoldsBefore`]. That search builds strips of other lengths after a fold
/// refusal: the pin's retry, ported as written, and the result owes [`Owed::PinRetry`] when
/// it ran more than one strip (RD62).
///
/// # Errors
///
/// - [`LawRefusal`]: the angle, no edges, an edge between two faces or of a hole, a miss, a
///   fold before the target, a strip that does not join along every edge.
/// - [`LawError::Strip`] as [`ruled_strip_close`] refuses other than by folding.
/// - [`LawError::Trim`] as [`trim_by`] fails other than by a refusal (a refusal is a miss).
/// - [`LawError::Stitch`] as [`stitch`] refuses.
pub fn law_up_to(
    body: &Brep,
    edges: &[EdgeId],
    angle: f64,
    tool: Tool<'_>,
    cx: &mut Cx<'_>,
) -> Result<Done<NoItems>, LawError> {
    let ruled = picked(body, edges, angle)?;
    let mark = cx.scratch.owed_mark();
    let size = size_of(body);
    let reach = size.max(1e-6) * REACH;
    let on_edges: Vec<Point3> = edges
        .iter()
        .map(|&e| {
            scx_bodyq::edge_middle(body, e).ok_or(LawError::Refused(LawRefusal::NotBoundary(e)))
        })
        .collect::<Result<_, _>>()?;
    let ends: Vec<Point3> = edges
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(scx_brep::Edge::ends)
        .filter_map(|v| body.vertex(v).map(scx_brep::Vertex::point))
        .collect();
    let mut tries = 0_usize;
    let attempt = |length: f64| -> Result<Option<Brep>, LawError> {
        tries += 1;
        let long = strip(body, edges, ruled, length, cx)?;
        let cut = match trim_by(&long, tool, &on_edges, cx) {
            Ok(cut) => cut,
            Err(BooleanError::Refused(_)) => return Ok(None),
            Err(e) => return Err(LawError::Trim(e)),
        };
        if keeps_far_edge(&long, &cut, &ends, far_tolerance(size, length)) {
            return Ok(None);
        }
        Ok(Some(cut.body))
    };
    // The pin's own retry (RD62): strips of other lengths after a fold refusal.
    let reached = up_to_target(reach, attempt, folds)?;
    if tries > 1 {
        cx.scratch.owe(Owed::PinRetry, None);
    }
    let cut = match reached {
        Reach::Cut(cut) => cut,
        Reach::Missed => return refused(LawRefusal::Missed),
        Reach::Folded => return refused(LawRefusal::FoldsBefore),
    };
    sewn_to(body, &cut, edges.len(), mark, cx)
}

/// Whether `cut`, the strip `long` trimmed at a target, still holds a piece of the strip's far
/// edge, so the target missed the strip there (the pin's `keeps_far_edge`). A far edge is a
/// boundary edge of `long` with neither end within `tol` of the picked edges' ends `ends`
/// (the rulings' far ends and the far curves between them). The trim's changes are against
/// `long`: a far edge kept is an edge of `cut` it did not create with the far edge's id, a
/// piece of one an edge it created with the far edge among its origins. Read off the lineage,
/// with no samples (the pin samples points of each far edge near the cut).
fn keeps_far_edge(
    long: &Brep,
    cut: &Done<scx_boolean::NoItems>,
    ends: &[Point3],
    tol: f64,
) -> bool {
    let on_edge = |v: VertexId| {
        long.vertex(v)
            .map(scx_brep::Vertex::point)
            .is_some_and(|p| ends.iter().any(|q| (p - *q).length() <= tol))
    };
    let far: BTreeSet<EdgeId> = long
        .edges()
        .filter(|e| e.fins().len() == 1 && !e.ends().into_iter().any(on_edge))
        .map(scx_brep::Edge::id)
        .collect();
    cut.body
        .edges()
        .any(|e| match cut.changes.edges.origins(e.id()) {
            None => far.contains(&e.id()),
            Some(o) => o
                .iter()
                .any(|x| matches!(x, Origin::Edge(f) if far.contains(f))),
        })
}
