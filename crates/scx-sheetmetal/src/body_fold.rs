// Written for solidcorex. Apache-2.0.
//! A flat region folded into a one-face sheet on its development's surface ([`fold_region`]), and
//! several sewn into one sheet ([`fold_sew`]) (ported from the pin's ops `develop.rs`, PF1903).
//!
//! | pin (`solidcore-ops/src/develop.rs`) | here |
//! |---|---|
//! | `fold(development, region, at, tolerance) -> Body` | [`fold_region`]`(&Laid, &Region, at, tolerance, cx) -> Brep` |
//! | the plane's arm: `flat_frame`, then `sweep::planar_faces` of the region's curves | [`flat_frame`], then [`scx_make::face`] of the region on the plane of that frame (the flat's coordinates are the plane's uv) |
//! | the cylinder's arm: `fold_face`, then `sheet_record` and `canonical` (a record written by hand: vertices, edges and their uses, NURBS forms, pcurves fitted) | [`fold_face`] proves every edge a ruling or a parallel within half the tolerance and every join closed; the region's corners then go to the cylinder's uv by the chart, each ruling's ends given one `u` and each parallel's one `v` (`snapped`), and [`scx_make::face`] builds the sheet on the folded cylinder. scx-make writes the body, so no record is written here |
//! | `placeholder` (a dummy pcurve before the fit) | not needed: scx-make writes exact pcurves |
//! | `fold_sew(pieces, at, tolerance) -> Sewn` | [`fold_sew`]: the pieces folded, joined ([`compound`]) and sewn within `tolerance` ([`sew_within`], [`Want::Sheets`]) |
//! | `at_face` naming a piece | [`FoldError::Piece`] |
//!
//! The pin wrote the folded face's record with its own sides (a shell entry used against the
//! surface's normal for a mirrored development); an scx sheet's face bounds the outside on
//! both sides, so the folded face is the region's on its surface's uv, outer loop
//! counter-clockwise ([`Region::new`] orients it).

use core::fmt;

use scx_brep::op::Cx;
use scx_brep::{Brep, PartError, compound};
use scx_make::{Bound, MakeError, face};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{PlanarError, Region, Segment};
use scx_stitch::{Sewn, StitchError, Want, sew_within};
use scx_surface::{Plane, Surface};

use crate::face_chart::{ChartRefusal, FaceChart};
use crate::folded::{FoldRefusal, flat_frame, fold_face};
use crate::laid::Laid;

/// Why a flat region is not folded into a sheet, or the pieces not sewn.
#[derive(Debug)]
#[non_exhaustive]
pub enum FoldError {
    /// `at` not finite, or `tolerance` not finite and above 0.
    NotFinite,
    /// No piece to fold.
    NoPieces,
    /// The development's surface has no chart.
    Chart(ChartRefusal),
    /// The kernel's fold refuses (a segment that folds to no exact curve, a depth past the
    /// axis, a join that opens).
    Fold(FoldRefusal),
    /// The region's corners in the surface's uv are no region.
    Uv(PlanarError),
    /// scx-make refuses the face.
    Make(MakeError),
    /// Piece `piece` of [`fold_sew`] refuses.
    Piece {
        /// The piece.
        piece: usize,
        /// Why.
        why: Box<FoldError>,
    },
    /// The folded pieces are not joined into one body.
    Join(PartError),
    /// The sewing refuses.
    Sew(StitchError),
}

impl fmt::Display for FoldError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NotFinite => f.write_str("a depth or a tolerance is not finite"),
            Self::NoPieces => f.write_str("no piece to fold"),
            Self::Chart(r) => write!(f, "the surface has no chart: {r}"),
            Self::Fold(r) => write!(f, "the fold refuses: {r}"),
            Self::Uv(r) => write!(f, "the folded region's uv is no region: {r}"),
            Self::Make(r) => write!(f, "the folded face is not made: {r}"),
            Self::Piece { piece, why } => write!(f, "piece {piece}: {why}"),
            Self::Join(r) => write!(f, "the folded pieces are not joined: {r}"),
            Self::Sew(r) => write!(f, "the folded pieces are not sewn: {r}"),
        }
    }
}

impl core::error::Error for FoldError {}

/// The flat `region` (in the flat frame) folded onto `laid`'s surface `at` along its natural
/// normal, as a one-face sheet. A plane's flat lies on one frame ([`flat_frame`]); on a
/// cylinder each edge must fold to a ruling or a parallel within half of `tolerance`, and each
/// join close within half of it ([`fold_face`]); any other surface is refused
/// ([`FoldRefusal::NoExactImage`]).
///
/// # Errors
/// [`FoldError::NotFinite`]; [`FoldError::Chart`] for a surface with no chart at the
/// development's depth; [`FoldError::Fold`] for the kernel's refusal; [`FoldError::Uv`] and
/// [`FoldError::Make`] where the folded face's uv region or the sheet is refused.
pub fn fold_region(
    laid: &Laid,
    region: &Region,
    at: f64,
    tolerance: f64,
    cx: &mut Cx<'_>,
) -> Result<Brep, FoldError> {
    if !(at.is_finite() && tolerance.is_finite() && tolerance > 0.0) {
        return Err(FoldError::NotFinite);
    }
    let chart = FaceChart::of(&laid.surface, laid.depth).map_err(FoldError::Chart)?;
    let (placement, mirrored) = (&laid.placement, laid.mirrored);
    if let Surface::Plane(_) = laid.surface {
        let frame = flat_frame(&chart, placement, mirrored, at).map_err(FoldError::Fold)?;
        let plane = Surface::Plane(Plane::new(frame));
        return face(&plane, &Bound::Region(region.clone()), cx)
            .map(|m| m.body)
            .map_err(FoldError::Make);
    }
    let loops: Vec<Vec<Segment>> = core::iter::once(region.outer())
        .chain(region.holes())
        .map(|l| l.segments().to_vec())
        .collect();
    let folded =
        fold_face(&chart, placement, mirrored, &loops, at, tolerance).map_err(FoldError::Fold)?;
    // Each loop's corners in the folded cylinder's uv, each near the corner before it. The
    // folded cylinder is coaxial and its `v` the chart's; its `u` runs by arc length over
    // `[0, 2 pi r]`, so the chart's `u` is scaled by the ratio of the radii.
    let scale = match (&laid.surface, &folded.surface) {
        (Surface::Cylinder(from), Surface::Cylinder(to)) => to.radius().mm() / from.radius().mm(),
        _ => return Err(FoldError::Fold(FoldRefusal::NoExactImage)),
    };
    let mut uv_loops = Vec::with_capacity(loops.len());
    let mut near_u = 0.0;
    for l in &loops {
        let mut corners = Vec::with_capacity(l.len());
        for s in l {
            let p = placement.inverse().point(s.start());
            let q = if mirrored { Point2::new(p.x, -p.y) } else { p };
            let uv = chart.param(q, near_u).map_err(FoldError::Chart)?;
            near_u = uv.x;
            corners.push(Point2::new(uv.x * scale, uv.y));
        }
        uv_loops.push(snapped(corners));
    }
    let mut lines = uv_loops.into_iter().map(|c| {
        (0..c.len())
            .filter_map(|i| {
                Some(Segment::Line {
                    start: *c.get(i)?,
                    end: *c.get((i + 1) % c.len())?,
                })
            })
            .collect::<Vec<_>>()
    });
    let outer = lines.next().unwrap_or_default();
    let uv = Region::new(outer, lines.collect(), cx.doc.resolution()).map_err(FoldError::Uv)?;
    face(&folded.surface, &Bound::Region(uv), cx)
        .map(|m| m.body)
        .map_err(FoldError::Make)
}

/// A loop's corners in a cylinder's uv with each edge made exactly a ruling (one `u`) or a
/// parallel (one `v`), whichever its corners are nearer to ([`fold_face`] proved each within
/// half the tolerance of one): the corners an edge joins in that coordinate take the first's
/// value, through runs of edges of one kind.
fn snapped(mut c: Vec<Point2>) -> Vec<Point2> {
    let n = c.len();
    // Each corner's class in each coordinate: the corner whose value it takes.
    let mut u_of: Vec<usize> = (0..n).collect();
    let mut v_of: Vec<usize> = (0..n).collect();
    for i in 0..n {
        let j = (i + 1) % n;
        let (Some(a), Some(b)) = (c.get(i).copied(), c.get(j).copied()) else {
            continue;
        };
        let of = if (b.x - a.x).abs() <= (b.y - a.y).abs() {
            &mut u_of
        } else {
            &mut v_of
        };
        let (ri, rj) = (root(of, i), root(of, j));
        let (lo, hi) = (ri.min(rj), ri.max(rj));
        if let Some(slot) = of.get_mut(hi) {
            *slot = lo;
        }
    }
    let original = c.clone();
    for (i, p) in c.iter_mut().enumerate() {
        if let Some(q) = original.get(root(&u_of, i)) {
            p.x = q.x;
        }
        if let Some(q) = original.get(root(&v_of, i)) {
            p.y = q.y;
        }
    }
    c
}

/// The corner whose value corner `i`'s class takes.
fn root(of: &[usize], mut i: usize) -> usize {
    while let Some(&j) = of.get(i) {
        if j == i {
            break;
        }
        i = j;
    }
    i
}

/// The pieces, each folded ([`fold_region`]), joined into one body and sewn within `tolerance`:
/// ends and open edges of different pieces that close are one ([`sew_within`],
/// [`Want::Sheets`]). A piece's refusal names it.
///
/// # Errors
/// [`FoldError::NoPieces`]; [`FoldError::Piece`] with [`fold_region`]'s refusal; [`FoldError::Join`]
/// and [`FoldError::Sew`] for the join's and the sewing's.
pub fn fold_sew(
    pieces: &[(Laid, Region)],
    at: f64,
    tolerance: f64,
    cx: &mut Cx<'_>,
) -> Result<Sewn, FoldError> {
    if pieces.is_empty() {
        return Err(FoldError::NoPieces);
    }
    let mut bodies = Vec::with_capacity(pieces.len());
    for (piece, (laid, region)) in pieces.iter().enumerate() {
        bodies.push(fold_region(laid, region, at, tolerance, cx).map_err(|why| {
            FoldError::Piece {
                piece,
                why: Box::new(why),
            }
        })?);
    }
    let refs: Vec<&Brep> = bodies.iter().collect();
    let (joined, _) = compound(&refs, cx.doc).map_err(FoldError::Join)?;
    sew_within(&joined, Length::from_mm(tolerance), Want::Sheets, cx).map_err(FoldError::Sew)
}
