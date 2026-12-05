// Written for solidcorex. Apache-2.0.
//! A body's edges projected onto a sketch plane without changing the body (the pin's ops
//! `spline_projection` edge readers). Each reads the edge's curve over its interval and
//! hands it to [`scx_planar`]'s exact projections; the tolerance is the body's zone.
//!
//! | pin (ops `spline_projection`) | here |
//! |---|---|
//! | `project_edges(body, plane, edges, tol)` | [`project_edges`] ([`scx_planar::read_in_plane`]) |
//! | `projected_edge(body, plane, index, tol, limit, max_coord)` | [`projected_edge`] ([`scx_planar::project_edge_curve`]) |
//! | `has_parallel_projection(body, plane, index, tol)` | [`edge_has_parallel_projection`] |
//! | `cylinder_edge_projection(body, plane, index, tol)` | [`cylinder_edge_projection`] |
//! | `circle_edge(body, plane, index, tol, max_coord)` | [`circle_edge_projection`] |
//! | `kernel_spline`, `record_spline`, `record_pieces` | not needed: no record conversion |
//!
//! An edge id the body does not have, or a collapsed edge, has no projection (`None`,
//! `false`), as the pin's out-of-range index.

use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_planar::{Seg2, SketchImage, SketchPiece, SketchProjectionError};
use scx_surface::Surface;

fn edge_curve(body: &Brep, edge: EdgeId) -> Option<(&Curve, Extent1d)> {
    match body.edge(edge)?.shape() {
        EdgeShape::Curve { curve, interval } => Some((curve, *interval)),
        EdgeShape::Collapsed => None,
    }
}

fn tol(body: &Brep) -> f64 {
    body.resolution().zone().mm()
}

/// Each of `edges` read exactly in the `target` plane ([`scx_planar::read_in_plane`]),
/// `None` where it is not read.
#[must_use]
pub fn project_edges(
    body: &Brep,
    target: &Frame,
    edges: &[EdgeId],
) -> Vec<Option<Vec<SketchPiece>>> {
    edges
        .iter()
        .map(|&e| {
            let (curve, extent) = edge_curve(body, e)?;
            scx_planar::read_in_plane(curve, extent, target, tol(body))
        })
        .collect()
}

/// Edge `edge` projected onto `target` as sketch geometry
/// ([`scx_planar::project_edge_curve`] within `limit` controls and `max_coord`); `Ok(None)`
/// when it is not read.
///
/// # Errors
///
/// As [`scx_planar::project_edge_curve`].
pub fn projected_edge(
    body: &Brep,
    edge: EdgeId,
    target: &Frame,
    limit: usize,
    max_coord: f64,
) -> Result<Option<Vec<SketchImage>>, SketchProjectionError> {
    let Some((curve, extent)) = edge_curve(body, edge) else {
        return Ok(None);
    };
    scx_planar::project_edge_curve(curve, extent, target, tol(body), limit, max_coord)
}

/// Whether edge `edge` lies in a plane parallel to `target` within the body's zone
/// ([`scx_planar::has_parallel_projection`]).
#[must_use]
pub fn edge_has_parallel_projection(body: &Brep, edge: EdgeId, target: &Frame) -> bool {
    edge_curve(body, edge).is_some_and(|(curve, extent)| {
        scx_planar::has_parallel_projection(curve, extent, target, tol(body))
    })
}

/// A free-form boundary of a cylinder face projected along the cylinder's axis
/// ([`scx_planar::cylinder_projection`]): the arc of the support's circle. `None` for a line,
/// circle or ellipse (they keep their own projection), an edge on no cylinder face, or one
/// whose cylinder faces give different arcs (ambiguous).
#[must_use]
pub fn cylinder_edge_projection(body: &Brep, edge: EdgeId, target: &Frame) -> Option<Vec<Seg2>> {
    let (curve, extent) = edge_curve(body, edge)?;
    if matches!(curve, Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)) {
        return None;
    }
    let mut found: Option<Vec<Seg2>> = None;
    for u in body.edge(edge)?.uses() {
        let Surface::Cylinder(cy) = u.face().surface() else {
            continue;
        };
        let Some(arcs) = scx_planar::cylinder_projection(
            curve,
            extent,
            (cy.frame(), cy.radius().mm()),
            target,
            tol(body),
        ) else {
            continue;
        };
        if found.as_ref().is_some_and(|f| *f != arcs) {
            return None;
        }
        found = Some(arcs);
    }
    found
}

/// Edge `edge` projected as the circular arc it is proved to be
/// ([`scx_planar::circle_edge`]); `Ok(None)` when it is no such arc.
///
/// # Errors
///
/// As [`scx_planar::circle_edge`].
pub fn circle_edge_projection(
    body: &Brep,
    edge: EdgeId,
    target: &Frame,
    max_coord: f64,
) -> Result<Option<Vec<SketchImage>>, SketchProjectionError> {
    let Some((curve, extent)) = edge_curve(body, edge) else {
        return Ok(None);
    };
    scx_planar::circle_edge(curve, extent, target, tol(body), max_coord)
}
