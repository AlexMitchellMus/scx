// Written for solidcorex. Apache-2.0.
// Ported from solidcore `solidcore/crates/solidcore-ops/src/forms_view_queries/native_face.rs`
// (`prepare`, `preflight_surface`, `tensor_work`; pin ba1011fe0d, #26471), which has no
// upstream. Changes: the body is scx's `Brep`, so the face's modelled rectangle is
// `Face::uv_box` (an enclosure of its loops inside the surface's domain) and a tolerance is
// the coincidence distance of the entity's recorded accuracy and the body's resolution; a
// straight pcurve (scx keeps lines as lines) is restricted with outward ends; the use of a
// collapsed edge (a point in uv) adds no trim, its two neighbours meet at its one vertex.
//! A face of a body prepared for the exact region and visibility proofs of
//! [`scx_forms::view_queries::native_face`]: its surface and its loops' pcurves, each loop
//! closed at its shared vertices with the band their tolerances leave uncertain.

use scx_brep::{Brep, Face, FaceId, UseGeom};
use scx_curve::Curve2;
use scx_forms::FormsError;
use scx_forms::view_queries::native_face::{
    FaceBuilder, MAX_CONTROLS, NativeSurface, PreparedFace, TensorNet, TrimPiece, restrict_trim,
};
use scx_num::budget::Budget;
use scx_num::eft::{two_prod, two_sum};
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector3d::Point3;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use crate::geom::{coincidence, recorded};

const OP: &str = "bodyq::native_face";

/// The most loops of a face, and uses of a loop (the pin's 4096).
pub const MAX_LOOPS: usize = 4096;

type Result<T> = core::result::Result<T, FormsError>;

const fn bad(why: &'static str) -> FormsError {
    FormsError::Invalid { op: OP, why }
}

fn spend(budget: &mut Budget, work: usize) -> Result<()> {
    budget
        .charge(u64::try_from(work).unwrap_or(u64::MAX))
        .map_err(FormsError::from)
}

/// The work of reading a net of `count` controls over `knots`, checked against the size
/// limits before anything is converted (the pin's `tensor_work`).
fn tensor_work(surface: &NurbsSurface<3>) -> Result<usize> {
    let knots = [ParamAxis::U, ParamAxis::V].map(|axis| surface.knots(axis).len());
    let count = [ParamAxis::U, ParamAxis::V].map(|axis| {
        surface
            .knots(axis)
            .len()
            .saturating_sub(surface.degree(axis) + 1)
    });
    if knots.iter().chain(&count).any(|&n| n > MAX_CONTROLS) {
        return Err(bad("raw Form tensor exceeds its borrowed-size budget"));
    }
    let total = count[0]
        .checked_mul(count[1])
        .ok_or_else(|| bad("raw Form tensor size overflowed"))?;
    if total == 0 || total > MAX_CONTROLS {
        return Err(bad(
            "raw Form tensor has an invalid or excessive coefficient shape",
        ));
    }
    total
        .checked_mul(4)
        .and_then(|w| w.checked_add(knots[0]))
        .and_then(|w| w.checked_add(knots[1]))
        .ok_or_else(|| bad("raw Form tensor work size overflowed"))
}

/// The face's surface as the proofs take it, its reading charged first (the pin's
/// `preflight_surface`, then its conversion).
fn native_surface(surface: &Surface, budget: &mut Budget) -> Result<NativeSurface> {
    match surface {
        Surface::Plane(plane) => {
            spend(budget, 12)?;
            let frame = plane.frame();
            Ok(NativeSurface::Plane {
                origin: frame.origin(),
                du: *frame.x(),
                dv: *frame.y(),
            })
        }
        Surface::Nurbs(net) => {
            let work = tensor_work(net)?;
            spend(budget, work)?;
            Ok(NativeSurface::Nurbs(TensorNet::of(net)))
        }
        _ => Err(bad(
            "exact Form region selection requires the raw planar or NURBS skin form",
        )),
    }
}

/// `x + t d`: the one double where it is one, else enclosed outward.
fn along(x: f64, d: f64, t: f64) -> Ivl {
    let (product, product_error) = two_prod(t, d);
    let (sum, sum_error) = two_sum(x, product);
    if sum.is_finite() && product_error == 0.0 && sum_error == 0.0 {
        return Ivl::from(sum);
    }
    Ivl::from(x).add_ulp(Ivl::from(t).mul_ulp(Ivl::from(d)))
}

/// A use's pcurve over its edge's interval as oriented Bernstein pieces, in the use's sense;
/// `None` for the use of a collapsed edge.
fn use_pieces(geom: &UseGeom, sense: Sense, budget: &mut Budget) -> Result<Option<Vec<TrimPiece>>> {
    let UseGeom::Pcurve { curve, interval } = geom else {
        return Ok(None);
    };
    let range = [interval.min(), interval.max()];
    let mut pieces = match curve {
        Curve2::Nurbs(n) => restrict_trim(n, range, budget)?,
        Curve2::Line(line) => {
            spend(budget, 12)?;
            let (o, d) = (line.origin(), line.direction());
            let at = |t: f64| [along(o.x, d.x, t), along(o.y, d.y, t)];
            vec![TrimPiece::segment(at(range[0]), at(range[1]))?]
        }
        _ => {
            return Err(bad(
                "exact Form region selection requires a raw NURBS or straight trim",
            ));
        }
    };
    if sense == Sense::Reversed {
        pieces.reverse();
        for piece in &mut pieces {
            piece.reverse();
        }
    }
    Ok(Some(pieces))
}

/// The face's modelled rectangle: a box around every loop, inside its surface's domain.
fn domain(face: Face<'_>) -> Result<[[f64; 2]; 2]> {
    let b = face
        .uv_box()
        .ok_or_else(|| bad("Form face has no finite raw parameter domain"))?;
    let (lo, hi) = (b.min(), b.max());
    Ok([[lo.x, hi.x], [lo.y, hi.y]])
}

/// Prepare face `id` of `body` for the region and visibility proofs, on `budget` (the pin's
/// ops `prepare`): its surface as tiles, every loop's pcurves restricted to their edges, and a
/// connector at each shared vertex, within the vertex's tolerance and its two edges'.
///
/// # Errors
///
/// [`FormsError::Invalid`] for a face outside the body, one with no bounded domain, past
/// [`MAX_LOOPS`] loops or uses, a surface other than a plane or NURBS, a pcurve other than a
/// NURBS or a line, a loop whose uses do not share their vertices, a connector that cannot be
/// proved inside its vertex's tolerance, and the limits of [`FaceBuilder`] and
/// [`restrict_trim`]; [`FormsError::Exhausted`] when the budget runs out.
pub fn prepare(body: &Brep, id: FaceId, budget: &mut Budget) -> Result<PreparedFace> {
    let face = body
        .face(id)
        .ok_or_else(|| bad("Form face identity is outside its exact body"))?;
    let domain = domain(face)?;
    if face.loops().len() == 0 || face.loops().len() > MAX_LOOPS {
        return Err(bad("Form face exceeds its trim-loop budget"));
    }
    spend(budget, face.loops().len())?;
    let surface = native_surface(face.surface(), budget)?;
    let mut builder = FaceBuilder::new(surface, domain, id.index(), budget)?;
    let edge_tolerance = |u: scx_brep::Use<'_>| {
        let edge = recorded(u.edge().accuracy());
        let own = recorded(u.bound());
        coincidence(body, edge).max(coincidence(body, own))
    };
    let vertex_point = |v: scx_brep::Vertex<'_>| -> (Point3, f64) {
        (v.point(), coincidence(body, recorded(v.accuracy())))
    };
    for lp in face.loops() {
        if lp.len() > MAX_LOOPS {
            return Err(bad("Form face trim loop exceeds its edge budget"));
        }
        let mut first = None;
        let mut previous = None;
        for u in lp.uses() {
            let Some(pieces) = use_pieces(u.geom(), u.sense(), budget)? else {
                continue;
            };
            let [a, b] = builder.append(pieces)?;
            let (start, end) = (u.start(), u.end());
            let tolerance = edge_tolerance(u);
            if let Some((point, vertex, previous_tolerance)) = previous {
                if vertex != start.id() {
                    return Err(bad(
                        "Form trim loop does not retain one native vertex at its join",
                    ));
                }
                let (at, vertex_tolerance) = vertex_point(start);
                builder.join(
                    point,
                    a,
                    at,
                    vertex_tolerance,
                    [previous_tolerance, tolerance],
                    budget,
                )?;
            } else {
                first = Some((a, start.id(), tolerance));
            }
            previous = Some((b, end.id(), tolerance));
        }
        if let (Some((a, first_vertex, first_tolerance)), Some((b, last_vertex, last_tolerance))) =
            (first, previous)
        {
            if first_vertex != last_vertex {
                return Err(bad("Form trim loop is not closed in native topology"));
            }
            let closing = body
                .vertex(first_vertex)
                .ok_or_else(|| bad("Form trim lost its closing native vertex"))?;
            let (at, vertex_tolerance) = vertex_point(closing);
            builder.join(
                b,
                a,
                at,
                vertex_tolerance,
                [last_tolerance, first_tolerance],
                budget,
            )?;
        }
    }
    builder.finish()
}

#[cfg(test)]
#[path = "native_face_tests.rs"]
mod tests;
