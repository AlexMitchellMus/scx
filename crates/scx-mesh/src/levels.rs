// Written for solidcorex. Apache-2.0. Ported from solidcore at
// 08ddd4cd09, `solidcore-tess` `simplify.rs`: `make_levels`, `levels_from_indexed_facets`
// and `Collapser::level`.
// Changes: the simplifier is [`reduce`] (its guards, exact crossing test and input-only
// positions), not the pin's own collapser; the level's error is the certified
// [`mesh_hausdorff`] bound, not the pin's sampled distance, and is `None` when the proof
// ends unproven; the pin's silent leaving out of a bad triangle is a typed refusal; the
// weld is [`weld`], which numbers vertices by first corner in facet order.
//! Display levels of detail ([`levels`]).
//!
//! One mesh is reduced once, in turn, to each of a descending list of target triangle
//! counts, and a copy kept at each. A level is made from the one before it (one run of
//! [`reduce`]'s collapses, not a restart from the full mesh), so the work is that of the
//! finest target plus the steps between. A level that is not at least a fifth smaller than
//! the one before it, or a target not below the mesh so far, is not a level, and the
//! first such stop ends the list: the pin's rule. Each level states how far it lies from
//! the original mesh, both ways, by [`mesh_hausdorff`] enclosed to `within`, and never less
//! than a finer level's (a coarser level is no nearer the original). Display only:
//! nothing measured or exported reads a level.

use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;

use crate::distance::{Aim, Proof, mesh_hausdorff};
use crate::error::{Corner, MeshError, MeshRefusal};
use crate::mesh::{TriMesh, TriangleId};
use crate::reduce::{Report, Target, reduce};
use crate::weld::{Weld, weld};

/// Most triangles [`levels`] takes (more is [`MeshRefusal::TooManyTriangles`]): the
/// pin's cap.
pub const MAX_LEVEL_TRIANGLES: usize = 50_000_000;

/// One level of detail.
#[derive(Debug, Clone, PartialEq)]
pub struct Level {
    /// The reduced mesh: the original's positions that remain, and the triangles that
    /// remain.
    pub mesh: TriMesh,
    /// A certified upper bound on the Hausdorff distance between the original and this
    /// level, never below a finer level's; `None` with [`Report::Nothing`] or when the proof ends
    /// unproven within the budget (ruling J).
    pub deviation: Option<Length>,
}

/// The levels of `mesh`, one per target of `targets` (largest first) that [`reduce`]
/// reaches (see the module), each with, under [`Report::Deviation`], its deviation from
/// `mesh` enclosed to `within`.
/// The result is empty when no target is below the mesh, or when the first would not make
/// a level a fifth smaller.
///
/// Charges `budget` as [`reduce`] and [`mesh_hausdorff`] do, and polls `stop`.
///
/// # Errors
///
/// [`MeshRefusal::Empty`] for a mesh with no triangles, [`MeshRefusal::TooManyTriangles`]
/// for more than [`MAX_LEVEL_TRIANGLES`], [`MeshRefusal::PrecisionNotPositive`] for a
/// `within` that is not positive and finite; [`MeshError::Exhausted`] when the budget runs
/// out during a reduction, and [`MeshError::Stopped`].
pub fn levels(
    mesh: &TriMesh,
    targets: &[usize],
    report: Report,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Level>, MeshError> {
    let within = match report {
        Report::Nothing => None,
        Report::Deviation { within } => {
            let w = within.mm();
            if !(w > 0.0 && w.is_finite()) {
                return Err(MeshError::Refused(MeshRefusal::PrecisionNotPositive));
            }
            Some(within)
        }
    };
    let count = mesh.triangles().len();
    if count == 0 {
        return Err(MeshError::Refused(MeshRefusal::Empty));
    }
    if count > MAX_LEVEL_TRIANGLES {
        return Err(MeshError::Refused(MeshRefusal::TooManyTriangles {
            triangles: count,
        }));
    }
    let mut out: Vec<Level> = Vec::new();
    let mut from: Option<TriMesh> = None;
    let mut previous = count;
    let mut bound = Length::ZERO;
    for &target in targets {
        if target >= previous {
            continue;
        }
        let reduced = reduce(
            from.as_ref().unwrap_or(mesh),
            None,
            Target::Triangles(target),
            Report::Nothing,
            budget,
            stop,
        )?
        .mesh;
        let remaining = reduced.triangles().len();
        if remaining * 5 > previous * 4 {
            break;
        }
        previous = remaining;
        let deviation = match within {
            None => None,
            Some(w) => match mesh_hausdorff(mesh, &reduced, Aim::Within(w), budget, stop)? {
                Proof::Proven { deviation, .. } => {
                    bound = bound.max(deviation);
                    Some(bound)
                }
                Proof::Exceeds { .. } | Proof::Unproven { .. } => None,
            },
        };
        from = Some(reduced.clone());
        out.push(Level {
            mesh: reduced,
            deviation,
        });
    }
    Ok(out)
}

/// The levels of the indexed facets (`positions`, and `triangles` indexing them), welded
/// as if their positions were stored once per corner in facet order: each referenced
/// position becomes one vertex, numbered by its first corner in the facet stream (a
/// negative zero equal to zero), so equally costly collapses give the same result as on
/// the expanded facets. Then [`levels`].
///
/// # Errors
///
/// [`MeshRefusal::IndexOutOfRange`] for a corner index past `positions`, naming the corner;
/// the refusals of [`weld`] (a non-finite coordinate, a collapsed triangle, a non-manifold
/// mesh), then of [`levels`].
pub fn levels_from_indexed_facets(
    positions: &[Point3],
    triangles: &[[u32; 3]],
    targets: &[usize],
    report: Report,
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Level>, MeshError> {
    let mut soup = Vec::new();
    soup.try_reserve_exact(triangles.len()).map_err(|_| {
        MeshError::Refused(MeshRefusal::TooLarge {
            triangles: triangles.len(),
        })
    })?;
    for (t, tri) in (0_u32..).zip(triangles) {
        let mut corners = [Point3 {
            x: 0.0,
            y: 0.0,
            z: 0.0,
        }; 3];
        for (c, (slot, &i)) in (0_u8..).zip(corners.iter_mut().zip(tri)) {
            *slot = *positions.get(i as usize).ok_or(MeshError::Refused(
                MeshRefusal::IndexOutOfRange {
                    at: Corner {
                        triangle: TriangleId(t),
                        corner: c,
                    },
                },
            ))?;
        }
        soup.push(corners);
    }
    let mesh = weld(&soup, Weld::Exact, doc)?;
    drop(soup);
    levels(&mesh, targets, report, budget, stop)
}
