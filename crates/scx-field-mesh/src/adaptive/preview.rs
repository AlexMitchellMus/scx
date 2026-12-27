// Written for solidcorex.
//! Display-only adaptation with local tests against the original field.
use super::{
    Aabb, Budget, Coarsening, Complex, Error, Field, Length, Mesh, MeshError, Settings, Stop, Work,
    extract,
};
use crate::Vec3;

/// Display mesh with uncertainty retained from the fine grid. Unlike
/// [`super::AdaptiveMesh`], neither mesh has passed a self-contact audit.
#[derive(Debug)]
pub struct AdaptivePreview {
    /// Indexed triangles and the original unresolved cells.
    pub mesh: Mesh,
    /// Triangle count before coarsening.
    pub original_triangles: usize,
    /// Maximum vertex travel relative to the fine mesh, not to the field.
    pub displacement_bound: Length,
}

pub(super) struct Probes<'a> {
    pub(super) field: &'a dyn Field,
    pub(super) domain: Aabb,
    pub(super) offset: f64,
}

impl Probes<'_> {
    // A field need not return distances. Check the two sides in model
    // units and reject offsets lost to rounding or outside the query box.
    fn crosses(&self, point: Vec3, normal: Vec3, work: &mut Work) -> Result<bool, MeshError> {
        let [x, y, z] = point;
        let [a, b, c] = normal.map(|v| v * self.offset);
        for (p, inside) in [
            ([x - a, y - b, z - c], true),
            ([x + a, y + b, z + c], false),
        ] {
            work.step()?;
            if p == point
                || p.into_iter()
                    .zip(self.domain.min)
                    .zip(self.domain.max)
                    .any(|((v, lo), hi)| !v.is_finite() || v < lo || v > hi)
            {
                return Ok(false);
            }
            match work.sample(self.field, p) {
                Ok(s) if !s.is_finite() => return Err(MeshError::InvalidInput),
                Ok(s) if s != 0. && (s < 0.) == inside => (),
                Ok(_) | Err(Error::Unknown) => return Ok(false),
                Err(e) => return Err(MeshError::Field(e)),
            }
        }
        Ok(true)
    }

    pub(super) fn accepts(&self, points: [Vec3; 3], work: &mut Work) -> Result<bool, MeshError> {
        let Some(normal) = super::links::normal(points) else {
            return Ok(false);
        };
        let [a, b, c] = points;
        let mid = |[x, y, z]: Vec3, [u, v, w]: Vec3| [x.midpoint(u), y.midpoint(v), z.midpoint(w)];
        let mean = |u: f64, v: f64, w: f64| u + ((v - u) + (w - u)) / 3.;
        let [[x, y, z], [r, s, t], [u, v, w]] = points;
        let center = [mean(x, r, u), mean(y, s, v), mean(z, t, w)];
        // The opposite edge already existed. Check both incident chords,
        // including the ends of an open fan around the contracted edge.
        for p in [center, mid(a, b), mid(a, c)] {
            if !self.crosses(p, normal, work)? {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// Vary triangle density for display, retaining the finest sampling scale
/// from `settings`. Protect original ridges, require compatible vertex links
/// and test the proposed triangles against `field` before each contraction.
/// At each changed face center and the midpoints of its two incident edges,
/// samples at `probe_offset` on either side along its normal must straddle
/// zero in the outward direction. A failed probe retains local detail.
///
/// This is a sampling heuristic, not a surface error bound. Unchanged faces
/// need not pass the probes. Check `mesh.unresolved` for sampling uncertainty.
/// Both meshes undergo indexed closure checks but may have self-contact.
/// For the stricter contact-checked path use [`super::mesh_adaptive`].
///
/// # Errors
///
/// Rejects invalid options, including a nonpositive or nonfinite offset,
/// and propagates extraction, provider, work, cancellation and link errors.
/// An unknown probe skips that contraction without erasing diagnostics.
pub fn mesh_adaptive_preview(
    field: &dyn Field,
    domain: Aabb,
    settings: Settings,
    options: Coarsening,
    probe_offset: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<AdaptivePreview, MeshError> {
    options.check()?;
    let offset = probe_offset.mm();
    if !offset.is_finite() || offset <= 0. {
        return Err(MeshError::InvalidInput);
    }
    let mut work = Work::Shared(budget, stop);
    let mut cells = Vec::new();
    let (mut fine, _) = extract(
        field,
        domain,
        settings,
        crate::Purpose::Preview,
        options.refinement_queries,
        &mut work,
        Some(&mut cells),
    )?;
    let unresolved = std::mem::take(&mut fine.unresolved);
    fine.check_closed(&mut work)?;
    let original_triangles = fine.triangles.len();
    let visited = fine.visited_cells;
    let mut surface = Complex::new(&fine, cells, options.min_cosine, &mut work)?;
    drop(fine);
    let probes = Probes {
        field,
        domain,
        offset,
    };
    surface.coarsen(options, Some(&probes), &mut work)?;
    let (mut mesh, bound) = surface.finish(visited, &mut work)?;
    mesh.check_closed(&mut work)?;
    mesh.unresolved = unresolved;
    work.poll()?;
    Ok(AdaptivePreview {
        mesh,
        original_triangles,
        displacement_bound: Length::from_mm(bound),
    })
}
