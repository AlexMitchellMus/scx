// Written for solidcorex.
//! Independent checks for generated or externally edited triangle data.
use super::{
    Aabb, Error, Field, Mesh, MeshError, Vec3, Work, embedding::noncollinear_triangle, sub,
};
use scx_field::Metric;
use std::collections::BTreeMap;

fn usable_normal(a: Vec3, b: Vec3) -> bool {
    let check = |[x, y, z]: Vec3, [u, v, w]: Vec3| {
        let n = [y * w - z * v, z * u - x * w, x * v - y * u];
        n.into_iter().all(f64::is_finite) && n != [0.; 3]
    };
    if check(a, b) {
        return true;
    }
    // Products can overflow or underflow even for a well-shaped face.
    // Scale each edge separately by a power of two to preserve significands.
    let scaled = |v: Vec3| {
        let max = v.into_iter().map(f64::abs).fold(0., f64::max);
        if max == 0. || !max.is_finite() {
            return None;
        }
        let exponent = max.to_bits() & (0x7ff << 52);
        let scale = f64::from_bits(exponent).max(f64::MIN_POSITIVE);
        Some(v.map(|x| x / scale))
    };
    matches!((scaled(a), scaled(b)), (Some(u), Some(v)) if check(u, v))
}

type Link = BTreeMap<u32, u32>;

// Visit the neighbours of one vertex in cyclic order, consuming the arcs
// so that repeated arcs and disconnected cycles cannot pass the check.
fn walk_link(
    mut link: Link,
    work: &mut Work,
    mut visit: impl FnMut(usize) -> Result<(), MeshError>,
) -> Result<(), MeshError> {
    work.step()?;
    if link.len() < 3 {
        return Err(MeshError::Field(Error::Unknown));
    }
    let Some((&start, _)) = link.first_key_value() else {
        return Err(MeshError::Field(Error::Unknown));
    };
    let mut next = start;
    while let Some(v) = link.remove(&next) {
        work.step()?;
        visit(v as usize)?;
        next = v;
    }
    if next != start || !link.is_empty() {
        return Err(MeshError::Field(Error::Unknown));
    }
    Ok(())
}

impl Mesh {
    pub(super) fn triangle(&self, ids: [u32; 3]) -> Result<[Vec3; 3], MeshError> {
        let [Some(a), Some(b), Some(c)] = ids.map(|i| self.vertices.get(i as usize).copied())
        else {
            return Err(MeshError::InvalidInput);
        };
        if [a, b, c].into_iter().flatten().all(f64::is_finite) {
            Ok([a, b, c])
        } else {
            Err(MeshError::InvalidInput)
        }
    }

    /// Test for a nonempty closed oriented triangle manifold with no reported
    /// unresolved cells. Checks indexed connectivity and rejects faces with
    /// exactly collinear vertices or a rounded normal that remains zero or
    /// nonfinite after rescaling the edges. The exact collinearity check
    /// always uses the original vertices.
    /// Does not rule out self-intersections, missed features, reversed
    /// components or coincident sheets.
    pub fn is_closed_preview(&self) -> bool {
        self.check_closed(&mut Work::Legacy).is_ok()
    }

    pub(super) fn check_closed(&self, work: &mut Work) -> Result<(), MeshError> {
        for link in self.vertex_links(work)? {
            walk_link(link, work, |_| Ok(()))?;
        }
        Ok(())
    }

    fn vertex_links(&self, work: &mut Work) -> Result<Vec<Link>, MeshError> {
        work.poll()?;
        if !self.unresolved.is_empty() || self.triangles.is_empty() {
            return Err(MeshError::Field(Error::Unknown));
        }
        // Each oriented triangle contributes one directed arc to the link
        // of each vertex. Each link must be a single simple cycle. This also
        // catches bow ties that a two-triangles-per-edge test would miss.
        let mut links = Vec::with_capacity(self.vertices.len());
        for _ in &self.vertices {
            work.step()?;
            links.push(BTreeMap::new());
        }
        for &[a, b, c] in &self.triangles {
            work.step()?;
            let Ok([p, q, r]) = self.triangle([a, b, c]) else {
                return Err(MeshError::Field(Error::Unknown));
            };
            if !usable_normal(sub(q, p), sub(r, p)) || noncollinear_triangle([p, q, r]).is_none() {
                return Err(MeshError::Field(Error::Unknown));
            }
            for (i, j, k) in [(a, b, c), (b, c, a), (c, a, b)] {
                let Some(link) = links.get_mut(i as usize) else {
                    return Err(MeshError::Field(Error::Unknown));
                };
                if link.insert(j, k).is_some() {
                    return Err(MeshError::Field(Error::Unknown));
                }
            }
        }
        Ok(links)
    }

    /// Count connected shells by genus (number of handles) after the same
    /// checks as [`Self::is_closed_preview`]. A sphere and two tori give
    /// `{0: 1, 1: 2}`, independent of indexing and whole-shell winding.
    ///
    /// Different counts across samplings reveal a change in mesh topology.
    /// Agreement cannot exclude missed features, different nesting or
    /// self-intersections. This checks only the indexed surface. Use
    /// [`Self::shell_orientations_with_budget`] for contact and winding.
    pub fn shell_genera_with_budget(
        &self,
        budget: &mut scx_num::budget::Budget,
        stop: &scx_num::budget::Stop,
    ) -> Result<BTreeMap<usize, usize>, MeshError> {
        let mut work = Work::Shared(budget, stop);
        let mut links = self.vertex_links(&mut work)?;
        let mut seen = vec![false; links.len()];
        let mut pending = Vec::new();
        let mut counts = BTreeMap::new();
        for start in 0..links.len() {
            work.step()?;
            let marked = seen.get_mut(start).ok_or(MeshError::InvalidInput)?;
            if *marked {
                continue;
            }
            *marked = true;
            pending.push(start);
            let (mut vertices, mut arcs) = (0, 0);
            while let Some(i) = pending.pop() {
                let link = links.get_mut(i).ok_or(MeshError::InvalidInput)?;
                vertices += 1;
                arcs += link.len();
                walk_link(std::mem::take(link), &mut work, |v| {
                    let marked = seen.get_mut(v).ok_or(MeshError::InvalidInput)?;
                    if !*marked {
                        *marked = true;
                        pending.push(v);
                    }
                    Ok(())
                })?;
            }
            // Each triangle contributes three arcs. Closed links give
            // 2E = 3F, so 2 - 2g = V - E + F = V - F/2.
            let Some(twice_genus) = (2 + arcs / 6).checked_sub(vertices) else {
                return Err(MeshError::Field(Error::Unknown));
            };
            if arcs % 6 != 0 || twice_genus % 2 != 0 {
                return Err(MeshError::Field(Error::Unknown));
            }
            *counts.entry(twice_genus / 2).or_default() += 1;
        }
        Ok(counts)
    }

    /// Upper bound on distance from every triangle point to the field surface,
    /// conditional on exact signed-distance semantics and conservative provider
    /// intervals. Encloses whole triangles, including interiors. This one-way
    /// bound says nothing about missed surface patches or mesh topology.
    pub fn surface_distance_bound(&self, field: &dyn Field) -> Result<f64, MeshError> {
        self.distance_bound(field, &mut Work::Legacy)
    }

    pub(super) fn distance_bound(
        &self,
        field: &dyn Field,
        work: &mut Work,
    ) -> Result<f64, MeshError> {
        if field.metric() != Metric::SignedDistance {
            return Err(MeshError::Field(Error::Unsupported));
        }
        if self.triangles.is_empty() {
            return Err(MeshError::Field(Error::Unknown));
        }
        let mut upper = 0.0_f64;
        for &ids in &self.triangles {
            work.step()?;
            let [a, b, c] = self.triangle(ids)?;
            let mut bounds = Aabb { min: a, max: a };
            for ((lo, hi), (x, y)) in bounds
                .min
                .iter_mut()
                .zip(&mut bounds.max)
                .zip(b.into_iter().zip(c))
            {
                *lo = lo.min(x).min(y);
                *hi = hi.max(x).max(y);
            }
            let range = work.bounds(field, bounds).map_err(MeshError::Field)?;
            if range.lo.is_nan() || range.hi.is_nan() || range.lo > range.hi {
                return Err(MeshError::InvalidInput);
            }
            upper = upper.max(range.lo.abs()).max(range.hi.abs());
        }
        if !upper.is_finite() {
            return Err(MeshError::Field(Error::Unknown));
        }
        work.poll()?;
        Ok(upper)
    }
}
