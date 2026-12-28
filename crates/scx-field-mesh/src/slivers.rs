// Written for solidcorex.
//! Change a diagonal only where a sliver hides the common boundary of
//! two broad faces. All decisions use the original triangles.
use super::{Error, Field, Mesh, MeshError, Vec3, Work, norm, sub};
use scx_num::budget::{Budget, Stop};
use std::collections::{BTreeMap, BTreeSet};

type Face = [u32; 3];
type Edge = [u32; 2];

fn key(a: u32, b: u32) -> Edge {
    [a.min(b), a.max(b)]
}

// The largest component, if the vector has a direction at all.
fn largest(v: Vec3) -> Option<f64> {
    let scale = v.into_iter().fold(0., |a: f64, x| a.max(x.abs()));
    (v.into_iter().all(f64::is_finite) && scale > 0.).then_some(scale)
}

// Scale before taking the length. The length of a subnormal vector can be
// off by a large factor, and dividing by it would not give a unit vector.
pub(super) fn unit(v: Vec3) -> Option<Vec3> {
    let scale = largest(v)?;
    let v = v.map(|x| x / scale);
    let length = norm(v);
    Some(v.map(|x| x / length))
}

// Scale first. The quality is the altitude divided by the longest edge.
fn shape([a, b, c]: [Vec3; 3]) -> Option<(Vec3, f64, usize)> {
    let edges = [sub(b, a), sub(c, b), sub(a, c)];
    if !edges.into_iter().flatten().all(f64::is_finite) {
        return None;
    }
    let scale = edges
        .into_iter()
        .filter_map(largest)
        .max_by(f64::total_cmp)?;
    let edges = edges.map(|e| e.map(|v| v / scale));
    let (longest, length) = edges
        .map(norm)
        .into_iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(&b.1))?;
    let [x, y, z] = edges[0].map(|v| v / length);
    let [u, v, w] = edges[1].map(|v| v / length);
    let n = [y * w - z * v, z * u - x * w, x * v - y * u];
    // A collinear face can supply a long edge. Its broad neighbor
    // supplies the normal. Both replacements still need positive area.
    Some((unit(n).unwrap_or([0.; 3]), norm(n), longest))
}

fn dot([a, b, c]: Vec3, [x, y, z]: Vec3) -> f64 {
    a * x + b * y + c * z
}

fn offset([x, y, z]: Vec3, [u, v, w]: Vec3, t: f64) -> Vec3 {
    [x + t * u, y + t * v, z + t * w]
}

fn agrees(
    field: &dyn Field,
    face: [Vec3; 3],
    wide: Vec3,
    step: f64,
    work: &mut Work,
) -> Result<bool, MeshError> {
    let Some((normal, height, _)) = shape(face) else {
        return Ok(false);
    };
    if height <= 0.1 || dot(normal, wide) <= 0.9999 {
        return Ok(false);
    }
    let [a, b, c] = face;
    let center: Vec3 = offset(offset(a, sub(b, a), 1. / 3.), sub(c, a), 1. / 3.);
    if !center.into_iter().all(f64::is_finite) {
        return Ok(false);
    }
    // A provider may refuse without charging, so each query is paid here too.
    work.step()?;
    let gradient = match work.gradient(field, center) {
        Ok(v) if v.into_iter().all(f64::is_finite) => v,
        Ok(_) => return Err(MeshError::InvalidInput),
        Err(Error::Unknown | Error::Unsupported) => return Ok(false),
        Err(e) => return Err(MeshError::Field(e)),
    };
    if unit(gradient).is_none_or(|g| dot(normal, g) <= 0.995) {
        return Ok(false);
    }
    // Check inside each edge as well as at the center. Only signs are
    // meaningful when the provider does not supply a distance field.
    for p in [center, a, b, c].into_iter().enumerate().map(|(i, p)| {
        if i == 0 {
            center
        } else {
            offset(center, sub(center, p), 0.45)
        }
    }) {
        for side in [-1., 1.] {
            let q: Vec3 = offset(p, normal, side * step);
            if !q.into_iter().all(f64::is_finite) || q == p {
                return Ok(false);
            }
            work.step()?;
            match work.sample(field, q) {
                Ok(s) if !s.is_finite() => return Err(MeshError::InvalidInput),
                Ok(s) if side * s > 0. => (),
                Ok(_) | Err(Error::Unknown | Error::Unsupported) => return Ok(false),
                Err(e) => return Err(MeshError::Field(e)),
            }
        }
    }
    Ok(true)
}

#[derive(Default)]
struct Pair {
    thin: Option<(usize, Face)>,
    other: Option<(usize, Face)>,
    count: usize,
}

impl Mesh {
    /// Try one pass of field-guided edge flips on a triangle preview.
    /// Supply a positive finite probe distance in model units. The field
    /// is negative inside. Returns the number of replaced diagonals.
    ///
    /// The height to longest-edge ratio must be below 0.001 on one
    /// face and above 0.1 on its neighbor and both replacements. Both
    /// proposed normals must align with the broader triangle and with
    /// the field gradient. An unknown sign or gradient skips the swap.
    ///
    /// No vertices move. A flip requires exactly two oppositely incident
    /// faces and an absent new diagonal. Each triangle participates at
    /// most once. Failure leaves the input untouched. This local test does
    /// not rule out collisions or prove fidelity to the source surface.
    /// Check the resulting embedding separately before accepting a mesh.
    pub fn improve_slivers(
        &mut self,
        field: &dyn Field,
        step: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<usize, MeshError> {
        let mut work = Work::Shared(budget, stop);
        work.poll()?;
        if !step.is_finite() || step <= 0. {
            return Err(MeshError::InvalidInput);
        }
        // Track incidence only for the long edges of slivers.
        let mut candidates = BTreeMap::<Edge, Pair>::new();
        for (i, &face) in self.triangles.iter().enumerate() {
            work.step()?;
            let Some((_, h, k)) = shape(self.triangle(face)?) else {
                continue;
            };
            if h < 0.001 {
                let mut ordered = face;
                ordered.rotate_left(k);
                let [a, b, _] = ordered;
                candidates.entry(key(a, b)).or_default().thin = Some((i, ordered));
            }
        }
        if candidates.is_empty() {
            work.poll()?;
            return Ok(0);
        }
        for (i, &[a, b, c]) in self.triangles.iter().enumerate() {
            work.step()?;
            for [x, y, z] in [[a, b, c], [b, c, a], [c, a, b]] {
                if let Some(pair) = candidates.get_mut(&key(x, y)) {
                    pair.count += 1;
                    if matches!(pair.thin, Some((_, [u, v, _])) if x == v && y == u) {
                        pair.other = Some((i, [x, y, z]));
                    }
                }
            }
        }
        // A third triangle anywhere in the mesh may already use the new diagonal.
        let mut available = BTreeSet::new();
        for pair in candidates.values() {
            work.step()?;
            if let (2, Some((_, [_, _, c])), Some((_, [_, _, d]))) =
                (pair.count, pair.thin, pair.other)
                && c != d
            {
                available.insert(key(c, d));
            }
        }
        for &[a, b, c] in &self.triangles {
            work.step()?;
            for e in [key(a, b), key(b, c), key(c, a)] {
                available.remove(&e);
            }
        }
        let mut edits = BTreeMap::new();
        for pair in candidates.values() {
            work.step()?;
            let (2, Some((i, [a, b, c])), Some((j, other @ [_, _, d]))) =
                (pair.count, pair.thin, pair.other)
            else {
                continue;
            };
            if edits.contains_key(&i) || edits.contains_key(&j) || !available.contains(&key(c, d)) {
                continue;
            }
            let Some((wide, h, _)) = shape(self.triangle(other)?) else {
                continue;
            };
            if h <= 0.1 {
                continue;
            }
            let left = [a, d, c];
            let right = [d, b, c];
            if agrees(field, self.triangle(left)?, wide, step, &mut work)?
                && agrees(field, self.triangle(right)?, wide, step, &mut work)?
            {
                available.remove(&key(c, d));
                edits.insert(i, left);
                edits.insert(j, right);
            }
        }
        work.poll()?;
        let count = edits.len() / 2;
        // Keys were collected from this same vector. The infallible
        // commit starts only after all field and budget checks finish.
        for (i, face) in edits {
            if let Some(slot) = self.triangles.get_mut(i) {
                *slot = face;
            }
        }
        Ok(count)
    }
}

#[cfg(test)]
mod tests;
