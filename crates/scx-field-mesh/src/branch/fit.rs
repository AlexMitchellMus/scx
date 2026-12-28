// Written for solidcorex.
//! Fit each shared vertex against all its active constraints.
//! Connectivity and uncertainty are fixed before this optional step.
use super::nearby::Tree;
use super::{Build, Error, MeshError, Vec3, mid, norm, sub};

fn dot([x, y, z]: Vec3, [a, b, c]: Vec3) -> f64 {
    x * a + y * b + z * c
}
fn cross([x, y, z]: Vec3, [a, b, c]: Vec3) -> Vec3 {
    [y * c - z * b, z * a - x * c, x * b - y * a]
}
fn add(p: Vec3, q: Vec3, k: f64) -> Vec3 {
    let [x, y, z] = q;
    [p[0] + k * x, p[1] + k * y, p[2] + k * z]
}

fn at(points: &[Vec3], id: u32) -> Result<Vec3, MeshError> {
    points
        .get(id as usize)
        .copied()
        .ok_or(MeshError::InvalidInput)
}

// Compare oriented areas using the original polygon as a reference.
fn aligned(
    original: &[Vec3],
    current: &[Vec3],
    p: Vec3,
    target: Vec3,
    [a, b]: [u32; 2],
) -> Result<bool, MeshError> {
    let before = cross(sub(at(original, a)?, p), sub(at(original, b)?, p));
    let after = cross(sub(at(current, a)?, target), sub(at(current, b)?, target));
    let area2 = dot(before, before);
    let alignment = dot(before, after);
    Ok(area2.is_normal() && alignment.is_finite() && alignment >= 0.02 * area2)
}

impl Build<'_, '_> {
    // Solve the linearized constraints in the orthogonal complement of
    // earlier rows. A small pivot gives an unreliable seam direction.
    fn project(
        &mut self,
        start: Vec3,
        mut p: Vec3,
        mask: u64,
        radius: f64,
    ) -> Result<Option<Vec3>, MeshError> {
        // Nearly tangent supports can take more Newton steps to agree.
        // Keep the same conditioning, residual-step and travel guards.
        let iterations = if mask.count_ones() > 1 { 8 } else { 4 };
        for _ in 0..iterations {
            let mut basis = [[0.; 3]; 3];
            let mut delta = [0.; 3];
            let mut bits = mask;
            for row in 0..mask.count_ones() as usize {
                self.work.step()?;
                let i = bits.trailing_zeros() as usize;
                bits &= bits - 1;
                let &f = self.fields.get(i).ok_or(MeshError::InvalidInput)?;
                let g = match self.work.gradient(f, p) {
                    Ok(g) if g.iter().all(|x| x.is_finite()) => g,
                    Ok(_) => return Err(MeshError::InvalidInput),
                    Err(Error::Unsupported | Error::Unknown) => return Ok(None),
                    Err(e) => return Err(MeshError::Field(e)),
                };
                let value = match self.work.sample(f, p) {
                    Ok(value) => value,
                    Err(Error::Unsupported | Error::Unknown) => return Ok(None),
                    Err(e) => return Err(MeshError::Field(e)),
                };
                if !value.is_finite() {
                    return Err(MeshError::InvalidInput);
                }
                let mut v = g;
                for &normal in basis.iter().take(row) {
                    v = add(v, normal, -dot(v, normal));
                }
                let len = norm(v);
                if !len.is_normal() || len <= norm(g) * 0.015 {
                    return Ok(None);
                }
                let dir = v.map(|x| x / len);
                *basis.get_mut(row).ok_or(MeshError::InvalidInput)? = dir;
                delta = add(delta, dir, (-value - dot(g, delta)) / len);
            }
            p = add(p, delta, 1.);
            if !p.iter().all(|x| x.is_finite()) || norm(sub(p, start)) > radius {
                return Ok(None);
            }
            if norm(delta) <= radius * 1.0e-9 {
                return Ok(Some(p));
            }
        }
        Ok(None)
    }

    fn fit_vertex(
        &mut self,
        original: &[Vec3],
        masks: &[u64],
        i: usize,
        fan: &[[u32; 2]],
        radius: f64,
    ) -> Result<(), MeshError> {
        let &mask = masks.get(i).ok_or(MeshError::InvalidInput)?;
        if !(1..=3).contains(&mask.count_ones()) {
            return Ok(());
        }
        let &p = original.get(i).ok_or(MeshError::InvalidInput)?;
        let &current = self.mesh.vertices.get(i).ok_or(MeshError::InvalidInput)?;
        // Slide along a patch or crease only when its neighbours carry
        // every defining constraint. Each fan neighbour occurs once as a.
        let mut offset = [0.; 3];
        let mut count = 0u32;
        for &[a, _] in fan {
            self.work.step()?;
            let &other = masks.get(a as usize).ok_or(MeshError::InvalidInput)?;
            if other & mask == mask {
                offset = add(offset, sub(at(&self.mesh.vertices, a)?, current), 1.);
                count += 1;
            }
        }
        let start = if count >= 2 && mask.count_ones() < 3 {
            add(current, offset, 0.55 / f64::from(count))
        } else {
            p
        };
        // A slide can leave the useful part of a short intersection.
        // Also try projecting the unredistributed seam vertex.
        let retry = (mask.count_ones() >= 2 && start != current).then_some(current);
        'candidate: for start in std::iter::once(start).chain(retry) {
            let Some(target) = self.project(p, start, mask, radius)? else {
                continue;
            };
            if target == current
                || target
                    .iter()
                    .zip(self.domain.min)
                    .zip(self.domain.max)
                    .any(|((&x, lo), hi)| x <= lo || x >= hi)
            {
                continue;
            }
            // Test against the original normals, using already accepted
            // positions for earlier neighbours. The last move on a triangle
            // therefore checks its final shape.
            for &[a, b] in fan {
                self.work.step()?;
                if !aligned(original, &self.mesh.vertices, p, target, [a, b])? {
                    continue 'candidate;
                }
            }
            *self
                .mesh
                .vertices
                .get_mut(i)
                .ok_or(MeshError::InvalidInput)? = target;
            break;
        }
        Ok(())
    }

    pub(super) fn fit_vertices(&mut self, diagonal: f64) -> Result<(), MeshError> {
        let mut masks = vec![0u64; self.mesh.vertices.len()];
        for (key, &id) in &self.index {
            self.work.step()?;
            *masks.get_mut(id as usize).ok_or(MeshError::InvalidInput)? = key.zeros;
        }
        let mut fans = vec![Vec::new(); masks.len()];
        for &[a, b, c] in &self.mesh.triangles {
            self.work.step()?;
            for [x, y, z] in [[a, b, c], [b, c, a], [c, a, b]] {
                fans.get_mut(x as usize)
                    .ok_or(MeshError::InvalidInput)?
                    .push([y, z]);
            }
        }
        let original = self.mesh.vertices.clone();
        let mut moved = false;
        for _ in 0..3 {
            for (i, fan) in fans.iter().enumerate() {
                self.work.step()?;
                self.fit_vertex(&original, &masks, i, fan, diagonal * 0.45)?;
                moved |= self.mesh.vertices.get(i) != original.get(i);
            }
        }

        if moved && self.fields.len() > 1 {
            self.guard_seams(&original, &masks, &fans)?;
        }
        Ok(())
    }

    // A seam move can affect adjacent patches through later slides. Even
    // nonincident triangles can now cross without reversing either face.
    fn guard_seams(
        &mut self,
        original: &[Vec3],
        masks: &[u64],
        fans: &[Vec<[u32; 2]>],
    ) -> Result<(), MeshError> {
        let seam = |id: u32| -> Result<bool, MeshError> {
            Ok(masks
                .get(id as usize)
                .ok_or(MeshError::InvalidInput)?
                .count_ones()
                > 1)
        };
        let tree = Tree::build(&self.mesh, original, &mut self.work)?;
        let mut backed = vec![false; original.len()];
        let mut start = 0;
        let mut pending = Vec::new();
        loop {
            self.work.step()?;
            // Initial pairs are unordered. A rollback invalidates all
            // previous pair tests involving any incident triangle.
            let (ids, first) = if let Some(ids) = pending.pop() {
                (ids, 0)
            } else if let Some(&ids) = self.mesh.triangles.get(start) {
                start += 1;
                (ids, start)
            } else {
                break;
            };
            let [i, a, b] = ids;
            // A fully restored face has no orientation change to undo.
            // Even if its squared area underflows, it must still query
            // the tree for other moving faces after a partner retreats.
            let other = if first == 0
                && ids
                    .into_iter()
                    .any(|id| self.mesh.vertices.get(id as usize) != original.get(id as usize))
                && !aligned(
                    original,
                    &self.mesh.vertices,
                    at(original, i)?,
                    at(&self.mesh.vertices, i)?,
                    [a, b],
                )? {
                ids
            } else if let Some(other) =
                tree.first(&self.mesh, ids, first, original, &mut self.work)?
            {
                other
            } else {
                continue;
            };
            // Prefer to keep the intersection itself on both surfaces.
            // Retreat its patch neighbours first. Each vertex can bisect
            // its displacement once, then only revert to the original.
            let [r, s, t] = other;
            let mut affected = [i, a, b, r, s, t];
            affected.sort_unstable();
            for retreat_seams in [false, true] {
                let mut changed = false;
                let mut prev = None;
                for id in affected {
                    if prev == Some(id) {
                        continue;
                    }
                    prev = Some(id);
                    self.work.step()?;
                    if seam(id)? != retreat_seams {
                        continue;
                    }
                    let v = id as usize;
                    let point = self
                        .mesh
                        .vertices
                        .get_mut(v)
                        .ok_or(MeshError::InvalidInput)?;
                    let p = at(original, id)?;
                    if *point == p {
                        continue;
                    }
                    let flag = backed.get_mut(v).ok_or(MeshError::InvalidInput)?;
                    *point = if *flag { p } else { mid(*point, p) };
                    *flag = true;
                    changed = true;
                    for &[x, y] in fans.get(v).ok_or(MeshError::InvalidInput)? {
                        self.work.step()?;
                        pending.push([id, x, y]);
                    }
                }
                if changed {
                    // The search stopped at the first conflict, so check
                    // this triangle again even if only its partner moved.
                    pending.push(ids);
                    break;
                }
            }
        }
        Ok(())
    }
}

#[test]
fn stationary_tiny_face_still_checks_its_second_partner() -> Result<(), MeshError> {
    use super::{Aabb, BTreeMap, Budget, Mesh, Settings, Stop, Work};
    use crate::embedding::Contact;

    // The stationary face has a subnormal squared area. The two larger
    // faces slide in from opposite sides and both cross its interior.
    let s = 1e-80;
    let mut mesh = Mesh::default();
    mesh.vertices.extend([[0.; 3], [s, 0., 0.], [0., s, 0.]]);
    mesh.triangles.push([0, 1, 2]);
    for x in [0.25 * s, 0.6 * s] {
        let v = mesh.vertices.len() as u32;
        mesh.vertices
            .extend([[x, -1., -1.], [x, 1., -1.], [x, 0., 1.]]);
        mesh.triangles.push([v, v + 1, v + 2]);
    }
    let mut original = mesh.vertices.clone();
    let mut fans = vec![Vec::new(); original.len()];
    for (k, &[i, j, h]) in mesh.triangles.iter().enumerate() {
        for [a, b, c] in [[i, j, h], [j, h, i], [h, i, j]] {
            fans[a as usize].push([b, c]);
            if k != 0 {
                original[a as usize][0] = if k == 1 { -s } else { 2. * s };
            }
        }
    }
    assert!(mesh.pair_contact([0, 1, 2], [3, 4, 5])?);
    assert!(mesh.pair_contact([0, 1, 2], [6, 7, 8])?);
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    let mut build = Build {
        fields: &[],
        program: &[],
        work: Work::Shared(&mut budget, &stop),
        domain: Aabb {
            min: [-2.; 3],
            max: [2.; 3],
        },
        settings: Settings {
            tolerance: 1.,
            max_cells: 1,
        },
        mesh,
        index: BTreeMap::new(),
        search: super::Search::new(0),
    };
    build.guard_seams(&original, &[1; 9], &fans)?;
    assert_eq!(build.mesh.self_contact(usize::MAX)?, Contact::Clear);
    Ok(())
}
