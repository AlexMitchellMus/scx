// Written for solidcorex.
//! Optional crease and curvature refinement of closed, indexed field previews.
//! Each incident triangle uses the same proposed point on a crossed edge.
//! An insert may leave the old chord. The input vertices do not move.

use super::{Error, Field, Mesh, MeshError, Vec3, Work, embedding::Contact, norm, sub};
use scx_num::budget::{Budget, Stop};
use std::collections::{BTreeMap, BTreeSet};

mod fit;
mod split;

type Face = [u32; 3];
type Edge = [u32; 2];
type Marks = BTreeMap<Edge, Vec3>;
type Result<T> = std::result::Result<T, MeshError>;

fn edge(i: u32, j: u32) -> Edge {
    [i.min(j), i.max(j)]
}

fn sides([a, b, c]: Face) -> [Edge; 3] {
    [edge(a, b), edge(b, c), edge(c, a)]
}

fn dot([x, y, z]: Vec3, [a, b, c]: Vec3) -> f64 {
    x * a + y * b + z * c
}

// The size of a face, as a power of two. Dividing by it is exact unless a
// component is so much smaller than the largest that it leaves the normal
// doubles. The products for a well-shaped face then neither vanish nor
// overflow because of its size.
fn size([a, b, c]: [Vec3; 3]) -> f64 {
    let max = [sub(b, a), sub(c, b), sub(a, c)]
        .into_iter()
        .flatten()
        .map(f64::abs)
        .fold(0., f64::max);
    f64::from_bits(max.to_bits() & (0x7ff << 52)).max(f64::MIN_POSITIVE)
}

fn over(v: Vec3, size: f64) -> Vec3 {
    v.map(|x| x / size)
}

fn normal([a, b, c]: [Vec3; 3], size: f64) -> Vec3 {
    let [x, y, z] = over(sub(b, a), size);
    let [u, v, w] = over(sub(c, a), size);
    [y * w - z * v, z * u - x * w, x * v - y * u]
}

fn unit(v: Vec3) -> Option<Vec3> {
    let h = norm(v);
    h.is_normal().then(|| v.map(|x| x / h))
}

struct Pass<'a, 'b> {
    field: &'a dyn Field,
    work: Work<'b>,
    probe: f64,
}

/// Insert shared points where the field's endpoint tangent planes indicate
/// a fold, then triangulate across the new crease. Requires a stable,
/// budget-aware field (negative inside) and an indexed closed preview with
/// no unresolved cells. Only the output has to pass the contact sweep.
///
/// `probe` is a positive distance in model units. Set it small enough to
/// distinguish nearby sheets. It also sets the finite difference scale.
/// The requested triangle cap includes the original faces. The pass can
/// return unchanged geometry if no candidates survive the local tests.
///
/// The output passes the indexed link and self-contact checks. Four
/// two-sided sign probes per affected triangle screen local edits. This
/// cannot prove correspondence to the field, preserve features omitted
/// from the input, or guarantee the accuracy of a crease or a tip.
///
/// # Errors
///
/// Invalid inputs, a failed provider call, work or triangle limits,
/// cancellation and a failed final audit discard the complete result.
pub fn refine_with_budget(
    field: &dyn Field,
    input: &Mesh,
    probe: f64,
    max_triangles: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh> {
    refine(field, input, probe, max_triangles, budget, stop, Kind::Fold)
}

/// Split smooth chords whose projected midpoint moves by more than one
/// fifth of `probe`. Both incident faces share the new vertex. A single
/// pass only considers edges present in the input. Existing vertices
/// stay fixed. Use [`refine_with_budget`] separately for sharp folds.
///
/// The stable field must be negative inside. Supply a closed indexed
/// preview without unresolved cells, a positive sign probe distance in
/// model units and an inclusive triangle cap. Nearly parallel endpoint
/// normals and a bracketed sign change are local evidence of curvature,
/// not an error bound. Small features can still escape detection.
///
/// # Errors
///
/// Invalid input, provider failures, cancellation, exhausted work or
/// triangle limits and failed final closure or contact checks discard
/// the entire result.
pub fn refine_chords_with_budget(
    field: &dyn Field,
    input: &Mesh,
    probe: f64,
    max_triangles: usize,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mesh> {
    refine(
        field,
        input,
        probe,
        max_triangles,
        budget,
        stop,
        Kind::Chord,
    )
}

#[derive(Clone, Copy)]
enum Kind {
    Fold,
    Chord,
}

fn refine(
    field: &dyn Field,
    input: &Mesh,
    probe: f64,
    max_triangles: usize,
    budget: &mut Budget,
    stop: &Stop,
    kind: Kind,
) -> Result<Mesh> {
    let mut pass = Pass {
        field,
        work: Work::Shared(budget, stop),
        probe,
    };
    pass.work.poll()?;
    if !probe.is_normal() || probe <= 0. || max_triangles == 0 {
        return Err(MeshError::InvalidInput);
    }
    if input.triangles.len() > max_triangles {
        return Err(MeshError::Budget);
    }
    input.check_closed(&mut pass.work)?;
    let mut marks = pass.candidates(input, kind)?;
    pass.screen(&input.triangles, &mut marks, |pass, ids, marks| {
        let before = input.triangle(ids)?;
        pass.accept(before, &split::children(ids, before, marks))
    })?;
    // Every inserted point splits two face sides. Each such side adds
    // exactly one triangle, even when all three sides of a face split.
    if marks.len() > (max_triangles - input.triangles.len()) / 2 {
        return Err(MeshError::Budget);
    }
    let output = pass.emit(input, &marks)?;
    output.check_closed(&mut pass.work)?;
    if output.contacts(usize::MAX, &mut pass.work)? != Contact::Clear {
        return Err(MeshError::Field(Error::Unknown));
    }
    pass.work.poll()?;
    Ok(output)
}

impl Pass<'_, '_> {
    fn candidates(&mut self, input: &Mesh, kind: Kind) -> Result<Marks> {
        let mut normals = Vec::with_capacity(input.vertices.len());
        for &p in &input.vertices {
            self.work.step()?;
            normals.push(self.direction(p)?);
        }
        let mut marks = Marks::new();
        for &[a, b, c] in &input.triangles {
            self.work.step()?;
            for (i, j) in [(a, b), (b, c), (c, a)] {
                // A closed oriented input uses each direction once.
                if i >= j {
                    continue;
                }
                let at = |k: u32| {
                    let p = input
                        .vertices
                        .get(k as usize)
                        .ok_or(MeshError::InvalidInput)?;
                    let n = normals.get(k as usize).ok_or(MeshError::InvalidInput)?;
                    Ok::<_, MeshError>((*p, *n))
                };
                let ((p, Some(g)), (q, Some(h))) = (at(i)?, at(j)?) else {
                    continue;
                };
                let point = match kind {
                    Kind::Fold => self.propose(p, q, g, h)?,
                    Kind::Chord => self.chord(p, q, g, h)?,
                };
                if let Some(x) = point {
                    marks.insert([i, j], x);
                }
            }
        }
        Ok(marks)
    }

    fn screen(
        &mut self,
        triangles: &[Face],
        marks: &mut Marks,
        mut accept: impl FnMut(&mut Self, Face, &Marks) -> Result<bool>,
    ) -> Result<()> {
        if marks.is_empty() {
            return Ok(());
        }
        // Each marked edge has two incident faces on a closed input.
        let mut incident = BTreeMap::<Edge, Vec<usize>>::new();
        let mut pending = BTreeSet::new();
        for (i, &face) in triangles.iter().enumerate() {
            self.work.step()?;
            for key in sides(face) {
                if marks.contains_key(&key) {
                    incident.entry(key).or_default().push(i);
                    pending.insert(i);
                }
            }
        }
        // All faces in a round see the same marks. Only a lost cut on
        // the face itself can change its children. Every further round
        // consumes at least one mark, and each face can lose at most three.
        while !pending.is_empty() {
            let mut remove = BTreeSet::new();
            for i in std::mem::take(&mut pending) {
                self.work.step()?;
                let &ids = triangles.get(i).ok_or(MeshError::InvalidInput)?;
                let keys = sides(ids);
                if !keys.iter().any(|k| marks.contains_key(k)) {
                    continue;
                }
                if !accept(self, ids, marks)? {
                    remove.extend(keys);
                }
            }
            for k in remove {
                self.work.step()?;
                if marks.remove(&k).is_some() {
                    let pair = incident.remove(&k).ok_or(MeshError::InvalidInput)?;
                    pending.extend(pair);
                }
            }
        }
        Ok(())
    }

    fn emit(&mut self, input: &Mesh, marks: &Marks) -> Result<Mesh> {
        let mut result = Mesh {
            visited_cells: input.visited_cells,
            ..Mesh::default()
        };
        for &p in &input.vertices {
            self.work.step()?;
            result.vertices.push(p);
        }
        let mut ids = BTreeMap::new();
        for (&key, &p) in marks {
            self.work.step()?;
            let id = u32::try_from(result.vertices.len()).map_err(|_| MeshError::Budget)?;
            ids.insert(key, id);
            result.vertices.push(p);
        }
        for &face in &input.triangles {
            self.work.step()?;
            if !sides(face).iter().any(|k| marks.contains_key(k)) {
                result.triangles.push(face);
                continue;
            }
            let id = |v: split::Vertex| {
                let [i, j] = v.key;
                if i == j {
                    Ok(i)
                } else {
                    ids.get(&v.key).copied().ok_or(MeshError::InvalidInput)
                }
            };
            for [a, b, c] in split::children(face, input.triangle(face)?, marks) {
                result.triangles.push([id(a)?, id(b)?, id(c)?]);
            }
        }
        Ok(result)
    }
}

#[cfg(test)]
mod tests;
