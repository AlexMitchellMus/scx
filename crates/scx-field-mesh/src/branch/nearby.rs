// Written for solidcorex.
//! Broad phase for local fit repairs. Branch triangles already follow
//! octree cell order. Keep that order and enclose consecutive runs.
use super::{Aabb, Mesh, MeshError, Vec3, Work};

type Tri = [u32; 3];
// The block width trades tree storage for leaf tests, with no effect
// on candidate order or the contact predicate.
const BLOCK: usize = 4;

fn enclose(a: Aabb, b: Aabb) -> Aabb {
    let mut merged = a;
    for (v, x) in merged.min.iter_mut().zip(b.min) {
        *v = v.min(x);
    }
    for (v, x) in merged.max.iter_mut().zip(b.max) {
        *v = v.max(x);
    }
    merged
}
fn bounds(points: [Vec3; 3]) -> Aabb {
    let [a, b, c] = points;
    let mut min = a;
    let mut max = a;
    for ((lo, hi), (p, q)) in min.iter_mut().zip(&mut max).zip(b.into_iter().zip(c)) {
        *lo = lo.min(p).min(q);
        *hi = hi.max(p).max(q);
    }
    Aabb { min, max }
}
fn overlaps(a: Aabb, b: Aabb) -> bool {
    a.min.into_iter().zip(b.max).all(|(x, y)| x <= y)
        && b.min.into_iter().zip(a.max).all(|(x, y)| x <= y)
}

// Preorder, with a skip link past each subtree, including the leaves.
struct Node {
    bounds: Aabb,
    end: usize,
    first: usize,
}
pub(super) struct Tree(Vec<Node>);
impl Tree {
    pub(super) fn build(
        mesh: &Mesh,
        original: &[Vec3],
        work: &mut Work,
    ) -> Result<Self, MeshError> {
        let mut tree = Self(Vec::new());
        tree.cover(mesh, original, 0, mesh.triangles.len(), work)?;
        Ok(tree)
    }

    fn cover(
        &mut self,
        mesh: &Mesh,
        original: &[Vec3],
        first: usize,
        count: usize,
        work: &mut Work,
    ) -> Result<Aabb, MeshError> {
        work.step()?;
        let index = self.0.len();
        let mut bound = Aabb {
            min: [f64::INFINITY; 3],
            max: [f64::NEG_INFINITY; 3],
        };
        self.0.push(Node {
            bounds: bound,
            first,
            end: 0,
        });
        if count > BLOCK {
            let half = count / 2;
            bound = enclose(
                self.cover(mesh, original, first, half, work)?,
                self.cover(mesh, original, first + half, count - half, work)?,
            );
        } else {
            // Every later rollback is on a segment between these endpoints.
            for &ids in mesh
                .triangles
                .get(first..first + count)
                .ok_or(MeshError::InvalidInput)?
            {
                work.step()?;
                bound = enclose(bound, bounds(mesh.triangle(ids)?));
                for i in ids {
                    let p = *original.get(i as usize).ok_or(MeshError::InvalidInput)?;
                    bound = enclose(bound, Aabb { min: p, max: p });
                }
            }
        }
        let end = self.0.len();
        *self.0.get_mut(index).ok_or(MeshError::InvalidInput)? = Node {
            bounds: bound,
            first,
            end,
        };
        Ok(bound)
    }

    // Find the first conflict which can still be repaired. Pre-existing
    // contacts between unmodified triangles must not hide later pairs.
    pub(super) fn first(
        &self,
        mesh: &Mesh,
        ids: Tri,
        first: usize,
        original: &[Vec3],
        work: &mut Work,
    ) -> Result<Option<Tri>, MeshError> {
        let q = bounds(mesh.triangle(ids)?);
        let mut i = 0;
        while let Some(node) = self.0.get(i) {
            work.step()?;
            i += 1;
            // Runs are contiguous. The next subtree begins immediately
            // after the last triangle covered by this node.
            if self.0.get(node.end).is_some_and(|next| next.first <= first)
                || !overlaps(q, node.bounds)
            {
                i = node.end;
            } else if i == node.end {
                let limit = self.0.get(i).map_or(mesh.triangles.len(), |n| n.first);
                for &other in mesh
                    .triangles
                    .get(node.first.max(first)..limit)
                    .ok_or(MeshError::InvalidInput)?
                {
                    work.step()?;
                    if (first == 0 && ids.into_iter().all(|id| other.contains(&id)))
                        || !overlaps(q, bounds(mesh.triangle(other)?))
                    {
                        continue;
                    }
                    if mesh.pair_contact(ids, other)?
                        && ids
                            .into_iter()
                            .chain(other)
                            .any(|id| mesh.vertices.get(id as usize) != original.get(id as usize))
                    {
                        return Ok(Some(other));
                    }
                }
            }
        }
        Ok(None)
    }
}

#[test]
fn rollback_can_expose_a_partner_in_another_subtree() -> Result<(), MeshError> {
    use super::{Budget, Error, Stop};
    let mut mesh = Mesh::default();
    let first = [0, 1, 2];
    mesh.vertices
        .extend([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]]);
    mesh.triangles.push(first);
    // One pre-existing crossing, several distant triangles and a final
    // moving triangle ending at x=2. Its midpoint intersects the first.
    for x in [0.25, 3., 4., 5., 6., 7., 8., 2.] {
        let v = mesh.vertices.len() as u32;
        mesh.vertices
            .extend([[x, 0.1, -1.], [x, 0.1, 1.], [x, 0.6, 0.]]);
        mesh.triangles.push([v, v + 1, v + 2]);
    }
    let mut original = mesh.vertices.clone();
    for p in original.iter_mut().rev().take(3) {
        p[0] = -1.;
    }
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    let mut work = Work::Shared(&mut budget, &stop);
    let tree = Tree::build(&mesh, &original, &mut work)?;
    assert_eq!(tree.first(&mesh, first, 1, &original, &mut work)?, None);
    for p in mesh.vertices.iter_mut().rev().take(3) {
        p[0] = 0.5;
    }
    assert_eq!(
        tree.first(&mesh, first, 1, &original, &mut work)?,
        mesh.triangles.last().copied()
    );
    let mut short = Budget::new(1);
    assert!(matches!(
        tree.first(
            &mesh,
            first,
            1,
            &original,
            &mut Work::Shared(&mut short, &stop)
        ),
        Err(MeshError::Field(Error::Limit))
    ));
    stop.set();
    assert!(matches!(
        tree.first(&mesh, first, 1, &original, &mut work),
        Err(MeshError::Field(Error::Cancelled))
    ));
    Ok(())
}
