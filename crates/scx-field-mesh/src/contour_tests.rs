// Written for solidcorex.
use super::*;
use scx_num::budget::{Budget, Stop};

const DOMAIN: Aabb = Aabb {
    min: [-1.; 3],
    max: [3.; 3],
};
const UNIT: Aabb = Aabb {
    min: [0.; 3],
    max: [1.; 3],
};
const SETTINGS: Settings = Settings {
    tolerance: 1.75,
    max_cells: 73,
};

// One ball about each selected corner. At unit spacing the two radii
// below have identical vertex signs, but opposite signs at saddle centers.
struct Balls {
    mask: u8,
    radius: f64,
}

impl Field for Balls {
    fn sample(&self, p: Vec3) -> Result<f64, Error> {
        Ok((0..8)
            .filter(|i| self.mask & (1 << i) != 0)
            .map(|i| norm(sub(p, corner(i, UNIT))) - self.radius)
            .fold(f64::INFINITY, f64::min))
    }
    fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        stop.check().map_err(|_| Error::Cancelled)?;
        budget.charge(1).map_err(|_| Error::Limit)?;
        self.sample(p)
    }
}

// Audit the triangle complex in isolation. A correct link is necessary,
// but says nothing about unresolved features of the original field.
fn check_links(mesh: Mesh) {
    let complex = Mesh {
        vertices: mesh.vertices,
        triangles: mesh.triangles,
        ..Mesh::default()
    };
    assert!(complex.is_closed_preview());
}

#[test]
fn separate_cycles_and_two_arcs_on_the_same_face() -> Result<(), MeshError> {
    for (radius, triangles) in [(0.375, 24), (0.8, 28)] {
        let balls = Balls {
            mask: 0b1001,
            radius,
        };
        let m = mesh(&balls, DOMAIN, SETTINGS)?;
        assert_eq!(m.vertices.len(), 16);
        assert_eq!(m.triangles.len(), triangles);
        assert!(
            m.unresolved
                .iter()
                .any(|b| b.min == UNIT.min && b.max == UNIT.max)
        );
        assert!(!m.is_closed_preview());
        if radius < 0.5 {
            // The two disjoint fans must not share a vertex or bridge the gap.
            for &tri in &m.triangles {
                let [a, b, c] = m.triangle(tri)?;
                let first = |p: Vec3| p[0] + p[1] < 1.;
                assert!(first(a) == first(b) && first(a) == first(c));
            }
        } else {
            let arc_points: Vec<_> = m.vertices.iter().filter(|p| p[2] == 0.).collect();
            assert_eq!(arc_points.len(), 2);
            for &p in arc_points {
                assert!(balls.sample(p).map_err(MeshError::Field)?.abs() < 1.0e-6);
            }
        }
        check_links(m);
    }
    Ok(())
}

#[test]
fn corner_masks_have_cyclic_links() -> Result<(), MeshError> {
    for mask in 1..=u8::MAX {
        for radius in [0.375, 0.8] {
            let m = mesh(&Balls { mask, radius }, DOMAIN, SETTINGS)?;
            check_links(m);
        }
    }
    Ok(())
}

#[test]
fn shared_arc_limit_and_determinism() -> Result<(), MeshError> {
    let balls = Balls {
        mask: 9,
        radius: 0.8,
    };
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    let m = mesh_with_budget(&balls, DOMAIN, SETTINGS, &mut budget, &stop)?;
    let reference = mesh(&balls, DOMAIN, SETTINGS)?;
    assert_eq!(m.vertices, reference.vertices);
    assert_eq!(m.triangles, reference.triangles);
    // 12 rings assemble after the last arc. Exhaust the budget while
    // bisecting its crossing, not on a lattice edge.
    let mut short = Budget::new(budget.used() - 13);
    assert!(matches!(
        mesh_with_budget(&balls, DOMAIN, SETTINGS, &mut short, &stop),
        Err(MeshError::Field(Error::Limit))
    ));
    Ok(())
}
