// Written for solidcorex.
use super::refine_with_budget;
use crate::{Mesh, MeshError};
use scx_field::{Error, Field, Vec3, charge};
use scx_num::budget::{Budget, Stop};

const PROBE: f64 = 0.05;
const CAP: usize = 512;

// A prism with a ridge (negative slope), a valley or a flat roof.
// The input spans the two roof planes by a chord from x = 1 to x = -1.
struct Roof {
    apex: f64,
    slope: f64,
}

impl Roof {
    fn height(&self, x: f64) -> f64 {
        self.slope * (x - self.apex).abs()
    }

    fn prism(&self) -> Mesh {
        let mut m = Mesh {
            visited_cells: 17,
            ..Mesh::default()
        };
        for z in -3..=3 {
            let z = f64::from(z);
            m.vertices.extend([[-2., -3., z], [2., -3., z]]);
            for x in [2., 1., -1., -2.] {
                m.vertices.push([x, self.height(x), z]);
            }
        }
        for i in 0..6 {
            let j = (i + 1) % 6;
            for ring in 0..6 {
                let (a, b) = (6 * ring + i, 6 * ring + j);
                m.triangles.extend([[a, b, b + 6], [a, b + 6, a + 6]]);
            }
            m.triangles.push([42, j, i]);
            m.triangles.push([43, i + 36, j + 36]);
        }
        m.vertices.extend([[0., -2., -3.], [0., -2., 3.]]);
        m
    }

    fn refine(&self, m: &Mesh, cap: usize, budget: &mut Budget) -> Result<Mesh, MeshError> {
        refine_with_budget(self, m, PROBE, cap, budget, &Stop::new())
    }
}

impl Field for Roof {
    fn sample(&self, _: Vec3) -> Result<f64, Error> {
        Err(Error::Defect) // Unmetered queries must not be used.
    }

    fn sample_with(&self, [x, y, z]: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        charge(budget, stop, 1)?;
        Ok((x.abs() - 2.)
            .max(-3. - y)
            .max(y - self.height(x))
            .max(z.abs() - 3.))
    }
}

#[test]
fn ridge_and_valley_share_a_seam_between_the_two_planes() -> Result<(), MeshError> {
    for slope in [-0.5, 0.5] {
        for apex in [-0.25, 0., 0.25] {
            let roof = Roof { apex, slope };
            let input = roof.prism();
            assert!(input.is_closed_preview());
            let m = roof.refine(&input, CAP, &mut Budget::unlimited())?;
            assert!(m.vertices.starts_with(&input.vertices));
            assert_eq!(m.visited_cells, input.visited_cells);
            assert_eq!(
                m.triangles.len() - input.triangles.len(),
                2 * (m.vertices.len() - input.vertices.len())
            );
            // This also rejects cracks, pinched links and self-contact.
            let shells = m.shell_orientations(1_000_000)?;
            assert_eq!(shells.len(), 1);
            assert!(shells.iter().all(|s| s.outward));

            // Away from the caps the crease is the line (apex, 0, z).
            // Each side must cover the whole middle strip, with opposite
            // edge directions. Isolated correct vertices are insufficient.
            let on_seam = |[x, y, _]: Vec3| (x - apex).abs() < 1e-4 && y.abs() < 1e-4;
            let (mut left, mut right) = (0., 0.);
            for &ids in &m.triangles {
                let [a, b, c] = m.triangle(ids)?;
                for (p, q, [x, y, _]) in [(a, b, c), (b, c, a), (c, a, b)] {
                    if !on_seam(p) || !on_seam(q) {
                        continue;
                    }
                    let dz = q[2].clamp(-1., 1.) - p[2].clamp(-1., 1.);
                    if dz != 0. {
                        assert!((x - apex) * dz > 0.);
                        assert!((y - roof.height(x)).abs() < 1e-4);
                        if dz > 0. {
                            right += dz;
                        } else {
                            left -= dz;
                        }
                    }
                }
            }
            for span in [left, right] {
                assert!((span - 2.).abs() < 1e-4, "{apex} {slope} {span}");
            }
        }
    }
    Ok(())
}

#[test]
fn flat_roof_is_unchanged_but_overlapping_shells_are_rejected() -> Result<(), MeshError> {
    let roof = Roof {
        apex: 0.,
        slope: 0.,
    };
    let mut m = roof.prism();
    let clean = roof.refine(&m, m.triangles.len(), &mut Budget::unlimited())?;
    assert_eq!(clean.vertices, m.vertices);
    assert_eq!(clean.triangles, m.triangles);

    let offset = u32::try_from(m.vertices.len()).map_err(|_| MeshError::Budget)?;
    let other = roof.prism();
    m.vertices.extend(other.vertices);
    m.triangles
        .extend(other.triangles.into_iter().map(|t| t.map(|i| i + offset)));
    assert!(m.is_closed_preview());
    assert!(matches!(
        roof.refine(&m, CAP, &mut Budget::unlimited()),
        Err(MeshError::Field(Error::Unknown))
    ));
    Ok(())
}

#[test]
fn refinement_charges_the_full_pass_and_counts_both_sides_of_a_split() -> Result<(), MeshError> {
    let roof = Roof {
        apex: 0.,
        slope: -0.5,
    };
    let m = roof.prism();
    let mut budget = Budget::unlimited();
    let n = roof.refine(&m, CAP, &mut budget)?.triangles.len();
    assert!(n > m.triangles.len());
    let mut exact = Budget::new(budget.used());
    assert_eq!(roof.refine(&m, n, &mut exact)?.triangles.len(), n);
    assert_eq!(exact.remaining(), 0);
    assert!(matches!(
        roof.refine(&m, n, &mut Budget::new(budget.used() - 1)),
        Err(MeshError::Field(Error::Limit))
    ));
    for cap in [m.triangles.len() - 1, n - 1] {
        assert!(matches!(
            roof.refine(&m, cap, &mut Budget::unlimited()),
            Err(MeshError::Budget)
        ));
    }
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        refine_with_budget(&roof, &m, PROBE, CAP, &mut Budget::unlimited(), &stop),
        Err(MeshError::Field(Error::Cancelled))
    ));
    Ok(())
}

#[test]
fn invalid_probes_and_open_input_are_rejected() {
    let roof = Roof {
        apex: 0.,
        slope: 0.5,
    };
    let mut m = roof.prism();
    for probe in [0., -PROBE, f64::INFINITY, f64::NAN] {
        assert!(matches!(
            refine_with_budget(
                &roof,
                &m,
                probe,
                CAP,
                &mut Budget::unlimited(),
                &Stop::new()
            ),
            Err(MeshError::InvalidInput)
        ));
    }
    m.triangles.truncate(m.triangles.len() - 1);
    assert!(matches!(
        roof.refine(&m, CAP, &mut Budget::unlimited()),
        Err(MeshError::Field(Error::Unknown))
    ));
}

#[test]
fn provider_failure_does_not_fall_back_to_the_input() {
    struct Broken(Result<f64, Error>);
    impl Field for Broken {
        fn sample(&self, _: Vec3) -> Result<f64, Error> {
            Err(Error::Defect)
        }
        fn sample_with(&self, _: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
            charge(budget, stop, 1)?;
            self.0
        }
    }
    let roof = Roof {
        apex: 0.,
        slope: -0.5,
    };
    let input = roof.prism();
    let run = |r| {
        refine_with_budget(
            &Broken(r),
            &input,
            PROBE,
            CAP,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    assert!(matches!(run(Ok(f64::NAN)), Err(MeshError::InvalidInput)));
    assert!(matches!(
        run(Err(Error::Unknown)),
        Err(MeshError::Field(Error::Unknown))
    ));
}

#[test]
fn a_two_cut_face_uses_the_diagonal_that_keeps_its_orientation() {
    use super::{Marks, normal, split, unit};

    let face = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]];
    // The rounder pair would have a child pointing almost sideways
    // (cosine 0.032) or backwards. The other diagonal avoids both.
    for y in [0.20, 0.22] {
        let marks = Marks::from([([0, 1], [0.6, y, 0.25]), ([1, 2], [0.7, 0.25, -0.2])]);
        for ids in [[0, 1, 2], [1, 2, 0], [2, 0, 1]] {
            let children = split::children(ids, ids.map(|i| face[i as usize]), &marks);
            assert_eq!(children.len(), 3);
            for tri in children {
                let n = normal(tri.map(|v| v.p));
                assert!(unit(n).is_some_and(|[_, _, z]| z > 0.05));
            }
        }
    }
}

#[test]
fn all_cut_patterns_preserve_the_oriented_boundary() {
    use super::{Marks, sides, split};
    use std::collections::BTreeMap;
    let ids = [0, 1, 2];
    let p = [[0., 0., 0.], [2., 0., 0.], [0., 2., 0.]];
    let mid = [[1., 0., 0.], [1., 1., 0.], [0., 1., 0.]];
    let arc = |map: &mut BTreeMap<_, i32>, a, b| {
        *map.entry((a, b)).or_default() += 1;
    };
    for mask in 0u32..8 {
        let mut marks = Marks::new();
        let mut expected = BTreeMap::new();
        for (i, ((a, b), m)) in [(0, 1), (1, 2), (2, 0)].into_iter().zip(mid).enumerate() {
            let key = super::edge(a, b);
            if mask & (1 << i) != 0 {
                marks.insert(key, m);
                arc(&mut expected, [a, a], key);
                arc(&mut expected, key, [b, b]);
            } else {
                arc(&mut expected, [a, a], [b, b]);
            }
        }
        let children = split::children(ids, p, &marks);
        assert_eq!(children.len(), marks.len() + 1);
        let mut actual = BTreeMap::new();
        for t in children {
            assert!(super::normal(t.map(|v| v.p))[2] > 0.);
            let [a, b, c] = t.map(|v| v.key);
            for (u, v) in [(a, b), (b, c), (c, a)] {
                if actual.remove(&(v, u)).is_none() {
                    arc(&mut actual, u, v);
                }
            }
        }
        assert_eq!(actual, expected, "{mask}");
        assert_eq!(
            sides(ids)
                .into_iter()
                .filter(|k| marks.contains_key(k))
                .count(),
            marks.len()
        );
    }
}

#[test]
fn a_long_removal_chain_only_rechecks_its_front() -> Result<(), MeshError> {
    use super::{Marks, Pass, Work};
    use std::collections::BTreeMap;
    // Consecutive triangles in a zigzag strip share [i+1, i+2].
    // Isolate scheduling from floating-point fitting. The local screen
    // rejects a split when the cut on its left has disappeared.
    let mut triangles = Vec::new();
    let mut marks = Marks::new();
    for i in 0..=40 {
        let mut face = [i, i + 1, i + 2];
        if i % 2 == 1 {
            face.reverse();
        }
        triangles.push(face);
        if i != 0 {
            marks.insert([i, i + 1], [0.; 3]);
        }
    }
    // An unrelated pair stays valid throughout all forty rounds.
    triangles.extend([[50, 51, 52], [53, 52, 51]]);
    marks.insert([51, 52], [0.; 3]);
    let mut visits = BTreeMap::new();
    let roof = Roof {
        apex: 0.,
        slope: 0.,
    };
    let mut budget = Budget::unlimited();
    let mut pass = Pass {
        field: &roof,
        probe: PROBE,
        work: Work::Shared(&mut budget, &Stop::new()),
    };
    pass.screen(&triangles, &mut marks, |_, [a, b, c], current| {
        let i = a.min(b).min(c);
        *visits.entry(i).or_insert(0) += 1;
        Ok(i >= 50 || current.contains_key(&[i, i + 1]))
    })?;
    assert_eq!(marks.into_keys().collect::<Vec<_>>(), [[51, 52]]);
    assert_eq!(visits.len(), 43);
    for (i, count) in visits {
        assert_eq!(count, if (1..40).contains(&i) { 2 } else { 1 });
    }
    Ok(())
}
