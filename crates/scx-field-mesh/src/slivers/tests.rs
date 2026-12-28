// Written for solidcorex.
use super::*;
struct Plane(f64);
impl Field for Plane {
    fn sample(&self, p: Vec3) -> Result<f64, Error> {
        Ok(self.0 * p[2])
    }
    fn sample_with(&self, p: Vec3, b: &mut Budget, s: &Stop) -> Result<f64, Error> {
        s.check().map_err(|_| Error::Cancelled)?;
        b.charge(1).map_err(|_| Error::Limit)?;
        self.sample(p)
    }
    fn gradient_with(&self, p: Vec3, b: &mut Budget, s: &Stop) -> Result<Vec3, Error> {
        self.sample_with(p, b, s)?;
        Ok([0., 0., self.0])
    }
}
fn patch() -> Mesh {
    Mesh {
        vertices: vec![[-1., 0., 0.], [1., 0., 0.], [0., 0.0001, 0.], [0., -1., 0.]],
        triangles: vec![[0, 1, 2], [1, 0, 3]],
        ..Mesh::default()
    }
}
#[test]
fn a_flat_sliver_can_use_its_broad_neighbor() -> Result<(), MeshError> {
    for x in [0., -1., 1.] {
        let mut m = patch();
        m.vertices[2] = [x, 0., 0.];
        let count =
            m.improve_slivers(&Plane(1.), 0.0001, &mut Budget::unlimited(), &Stop::new())?;
        if x == 0. {
            assert_eq!(count, 1);
            for &face in &m.triangles {
                assert!(shape(m.triangle(face)?).is_some_and(|(n, h, _)| n[2] > 0. && h > 0.1));
            }
        } else {
            // Coincident endpoints would leave another zero-area face.
            assert_eq!(count, 0);
            assert_eq!(m.triangles, patch().triangles);
        }
    }
    Ok(())
}

#[test]
fn either_winding_and_field_scale() -> Result<(), MeshError> {
    for s in [1., 1e-12, -1e10] {
        let mut m = patch();
        if s < 0. {
            for t in &mut m.triangles {
                t.swap(0, 1);
            }
        }
        let mut budget = Budget::unlimited();
        let stop = Stop::new();
        assert_eq!(m.improve_slivers(&Plane(s), 0.0001, &mut budget, &stop)?, 1);
        assert_eq!(m.vertices, patch().vertices);
        for &t in &m.triangles {
            assert!(t.contains(&2) && t.contains(&3));
            assert!(shape(m.triangle(t)?).is_some_and(|(n, q, _)| n[2] * s > 0. && q > 0.4));
        }
        assert_eq!(m.improve_slivers(&Plane(s), 0.0001, &mut budget, &stop)?, 0);
    }
    Ok(())
}
#[test]
fn existing_diagonal_bad_incidence_and_field_disagreement() -> Result<(), MeshError> {
    for extra in [[2, 3, 1], [1, 0, 2], [0, 1, 3]] {
        let mut m = patch();
        m.triangles.push(extra);
        assert_eq!(
            m.improve_slivers(&Plane(1.), 0.0001, &mut Budget::unlimited(), &Stop::new())?,
            0
        );
    }
    let mut m = patch();
    for s in [0., -1.] {
        assert_eq!(
            m.improve_slivers(&Plane(s), 0.0001, &mut Budget::unlimited(), &Stop::new())?,
            0
        );
    }
    m.vertices[2][2] = 0.0002;
    assert_eq!(
        m.improve_slivers(&Plane(1.), 0.00001, &mut Budget::unlimited(), &Stop::new())?,
        0
    );
    Ok(())
}
#[test]
fn failure_leaves_the_input_unchanged() -> Result<(), MeshError> {
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    patch().improve_slivers(&Plane(1.), 0.001, &mut budget, &stop)?;
    let mut m = patch();
    let mut short = Budget::new(budget.used() - 1);
    assert!(matches!(
        m.improve_slivers(&Plane(1.), 0.001, &mut short, &stop),
        Err(MeshError::Field(Error::Limit))
    ));
    assert_eq!(m.triangles, patch().triangles);
    stop.set();
    assert!(matches!(
        m.improve_slivers(&Plane(1.), 0.001, &mut budget, &stop),
        Err(MeshError::Field(Error::Cancelled))
    ));
    assert_eq!(m.triangles, patch().triangles);
    Ok(())
}

#[test]
fn shared_diagonal_keeps_closed_links_and_shell() -> Result<(), MeshError> {
    let mut m = patch();
    // Close the convex quadrilateral with a pyramid below the patch.
    m.vertices.push([0., -0.2, -1.]);
    m.triangles
        .extend([[2, 1, 4], [0, 2, 4], [1, 3, 4], [3, 0, 4]]);
    assert!(m.is_closed_preview());
    let vertices = m.vertices.clone();
    assert_eq!(
        m.improve_slivers(&Plane(1.), 0.00001, &mut Budget::unlimited(), &Stop::new())?,
        1
    );
    assert!(m.is_closed_preview());
    assert_eq!(m.self_contact(100)?, crate::embedding::Contact::Clear);
    assert_eq!(m.vertices, vertices);
    Ok(())
}

#[test]
fn later_failure_rolls_back_earlier_edits() -> Result<(), MeshError> {
    let pair = || {
        let mut m = patch();
        m.vertices.extend(
            patch()
                .vertices
                .into_iter()
                .map(|p| offset(p, [1., 0., 0.], 5.)),
        );
        m.triangles.extend([[4, 5, 6], [5, 4, 7]]);
        m
    };
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    assert_eq!(
        pair().improve_slivers(&Plane(1.), 0.0001, &mut budget, &stop)?,
        2
    );
    let mut m = pair();
    let mut short = Budget::new(budget.used() - 1);
    assert!(matches!(
        m.improve_slivers(&Plane(1.), 0.0001, &mut short, &stop),
        Err(MeshError::Field(Error::Limit))
    ));
    assert_eq!(m.triangles, pair().triangles);
    for d in [0., -1., f64::INFINITY, f64::NAN] {
        assert!(matches!(
            m.improve_slivers(&Plane(1.), d, &mut budget, &stop),
            Err(MeshError::InvalidInput)
        ));
    }
    assert_eq!(m.triangles, pair().triangles);
    Ok(())
}

#[test]
fn two_slivers_competing_for_the_same_neighbor() -> Result<(), MeshError> {
    // Both the horizontal and the left sloping edge of [1, 0, 3]
    // can be exchanged. First check each candidate in isolation.
    let wide = [1, 0, 3];
    let horizontal = [0, 1, 2];
    let sloping = [3, 0, 4];
    let improve = |triangles| -> Result<Vec<Face>, MeshError> {
        let mut mesh = patch();
        mesh.vertices.push([-0.5001, -0.5001, 0.]);
        mesh.triangles = triangles;
        let swaps =
            mesh.improve_slivers(&Plane(1.), 0.0001, &mut Budget::unlimited(), &Stop::new())?;
        assert_eq!(swaps, 1);
        Ok(mesh.triangles)
    };
    let alone = improve(vec![horizontal, wide])?;
    assert_eq!(alone, [[0, 3, 2], [3, 1, 2]]);
    assert_eq!(improve(vec![sloping, wide])?, [[3, 1, 4], [1, 0, 4]]);

    // A stable vertex key gives edge [0, 1] priority over [0, 3].
    // The losing triangle and all of its indices stay untouched.
    assert_eq!(
        improve(vec![horizontal, wide, sloping])?,
        [alone[0], alone[1], sloping]
    );
    assert_eq!(
        improve(vec![sloping, wide, horizontal])?,
        [sloping, alone[1], alone[0]]
    );
    Ok(())
}

#[test]
fn queries_are_paid_even_if_the_field_never_charges() {
    struct Free;
    impl Field for Free {
        fn sample(&self, p: Vec3) -> Result<f64, Error> {
            Ok(p[2])
        }
        fn sample_with(&self, p: Vec3, _: &mut Budget, _: &Stop) -> Result<f64, Error> {
            self.sample(p)
        }
        fn gradient_with(&self, _: Vec3, _: &mut Budget, _: &Stop) -> Result<Vec3, Error> {
            Ok([0., 0., 1.])
        }
    }
    let run = |units| {
        let mut m = patch();
        let count = m.improve_slivers(&Free, 0.0001, &mut Budget::new(units), &Stop::new());
        (count, m.triangles)
    };
    // Three walks over two faces, two over the one candidate, then a
    // gradient and four points on two sides for each replacement.
    let units = 3 * 2 + 2 + 2 * (1 + 4 * 2);
    assert!(matches!(run(units), (Ok(1), _)));
    for short in 0..units {
        let (count, triangles) = run(short);
        assert!(matches!(count, Err(MeshError::Field(Error::Limit))));
        assert_eq!(triangles, patch().triangles);
    }
}

#[test]
fn the_gradient_keeps_its_direction_at_every_scale() -> Result<(), MeshError> {
    // The length of [s, 0, s] rounds to s itself at the least double.
    struct Linear(Vec3);
    impl Field for Linear {
        fn sample(&self, p: Vec3) -> Result<f64, Error> {
            Ok(dot(self.0, p))
        }
        fn sample_with(&self, p: Vec3, _: &mut Budget, _: &Stop) -> Result<f64, Error> {
            self.sample(p)
        }
        fn gradient_with(&self, _: Vec3, _: &mut Budget, _: &Stop) -> Result<Vec3, Error> {
            Ok(self.0)
        }
    }
    let least = f64::from_bits(1);
    for s in [1., least, 3. * least, f64::MIN_POSITIVE, 1e300] {
        for (gradient, swaps) in [([s, 0., s], 0), ([0., 0., s], 1)] {
            let field = Linear(gradient);
            // Far enough out that every probe has a sign of its own.
            for side in [-4., 4.] {
                for x in [-1., 1.] {
                    let value = field.sample([x, 0., side]).map_err(MeshError::Field)?;
                    assert!(value * side.signum() > 0.);
                }
            }
            let mut m = patch();
            let count = m.improve_slivers(&field, 4., &mut Budget::unlimited(), &Stop::new())?;
            assert_eq!(count, swaps, "{gradient:?}");
        }
    }
    Ok(())
}

#[test]
fn the_shape_of_a_triangle_does_not_depend_on_its_size() {
    for s in [1., f64::from_bits(1), f64::MIN_POSITIVE, 1e300] {
        let right = [[0.; 3], [s, 0., 0.], [0., s, 0.]];
        assert!(shape(right).is_some_and(|(n, h, longest)| {
            n == [0., 0., 1.] && (h - 0.5).abs() < 1e-12 && longest == 1
        }));
    }
    assert!(shape([[0.; 3]; 3]).is_none());
    assert!(shape([[0.; 3], [f64::NAN, 0., 0.], [0., 1., 0.]]).is_none());
    assert!(shape([[f64::MAX, 0., 0.], [-f64::MAX, 0., 0.], [0., 1., 0.]]).is_none());
}
