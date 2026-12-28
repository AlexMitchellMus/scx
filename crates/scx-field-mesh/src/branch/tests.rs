// Written for solidcorex. Apache-2.0.
use super::*;
use crate::embedding::Contact;
use Op::{Difference as Minus, Field as F, Intersection as And, Union as Or};
use scx_field::{Interval, Sphere, charge};

const DOMAIN: Aabb = Aabb {
    min: [-1.; 3],
    max: [1.; 3],
};
const SETTINGS: Settings = Settings {
    tolerance: 0.5,
    max_cells: 1000,
};

struct Plane(usize, f64, f64);

impl Field for Plane {
    fn sample(&self, p: Vec3) -> Result<f64, Error> {
        Ok((p.get(self.0).ok_or(Error::Invalid)? - self.1) * self.2)
    }

    fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        charge(budget, stop, 1)?;
        self.sample(p)
    }

    fn bounds_with(&self, b: Aabb, budget: &mut Budget, stop: &Stop) -> Result<Interval, Error> {
        charge(budget, stop, 1)?;
        let a = self.sample(b.min)?;
        let z = self.sample(b.max)?;
        Ok(Interval {
            lo: a.min(z).next_down(),
            hi: a.max(z).next_up(),
        })
    }
}

const PLANES: [Plane; 8] = [
    Plane(0, -0.73, -1.),
    Plane(0, 0.55, 1.),
    Plane(1, -0.39, -1.),
    Plane(1, 0.66, 1.),
    Plane(2, -0.42, -1.),
    Plane(2, 0.28, 1.),
    Plane(0, 0.12, -1.),
    Plane(1, 0.07, -1.),
];
const BLOCK: [Op; 11] = [F(0), F(1), And, F(2), F(3), And, And, F(4), F(5), And, And];

fn shape(notch: bool, budget: &mut Budget) -> Result<Mesh, MeshError> {
    let mut program = BLOCK.to_vec();
    let mut fields: Vec<&dyn Field> = PLANES.iter().map(|p| p as &dyn Field).collect();
    if notch {
        program.extend([F(6), F(7), And, Minus]);
    } else {
        fields.truncate(6);
    }
    mesh_with_budget(&fields, &program, DOMAIN, SETTINGS, budget, &Stop::new())
}

fn measures(mesh: &Mesh) -> Result<(f64, f64), MeshError> {
    let mut area = 0.;
    let mut volume = 0.;
    for &ids in &mesh.triangles {
        let [a, b, c] = mesh.triangle(ids)?;
        let [x, y, z] = sub(b, a);
        let [u, v, w] = sub(c, a);
        let n = [y * w - z * v, z * u - x * w, x * v - y * u];
        area += 0.5 * norm(n);
        volume += a.into_iter().zip(n).map(|(p, q)| p * q).sum::<f64>() / 6.;
    }
    Ok((volume, area))
}

#[test]
fn convex_and_reentrant_corners_are_shared_and_outward() -> Result<(), MeshError> {
    for notch in [false, true] {
        let mut budget = Budget::unlimited();
        let mesh = shape(notch, &mut budget)?;
        let (volume, area) = measures(&mesh)?;
        let top = 1.28 * 1.05 - if notch { 0.43 * 0.59 } else { 0. };
        assert!((volume - top * 0.7).abs() < 1e-12, "{volume}");
        assert!(
            (area - 2. * (top + 0.7 * (1.28 + 1.05))).abs() < 1e-12,
            "{area}"
        );
        let (x, y) = if notch { (0.12, 0.07) } else { (0.55, 0.66) };
        for z in [-0.42, 0.28] {
            assert_eq!(
                mesh.vertices
                    .iter()
                    .filter(|&&p| norm(sub(p, [x, y, z])) < 1e-12)
                    .count(),
                1
            );
        }
        assert!(
            mesh.is_closed_preview(),
            "{} unresolved",
            mesh.unresolved.len()
        );
        assert!(matches!(mesh.self_contact(1_000_000)?, Contact::Clear));
        assert_eq!(budget.used(), if notch { 32_960 } else { 27_688 });
    }
    Ok(())
}

#[test]
fn union_and_intersection_of_balls_use_common_circle_vertices() -> Result<(), MeshError> {
    let a = Sphere {
        center: [-0.24, 0.02, -0.03],
        radius: 0.49,
    };
    let b = Sphere {
        center: [0.26, 0.02, -0.03],
        radius: 0.49,
    };
    for op in [And, Or, Minus] {
        let mesh = mesh_with_budget(
            &[&a, &b],
            &[F(0), F(1), op],
            DOMAIN,
            SETTINGS,
            &mut Budget::unlimited(),
            &Stop::new(),
        )?;
        assert!(
            mesh.vertices
                .iter()
                .any(|&p| a.sample(p).is_ok_and(|v| v.abs() < 0.05)
                    && b.sample(p).is_ok_and(|v| v.abs() < 0.05))
        );
        assert!(measures(&mesh)?.0 > 0.);
    }
    Ok(())
}

#[test]
fn repeated_field_and_exact_grid_plane_are_well_defined() -> Result<(), MeshError> {
    let ball = Sphere {
        center: [0.04, -0.013, 0.1],
        radius: 0.73,
    };
    let plane = Plane(0, 0., 1.);
    let fields: [&dyn Field; 2] = [&ball, &plane];
    let go = |ops: &[Op]| {
        mesh_with_budget(
            &fields,
            ops,
            DOMAIN,
            SETTINGS,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    let one = go(&[F(0), F(1), And])?;
    let two = go(&[F(0), F(0), Or, F(1), And])?;
    assert_eq!(one.vertices, two.vertices);
    assert_eq!(one.triangles, two.triangles);
    assert!(one.vertices.iter().all(|p| p[0] <= 0.));
    assert!(one.vertices.iter().any(|p| p[0] == 0.));
    Ok(())
}

#[test]
fn no_shape_returns_on_cancellation_or_insufficient_work() -> Result<(), MeshError> {
    struct Interrupt;
    impl Field for Interrupt {
        fn sample(&self, _: Vec3) -> Result<f64, Error> {
            Err(Error::Defect)
        }
        fn sample_with(&self, _: Vec3, _: &mut Budget, stop: &Stop) -> Result<f64, Error> {
            stop.set();
            Ok(1.)
        }
    }
    let mut counted = Budget::unlimited();
    let first = shape(true, &mut counted)?;
    let mut exact = Budget::new(counted.used());
    let second = shape(true, &mut exact)?;
    assert_eq!(exact.remaining(), 0);
    assert_eq!(first.vertices, second.vertices);
    assert_eq!(first.triangles, second.triangles);
    for limit in [0, 1, 300, counted.used() - 1] {
        let mut short = Budget::new(limit);
        assert!(matches!(
            shape(true, &mut short),
            Err(MeshError::Field(Error::Limit))
        ));
        assert_eq!(short.used(), limit + 1);
    }
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    for _ in 0..2 {
        assert!(matches!(
            mesh_with_budget(&[&Interrupt], &[F(0)], DOMAIN, SETTINGS, &mut budget, &stop),
            Err(MeshError::Field(Error::Cancelled))
        ));
    }
    Ok(())
}

#[test]
fn validate_before_calling_unknown_providers() {
    struct Broken;
    impl Field for Broken {
        fn sample(&self, _: Vec3) -> Result<f64, Error> {
            Err(Error::Defect)
        }
        fn bounds_with(&self, _: Aabb, _: &mut Budget, _: &Stop) -> Result<Interval, Error> {
            Err(Error::Missing)
        }
    }
    let build = |fields: &[&dyn Field], ops: &[Op]| {
        mesh_with_budget(
            fields,
            ops,
            DOMAIN,
            SETTINGS,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    for p in [
        &[][..],
        &[F(1)],
        &[F(0), Minus],
        &[F(0), F(0)],
        &[F(0); 256],
    ] {
        assert!(matches!(build(&[&Broken], p), Err(MeshError::InvalidInput)));
    }
    assert!(matches!(
        build(&[&Broken, &Broken], &[F(0)]),
        Err(MeshError::InvalidInput)
    ));
    assert!(matches!(
        build(&[&Broken], &[F(0)]),
        Err(MeshError::Field(Error::Missing))
    ));
    let plane = Plane(0, 0.2, 1.);
    assert!(matches!(
        build(&[&plane], &[F(0)]),
        Err(MeshError::IncompleteEdge)
    ));
    let ball = Sphere {
        center: [0.; 3],
        radius: 0.6,
    };
    assert!(matches!(
        build(&[&ball, &Plane(0, 0., 0.)], &[F(0), F(1), Or]),
        Err(MeshError::Field(Error::Unsupported))
    ));
    let limited = Settings {
        max_cells: 1,
        ..SETTINGS
    };
    assert!(matches!(
        mesh_with_budget(
            &[&ball],
            &[F(0)],
            DOMAIN,
            limited,
            &mut Budget::unlimited(),
            &Stop::new()
        ),
        Err(MeshError::Budget)
    ));
}

#[test]
fn unresolved_subcell_sphere_is_not_silently_excluded() -> Result<(), MeshError> {
    let ball = Sphere {
        center: [0.1; 3],
        radius: 0.01,
    };
    let mesh = mesh_with_budget(
        &[&ball],
        &[F(0)],
        DOMAIN,
        SETTINGS,
        &mut Budget::unlimited(),
        &Stop::new(),
    )?;
    assert!(mesh.triangles.is_empty());
    assert_eq!(mesh.unresolved.len(), 1);
    assert!(!mesh.is_closed_preview());
    Ok(())
}

#[test]
fn fitting_reduces_radial_error_without_changing_topology() -> Result<(), MeshError> {
    let ball = Sphere {
        center: [-0.24, 0.02, -0.03],
        radius: 0.49,
    };
    let fields: [&dyn Field; 1] = [&ball];
    let stop = Stop::new();
    let raw = mesh_with_budget(
        &fields,
        &[F(0)],
        DOMAIN,
        SETTINGS,
        &mut Budget::unlimited(),
        &stop,
    )?;
    let mut budget = Budget::unlimited();
    let fit = fitted_with_budget(&fields, &[F(0)], DOMAIN, SETTINGS, &mut budget, &stop)?;
    let residual = |m: &Mesh| {
        m.vertices
            .iter()
            .map(|&v| (norm(sub(v, ball.center)) - ball.radius).abs())
            .sum::<f64>()
    };
    assert!(residual(&fit) < 0.5 * residual(&raw));
    assert_eq!(fit.triangles, raw.triangles);
    assert_eq!(fit.unresolved, raw.unresolved);
    assert!(matches!(
        fitted_with_budget(
            &fields,
            &[F(0)],
            DOMAIN,
            SETTINGS,
            &mut Budget::new(budget.used() - 1),
            &stop
        ),
        Err(MeshError::Field(Error::Limit))
    ));
    Ok(())
}

#[test]
fn missing_gradients_preserve_geometry_but_provider_errors_abort() -> Result<(), MeshError> {
    struct Broken(Plane);
    impl Field for Broken {
        fn sample(&self, p: Vec3) -> Result<f64, Error> {
            self.0.sample(p)
        }
        fn sample_with(&self, p: Vec3, b: &mut Budget, s: &Stop) -> Result<f64, Error> {
            self.0.sample_with(p, b, s)
        }
        fn bounds_with(&self, d: Aabb, b: &mut Budget, s: &Stop) -> Result<Interval, Error> {
            self.0.bounds_with(d, b, s)
        }
        fn gradient_with(&self, _: Vec3, b: &mut Budget, s: &Stop) -> Result<Vec3, Error> {
            charge(b, s, 1)?;
            Err(Error::Missing)
        }
    }
    let raw = shape(false, &mut Budget::unlimited())?;
    let fit = |first: &dyn Field| {
        let mut fields = vec![first];
        fields.extend(PLANES.iter().skip(1).take(5).map(|p| p as &dyn Field));
        fitted_with_budget(
            &fields,
            &BLOCK,
            DOMAIN,
            SETTINGS,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    let plain = fit(&Plane(0, -0.73, -1.))?;
    assert_eq!(plain.vertices, raw.vertices);
    assert_eq!(plain.triangles, raw.triangles);
    assert!(matches!(
        fit(&Broken(Plane(0, -0.73, -1.))),
        Err(MeshError::Field(Error::Missing))
    ));
    Ok(())
}

#[test]
fn duplicate_and_opposing_supports_do_not_create_internal_walls() -> Result<(), MeshError> {
    let ball = Sphere {
        center: [0.03, 0.07, 0.1],
        radius: 0.61,
    };
    let build = |fields: &[&dyn Field], program: &[Op]| {
        mesh_with_budget(
            fields,
            program,
            DOMAIN,
            SETTINGS,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    let single = build(&[&ball], &[F(0)])?;
    let pair = build(&[&ball, &ball], &[F(0), F(1), Or])?;
    assert_eq!(single.vertices, pair.vertices);
    assert_eq!(single.triangles, pair.triangles);
    assert!(
        build(&[&ball, &ball], &[F(0), F(1), Minus])?
            .triangles
            .is_empty()
    );
    let mut program = BLOCK.to_vec();
    program.extend([F(6), F(7), Or, And]);
    let left = Plane(0, 0.12, 1.);
    for gap in [0., 0.00001] {
        let right = Plane(0, 0.12 + gap, -1.);
        let mut fields: Vec<&dyn Field> = PLANES.iter().take(6).map(|p| p as &dyn Field).collect();
        fields.push(&left);
        fields.push(&right);
        let mesh = build(&fields, &program)?;
        let (volume, area) = measures(&mesh)?;
        let width = 1.28 - gap;
        assert!((volume - width * 1.05 * 0.70).abs() < 1e-10);
        let ends = if gap > 0. { 4. } else { 2. };
        assert!((area - (ends * 1.05 * 0.70 + 2. * width * (1.05 + 0.70))).abs() < 1e-10);
    }
    Ok(())
}

// A half space with a gradient, so the fit moves its vertices.
#[derive(Clone, Copy)]
struct Half {
    normal: Vec3,
    offset: f64,
}

impl Field for Half {
    fn sample(&self, p: Vec3) -> Result<f64, Error> {
        Ok(p.into_iter()
            .zip(self.normal)
            .map(|(x, n)| x * n)
            .sum::<f64>()
            - self.offset)
    }
    fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        charge(budget, stop, 1)?;
        self.sample(p)
    }
    fn gradient_with(&self, _: Vec3, budget: &mut Budget, stop: &Stop) -> Result<Vec3, Error> {
        charge(budget, stop, 1)?;
        Ok(self.normal)
    }
}

fn half(normal: Vec3, offset: f64) -> Half {
    Half { normal, offset }
}

fn both(fields: &[&dyn Field], program: &[Op]) -> Result<[Mesh; 2], MeshError> {
    let stop = Stop::new();
    let mut budget = Budget::unlimited();
    let raw = mesh_with_budget(fields, program, DOMAIN, SETTINGS, &mut budget, &stop)?;
    let fit = fitted_with_budget(fields, program, DOMAIN, SETTINGS, &mut budget, &stop)?;
    Ok([raw, fit])
}

#[test]
fn a_cut_almost_along_a_face_keeps_its_volume() -> Result<(), MeshError> {
    // The block of BLOCK, 1.28 by 1.05 by 0.7. The cut turns about the line
    // x = 0.55, y = 0.1 in its right face, by the slope given: it takes a
    // wedge 0.56 long from the upper part, 0.7 high.
    let faces = [
        half([-1., 0., 0.], 0.73),
        half([1., 0., 0.], 0.55),
        half([0., -1., 0.], 0.39),
        half([0., 1., 0.], 0.66),
        half([0., 0., -1.], 0.42),
        half([0., 0., 1.], 0.28),
    ];
    let mut program = BLOCK.to_vec();
    program.extend([F(6), And]);
    for slope in [0.1, 1e-3, 1e-6, 1e-9, 1e-12] {
        let cut = half([1., slope, 0.], 0.55 + 0.1 * slope);
        let mut fields: Vec<&dyn Field> = faces.iter().map(|f| f as &dyn Field).collect();
        fields.push(&cut);
        let want = (1.28 * 1.05 - 0.5 * 0.56 * 0.56 * slope) * 0.7;
        let [raw, fit] = both(&fields, &program)?;
        // Moves stay within a plane or along a crease, so the volume of
        // the fitted mesh is the same, though its vertices are not.
        assert_ne!(raw.vertices, fit.vertices);
        for mesh in [raw, fit] {
            assert!((measures(&mesh)?.0 - want).abs() < 1e-12, "{slope}");
            assert!(!matches!(mesh.self_contact(1_000_000)?, Contact::Found(..)));
        }
    }
    Ok(())
}

#[test]
fn an_uneven_box_meshes_a_cut_that_a_round_one_refuses() -> Result<(), MeshError> {
    // As above with the slope 0.3. On the round grid the cut meets a point
    // where another face already crosses, but for the last digits.
    let faces = [
        half([-1., 0., 0.], 0.73),
        half([1., 0., 0.], 0.55),
        half([0., -1., 0.], 0.39),
        half([0., 1., 0.], 0.66),
        half([0., 0., -1.], 0.42),
        half([0., 0., 1.], 0.28),
        half([1., 0.3, 0.], 0.55 + 0.1 * 0.3),
    ];
    let fields: Vec<&dyn Field> = faces.iter().map(|f| f as &dyn Field).collect();
    let mut program = BLOCK.to_vec();
    program.extend([F(6), And]);
    let want = (1.28 * 1.05 - 0.5 * 0.56 * 0.56 * 0.3) * 0.7;
    let uneven = Aabb {
        min: [-1.0137, -1.0271, -1.0093],
        max: [1.0219, 1.0153, 1.0331],
    };
    let run = |domain| {
        fitted_with_budget(
            &fields,
            &program,
            domain,
            SETTINGS,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    assert!((measures(&run(uneven)?)?.0 - want).abs() < 1e-12);
    // The round box may be refused, by this name only, or be right.
    match run(DOMAIN) {
        Err(MeshError::Precision) => (),
        other => assert!((measures(&other?)?.0 - want).abs() < 1e-12),
    }
    Ok(())
}

#[test]
fn a_wall_far_thinner_than_a_cell_stays_clear_until_it_is_fitted() -> Result<(), MeshError> {
    let center = [0.03, -0.02, 0.01];
    let outer = Sphere {
        center,
        radius: 0.7,
    };
    let inner = Sphere {
        center,
        radius: 0.699,
    };
    let [raw, fit] = both(&[&outer, &inner], &[F(0), F(1), Minus])?;
    // Both walls are cut from the same simplices, so they cannot cross.
    assert!(!matches!(raw.self_contact(1_000_000)?, Contact::Found(..)));
    // The fit moves each wall by itself. Its promise is the travel alone:
    // 0.45 of the leaf's diagonal, here a cube of 0.25.
    let travel = 0.45 * norm([0.25; 3]);
    let moved = raw.vertices.iter().zip(&fit.vertices);
    assert!(
        moved
            .clone()
            .all(|(&a, &b)| norm(sub(a, b)) <= travel * (1. + 1e-12))
    );
    assert!(moved.clone().any(|(&a, &b)| norm(sub(a, b)) > 0.1 * travel));
    Ok(())
}

#[test]
fn a_fitted_wall_backs_off_before_it_crosses_itself() -> Result<(), MeshError> {
    // A shell 0.001 thick on cells of 0.125. Fitted without looking at the
    // other wall it crosses itself.
    let center = [0.11, 0.07, -0.05];
    let outer = Sphere {
        center,
        radius: 0.7,
    };
    let inner = Sphere {
        center,
        radius: 0.699,
    };
    let settings = Settings {
        tolerance: 0.25,
        max_cells: 100_000,
    };
    // The triangles alone: unresolved cells would leave the check undecided.
    let wall = |fitted: bool| -> Result<Mesh, MeshError> {
        let make = if fitted {
            fitted_with_budget
        } else {
            mesh_with_budget
        };
        let program = [F(0), F(1), Minus];
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut mesh = make(
            &[&outer, &inner],
            &program,
            DOMAIN,
            settings,
            &mut budget,
            &stop,
        )?;
        mesh.unresolved.clear();
        Ok(mesh)
    };
    let raw = wall(false)?;
    assert_eq!(raw.self_contact(5_000_000)?, Contact::Clear);
    let mut fitted = wall(true)?;
    assert_ne!(raw.vertices, fitted.vertices);
    assert_eq!(fitted.self_contact(5_000_000)?, Contact::Clear);
    // The control: one outer vertex pushed in through the inner wall.
    let radius = |p: Vec3| norm(sub(p, center));
    let far = fitted
        .vertices
        .iter_mut()
        .max_by(|a, b| radius(**a).total_cmp(&radius(**b)))
        .ok_or(MeshError::InvalidInput)?;
    for (x, c) in far.iter_mut().zip(center) {
        *x += 0.05 * (c - *x);
    }
    let contact = fitted.self_contact(5_000_000)?;
    assert!(matches!(contact, Contact::Found(..)));
    Ok(())
}

#[test]
fn a_field_that_cannot_answer_off_the_grid_is_left_unfitted() -> Result<(), MeshError> {
    // Such a field is sound at every corner the mesher needs. The fit asks
    // elsewhere, and what it cannot learn there must not cost the mesh.
    struct Corners(Sphere);
    impl Field for Corners {
        fn sample(&self, p: Vec3) -> Result<f64, Error> {
            if p.into_iter().all(|x| (x * 4.).fract() == 0.) {
                self.0.sample(p)
            } else {
                Err(Error::Unknown)
            }
        }
        fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
            charge(budget, stop, 1)?;
            self.sample(p)
        }
        fn gradient_with(&self, p: Vec3, _: &mut Budget, _: &Stop) -> Result<Vec3, Error> {
            self.0.gradient(p)
        }
    }
    let ball = Corners(Sphere {
        center: [0.04, -0.013, 0.1],
        radius: 0.73,
    });
    let [raw, fit] = both(&[&ball], &[F(0)])?;
    assert!(!raw.triangles.is_empty());
    assert_eq!(raw.vertices, fit.vertices);
    assert_eq!(raw.triangles, fit.triangles);
    Ok(())
}

fn check_fit(raw: &Mesh, mesh: &Mesh) -> Result<(), MeshError> {
    let normal = |[a, b, c]: [Vec3; 3]| {
        let [x, y, z] = sub(b, a);
        let [u, v, w] = sub(c, a);
        [y * w - z * v, z * u - x * w, x * v - y * u]
    };
    assert_eq!(mesh.triangles, raw.triangles);
    assert_eq!(mesh.unresolved, raw.unresolved);
    assert_eq!(mesh.visited_cells, raw.visited_cells);
    for &t in &raw.triangles {
        let a = normal(raw.triangle(t)?);
        let b = normal(mesh.triangle(t)?);
        assert!(a.into_iter().zip(b).map(|(u, v)| u * v).sum::<f64>() > 0.);
    }
    Ok(())
}

// The inner sphere breaks through the outer by 0.04 cell widths.
// A fully oriented fan can still fold where these two sheets meet.
#[test]
fn near_tangent_cut_and_nested_creases_keep_their_embedding() -> Result<(), MeshError> {
    let stop = Stop::new();
    for (scale, extra, center, radius, inner) in [
        (1., None, [0.; 3], 0.58, 0.28),
        (0.125, Some(Or), [0.; 3], 0.58, 0.28),
        (16., Some(Minus), [0.; 3], 0.58, 0.28),
        // Here the contacting pair has six different vertex IDs. A
        // shared-vertex fan test alone misses the wall crossing.
        (1., None, [0.01, -0.02, 0.03], 0.70, 0.40),
    ] {
        let [x, y, z] = center;
        let outer = Sphere {
            center,
            radius: radius * scale,
        };
        let cut = Sphere {
            center: [x + 0.31 * scale, y, z],
            radius: inner * scale,
        };
        let other = Sphere {
            center: [0., 0.23 * scale, 0.08 * scale],
            radius: 0.47 * scale,
        };
        let mut fields: Vec<&dyn Field> = vec![&outer, &cut];
        let mut program = vec![F(0), F(1), Minus];
        if let Some(op) = extra {
            fields.push(&other);
            program.extend([F(2), op]);
        }
        let domain = Aabb {
            min: [-scale; 3],
            max: [scale; 3],
        };
        let settings = Settings {
            tolerance: SETTINGS.tolerance * scale,
            ..SETTINGS
        };
        let raw = mesh_with_budget(
            &fields,
            &program,
            domain,
            settings,
            &mut Budget::unlimited(),
            &stop,
        )?;
        let fit = |budget: &mut Budget| {
            fitted_with_budget(&fields, &program, domain, settings, budget, &stop)
        };
        let mut budget = Budget::unlimited();
        let mesh = fit(&mut budget)?;
        check_fit(&raw, &mesh)?;
        if extra.is_none() {
            // Verify actual intersection points, not just a fallback to the
            // original piecewise linear approximation.
            let on_circle = mesh
                .vertices
                .iter()
                .filter(|&&p| {
                    [&outer, &cut]
                        .iter()
                        .all(|s| (norm(sub(p, s.center)) - s.radius).abs() < 1.0e-10 * scale)
                })
                .count();
            assert!(on_circle >= 3);
            let mut exact = Budget::new(budget.used());
            assert_eq!(fit(&mut exact)?.vertices, mesh.vertices);
            assert_eq!(exact.remaining(), 0);
            let mut short = Budget::new(budget.used() - 1);
            assert!(matches!(
                fit(&mut short),
                Err(MeshError::Field(Error::Limit))
            ));
        }
        if extra == Some(Minus) {
            assert!(!mesh.unresolved.is_empty());
        }
        let complex = Mesh {
            vertices: mesh.vertices,
            triangles: mesh.triangles,
            ..Mesh::default()
        };
        assert!(complex.is_closed_preview());
        assert_eq!(complex.self_contact(usize::MAX)?, Contact::Clear);
    }
    Ok(())
}

// At the narrow waist, two parts of a single branch can meet
// after projection even though each triangle keeps its orientation.
#[test]
fn single_field_fitting_checks_both_sides_of_a_narrow_waist() -> Result<(), MeshError> {
    use scx_num::fmath::hypot;

    struct Torus(f64);
    impl Field for Torus {
        fn sample(&self, [x, y, z]: Vec3) -> Result<f64, Error> {
            Ok(hypot(hypot(x, y) - 1., z) - self.0)
        }
        fn sample_with(&self, p: Vec3, b: &mut Budget, s: &Stop) -> Result<f64, Error> {
            charge(b, s, 1)?;
            self.sample(p)
        }
        fn gradient_with(&self, [x, y, z]: Vec3, b: &mut Budget, s: &Stop) -> Result<Vec3, Error> {
            charge(b, s, 1)?;
            let radial = hypot(x, y);
            let delta = radial - 1.;
            let length = hypot(delta, z);
            if radial == 0. || length == 0. {
                return Err(Error::Unknown);
            }
            let q = delta / radial;
            Ok([x * q, y * q, z].map(|v| v / length))
        }
    }
    let edge = 4.5 / 16.;
    let shift = [0.1, 0.2, 0.3].map(|f| f * edge);
    let domain = Aabb {
        min: shift.map(|x| x - 2.25),
        max: shift.map(|x| x + 2.25),
    };
    let settings = Settings {
        tolerance: 1.74 * edge,
        max_cells: 5000,
    };
    let stop = Stop::new();
    for minor in [1., 0.998] {
        let torus = Torus(minor);
        let fields = [&torus as &dyn Field];
        let raw = mesh_with_budget(
            &fields,
            &[F(0)],
            domain,
            settings,
            &mut Budget::unlimited(),
            &stop,
        )?;
        let fit = |budget: &mut Budget| {
            fitted_with_budget(&fields, &[F(0)], domain, settings, budget, &stop)
        };
        let mut budget = Budget::unlimited();
        let mesh = fit(&mut budget)?;
        check_fit(&raw, &mesh)?;
        assert_ne!(mesh.vertices, raw.vertices);
        assert!(!mesh.unresolved.is_empty());
        // Test the triangulations independently of sampling uncertainty.
        for m in [raw, mesh] {
            let complex = Mesh {
                vertices: m.vertices,
                triangles: m.triangles,
                ..Mesh::default()
            };
            assert!(complex.is_closed_preview());
            assert_eq!(complex.self_contact(usize::MAX)?, Contact::Clear);
        }
        let mut short = Budget::new(budget.used() / 2);
        assert!(matches!(
            fit(&mut short),
            Err(MeshError::Field(Error::Limit))
        ));
    }
    Ok(())
}
