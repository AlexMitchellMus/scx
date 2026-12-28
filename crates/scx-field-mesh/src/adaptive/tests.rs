// Written for solidcorex.
use super::*;
use crate::{Vec3, corner, mesh, norm, sub};
use scx_field::{BoxField, Sphere};

const DOMAIN: Aabb = Aabb {
    min: [-1.5; 3],
    max: [1.5; 3],
};
const SETTINGS: Settings = Settings {
    tolerance: 0.36,
    max_cells: 20_000,
};
const ADAPT: Coarsening = Coarsening {
    max_displacement: Length::from_mm(0.53),
    levels: 2,
    min_cosine: 0.9,
    refinement_queries: 0,
};
const BLOCK: BoxField = BoxField {
    center: [0.; 3],
    half: [0.8, 0.6, 0.4],
};
const BALL: Sphere = Sphere {
    center: [0.; 3],
    radius: 1.,
};

#[test]
fn flat_regions_coarsen_while_corners_survive() -> Result<(), MeshError> {
    let fine = mesh(&BLOCK, DOMAIN, SETTINGS)?;
    let adapted = mesh_adaptive(
        &BLOCK,
        DOMAIN,
        SETTINGS,
        ADAPT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )?;
    let m = adapted.mesh();
    eprintln!(
        "block triangles {} -> {}, displacement <= {} mm",
        fine.triangles.len(),
        m.triangles.len(),
        adapted.displacement_bound().mm()
    );
    assert!(m.is_closed_preview());
    assert_eq!(adapted.original_triangles(), fine.triangles.len());
    assert!(m.triangles.len() * 4 < fine.triangles.len() * 3);
    assert!(adapted.displacement_bound().mm() > 0.);
    assert!(adapted.displacement_bound().mm() <= ADAPT.max_displacement.mm());
    let shells = m.shell_orientations(usize::MAX)?;
    assert!(matches!(shells.as_slice(),[shell] if shell.outward));
    for i in 0..8 {
        let p = corner(
            i,
            Aabb {
                min: BLOCK.half.map(|x| -x),
                max: BLOCK.half,
            },
        );
        assert!(m.vertices.iter().any(|&v| norm(sub(v, p)) < 0.0001));
    }
    for &v in &fine.vertices {
        assert!(
            m.vertices
                .iter()
                .any(|&p| norm(sub(p, v)) <= adapted.displacement_bound().mm())
        );
    }
    Ok(())
}

#[test]
fn sphere_remains_closed_and_oriented() -> Result<(), MeshError> {
    let out = mesh_adaptive(
        &BALL,
        DOMAIN,
        SETTINGS,
        ADAPT,
        &mut Budget::unlimited(),
        &Stop::new(),
    )?;
    let m = out.mesh();
    eprintln!(
        "sphere triangles {} -> {}, displacement <= {} mm",
        out.original_triangles(),
        m.triangles.len(),
        out.displacement_bound().mm()
    );
    assert!(m.triangles.len() < out.original_triangles());
    assert!(m.is_closed_preview());
    assert_eq!(m.triangles.len() + 4, 2 * m.vertices.len());
    for &face in &m.triangles {
        let [a, b, c] = m.triangle(face)?;
        let [x, y, z] = sub(b, a);
        let [u, v, w] = sub(c, a);
        assert!(a[0] * (y * w - z * v) + a[1] * (z * u - x * w) + a[2] * (x * v - y * u) > 0.);
    }
    Ok(())
}

#[test]
fn cutoff_and_cancellation_are_deterministic() -> Result<(), MeshError> {
    let stop = Stop::new();
    let run = |b: &mut Budget| mesh_adaptive(&BLOCK, DOMAIN, SETTINGS, ADAPT, b, &stop);
    let mut used = Budget::unlimited();
    let first = run(&mut used)?;
    let mut exact = Budget::new(used.used());
    let second = run(&mut exact)?;
    assert_eq!(exact.remaining(), 0);
    assert_eq!(first.mesh().vertices, second.mesh().vertices);
    assert_eq!(first.mesh().triangles, second.mesh().triangles);
    let mut short = Budget::new(used.used() - 1);
    assert!(matches!(
        run(&mut short),
        Err(MeshError::Field(Error::Limit))
    ));
    assert_eq!(short.used(), used.used());
    stop.set();
    assert!(matches!(
        run(&mut exact),
        Err(MeshError::Field(Error::Cancelled))
    ));
    assert_eq!(exact.used(), used.used());
    Ok(())
}

#[test]
fn unresolved_or_invalid_never_returns_a_simplification() {
    let hidden = Sphere {
        center: [0.08; 3],
        radius: 0.02,
    };
    let run = |options| {
        mesh_adaptive(
            &hidden,
            DOMAIN,
            SETTINGS,
            options,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    assert!(matches!(run(ADAPT), Err(MeshError::Field(Error::Unknown))));
    assert!(matches!(
        run(Coarsening {
            levels: 31,
            ..ADAPT
        }),
        Err(MeshError::InvalidInput)
    ));
    assert!(matches!(
        run(Coarsening {
            max_displacement: Length::from_mm(f64::NAN),
            ..ADAPT
        }),
        Err(MeshError::InvalidInput)
    ));
}

#[test]
fn directed_distances_cover_original_leaf_and_mesh_motion() -> Result<(), MeshError> {
    let mut work = Budget::new(10_000_000);
    let out =
        crate::mesh_adaptive_with_bounds(&BALL, DOMAIN, SETTINGS, ADAPT, &mut work, &Stop::new())?;
    assert!(out.mesh().is_closed_preview());
    assert!(out.surface_to_mesh_bound() <= SETTINGS.tolerance + ADAPT.max_displacement.mm());
    assert_eq!(
        out.mesh_to_surface_bound(),
        out.mesh().surface_distance_bound(&BALL)?
    );
    for &p in &out.mesh().vertices {
        assert!((norm(p) - 1.).abs() <= out.mesh_to_surface_bound());
    }
    for point in [[1., 0., 0.], [0., -1., 0.], [0., 0., 1.]] {
        assert!(
            out.mesh()
                .vertices
                .iter()
                .any(|&p| norm(sub(p, point)) <= out.surface_to_mesh_bound())
        );
    }
    eprintln!(
        "sphere bounds mesh to field {} mm, field to mesh {} mm, units {}",
        out.mesh_to_surface_bound(),
        out.surface_to_mesh_bound(),
        work.used()
    );
    Ok(())
}

// Distance from p to a closed triangle: the plane foot when it projects
// inside, otherwise the nearest edge. Independent of the vertex map.
fn triangle_distance(p: Vec3, [a, b, c]: [Vec3; 3]) -> f64 {
    let dot = |[a, b, c]: Vec3, [x, y, z]: Vec3| a * x + b * y + c * z;
    let along = |[a, b, c]: Vec3, [x, y, z]: Vec3, t: f64| [a + t * x, b + t * y, c + t * z];
    let edge = |a: Vec3, b: Vec3| {
        let e = sub(b, a);
        let t = (dot(sub(p, a), e) / dot(e, e)).clamp(0., 1.);
        norm(sub(p, along(a, e, t)))
    };
    let (e, f, d) = (sub(b, a), sub(c, a), sub(p, a));
    let (ee, ef, ff, de, df) = (dot(e, e), dot(e, f), dot(f, f), dot(d, e), dot(d, f));
    let det = ee * ff - ef * ef;
    let (s, t) = ((de * ff - df * ef) / det, (df * ee - de * ef) / det);
    let rim = edge(a, b).min(edge(b, c)).min(edge(c, a));
    if s >= 0. && t >= 0. && s + t <= 1. {
        rim.min(norm(sub(p, along(along(a, e, s), f, t))))
    } else {
        rim
    }
}

#[test]
fn displacement_bound_covers_sampled_points_of_both_surfaces() -> Result<(), MeshError> {
    // Vertices alone would not test the bound inside the triangles.
    let worst = |from: &Mesh, to: &Mesh| -> Result<f64, MeshError> {
        let mut far = 0.0_f64;
        for &face in &from.triangles {
            let [a, b, c] = from.triangle(face)?;
            for [u, v] in [
                [0., 0.],
                [0.5, 0.],
                [0., 0.5],
                [0.5, 0.5],
                [0.25, 0.25],
                [1. / 3.; 2],
            ] {
                let (e, f) = (sub(b, a), sub(c, a));
                let p = [
                    a[0] + u * e[0] + v * f[0],
                    a[1] + u * e[1] + v * f[1],
                    a[2] + u * e[2] + v * f[2],
                ];
                let mut near = f64::INFINITY;
                for &other in &to.triangles {
                    near = near.min(triangle_distance(p, to.triangle(other)?));
                }
                far = far.max(near);
            }
        }
        Ok(far)
    };
    let coarse = Coarsening {
        max_displacement: Length::from_mm(1.2),
        levels: 3,
        min_cosine: 0.7,
        ..ADAPT
    };
    let fields: [&dyn Field; 2] = [&BALL, &BLOCK];
    for field in fields {
        let fine = mesh(field, DOMAIN, SETTINGS)?;
        for options in [ADAPT, coarse] {
            let budget = &mut Budget::unlimited();
            let out = mesh_adaptive(field, DOMAIN, SETTINGS, options, budget, &Stop::new())?;
            assert_eq!(out.original_triangles(), fine.triangles.len());
            assert!(out.mesh().triangles.len() < fine.triangles.len());
            let limit = out.displacement_bound().mm() + 1e-12;
            let (there, back) = (worst(&fine, out.mesh())?, worst(out.mesh(), &fine)?);
            assert!(there <= limit && back <= limit, "{there} {back} {limit}");
        }
    }
    Ok(())
}

#[test]
fn field_probes_vary_density_and_preserve_corners() -> Result<(), MeshError> {
    let run = |field: &dyn Field, offset| {
        mesh_adaptive_preview(
            field,
            DOMAIN,
            SETTINGS,
            ADAPT,
            Length::from_mm(offset),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    let fine = mesh(&BLOCK, DOMAIN, SETTINGS)?;
    let flat = run(&BLOCK, 0.0001)?;
    assert_eq!(flat.original_triangles, fine.triangles.len());
    assert!(flat.mesh.triangles.len() < flat.original_triangles);
    assert!(flat.mesh.is_closed_preview());
    assert!(flat.displacement_bound.mm() <= ADAPT.max_displacement.mm());
    for i in 0..8 {
        let p = corner(
            i,
            Aabb {
                min: BLOCK.half.map(|x| -x),
                max: BLOCK.half,
            },
        );
        let closest = |m: &Mesh| {
            m.vertices
                .iter()
                .map(|&v| norm(sub(p, v)))
                .fold(f64::INFINITY, f64::min)
        };
        assert_eq!(closest(&fine), closest(&flat.mesh));
    }
    let tight = run(&BALL, 0.00001)?;
    let loose = run(&BALL, 0.05)?;
    assert!(tight.mesh.triangles.len() > loose.mesh.triangles.len());
    assert!(tight.mesh.is_closed_preview() && loose.mesh.is_closed_preview());
    for offset in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(matches!(run(&BALL, offset), Err(MeshError::InvalidInput)));
    }
    Ok(())
}

#[test]
fn preview_retains_uncertainty_and_obeys_shared_limits() -> Result<(), MeshError> {
    // No interval implementation. Same-sign leaves must remain unresolved.
    struct SampleOnly;
    impl Field for SampleOnly {
        fn sample(&self, p: Vec3) -> Result<f64, Error> {
            BLOCK.sample(p)
        }
        fn sample_with(&self, p: Vec3, b: &mut Budget, s: &Stop) -> Result<f64, Error> {
            BLOCK.sample_with(p, b, s)
        }
    }
    let fine = crate::mesh_with_budget(
        &SampleOnly,
        DOMAIN,
        SETTINGS,
        &mut Budget::unlimited(),
        &Stop::new(),
    )?;
    assert!(!fine.unresolved.is_empty());
    let stop = Stop::new();
    let run = |b: &mut Budget| {
        mesh_adaptive_preview(
            &SampleOnly,
            DOMAIN,
            SETTINGS,
            ADAPT,
            Length::from_mm(0.001),
            b,
            &stop,
        )
    };
    let mut budget = Budget::unlimited();
    let adapted = run(&mut budget)?;
    assert_eq!(adapted.mesh.unresolved, fine.unresolved);
    assert_eq!(adapted.mesh.visited_cells, fine.visited_cells);
    assert!(!adapted.mesh.is_closed_preview());
    assert!(adapted.mesh.triangles.len() < fine.triangles.len());
    assert!(matches!(
        mesh_adaptive(
            &SampleOnly,
            DOMAIN,
            SETTINGS,
            ADAPT,
            &mut Budget::unlimited(),
            &stop
        ),
        Err(MeshError::Field(Error::Unknown))
    ));
    let repeat = run(&mut Budget::new(budget.used()))?;
    assert_eq!(repeat.mesh.vertices, adapted.mesh.vertices);
    assert_eq!(repeat.mesh.triangles, adapted.mesh.triangles);
    assert!(matches!(
        run(&mut Budget::new(budget.used() - 1)),
        Err(MeshError::Field(Error::Limit))
    ));
    stop.set();
    assert!(matches!(
        run(&mut Budget::unlimited()),
        Err(MeshError::Field(Error::Cancelled))
    ));
    Ok(())
}

#[test]
fn center_probe_can_jump_across_more_than_one_sheet() -> Result<(), MeshError> {
    // At the origin, z(r² - 1/16) crosses inward. Outside the sphere
    // of radius 1/4 the plane crosses outward. The edge midpoints lie
    // outside the sphere, so only a near center probe can see the flip.
    struct Layers;
    impl Field for Layers {
        fn sample(&self, [x, y, z]: Vec3) -> Result<f64, Error> {
            Ok(z * (x * x + y * y + z * z - 0.0625))
        }
    }
    let mut work = Work::Legacy;
    let probes = preview::Probes {
        field: &Layers,
        domain: DOMAIN,
        offset: 0.5,
    };
    let face = [[-1., -1., 0.], [1., 0., 0.], [0., 1., 0.]];
    assert!(!probes.accepts(face, &mut work)?);
    let shifted = face.map(|[x, y, z]| [x + 0.5, y, z]);
    assert!(probes.accepts(shifted, &mut work)?);
    Ok(())
}

// A spherical shell 0.35 thick, in cells several times as wide.
struct Shell;

impl Shell {
    const CENTER: Vec3 = [0.3, -0.3, 0.];
    const RADII: [f64; 2] = [2.75, 3.1];

    fn balls() -> [Sphere; 2] {
        Self::RADII.map(|radius| Sphere {
            center: Self::CENTER,
            radius,
        })
    }
}

impl Field for Shell {
    fn sample(&self, p: Vec3) -> Result<f64, Error> {
        let [inner, outer] = Self::balls();
        Ok(outer.sample(p)?.max(-inner.sample(p)?))
    }
    fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        scx_field::charge(budget, stop, 1)?;
        self.sample(p)
    }
    fn gradient_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<Vec3, Error> {
        let [inner, outer] = Self::balls();
        if outer.sample(p)? >= -inner.sample(p)? {
            outer.gradient_with(p, budget, stop)
        } else {
            Ok(inner.gradient_with(p, budget, stop)?.map(|v| -v))
        }
    }
    fn bounds_with(
        &self,
        b: Aabb,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<scx_field::Interval, Error> {
        let [inner, outer] = Self::balls();
        let (a, b) = (
            outer.bounds_with(b, budget, stop)?,
            inner.bounds_with(b, budget, stop)?,
        );
        Ok(scx_field::Interval {
            lo: a.lo.max(-b.hi),
            hi: a.hi.max(-b.lo),
        })
    }
}

#[test]
fn a_wide_offset_does_not_turn_the_faces_of_a_thin_shell() -> Result<(), MeshError> {
    let domain = Aabb {
        min: [-4.; 3],
        max: [4.; 3],
    };
    let settings = Settings {
        tolerance: 1.75,
        max_cells: 585,
    };
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let fine = crate::mesh_with_budget(&Shell, domain, settings, &mut budget, &stop)?;
    let preview = mesh_adaptive_preview(
        &Shell,
        domain,
        settings,
        Coarsening {
            max_displacement: Length::from_mm(2.),
            levels: 3,
            min_cosine: 0.8,
            refinement_queries: 0,
        },
        // Longer than the wall.
        Length::from_mm(0.5),
        &mut budget,
        &stop,
    )?;
    // Cells this wide already turn some faces of the fine mesh. The probes
    // answer only for the faces that coarsening changes.
    let turned = |mesh: &Mesh| -> Result<Vec<[Vec3; 3]>, MeshError> {
        let mut out = Vec::new();
        for &face in &mesh.triangles {
            let points = mesh.triangle(face)?;
            let [u, v, w] = links::normal(points).ok_or(MeshError::InvalidInput)?;
            let [a, b, c] = points.map(|p| sub(p, Shell::CENTER));
            let [x, y, z] = sub(sub(a, b.map(|t| -t)), c.map(|t| -t)).map(|t| t / 3.);
            // Outward on the outer sheet, towards the center on the inner.
            let [inner, outer] = Shell::RADII;
            let side = norm([x, y, z]) - inner.midpoint(outer);
            if (x * u + y * v + z * w) * side <= 0. {
                out.push(points);
            }
        }
        Ok(out)
    };
    let before = turned(&fine)?;
    for face in turned(&preview.mesh)? {
        // The same triangle may start at another of its corners.
        let kept = before
            .iter()
            .any(|old| face.iter().all(|p| old.contains(p)));
        assert!(kept, "{face:?}");
    }
    Ok(())
}
