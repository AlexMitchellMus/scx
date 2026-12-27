// Written for solidcorex.
use super::*;
use scx_field::{Error, Vec3, charge};

struct Probe<F>(F);
impl<F: Fn(Vec3) -> f64> Field for Probe<F> {
    fn sample(&self, _: Vec3) -> Result<f64, Error> {
        Err(Error::Defect) // This path would bypass the provider charge.
    }
    fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        charge(budget, stop, 1)?;
        Ok((self.0)(p))
    }
}

const STOCK: Aabb = Aabb {
    min: [-4., -3., -0.75],
    max: [4., 3., 0.75],
};
const LAYOUT: Layout = Layout {
    axis: Axis::Z,
    tiles: [2, 2],
    rays_per_quadrant: 4,
    reach: 0.9,
    max_triangles: 304,
};

fn holes([x, y, z]: Vec3) -> f64 {
    let (dx, dy) = (x.abs() - 2., y.abs() - 1.5);
    let r = if x < 0. { 0.75 } else { 1. };
    (r * r - dx * dx - dy * dy).max(z.abs() - 0.75)
}

#[test]
fn shares_indices_with_different_profiles_on_each_axis() -> Result<(), MeshError> {
    for axis in [Axis::X, Axis::Y, Axis::Z] {
        let stock = Aabb {
            min: axis.cyclic_from_last(STOCK.min),
            max: axis.cyclic_from_last(STOCK.max),
        };
        let field = Probe(|p| holes(axis.cyclic_to_last(p)));
        let mesh = preview(
            &field,
            stock,
            Layout { axis, ..LAYOUT },
            &mut Budget::unlimited(),
            &Stop::new(),
        )?;
        assert_eq!(mesh.visited_cells, 4);
        assert_eq!(mesh.vertices.len(), 2 * (9 + 4 * 16));
        assert_eq!(mesh.triangles.len(), LAYOUT.max_triangles);
        assert!(mesh.is_closed_preview());
        let shells = mesh.shell_orientations(100_000)?;
        assert!(matches!(shells.as_slice(),[shell] if shell.outward));

        // Match two sizes of regular 16-gons extruded through the stock.
        let mut volume = 0.;
        for &ids in &mesh.triangles {
            let [[a, b, c], [d, e, f], [g, h, i]] = mesh.triangle(ids)?;
            volume += (a * (e * i - f * h) + b * (f * g - d * i) + c * (d * h - e * g)) / 6.;
        }
        let area = 8. * sincosd(22.5).0 * (2. + 2. * 0.75 * 0.75);
        assert!((volume - 1.5 * (48. - area)).abs() < 0.0001);
    }
    Ok(())
}

#[test]
fn charges_each_provider_query_and_stops_at_cutoff() -> Result<(), MeshError> {
    let run = |budget: &mut Budget| preview(&Probe(holes), STOCK, LAYOUT, budget, &Stop::new());
    let mut budget = Budget::unlimited();
    let first = run(&mut budget)?;
    // Nine grid points. Per tile, five axial samples and sixteen rays.
    // Each query charges once here and once in the field.
    assert_eq!(budget.used(), 9 + 4 * (2 * 5 + 16 * (1 + 2 * 25)));
    let mut exact = Budget::new(budget.used());
    let second = run(&mut exact)?;
    assert_eq!(first.vertices, second.vertices);
    assert_eq!(first.triangles, second.triangles);
    assert_eq!(exact.remaining(), 0);
    let mut short = Budget::new(budget.used() - 1);
    assert!(matches!(
        run(&mut short),
        Err(MeshError::Field(Error::Limit))
    ));
    Ok(())
}

#[test]
fn cancellation_during_sampling_and_at_entry() {
    let stop = Stop::new();
    let field = Probe(|p| {
        stop.set();
        holes(p)
    });
    let mut budget = Budget::unlimited();
    for _ in 0..2 {
        assert!(matches!(
            preview(&field, STOCK, LAYOUT, &mut budget, &stop),
            Err(MeshError::Field(Error::Cancelled))
        ));
        assert_eq!(budget.used(), 11);
    }
}

#[test]
fn refuses_invalid_and_excessive_plans() {
    let run = |stock, layout| {
        preview(
            &Probe(holes),
            stock,
            layout,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    for bad in [
        Layout {
            tiles: [0, 1],
            ..LAYOUT
        },
        Layout {
            rays_per_quadrant: 0,
            ..LAYOUT
        },
        Layout {
            reach: 1.,
            ..LAYOUT
        },
        Layout {
            reach: f64::NAN,
            ..LAYOUT
        },
    ] {
        assert!(matches!(run(STOCK, bad), Err(MeshError::InvalidInput)));
    }
    for large in [
        Layout {
            tiles: [u32::MAX; 2],
            max_triangles: usize::MAX,
            ..LAYOUT
        },
        Layout {
            max_triangles: 303,
            ..LAYOUT
        },
    ] {
        assert!(matches!(run(STOCK, large), Err(MeshError::Budget)));
    }
    let collapsed = Aabb {
        min: [1.; 3],
        max: [1_f64.next_up(); 3],
    };
    assert!(matches!(run(collapsed, LAYOUT), Err(MeshError::Precision)));
}

#[test]
fn rejects_bad_samples_blind_holes_taper_and_short_rays() {
    let rejected = |f: fn(Vec3) -> f64| {
        matches!(
            preview(
                &Probe(f),
                STOCK,
                LAYOUT,
                &mut Budget::unlimited(),
                &Stop::new()
            ),
            Err(MeshError::InvalidInput)
        )
    };
    assert!(rejected(|_| f64::NAN));
    assert!(rejected(|p| holes(p).min(p[2] + 0.5)));
    assert!(rejected(|p| holes(p) + 0.1 * p[2]));
    assert!(rejected(|_| 1.));
    assert!(rejected(|_| -1.));
}

#[test]
fn refuses_an_unresolved_radius_and_a_folded_corner_fan() {
    let run = |f: fn(Vec3) -> f64| {
        preview(
            &Probe(f),
            STOCK,
            Layout {
                tiles: [1, 1],
                ..LAYOUT
            },
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    assert!(matches!(
        run(|[x, y, _]| 1e-18 - x * x - y * y),
        Err(MeshError::Precision)
    ));
    // The upper-right corner cannot see the first chord of this narrow,
    // tilted ellipse, even though the centre sees the entire profile.
    let tilted = run(|[x, y, _]| {
        let d = y - 0.4 * x;
        1. - x * x - 100. * d * d
    });
    assert!(matches!(tilted, Err(MeshError::InvalidInput)));
}
