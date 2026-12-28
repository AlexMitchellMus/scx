// Written for solidcorex.
use super::super::{Op, Refinement, mesh_with_budget, refined_with_budget};
use super::{Aabb, Error, Field, MeshError, TICKS, Vec3, segments};
use crate::{Mesh, Settings, embedding::Contact};
use scx_field::Sphere;
use scx_num::budget::{Budget, Stop};

const DOMAIN: Aabb = Aabb {
    min: [-1.; 3],
    max: [1.; 3],
};
const SETTINGS: Settings = Settings {
    tolerance: 0.5,
    max_cells: 100_000,
};
const SEARCH: Refinement = Refinement {
    max_probes: 100_000,
    fit: false,
};

fn pocket(options: Refinement, cells: usize, budget: &mut Budget) -> Result<Mesh, MeshError> {
    let ball = Sphere {
        center: [0.11, 0.113, 0.092],
        radius: 0.018,
    };
    refined_with_budget(
        &[&ball],
        &[Op::Field(0)],
        DOMAIN,
        Settings {
            max_cells: cells,
            ..SETTINGS
        },
        options,
        budget,
        &Stop::new(),
    )
}

#[test]
fn each_optional_sample_charges_the_mesh_and_the_provider() -> Result<(), MeshError> {
    let run = |max_probes| {
        let mut budget = Budget::unlimited();
        pocket(
            Refinement {
                max_probes,
                ..SEARCH
            },
            SETTINGS.max_cells,
            &mut budget,
        )?;
        Ok::<_, MeshError>(budget.used())
    };
    let base = run(0)?;
    for limit in [1, 2, 5, 17] {
        assert_eq!(run(limit)?, base + 2 * limit as u64);
    }
    Ok(())
}

#[test]
fn a_hidden_ball_needs_both_a_witness_and_room_for_the_new_cells() -> Result<(), MeshError> {
    let coarse = pocket(
        Refinement {
            max_probes: 1,
            ..SEARCH
        },
        SETTINGS.max_cells,
        &mut Budget::unlimited(),
    )?;
    assert!(coarse.triangles.is_empty());
    assert_eq!(coarse.unresolved.len(), 1);
    let mut budget = Budget::unlimited();
    let mut found = pocket(SEARCH, SETTINGS.max_cells, &mut budget)?;
    assert!(!found.triangles.is_empty());
    let fitted = pocket(
        Refinement {
            fit: true,
            ..SEARCH
        },
        found.visited_cells,
        &mut Budget::unlimited(),
    )?;
    assert_eq!(found.triangles, fitted.triangles);
    assert_eq!(found.unresolved.len(), fitted.unresolved.len());
    assert_ne!(found.vertices, fitted.vertices);
    let mut exact = Budget::new(budget.used());
    let replay = pocket(SEARCH, found.visited_cells, &mut exact)?;
    assert_eq!(exact.remaining(), 0);
    assert_eq!(found.vertices, replay.vertices);
    assert_eq!(found.triangles, replay.triangles);
    assert!(matches!(
        pocket(SEARCH, found.visited_cells - 1, &mut Budget::unlimited()),
        Err(MeshError::Budget)
    ));
    assert!(matches!(
        pocket(
            SEARCH,
            found.visited_cells,
            &mut Budget::new(budget.used() - 1)
        ),
        Err(MeshError::Field(Error::Limit))
    ));
    found.unresolved.clear(); // Check the supplied triangles alone.
    assert!(found.is_closed_preview());
    assert!(matches!(found.self_contact(1_000_000)?, Contact::Clear));
    Ok(())
}

fn euler(mesh: &Mesh) -> usize {
    // A closed triangular surface has three edges per two faces.
    mesh.vertices.len() - mesh.triangles.len() / 2
}

#[test]
fn the_overlap_between_grid_lines_connects_two_balls() -> Result<(), MeshError> {
    for axis in 0..3 {
        let sphere = |x| {
            let mut center = [x, 0.124, 0.117];
            center.rotate_right(axis);
            Sphere {
                center,
                radius: 0.325,
            }
        };
        let a = sphere(-0.20);
        let b = sphere(0.44);
        let fields: [&dyn Field; 2] = [&a, &b];
        let program = [Op::Field(0), Op::Field(1), Op::Union];
        let stop = Stop::new();
        let mut base = Budget::unlimited();
        let raw = mesh_with_budget(&fields, &program, DOMAIN, SETTINGS, &mut base, &stop)?;
        let run = |options, budget: &mut Budget| {
            refined_with_budget(&fields, &program, DOMAIN, SETTINGS, options, budget, &stop)
        };
        let mut disabled = Budget::unlimited();
        let off = run(
            Refinement {
                max_probes: 0,
                ..SEARCH
            },
            &mut disabled,
        )?;
        assert_eq!(base.used(), disabled.used());
        assert_eq!(raw.vertices, off.vertices);
        assert_eq!(raw.triangles, off.triangles);
        assert_eq!(euler(&raw), 4);
        let mut joined = run(SEARCH, &mut Budget::unlimited())?;
        assert_eq!(euler(&joined), 2);
        joined.unresolved.clear();
        assert!(joined.is_closed_preview());
        assert!(matches!(joined.self_contact(20_000_000)?, Contact::Clear));
    }
    Ok(())
}

#[test]
fn optional_probes_propagate_hard_errors_and_preserve_uncertainty() -> Result<(), MeshError> {
    struct OffGrid(Error);
    impl Field for OffGrid {
        fn sample(&self, _: Vec3) -> Result<f64, Error> {
            Err(Error::Defect)
        }
        fn sample_with(&self, p: Vec3, _: &mut Budget, stop: &Stop) -> Result<f64, Error> {
            if p.into_iter().all(|x| x.abs() == 1.) {
                return Ok(1.);
            }
            match self.0 {
                Error::Cancelled => {
                    stop.set();
                    Ok(1.)
                }
                Error::Invalid => Ok(f64::NAN),
                e => Err(e),
            }
        }
    }
    let run = |err| {
        refined_with_budget(
            &[&OffGrid(err)],
            &[Op::Field(0)],
            DOMAIN,
            Settings {
                tolerance: 4.,
                max_cells: 1,
            },
            SEARCH,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    for err in [Error::Unknown, Error::Unsupported] {
        let mesh = run(err)?;
        assert_eq!(mesh.unresolved.len(), 1);
        assert!(mesh.triangles.is_empty());
    }
    assert!(matches!(run(Error::Invalid), Err(MeshError::InvalidInput)));
    assert!(matches!(
        run(Error::Cancelled),
        Err(MeshError::Field(Error::Cancelled))
    ));
    assert!(matches!(
        run(Error::Defect),
        Err(MeshError::Field(Error::Defect))
    ));
    Ok(())
}

#[test]
fn an_unknown_interior_sample_does_not_hide_a_passage() -> Result<(), MeshError> {
    struct Passage(Error);
    impl Field for Passage {
        fn sample(&self, [x, y, z]: Vec3) -> Result<f64, Error> {
            // The grid has spacing 1/2. The first interior probe in
            // each of the two solid cells over the bore is unknown.
            if (0.02..0.04).contains(&z) || (-0.48..-0.46).contains(&z) {
                return Err(self.0);
            }
            let block = x.abs().max(y.abs()).max(z.abs()) - 0.75;
            let bore = scx_num::fmath::hypot(x - 0.25, y - 0.25) - 0.055;
            Ok(block.max(-bore))
        }

        fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
            scx_field::charge(budget, stop, 1)?;
            self.sample(p)
        }
    }
    let extract = |error, max_probes| {
        refined_with_budget(
            &[&Passage(error)],
            &[Op::Field(0)],
            DOMAIN,
            Settings {
                tolerance: 0.9,
                ..SETTINGS
            },
            Refinement {
                max_probes,
                ..SEARCH
            },
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    for error in [Error::Unknown, Error::Unsupported] {
        let limited = extract(error, 2)?;
        assert_eq!(euler(&limited), 2);
        assert!(!limited.unresolved.is_empty());
        let found = extract(error, SEARCH.max_probes)?;
        assert!(!found.triangles.is_empty());
        assert_eq!(euler(&found), 0);
    }
    Ok(())
}

#[test]
fn a_rounded_endpoint_or_exhausted_grid_index_is_refused() {
    let cut = |units, slab, hi| {
        let (mut budget, stop) = (Budget::new(units), Stop::new());
        let mut work = super::Work::Shared(&mut budget, &stop);
        segments(&mut work, &[(0, TICKS / 2)], slab, 0., hi)
    };
    assert!(matches!(
        cut(2, 0, f64::from_bits(1)),
        Err(MeshError::Precision)
    ));
    assert!(matches!(cut(2, u32::MAX, 1.), Err(MeshError::Precision)));
    // One plane, two pieces, each paid for before the first cell is read.
    assert!(cut(2, 0, 1.).is_ok_and(|parts| parts.len() == 2));
    assert!(matches!(cut(1, 0, 1.), Err(MeshError::Field(Error::Limit))));
}

#[test]
fn parallel_planes_closer_than_the_root_bracket_do_not_trade_places() -> Result<(), MeshError> {
    use super::{Ray, Search, Work};
    // Let h be the final bracket width. The second plane is always h/8
    // below the first. At a bracket midpoint the apparent gap instead
    // changes from -h/8 at all four corners to +3h/8 at the center.
    struct Tilted(f64);
    const H: f64 = 1. / ((1u64 << crate::EDGE_BISECTIONS) as f64);
    impl Field for Tilted {
        fn sample(&self, [x, _, z]: Vec3) -> Result<f64, Error> {
            Ok(z - (0.25 + (0.75 + x) * H) + self.0)
        }
        fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
            scx_field::charge(budget, stop, 1)?;
            self.sample(p)
        }
    }
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    let mut work = Work::Shared(&mut budget, &stop);
    let mut search = Search::new(10_000);
    let a = Tilted(0.);
    let b = Tilted(H / 8.);
    let far = Tilted(2. * H);
    let mut ray = Ray {
        search: &mut search,
        work: &mut work,
        f: &a,
        g: &b,
        cell: Aabb {
            min: [0.; 3],
            max: [1.; 3],
        },
        axis: 0,
    };
    assert_eq!(ray.witness()?, None);
    assert_eq!(ray.gap(0, 0)?, None);
    assert_eq!(ray.gap(TICKS / 2, TICKS / 2)?, None);
    ray.g = &far;
    // Two ray endpoints and the bisections, followed by three samples
    // of the second surface. Running out on the last one proves nothing.
    ray.search.remaining = crate::EDGE_BISECTIONS + 4;
    assert_eq!(ray.gap(0, 0)?, None);
    ray.search.remaining = crate::EDGE_BISECTIONS + 5;
    assert_eq!(ray.gap(0, 0)?, Some(1.75 * H));
    assert_eq!(ray.search.remaining, 0);
    Ok(())
}

// A square rod along z between the given x, 0 on its walls. It is a bore
// through a block or stands alone. All its numbers are exact, and the grid
// has a plane at every multiple of 1/2.
struct Rod {
    x: [f64; 2],
    bore: bool,
    // The bore reads 0 all through, not only on its walls.
    level: bool,
}

impl Field for Rod {
    fn sample(&self, [x, y, z]: Vec3) -> Result<f64, Error> {
        let [a, b] = self.x;
        let rod = (a - x).max(x - b).max(0.1875 - y).max(y - 0.3125);
        if !self.bore {
            return Ok(rod.max(z.abs() - 1.3125));
        }
        let gap = if self.level { (-rod).min(0.) } else { -rod };
        let block = x.abs().max(y.abs()).max(z.abs()) - 1.3125;
        Ok(block.max(gap))
    }

    fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        scx_field::charge(budget, stop, 1)?;
        self.sample(p)
    }
}

#[test]
fn a_wall_on_a_grid_plane_is_found_from_either_side() -> Result<(), MeshError> {
    for x in [[0.375, 0.5], [0.5, 0.625]] {
        for (bore, level) in [(true, false), (true, true), (false, false)] {
            let mesh = refined_with_budget(
                &[&Rod { x, bore, level }],
                &[Op::Field(0)],
                // Room for whole cells of material on both sides.
                Aabb {
                    min: [-2.; 3],
                    max: [2.; 3],
                },
                Settings {
                    tolerance: 0.9,
                    ..SETTINGS
                },
                // Enough for every cell of the box.
                Refinement {
                    max_probes: 2_000_000,
                    ..SEARCH
                },
                &mut Budget::unlimited(),
                &Stop::new(),
            )?;
            let wanted = if bore { 0 } else { 2 };
            assert_eq!(euler(&mesh), wanted, "{x:?} {bore} {level}");
        }
    }
    Ok(())
}

#[test]
fn a_field_that_is_zero_over_a_stretch_adds_each_plane_once() -> Result<(), MeshError> {
    use super::{Search, Work};
    struct Flat<F>(F);
    impl<F: Fn(Vec3) -> f64> Field for Flat<F> {
        fn sample(&self, p: Vec3) -> Result<f64, Error> {
            Ok((self.0)(p))
        }
        fn sample_with(&self, p: Vec3, budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
            scx_field::charge(budget, stop, 1)?;
            self.sample(p)
        }
    }
    let cell = Aabb {
        min: [0.; 3],
        max: [0.5; 3],
    };
    let planes = |f: &dyn Field| -> Result<[usize; 3], MeshError> {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut search = Search::new(100_000);
        // A second visit of the slab finds the same planes.
        for _ in 0..2 {
            search.pocket(&mut Work::Shared(&mut budget, &stop), f, cell, [0; 3])?;
        }
        Ok(search.cuts.each_ref().map(std::collections::BTreeSet::len))
    };
    // Nothing but zeros, and zeros beside a positive spot: both are outside.
    assert_eq!(planes(&Flat(|_| 0.))?, [0; 3]);
    let spot = |[x, _, _]: Vec3| f64::from(u8::from((0.2..0.3).contains(&x)));
    assert_eq!(planes(&Flat(spot))?, [0; 3]);
    // Material with a zero stretch that reaches one face, or runs through.
    let reach = |[x, y, z]: Vec3| {
        let zero = x >= 0.375 && (0.1..0.3).contains(&y) && (0.1..0.3).contains(&z);
        if zero { 0. } else { -1. }
    };
    assert_eq!(planes(&Flat(reach))?, [15; 3]);
    let through = |[x, y, _]: Vec3| {
        let zero = (0.1..0.3).contains(&x) && (0.1..0.3).contains(&y);
        if zero { 0. } else { -1. }
    };
    assert_eq!(planes(&Flat(through))?, [15; 3]);
    // The same with a positive reading keeps the axis along it uncut.
    let open = |p: Vec3| if through(p) == 0. { 1. } else { -1. };
    assert_eq!(planes(&Flat(open))?, [15, 15, 0]);
    Ok(())
}
