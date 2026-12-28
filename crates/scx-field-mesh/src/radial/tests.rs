// Written for solidcorex.
use super::*;
use crate::embedding::Contact;

struct Fun<F>(F);
impl<F: Fn(Vec3) -> f64> Field for Fun<F> {
    fn sample(&self, _p: Vec3) -> std::result::Result<f64, Error> {
        panic!("unexpected unmetered query")
    }
    fn sample_with(&self, p: Vec3, b: &mut Budget, s: &Stop) -> std::result::Result<f64, Error> {
        scx_field::charge(b, s, 3)?;
        Ok((self.0)(p))
    }
}
fn settings() -> Settings {
    Settings {
        center: [0.; 3],
        radius: 2.,
        probe: 0.03,
        coordinates: Coordinates::Native,
        limits: Limits {
            triangles: 100_000,
            ..Default::default()
        },
    }
}
fn sphere(p: Vec3) -> f64 {
    length(p) - 1.
}
fn run(field: &dyn Field, cfg: Settings) -> Result<Preview> {
    mesh_with_budget(field, cfg, &mut Budget::new(80_000_000), &Stop::new())
}
fn clean(preview: &Preview) {
    assert!(preview.geometry.is_closed_preview());
    assert!(matches!(
        preview.geometry.self_contact(50_000_000),
        Ok(Contact::Clear)
    ));
    assert!(preview.misses.is_empty());
}
#[test]
fn sphere_is_closed_outward_and_deterministic() {
    let mut budgets = [Budget::new(30_000_000); 2];
    let mut make = |i: usize| {
        mesh_with_budget(&Fun(sphere), settings(), &mut budgets[i], &Stop::new()).unwrap()
    };
    let first = make(0);
    let second = make(1);
    clean(&first);
    assert_eq!(first.geometry.vertices, second.geometry.vertices);
    assert_eq!(first.geometry.triangles, second.geometry.triangles);
    assert_eq!(first.samples, second.samples);
    assert_eq!(budgets[0].used(), budgets[1].used());
    assert!(budgets[0].used() >= 4 * first.samples);
    for p in first.geometry.vertices {
        assert!(sphere(p).abs() < 1e-9);
    }
}
#[test]
fn native_sphere_beyond_unit_translation_resolution() {
    for center in [[0.; 3], [18_014_398_509_481_984.; 3]] {
        check_native_sphere(center, 1e12, 3e10);
    }
}
#[test]
fn native_sphere_with_large_faces() {
    check_native_sphere([0.; 3], 1e100, 5e99);
    check_native_sphere([0.; 3], 1e200, 5e199);
}
#[test]
fn native_sphere_with_small_faces() {
    check_native_sphere([0.; 3], 1e-100, 5e-101);
    check_native_sphere([0.; 3], 1e-200, 5e-201);
}
fn check_native_sphere(center: Vec3, radius: f64, probe: f64) {
    let cfg = Settings {
        center,
        radius: 2. * radius,
        probe,
        coordinates: Coordinates::Native,
        limits: Limits::default(),
    };
    let value = |p| sphere(sub(p, center).map(|x| x / radius));
    let preview = run(&Fun(value), cfg).unwrap();
    assert!(preview.geometry.is_closed_preview());
    assert!(preview.misses.is_empty());
    for p in preview.geometry.vertices {
        assert!(value(p).abs() < 1e-9);
    }
}
#[test]
fn creased_octahedron_survives_binary32_rounding() {
    let field = Fun(|p: Vec3| p[0].abs() + p[1].abs() + p[2].abs() - 1.);
    let mut cfg = settings();
    cfg.coordinates = Coordinates::Binary32;
    let p = run(&field, cfg).unwrap();
    clean(&p);
    for v in p.geometry.vertices {
        assert_eq!(v, v.map(|x| f64::from(x as f32)));
    }
}
#[test]
fn off_center_smooth_shape_refines_across_shared_edges() {
    let c = [0.175, -0.2, 0.14];
    let mut cfg = settings();
    cfg.probe = 0.008;
    let p = run(&Fun(|p| sphere(sub(p, c))), cfg).unwrap();
    clean(&p);
    assert!(p.rounds > 7);
}
#[test]
fn hollow_and_disconnected_sources_are_refused() {
    let cavity = Fun(|p| sphere(p).max(0.5 - length(p)));
    assert_eq!(run(&cavity, settings()).unwrap_err(), Refusal::Seed);
    let islands = Fun(|p| (length(p) - 0.4).min(length(sub(p, [1.4, 0., 0.])) - 0.25));
    assert_eq!(run(&islands, settings()).unwrap_err(), Refusal::Reentry);
    let separated_shell = Fun(|p| (length(p) - 0.4).min((length(p) - 1.25).abs() - 0.18));
    assert_eq!(
        run(&separated_shell, settings()).unwrap_err(),
        Refusal::Reentry
    );
}
#[test]
fn thin_reentry_between_samples_can_leave_a_clean_but_incomplete_preview() {
    // On every ray the shell lies strictly between samples 10 and 11 of 16.
    let mut cfg = settings();
    cfg.limits.ray_intervals = 16;
    let shell = |r: f64| (r - 1.3125).abs() - 0.001;
    let value = |p| sphere(p).min(shell(length(p)));
    assert!(value([1.25, 0., 0.]) > 0.);
    assert!(value([1.3125, 0., 0.]) < 0.);
    assert!(value([1.375, 0., 0.]) > 0.);

    let field = Fun(value);
    let preview = run(&field, cfg).unwrap();
    clean(&preview);
    // The probe checks cover only the surface that was actually found.
    let ball = run(&Fun(sphere), cfg).unwrap();
    assert_eq!(preview.geometry.vertices, ball.geometry.vertices);
    assert_eq!(preview.geometry.triangles, ball.geometry.triangles);

    // Now sample the midpoint of that interval, inside the shell.
    cfg.limits.ray_intervals = 32;
    assert_eq!(run(&field, cfg).unwrap_err(), Refusal::Reentry);
}
#[test]
fn touching_spheres_and_zero_intervals_refuse() {
    let cfg = settings();
    let pinched = Fun(|p| (length(p) - 0.5).min(length(sub(p, [1., 0., 0.])) - 0.5));
    assert_eq!(run(&pinched, cfg).unwrap_err(), Refusal::Reentry);
    let plateau = Fun(|p| (length(p) - 0.5).min(0.) + (length(p) - 1.25).max(0.));
    assert_eq!(run(&plateau, cfg).unwrap_err(), Refusal::ZeroInterval);
}
#[test]
fn no_outer_clearance_or_boundary_seed() {
    let mut cfg = settings();
    cfg.radius = 1.;
    assert_eq!(run(&Fun(sphere), cfg).unwrap_err(), Refusal::Unbracketed);
    cfg.center = [1., 0., 0.];
    assert_eq!(run(&Fun(sphere), cfg).unwrap_err(), Refusal::Seed);
}
#[test]
fn arithmetic_and_provider_faults_do_not_escape() {
    for invalid in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let bad = Fun(|p| if p == [0.; 3] { -1. } else { invalid });
        assert_eq!(run(&bad, settings()).unwrap_err(), Refusal::NonFiniteSample);
    }
    let panic = Fun(|_| panic!("simulated unwinding provider"));
    assert_eq!(
        run(&panic, settings()).unwrap_err(),
        Refusal::ProviderPanicked
    );
    let mut cfg = settings();
    cfg.probe = f64::NAN;
    assert_eq!(
        run(&Fun(sphere), cfg).unwrap_err(),
        Refusal::InvalidSettings
    );
    cfg = settings();
    cfg.center = [1e200; 3];
    assert_eq!(run(&Fun(sphere), cfg).unwrap_err(), Refusal::Precision);
    cfg = settings();
    cfg.limits.triangles = usize::MAX;
    assert_eq!(
        run(&Fun(sphere), cfg).unwrap_err(),
        Refusal::InvalidSettings
    );
}
struct Fault;
impl Field for Fault {
    fn sample(&self, _: Vec3) -> std::result::Result<f64, Error> {
        Ok(-1.)
    }
    fn sample_with(&self, _: Vec3, b: &mut Budget, _: &Stop) -> std::result::Result<f64, Error> {
        b.charge(9).unwrap();
        Err(Error::Unknown)
    }
}
#[test]
fn preserves_query_error_and_failed_work() {
    let mut budget = Budget::new(100);
    let e = mesh_with_budget(&Fault, settings(), &mut budget, &Stop::new()).unwrap_err();
    assert_eq!(e, Refusal::Field(Error::Unknown));
    assert_eq!(budget.used(), 11);
}
#[test]
fn cancelled_before_and_during_query() {
    let stop = Stop::new();
    stop.set();
    let mut b = Budget::new(8000);
    let e = mesh_with_budget(&Fun(sphere), settings(), &mut b, &stop).unwrap_err();
    assert_eq!(e, Refusal::Field(Error::Cancelled));
    let stop = Stop::new();
    assert_eq!(b.used(), 0);
    let interrupt = Fun(|p| {
        stop.set();
        sphere(p)
    });
    let e = mesh_with_budget(&interrupt, settings(), &mut b, &stop).unwrap_err();
    assert_eq!(e, Refusal::Field(Error::Cancelled));
    assert_eq!(b.used(), 5);
}
#[test]
fn explicit_limits_refuse_without_returning_partial_geometry() {
    let mut cfg = settings();
    let mut b = Budget::new(40);
    let e = mesh_with_budget(&Fun(sphere), cfg, &mut b, &Stop::new()).unwrap_err();
    assert_eq!(e, Refusal::Field(Error::Limit));
    assert!(b.used() > b.limit());
    cfg.limits.triangles = 8;
    assert_eq!(run(&Fun(sphere), cfg).unwrap_err(), Refusal::TriangleLimit);
    cfg = settings();
    cfg.limits.rounds = 7;
    cfg.probe = 0.0001;
    assert_eq!(run(&Fun(sphere), cfg).unwrap_err(), Refusal::RoundLimit);
}

#[test]
fn last_round_reporting_is_explicit_and_bounded() {
    let mut cfg = settings();
    cfg.limits.rounds = 7;
    cfg.probe = 0.0002;
    cfg.limits.misses = 20_000;
    assert_eq!(run(&Fun(sphere), cfg).unwrap_err(), Refusal::RoundLimit);
    cfg.limits.report_at_limit = true;
    let p = run(&Fun(sphere), cfg).unwrap();
    assert!(p.at_round_limit && !p.misses.is_empty() && p.geometry.is_closed_preview());
    cfg.limits.misses = 1;
    assert_eq!(run(&Fun(sphere), cfg).unwrap_err(), Refusal::ProbeLimit);
}

#[test]
fn repeated_zero_tolerance_requires_explicit_permission() {
    let quantized = Fun(|p| {
        let s = sphere(p);
        if s.abs() <= 1e-6 { 0. } else { s }
    });
    let mut cfg = settings();
    assert_eq!(run(&quantized, cfg).unwrap_err(), Refusal::ZeroInterval);
    cfg.limits.zero_span = 2.1e-6;
    let p = run(&quantized, cfg).unwrap();
    assert!(
        p.repeated_zero_rays > 0
            && p.observed_zero_span > 0.
            && p.observed_zero_span <= cfg.limits.zero_span
    );
    cfg.limits.zero_span = cfg.probe;
    assert_eq!(run(&quantized, cfg).unwrap_err(), Refusal::InvalidSettings);
}

#[test]
fn microscopic_zero_then_interior_requires_an_explicit_bounded_report() {
    let rounded = Fun(|p| {
        let r = length(p);
        if r == 1. { 0. } else { r - 1. - 1e-6 }
    });
    let mut cfg = settings();
    assert_eq!(run(&rounded, cfg).unwrap_err(), Refusal::Reentry);
    cfg.limits.zero_span = 2e-6;
    let p = run(&rounded, cfg).unwrap();
    assert!(p.zero_then_inside_rays > 0 && p.observed_zero_span <= cfg.limits.zero_span);
    let outside_then_inside = Fun(|p| {
        let r = length(p);
        // A positive observation followed by a negative one on the next
        // sampled interval must refuse even with a numerical zero band.
        if r == 1. { 1e-14 } else { r - 1.2 }
    });
    assert_eq!(
        run(&outside_then_inside, cfg).unwrap_err(),
        Refusal::Reentry
    );
}

#[test]
fn intersecting_balls_keep_their_concave_and_convex_rims() {
    // Both balls contain the seed. The intersection plane cuts across
    // the initial angular cells. At the rim both radii are exactly one.
    let a = [0.36, 0.48, 0.];
    let b = a.map(|x| -x);
    for combine in [f64::min, f64::max] {
        let shape = Fun(|p| combine(length(sub(p, a)), length(sub(p, b))) - 1.);
        let mut cfg = settings();
        cfg.coordinates = Coordinates::Binary32;
        cfg.probe = 0.006;
        cfg.limits.triangles = 300_000;
        let result =
            mesh_with_budget(&shape, cfg, &mut Budget::new(300_000_000), &Stop::new()).unwrap();
        clean(&result);
        let mut upper = false;
        let mut lower = false;
        for &p in &result.geometry.vertices {
            let error = combine(length(sub(p, a)), length(sub(p, b))) - 1.;
            assert!(error.abs() < 1.0e-6_f64);
            if p[0].abs() < 1.0e-6_f64 && p[1].abs() < 1.0e-6_f64 {
                upper |= (p[2] - 0.8).abs() < 1.0e-6_f64;
                lower |= (p[2] + 0.8).abs() < 1.0e-6_f64;
            }
        }
        assert!(upper && lower);
    }
}
