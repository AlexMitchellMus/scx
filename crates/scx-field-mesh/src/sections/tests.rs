// Written for solidcorex. Apache-2.0.
use super::*;
use core::f64::consts::TAU;
use scx_num::fmath::atan2;

struct Scalar<F>(F);

impl<F: Fn([f64; 3]) -> Result<f64, Error>> Field for Scalar<F> {
    fn sample(&self, p: [f64; 3]) -> Result<f64, Error> {
        (self.0)(p)
    }
    fn sample_with(&self, p: [f64; 3], budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        charge(budget, stop, 1)?;
        self.sample(p)
    }
}

// A noncircular, tapered profile cannot be reconstructed from the guide alone.
fn ellipse([x, y, z]: [f64; 3]) -> f64 {
    ((x * x + 4. * y * y).sqrt() - 1. - 0.25 * z)
        .max(-z)
        .max(z - 2.)
}

fn axial(z: f64, x: Vec3) -> Result<Frame, Error> {
    Frame::new(Point3::new(0., 0., z), Vec3::Z, x).ok_or(Error::Invalid)
}
fn settings() -> Settings {
    Settings {
        spokes: 12,
        outer_radius: Length::from_mm(2.),
        radial_tolerance: Length::from_mm(1e-6),
        cap_inset: Length::from_mm(1e-5),
    }
}

#[test]
fn tapered_profile_caps_share_rims_and_face_outward() -> Result<(), Error> {
    let guide = [Frame::WORLD, axial(1., Vec3::X)?, axial(2., Vec3::X)?];
    let opts = settings();
    let n = opts.spokes as usize;
    let mesh = preview(
        &Scalar(|p| Ok(ellipse(p))),
        &guide,
        opts,
        &mut Budget::unlimited(),
        &Stop::new(),
    )?;
    assert_eq!(mesh.vertices.len(), guide.len() * n + 2);
    assert_eq!(mesh.triangles.len(), 2 * guide.len() * n);
    assert!(mesh.is_closed_preview());
    let shells = mesh
        .shell_orientations(100_000)
        .map_err(|_| Error::Unknown)?;
    assert_eq!(shells.len(), 1);
    assert!(shells.iter().all(|s| s.outward));
    for (j, ring) in mesh
        .vertices
        .get(1..)
        .ok_or(Error::Defect)?
        .chunks_exact(n)
        .enumerate()
    {
        let height = j as f64;
        let z = height.clamp(opts.cap_inset.mm(), 2. - opts.cap_inset.mm());
        for &[x, y, h] in ring {
            assert_eq!(height, h);
            assert!(
                ((x * x + 4. * y * y).sqrt() - 1. - 0.25 * z).abs() <= opts.radial_tolerance.mm()
            );
        }
    }
    Ok(())
}

#[test]
fn metered_replay_and_interruptions() -> Result<(), Error> {
    let guide = [Frame::WORLD, axial(2., Vec3::X)?];
    let stop = Stop::new();
    let mut full = Budget::unlimited();
    let make = |budget: &mut Budget| {
        preview(
            &Scalar(|p| Ok(ellipse(p))),
            &guide,
            settings(),
            budget,
            &stop,
        )
    };
    let first = make(&mut full)?;
    // Two stations, two extra cap centres and one intervening midpoint.
    // Each spoke samples the outer bound, 21 bisections and two cap
    // probes. Both the mesher and this test provider charge per sample.
    let rims = u64::from(settings().spokes) * 2;
    let samples = 5 + rims * (1 + 21 + 2);
    assert_eq!(full.used(), rims + 2 + 2 * samples + 2 * rims);
    let mut exact = Budget::new(full.used());
    let second = make(&mut exact)?;
    assert_eq!(first.vertices, second.vertices);
    assert_eq!(first.triangles, second.triangles);
    assert_eq!(exact.remaining(), 0);
    let mut short = Budget::new(full.used() - 1);
    assert!(matches!(make(&mut short), Err(Error::Limit)));
    assert_eq!(short.used(), full.used());
    let interrupted = Scalar(|p| {
        stop.set();
        Ok(ellipse(p))
    });
    assert!(matches!(
        preview(&interrupted, &guide, settings(), &mut full, &stop),
        Err(Error::Cancelled)
    ));
    assert!(matches!(make(&mut full), Err(Error::Cancelled)));
    Ok(())
}

#[test]
fn rejects_bad_input_missing_brackets_and_provider_errors() -> Result<(), Error> {
    let guide = [Frame::WORLD, axial(2., Vec3::X)?];
    let err = |field: &dyn Field, opt| {
        preview(field, &guide, opt, &mut Budget::unlimited(), &Stop::new()).err()
    };
    let opts = settings();
    let field = Scalar(|p| Ok(ellipse(p)));
    for invalid in [
        Settings { spokes: 2, ..opts },
        Settings {
            radial_tolerance: Length::from_mm(0.),
            ..opts
        },
        Settings {
            outer_radius: Length::from_mm(f64::NAN),
            ..opts
        },
        Settings {
            cap_inset: Length::from_mm(f64::INFINITY),
            ..opts
        },
    ] {
        assert_eq!(err(&field, invalid), Some(Error::Invalid));
    }
    assert_eq!(
        err(
            &field,
            Settings {
                spokes: u32::MAX,
                ..opts
            }
        ),
        Some(Error::Limit)
    );
    assert_eq!(
        err(
            &field,
            Settings {
                outer_radius: Length::from_mm(0.9),
                ..opts
            }
        ),
        Some(Error::Unknown)
    );
    assert_eq!(
        err(
            &field,
            Settings {
                radial_tolerance: Length::from_mm(1e-30),
                ..opts
            }
        ),
        Some(Error::Unknown)
    );
    // Both end sections exist, but they belong to disconnected pieces.
    let split = Scalar(|p: [f64; 3]| Ok(ellipse(p).max(0.1 - (p[2] - 1.).abs())));
    assert_eq!(err(&split, opts), Some(Error::Unknown));
    // A pipe without end planes must not be silently capped.
    assert_eq!(
        err(&Scalar(|[x, y, _]: [f64; 3]| Ok(x * x + y * y - 1.)), opts),
        Some(Error::Unknown)
    );
    assert_eq!(err(&Scalar(|_| Ok(f64::NAN)), opts), Some(Error::Unknown));
    assert_eq!(
        err(&Scalar(|_| Err(Error::Missing)), opts),
        Some(Error::Missing)
    );
    Ok(())
}

#[test]
fn rejects_overlapping_insets_repeated_stations_and_twists() -> Result<(), Error> {
    let first = Frame::WORLD;
    let middle = axial(1., Vec3::X)?;
    let last = axial(2., Vec3::X)?;
    let err = |guide: &[Frame], opts| {
        preview(
            &Scalar(|p| Ok(ellipse(p))),
            guide,
            opts,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .err()
    };
    assert_eq!(err(&[first], settings()), Some(Error::Invalid));
    assert_eq!(
        err(&[first, middle, middle, last], settings()),
        Some(Error::Unknown)
    );
    assert_eq!(
        err(&[first, axial(2., -Vec3::X)?], settings()),
        Some(Error::Unknown)
    );
    assert_eq!(
        err(
            &[first, last],
            Settings {
                cap_inset: Length::from_mm(1.1),
                ..settings()
            }
        ),
        Some(Error::Unknown)
    );
    Ok(())
}

#[test]
fn refuses_unrepresentable_rim_coordinates() -> Result<(), Error> {
    let base = 1e14;
    let frame = |z| Frame::new(Point3::new(base, 0., z), Vec3::Z, Vec3::X).ok_or(Error::Invalid);
    let field = Scalar(|[x, y, z]: [f64; 3]| Ok(ellipse([x - base, y, z])));
    let guide = [frame(0.)?, frame(2.)?];
    assert!(matches!(
        preview(
            &field,
            &guide,
            settings(),
            &mut Budget::unlimited(),
            &Stop::new()
        ),
        Err(Error::Unknown)
    ));
    Ok(())
}

#[test]
fn long_tightly_spaced_helix_uses_each_local_turn() -> Result<(), Error> {
    let major = 4.;
    let radius = 0.4;
    let pitch = 0.97;
    let rise = pitch / TAU;
    let turns = 40;
    let steps = 16;
    let end = f64::from(turns) * TAU;
    let guide = (0..=steps * turns)
        .map(|i| {
            let t = TAU * f64::from(i) / f64::from(steps);
            let (s, c) = sin_cos(t);
            Frame::new(
                Point3::new(major * c, major * s, rise * t),
                Vec3::new(-major * s, major * c, rise),
                Vec3::new(c, s, 0.),
            )
            .ok_or(Error::Invalid)
        })
        .collect::<Result<Vec<_>, _>>()?;
    // Recover the nearest turn from the point, then solve orthogonality
    // to its tangent independently of the supplied discrete frames.
    let field = Scalar(|[x, y, z]: [f64; 3]| {
        let a = atan2(y, x);
        let mut t = a + TAU * ((z - rise * a) / pitch).round();
        for _ in 0..4 {
            let (s, c) = sin_cos(t);
            t += (major * (y * c - x * s) + rise * (z - rise * t))
                / (major * (x * c + y * s) + rise * rise);
        }
        let (s, c) = sin_cos(t);
        let r = Vec3::new(x - major * c, y - major * s, z - rise * t).length();
        Ok((r - radius).max(-t).max(t - end))
    });
    let opts = Settings {
        spokes: 8,
        outer_radius: Length::from_mm(0.46),
        radial_tolerance: Length::from_mm(1e-4),
        ..settings()
    };
    let mesh = preview(&field, &guide, opts, &mut Budget::unlimited(), &Stop::new())?;
    assert!(mesh.is_closed_preview());
    let n = opts.spokes as usize;
    assert_eq!(mesh.vertices.len(), guide.len() * n + 2);
    for (frame, ring) in guide
        .iter()
        .zip(mesh.vertices.get(1..).ok_or(Error::Defect)?.chunks_exact(n))
    {
        for &p in ring {
            let v = Point3::from(p) - frame.origin();
            assert!((v.length() - radius).abs() < opts.radial_tolerance.mm());
            assert!(v.dot(frame.z().as_vec()).abs() < 1e-12);
        }
    }
    Ok(())
}
