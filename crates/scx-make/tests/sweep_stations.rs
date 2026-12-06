// Written for solidcorex. Apache-2.0.
//! A profile swept through placed stations (`sweep_stations`, PF1401): the pin's
//! `sweep_stations_prism` and `sweep_stations_scaled` (solidcore-ops `tests/sweep.rs`), and the
//! joined sweep that closes on itself (SolidCraft #2005's twisted ring), each held to a closed
//! form, and the refusals.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_curve::{Circle, Curve, Line};
use scx_make::loft::{LoftError, LoftRefusal, StationEnds, StationFaces, sweep_stations};
use scx_make::{Made, MakeError, PatchSide};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

type P = [f64; 3];

fn line(a: P, b: P) -> PatchSide {
    let (a, b) = (Point3::from_array(a), Point3::from_array(b));
    let c = Line::new(a, b - a).unwrap();
    PatchSide::new(Curve::Line(c), Extent1d::new(0.0, 1.0).unwrap())
}

fn polygon(at: &[P]) -> Vec<PatchSide> {
    (0..at.len())
        .map(|i| line(at[i], at[(i + 1) % at.len()]))
        .collect()
}

/// The pin's `square(x, y, s, z)`: the square of side `s` from `(x, y)` at height `z`.
fn square(x: f64, y: f64, s: f64, z: f64) -> Vec<PatchSide> {
    polygon(&[[x, y, z], [x + s, y, z], [x + s, y + s, z], [x, y + s, z]])
}

fn translate(t: P) -> Affine {
    Affine::translation(Vec3::new(t[0], t[1], t[2]))
}

/// The pin's `scale_up(s, z)`: `x` and `y` scaled by `s`, moved `z` up.
fn scale_up(s: f64, z: f64) -> Affine {
    Affine::from_axes(
        Vec3::new(s, 0.0, 0.0),
        Vec3::new(0.0, s, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(0.0, 0.0, z),
    )
}

fn swept(profile: &[PatchSide], stations: &[Affine], ends: StationEnds) -> Made<StationFaces> {
    let doc = Document::default();
    sweep_stations(profile, stations, ends, &mut PlainCx::new().cx(&doc)).unwrap()
}

#[track_caller]
fn solid(b: &Brep) {
    let doc = Document::default();
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Solid);
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

#[track_caller]
fn near(got: f64, want: f64, rel: f64) {
    assert!((got - want).abs() <= rel * want.abs(), "{got} vs {want}");
}

#[track_caller]
fn refused(profile: &[PatchSide], stations: &[Affine], ends: StationEnds) -> LoftRefusal {
    let doc = Document::default();
    match sweep_stations(profile, stations, ends, &mut PlainCx::new().cx(&doc)) {
        Err(MakeError::Loft(LoftError::Refused(r))) => r,
        other => panic!("not refused: {other:?}"),
    }
}

/// The pin's `sweep_stations_prism`: a 2 x 2 square carried 10 up through three stations,
/// capped, is the prism of volume 40.
#[test]
fn stations_prism() {
    let m = swept(
        &square(-1.0, -1.0, 2.0, 0.0),
        &[
            translate([0.0; 3]),
            translate([0.0, 0.0, 5.0]),
            translate([0.0, 0.0, 10.0]),
        ],
        StationEnds::Capped,
    );
    solid(&m.body);
    near(volume(&m.body), 40.0, 1e-9);
    let StationFaces::Capped(f) = &m.faces else {
        panic!("{:?}", m.faces)
    };
    assert!(f.caps.iter().all(Option::is_some));
}

/// The pin's `sweep_stations_scaled`: scaled by `s = 1 + z/10` on the way, the skin of degree 2
/// through three stations is that linear scaling exactly, so the volume is
/// `∫ (2 s)² dz = 4 · 10 · (2³ - 1) / 3`.
#[test]
fn stations_scaled() {
    let m = swept(
        &square(-1.0, -1.0, 2.0, 0.0),
        &[scale_up(1.0, 0.0), scale_up(1.5, 5.0), scale_up(2.0, 10.0)],
        StationEnds::Capped,
    );
    solid(&m.body);
    near(volume(&m.body), 4.0 * 10.0 * 7.0 / 3.0, 1e-9);
}

/// Open ends: a circle of radius 10 scaled to half on the way up 20 (SolidCraft's
/// cov-sweep-circle-scaled-half-is-a-frustum) is a sheet, traced to the one curve of each
/// section.
#[test]
fn stations_open_sheet() {
    let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let c = Circle::new(frame, Length::from_mm(10.0), Sense::Forward).unwrap();
    let profile = [PatchSide::new(
        Curve::Circle(c),
        Extent1d::new(0.0, TAU).unwrap(),
    )];
    let stations: Vec<Affine> = (0..=4)
        .map(|k| {
            let t = f64::from(k) / 4.0;
            scale_up(1.0 - 0.5 * t, 20.0 * t)
        })
        .collect();
    let m = swept(&profile, &stations, StationEnds::Open);
    let StationFaces::Open(sheet) = &m.faces else {
        panic!("{:?}", m.faces)
    };
    assert!(!sheet.faces.is_empty());
    for f in &sheet.faces {
        assert_eq!(f.sources.len(), stations.len(), "{f:?}");
    }
}

/// The station that carries an 8 x 8 square about `(30, 0, 0)` in the `xz` plane a fraction
/// `f` of the way round the `z` axis, turned `twist · f` about the way it travels (the circle's
/// tangent there).
fn round(f: f64, twist: f64) -> Affine {
    let c = Point3::new(30.0, 0.0, 0.0);
    let turn = Affine::rotation(c, Vec3::Y, twist * f).unwrap();
    let about = Affine::rotation(Point3::ORIGIN, Vec3::Z, TAU * f).unwrap();
    about * turn
}

fn ring_square() -> Vec<PatchSide> {
    polygon(&[
        [26.0, 0.0, -4.0],
        [34.0, 0.0, -4.0],
        [34.0, 0.0, 4.0],
        [26.0, 0.0, 4.0],
    ])
}

/// SolidCraft #2005: an 8 x 8 square swept a full turn round a circle of radius 30, turned a
/// quarter turn about the path on the way, joined: the last section is the first started at
/// its next corner, and the skin closes on itself there into one ring. Its centre follows the
/// circle (to the cubic skin's sag through 64 stations) and turning about it keeps its area, so
/// `V = A · 2 π R = 64 · 2 π · 30` (Pappus), within the skin's interpolation of the circle.
#[test]
fn stations_joined_twisted_ring() {
    let n = 64;
    let stations: Vec<Affine> = (0..=n)
        .map(|k| round(f64::from(k) / f64::from(n), FRAC_PI_2))
        .collect();
    let m = swept(&ring_square(), &stations, StationEnds::Joined);
    solid(&m.body);
    near(volume(&m.body), 64.0 * 2.0 * PI * 30.0, 1e-5);
    let StationFaces::Joined(walls) = &m.faces else {
        panic!("{:?}", m.faces)
    };
    assert_eq!(walls.faces.len(), 4);
}

/// With no twist the last section is the first as it is: the ring of the same volume.
#[test]
fn stations_joined_ring_untwisted() {
    let n = 64;
    let stations: Vec<Affine> = (0..=n)
        .map(|k| round(f64::from(k) / f64::from(n), 0.0))
        .collect();
    let m = swept(&ring_square(), &stations, StationEnds::Joined);
    solid(&m.body);
    near(volume(&m.body), 64.0 * 2.0 * PI * 30.0, 1e-5);
}

/// An eighth-turn twist leaves the last section turned off the first's corners: not joined.
#[test]
fn stations_joined_refused_off_the_corners() {
    let stations: Vec<Affine> = (0..=16)
        .map(|k| round(f64::from(k) / 16.0, FRAC_PI_4))
        .collect();
    assert_eq!(
        refused(&ring_square(), &stations, StationEnds::Joined),
        LoftRefusal::NotJoined
    );
}

/// The pin's argument checks: one station, and a map that flattens the profile.
#[test]
fn stations_refused_by_count_and_map() {
    let sq = square(-1.0, -1.0, 2.0, 0.0);
    assert_eq!(
        refused(&sq, &[translate([0.0; 3])], StationEnds::Capped),
        LoftRefusal::StationCount { count: 1 }
    );
    assert_eq!(
        refused(
            &sq,
            &[translate([0.0; 3]), scale_up(0.0, 5.0)],
            StationEnds::Capped
        ),
        LoftRefusal::StationMap { station: 1 }
    );
}
