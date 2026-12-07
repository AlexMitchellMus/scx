// Written for solidcorex. Apache-2.0.
//! The pin's #26424: sequential rounds up to equal radius over a convex mitre seam.
//!
//! A right-kite prism of height `H = 10` has its apex at the origin, interior wedge angle
//! `2 theta` there and legs `L = 40` long. Its two top legs are rounded `r = 2` with the mitre
//! turn, which leaves an elliptical mitre seam over the apex. The upright apex edge and that
//! seam are then rounded `R <= r` in one call, also with the mitre turn. The pin refused this
//! across three bands of `R` up to `r` (its band-cut pre-check, its side-to-discard choice in
//! `fillet_geom::p6`, now `same_station_other_rail_point`, and its equal-radius sphere limit).
//!
//! At `R = r` both legs' offsets collapse onto their axes, which meet: the ball stands still
//! and the seam's round is the lune of its sphere between the two great circles it touches
//! the legs along (scx-blend `closed::still::lune`). Below `r` the round's spine is the
//! ellipse its ball's centre runs on (`trace::centre::mitre`), and each rail is an exact
//! ellipse, the spine's image moved out radially from its leg's axis (`closed::mitre`, row
//! PF1862): the run is closed form, its net certified up to a knot short of the seam's
//! vanishing top and closed there by the pin's tangent piece.
//!
//! The counts are the pin's `[10, 21, 13]` and the collapsed rib where the seam's round
//! vanishes at the top (research 80 `BL52d`), as scx writes a vanishing end: `[10, 22, 13]`.
//!
//! At `R = r` the result is the simultaneous three-edge round's, whose volume has a closed
//! form (a sphere wedge of azimuthal sweep `pi - 2 theta` centred `(r / sin theta, 0, H - r)`):
//! `V = H L^2 tan(theta) - 2 (L - r cot(theta)) (1 - pi/4) r^2`
//! `  - (H - r) r^2 (cot(theta) - (pi/2 - theta)) - r^3 (cot(theta) - (pi - 2 theta)/3)`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI};
use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_bodyq::closest_to_point;
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

const L: f64 = 40.0;
const H: f64 = 10.0;
const R: f64 = 2.0;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The right-kite prism with interior wedge angle `wedge` degrees at its apex.
fn kite(wedge: f64) -> Brep {
    let theta = (0.5 * wedge).to_radians();
    let (ct, st) = (fmath::cos(theta), fmath::sin(theta));
    let plan = [
        [0.0, 0.0],
        [L * ct, -L * st],
        [L / ct, 0.0],
        [L * ct, L * st],
    ];
    let c: Vec<Point3> = [0.0, H]
        .iter()
        .flat_map(|&z| plan.iter().map(move |q| Point3::new(q[0], q[1], z)))
        .collect();
    let rings: [&[usize]; 6] = [
        &[0, 3, 2, 1],
        &[4, 5, 6, 7],
        &[0, 1, 5, 4],
        &[1, 2, 6, 5],
        &[2, 3, 7, 6],
        &[3, 0, 4, 7],
    ];
    scx_make::polyhedron(&c, &rings, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// The edge of `b` nearest `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let at = Point3::new(p[0], p[1], p[2]);
    let near = closest_to_point(b, &[], &edges, at, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    assert!(near.distance.mm() < 1e-3, "{p:?}: {near:?}");
    match near.member {
        scx_brep::Entity::Edge(e) => e,
        other => panic!("{p:?}: {other:?}"),
    }
}

/// How far `p` lies from `b`'s faces.
fn off(b: &Brep, p: [f64; 3]) -> f64 {
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let at = Point3::new(p[0], p[1], p[2]);
    closest_to_point(b, &faces, &[], at, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap()
        .distance
        .mm()
}

fn rounded(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Brep, String> {
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(b, &asks, &opts, cx))
        .map(|d| d.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// The kite with its top legs rounded `R` (mitred), then the apex edge and the mitre seam
/// rounded `big_r` in one call.
fn sequential(wedge: f64, big_r: f64) -> Result<Brep, String> {
    let theta = (0.5 * wedge).to_radians();
    let (ct, st) = (fmath::cos(theta), fmath::sin(theta));
    let b = kite(wedge);
    let legs = vec![
        edge_at(&b, [0.5 * L * ct, -0.5 * L * st, H]),
        edge_at(&b, [0.5 * L * ct, 0.5 * L * st, H]),
    ];
    let b = rounded(&b, legs, R).map_err(|e| format!("legs: {e}"))?;
    let seam_mid = [0.5 * R / st, 0.0, H - R + 0.5 * 3.0_f64.sqrt() * R];
    let chain = vec![edge_at(&b, [0.0, 0.0, 4.0]), edge_at(&b, seam_mid)];
    rounded(&b, chain, big_r)
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn equal_r_volume(wedge: f64) -> f64 {
    let theta = (0.5 * wedge).to_radians();
    let cot = fmath::cos(theta) / fmath::sin(theta);
    H * L * L * fmath::tan(theta)
        - 2.0 * (L - R * cot) * (1.0 - PI / 4.0) * R * R
        - (H - R) * R * R * (cot - (PI / 2.0 - theta))
        - R * R * R * (cot - (PI - 2.0 * theta) / 3.0)
}

/// One wedge angle's radii in increasing order: each builds one solid of the pin's counts
/// plus the collapsed rib (`[10, 22, 13]`) whose volume falls as the radius grows, the upright round's cylinder through
/// its probe, and at `R = r` the closed form's volume and the sphere patch's probe.
fn sweep(wedge: f64, radii: &[f64]) -> Vec<String> {
    let theta = (0.5 * wedge).to_radians();
    let mut prev = f64::INFINITY;
    let mut failed = Vec::new();
    for &big_r in radii {
        let case = format!("{wedge} deg R {big_r}");
        let b = match sequential(wedge, big_r) {
            Ok(b) => b,
            Err(e) => {
                failed.push(format!("{case}: {e}"));
                continue;
            }
        };
        let class = with_cx(|cx| scx_check::check(&b, cx, Scope::Full).unwrap().class);
        let v = vol(&b);
        let x_cyl = big_r / fmath::sin(theta) - big_r;
        let probes = [
            off(&b, [x_cyl, 0.0, 0.5 * H]),
            off(&b, [R / fmath::sin(theta), 0.0, H]),
        ];
        let mut bad = class != Class::Solid
            || counts(&b) != [10, 22, 13]
            || v >= prev
            || v.is_nan()
            || probes.iter().any(|&d| d >= 1e-6 || d.is_nan());
        let mut extra = String::new();
        if big_r == R {
            let want = equal_r_volume(wedge);
            let u = FRAC_1_SQRT_2;
            let on_sphere = off(&b, [R / fmath::sin(theta) - R * u, 0.0, H - R + R * u]);
            bad |= (v - want).abs() > 1e-9 * want
                || v.is_nan()
                || on_sphere >= 1e-6
                || on_sphere.is_nan();
            extra = format!(", closed form {want}, sphere probe {on_sphere:e}");
        }
        if bad {
            failed.push(format!(
                "{case}: {class:?} {:?} volume {v} (last {prev}), probes {probes:?}{extra}",
                counts(&b)
            ));
        }
        prev = v;
    }
    failed
}

/// #26424 part 3 (the pin's equal-radius sphere limit): at `R = r` the seam's round is the
/// still ball's lune, acute, right and obtuse, each at the closed form's volume.
#[test]
fn equal_radius_mitre_seams_round_to_the_closed_form() {
    let mut failed = Vec::new();
    for wedge in [30.0, 45.0, 60.0, 90.0, 120.0] {
        failed.extend(sweep(wedge, &[R]));
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The pin's volumes (303f928276) of radii below `r`, by wedge angle and radius.
const PIN: [(f64, f64, f64); 5] = [
    (45.0, 1.8, 6_523.293_227_957_791),
    (45.0, 1.95, 6_516.748_952_572_671),
    (45.0, 1.995, 6_514.680_508_661_955),
    (30.0, 1.9, 4_139.848_905_842_667),
    (30.0, 1.99, 4_131.830_880_027_004),
];

/// Each of `PIN`'s cases of wedge angle `wedge` and a radius in `radii` that built: its volume
/// against the pin's, to `1e-10` relative: ten times the volume's own accuracy (the march
/// the closed-form run replaced left 45 degrees `R = 1.95` `3.4e-10` off; row PF1862's run
/// keeps every row within `1e-14`).
fn against_pin(wedge: f64, radii: &[f64]) -> Vec<String> {
    PIN.iter()
        .filter(|(w, r, _)| *w == wedge && radii.contains(r))
        .filter_map(|&(w, r, want)| {
            let v = vol(&sequential(w, r).ok()?);
            ((v - want).abs() > 1e-10 * want)
                .then(|| format!("{w} deg R {r}: volume {v}, pin {want}"))
        })
        .collect()
}

/// #26424 part 1: the 45 degree corner over the two lower bands the pin refused. The seam
/// between the leg rounds is an ellipse: the round's spine is the conic its ball's centre runs
/// on (scx-blend `trace::centre::mitre`), the pin's trace on the legs' offsets.
#[test]
fn an_acute_mitre_seam_rounds_up_to_the_legs_radius() {
    let radii = [1.5, 1.7, 1.8, 1.95, 2.0];
    let mut failed = sweep(45.0, &radii);
    failed.extend(against_pin(45.0, &radii));
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// #26424 part 2: acute, right and obtuse corners.
#[test]
fn mitre_seams_of_other_wedge_angles_round_up_to_the_legs_radius() {
    let mut failed = Vec::new();
    for (wedge, radii) in [
        (30.0, &[1.7, 1.9, 2.0][..]),
        (60.0, &[1.7, 1.9, 2.0][..]),
        (90.0, &[1.9, 2.0][..]),
        (120.0, &[2.0][..]),
    ] {
        failed.extend(sweep(wedge, radii));
        failed.extend(against_pin(wedge, radii));
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// #26424's band just below `r` (`R` within `0.01 r` of it), which the pin builds. A march
/// toward the seam's vanishing top end stalled there (its steps shrink with the square of the
/// distance to it, faster the smaller `r - R` is); the closed-form run (row PF1862) places its
/// closing knot from the rails' closed form instead, and builds the pin's volumes.
#[test]
fn mitre_seams_round_just_below_the_legs_radius() {
    let mut failed = Vec::new();
    for (wedge, radii) in [(45.0, &[1.995][..]), (30.0, &[1.99][..])] {
        failed.extend(sweep(wedge, radii));
        failed.extend(against_pin(wedge, radii));
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
