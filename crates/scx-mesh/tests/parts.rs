// Written for solidcorex. Apache-2.0.
//! Shoulder parts (research 78 ME5): meshes built here by construction, cut at their
//! shoulders into extrusions, joined and proven, and checked against closed-form volumes
//! derived here, not the pin's numbers.
//!
//! - Stepped cylinders of 96-gons, each ring at its own angular phase and its `x, y`
//!   rounded to `f32` (the pin's `MR/tests.rs:466` and `:984` shapes, rebuilt here): two
//!   steps `144π·4 + 64π·5 = 896π`, three steps `144π·4 + 100π·3 + 64π·3 = 1068π`.
//! - The same, turned off the world axes and rounded to `f32` again (the pin's
//!   `MR/tests.rs:516` and `:1022` cases).
//! - Parts with no shoulder (an octahedron, `4000/3`; a cube trimmed by `x + y + z <= 30`,
//!   `20³`'s simplex `30³/6` less three corners `10³/6`, `4000`; a box, `800`): typed as
//!   not shoulder parts, their faceted bodies at the truth.
//! - Refusals and endings, typed: a deviation below the resolution, an open mesh, more
//!   than [`MAX_TRIANGLES`], a spent budget and a stop.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{PI, TAU};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{RelAccuracy, faceted_volume, volume};
use scx_mesh::{
    Fit, MAX_TRIANGLES, MeshError, MeshRefusal, NotParts, Parted, Proof, Recognised, TriMesh, Weld,
    faceted, parts, vertex_distances, weld,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

fn mesh(soup: &[[Point3; 3]]) -> TriMesh {
    weld(soup, Weld::Exact, &doc()).unwrap()
}

fn run(
    mesh: &TriMesh,
    fit: f64,
    settings: &Settings,
    stop: &Stop,
) -> Result<Recognised<Parted, NotParts>, MeshError> {
    let doc = doc();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
    parts(mesh, Fit { deviation: mm(fit) }, &mut cx)
}

fn recognise(mesh: &TriMesh, fit: f64) -> Result<Recognised<Parted, NotParts>, MeshError> {
    run(mesh, fit, &Settings::new(), &Stop::new())
}

fn volume_of(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A stack of cylinders as one closed mesh: `rings` of `(radius, z, phase)` from the bottom,
/// `n` points each at angles `(i + phase)·τ/n`, `x, y` rounded to `f32`; each ring joined
/// to the next, fans at the bottom and top centres.
fn stepped(n: usize, rings: &[(f64, f64, f64)]) -> Vec<[Point3; 3]> {
    let f = |x: f64| f64::from(x as f32);
    let ring: Vec<Vec<Point3>> = rings
        .iter()
        .map(|&(r, z, phase)| {
            (0..n)
                .map(|i| {
                    let a = (i as f64 + phase) * TAU / n as f64;
                    Point3::new(f(r * cos(a)), f(r * sin(a)), z)
                })
                .collect()
        })
        .collect();
    let mut soup = Vec::new();
    for w in ring.windows(2) {
        let (lo, hi) = (&w[0], &w[1]);
        for i in 0..n {
            let j = (i + 1) % n;
            soup.push([lo[i], lo[j], hi[j]]);
            soup.push([lo[i], hi[j], hi[i]]);
        }
    }
    let (bottom, top) = (&ring[0], &ring[ring.len() - 1]);
    let b = Point3::new(0.0, 0.0, rings[0].1);
    let t = Point3::new(0.0, 0.0, rings[rings.len() - 1].1);
    for i in 0..n {
        let j = (i + 1) % n;
        soup.push([b, bottom[j], bottom[i]]);
        soup.push([t, top[i], top[j]]);
    }
    soup
}

const TWO_STEPS: [(f64, f64, f64); 4] = [
    (12.0, 0.0, 0.0),
    (12.0, 4.0, 0.3),
    (8.0, 4.0, 0.7),
    (8.0, 9.0, 0.1),
];

const THREE_STEPS: [(f64, f64, f64); 6] = [
    (12.0, 0.0, 0.0),
    (12.0, 4.0, 0.3),
    (10.0, 4.0, 0.7),
    (10.0, 7.0, 0.1),
    (8.0, 7.0, 0.8),
    (8.0, 10.0, 0.2),
];

/// The volume bound for cylinders of radius error at most `delta`: `Σ 2π·r·h·δ` over the
/// steps (`(r, h)`), to first order.
fn wall_bound(steps: &[(f64, f64)], delta: f64) -> f64 {
    steps.iter().map(|&(r, h)| TAU * r * h * delta).sum()
}

fn found(mesh: &TriMesh, fit: f64) -> Parted {
    match recognise(mesh, fit).unwrap() {
        Recognised::Found(p) => p,
        Recognised::NotRecognised { why } => panic!("not parts: {why:?}"),
    }
}

/// The parted body: every piece a prism, the union proven within the fit and every mesh
/// vertex within it by the closed-form distances, the volume within `bound` of `truth`.
fn assert_parted(p: &Parted, mesh: &TriMesh, pieces: usize, fit: f64, truth: f64, bound: f64) {
    assert_eq!(p.pieces.len(), pieces, "pieces");
    assert_eq!(p.cuts.len(), pieces - 1, "cuts");
    assert!(
        matches!(p.proof, Proof::Proven { deviation, .. } if deviation.mm() <= fit),
        "{:?}",
        p.proof
    );
    let d = vertex_distances(mesh, &p.body, &Stop::new()).unwrap();
    let worst = d.iter().map(|d| d.upper.mm()).fold(0.0, f64::max);
    assert!(worst <= fit, "a vertex {worst} from the union");
    let v = volume_of(&p.body);
    assert!((v - truth).abs() <= bound, "volume {v}, truth {truth}");
}

#[test]
fn two_stepped_cylinders_are_896_pi() {
    let mesh = mesh(&stepped(96, &TWO_STEPS));
    let p = found(&mesh, 0.05);
    // The 96-gons' points lie on the circles within f32's rounding (below 1e-5 at r = 12):
    // the fitted radii within 5e-5 of the truth bound the volume.
    let bound = wall_bound(&[(12.0, 4.0), (8.0, 5.0)], 5e-5);
    assert_parted(&p, &mesh, 2, 0.05, 896.0 * PI, bound);
    let cut = p.cuts[0];
    assert!((cut.normal - Vec3::new(0.0, 0.0, 1.0)).length() < 1e-12);
    assert!((cut.height.mm() - 4.0).abs() < 1e-12);
    // Bottom, wall, shoulder, wall, top, once the union merges the shoulder's coplanar
    // faces.
    assert_eq!(p.body.faces().len(), 5);
}

#[test]
fn three_stepped_cylinders_are_1068_pi() {
    let mesh = mesh(&stepped(96, &THREE_STEPS));
    let p = found(&mesh, 0.05);
    let bound = wall_bound(&[(12.0, 4.0), (10.0, 3.0), (8.0, 3.0)], 5e-5);
    assert_parted(&p, &mesh, 3, 0.05, 1068.0 * PI, bound);
    // The larger shoulder (44π at z = 4) is cut first, the 36π one at z = 7 second.
    assert!((p.cuts[0].height.mm() - 4.0).abs() < 1e-12);
    assert!((p.cuts[1].height.mm() - 7.0).abs() < 1e-12);
    assert_eq!(p.body.faces().len(), 7);
}

/// A convex polyhedron from its faces' corners, each fanned and turned out of `inside`.
fn polyhedron(faces: &[Vec<Point3>], inside: Point3) -> Vec<[Point3; 3]> {
    let mut soup = Vec::new();
    for f in faces {
        for k in 1..f.len() - 1 {
            let (a, b, c) = (f[0], f[k], f[k + 1]);
            if (b - a).cross(c - a).dot(a - inside) > 0.0 {
                soup.push([a, b, c]);
            } else {
                soup.push([a, c, b]);
            }
        }
    }
    soup
}

fn assert_no_shoulder(soup: &[[Point3; 3]], truth: f64) {
    let mesh = mesh(soup);
    match recognise(&mesh, 0.05).unwrap() {
        Recognised::NotRecognised { why } => assert_eq!(why, NotParts::NoShoulder),
        Recognised::Found(p) => panic!("parted into {}", p.pieces.len()),
    }
    let doc = doc();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let f = faceted(
        &mesh,
        Fit {
            deviation: mm(0.05),
        },
        &mut cx,
    )
    .unwrap();
    let v = faceted_volume(&f.made.body).unwrap();
    assert!(
        (v - truth).abs() <= 1e-9 * truth,
        "volume {v}, truth {truth}"
    );
}

#[test]
fn an_octahedron_has_no_shoulder() {
    let p = |x, y, z| Point3::new(x, y, z);
    let r = 10.0;
    let mut faces = Vec::new();
    for sx in [-r, r] {
        for sy in [-r, r] {
            for sz in [-r, r] {
                faces.push(vec![p(sx, 0.0, 0.0), p(0.0, sy, 0.0), p(0.0, 0.0, sz)]);
            }
        }
    }
    // Eight tetrahedra of legs r: 8·r³/6.
    assert_no_shoulder(&polyhedron(&faces, Point3::ORIGIN), 4000.0 / 3.0);
}

#[test]
fn a_chamfered_cube_has_no_shoulder() {
    let p = |x, y, z| Point3::new(x, y, z);
    let faces = vec![
        vec![
            p(0., 0., 0.),
            p(20., 0., 0.),
            p(20., 10., 0.),
            p(10., 20., 0.),
            p(0., 20., 0.),
        ],
        vec![
            p(0., 0., 0.),
            p(0., 0., 20.),
            p(0., 10., 20.),
            p(0., 20., 10.),
            p(0., 20., 0.),
        ],
        vec![
            p(0., 0., 0.),
            p(20., 0., 0.),
            p(20., 0., 10.),
            p(10., 0., 20.),
            p(0., 0., 20.),
        ],
        vec![p(20., 0., 0.), p(20., 10., 0.), p(20., 0., 10.)],
        vec![p(0., 20., 0.), p(10., 20., 0.), p(0., 20., 10.)],
        vec![p(0., 0., 20.), p(10., 0., 20.), p(0., 10., 20.)],
        vec![
            p(20., 10., 0.),
            p(10., 20., 0.),
            p(0., 20., 10.),
            p(0., 10., 20.),
            p(10., 0., 20.),
            p(20., 0., 10.),
        ],
    ];
    // The cube [0, 20]³ below x + y + z = 30: the simplex 30³/6 less the three corners
    // past a face, 10³/6 each.
    let truth = 30.0 * 30.0 * 30.0 / 6.0 - 3.0 * (10.0 * 10.0 * 10.0) / 6.0;
    assert_no_shoulder(&polyhedron(&faces, p(5., 5., 5.)), truth);
}

#[test]
fn a_box_has_no_shoulder() {
    let p = |x, y, z| Point3::new(x, y, z);
    let (a, b, c) = (20.0, 10.0, 4.0);
    let faces = vec![
        vec![p(0., 0., 0.), p(a, 0., 0.), p(a, b, 0.), p(0., b, 0.)],
        vec![p(0., 0., c), p(a, 0., c), p(a, b, c), p(0., b, c)],
        vec![p(0., 0., 0.), p(a, 0., 0.), p(a, 0., c), p(0., 0., c)],
        vec![p(0., b, 0.), p(a, b, 0.), p(a, b, c), p(0., b, c)],
        vec![p(0., 0., 0.), p(0., b, 0.), p(0., b, c), p(0., 0., c)],
        vec![p(a, 0., 0.), p(a, b, 0.), p(a, b, c), p(a, 0., c)],
    ];
    assert_no_shoulder(&polyhedron(&faces, p(1., 1., 1.)), a * b * c);
}

#[test]
fn refusals_and_endings_are_typed() {
    let soup = stepped(96, &TWO_STEPS);
    let m = mesh(&soup);
    assert!(matches!(
        recognise(&m, 1e-7),
        Err(MeshError::Refused(MeshRefusal::DeviationBelowResolution))
    ));
    let open = mesh(&soup[1..]);
    assert!(matches!(
        recognise(&open, 0.05),
        Err(MeshError::Refused(MeshRefusal::OpenEdge { .. }))
    ));
    // 8n triangles: n = MAX_TRIANGLES / 8 + 1 is past the bound.
    let big = mesh(&stepped(MAX_TRIANGLES / 8 + 1, &TWO_STEPS));
    assert!(matches!(
        recognise(&big, 0.05),
        Err(MeshError::Refused(MeshRefusal::TooManyTriangles { triangles })) if triangles > MAX_TRIANGLES
    ));
    assert!(matches!(
        run(&m, 0.05, &Settings::new().with_budget(1000), &Stop::new()),
        Err(MeshError::Exhausted(_))
    ));
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        run(&m, 0.05, &Settings::new(), &stop),
        Err(MeshError::Stopped)
    ));
}

/// `soup` turned by 0.43 about `(1, 2, 3)` and moved by `(13, -9, 7)`, rounded to `f32`:
/// no axis is the world's and no shoulder is flat to better than the rounding.
fn turned(soup: &[[Point3; 3]]) -> Vec<[Point3; 3]> {
    let k = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap().as_vec();
    let (c, s) = (cos(0.43), sin(0.43));
    let f = |x: f64| f64::from(x as f32);
    soup.iter()
        .map(|t| {
            t.map(|p| {
                let v = p.to_vec();
                let r = v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c));
                Point3::new(f(r.x + 13.0), f(r.y - 9.0), f(r.z + 7.0))
            })
        })
        .collect()
}

#[test]
fn turned_steps_keep_their_volumes() {
    // The rounding moves each point by under 2e-6 at these coordinates: the same 5e-5
    // radius bound holds.
    let m = mesh(&turned(&stepped(96, &TWO_STEPS)));
    let bound = wall_bound(&[(12.0, 4.0), (8.0, 5.0)], 5e-5);
    assert_parted(&found(&m, 0.05), &m, 2, 0.05, 896.0 * PI, bound);
    let m = mesh(&turned(&stepped(96, &THREE_STEPS)));
    let bound = wall_bound(&[(12.0, 4.0), (10.0, 3.0), (8.0, 3.0)], 5e-5);
    assert_parted(&found(&m, 0.05), &m, 3, 0.05, 1068.0 * PI, bound);
}
