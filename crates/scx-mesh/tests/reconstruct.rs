// Written for solidcorex. Apache-2.0.
//! Reconstruction (research 78 ME6): meshes built here by construction or tessellated
//! from prisms of known regions, reconstructed through every form in order, and checked
//! against closed forms derived here, not the pin's numbers.
//!
//! - The truth row (78 §7.1 ME6): MK14 prisms (a box, a disc, a plate with a hole, and a
//!   field of four regions with an island in a hole), each in a plain and a tilted frame,
//!   tessellated, welded and reconstructed: an extrusion, its volume within the faces'
//!   area times the proven deviation and the chord of `Σ A·h` (`scx_testkit::solid`), each
//!   recognised face standing for exactly the triangles of one tessellated face.
//! - Stepped cylinders of 96-gons, plain and turned (the pin's `MR/tests.rs:505`, `:515`,
//!   `:981` shapes): shoulder parts, `896π` and `1068π`, with why they are not one prism.
//! - Radial damage past the fit on the stepped cylinder (the pin's `:525`): faceted, at the
//!   mesh's own exact volume (the faceted body's vertices are the mesh's).
//! - An octahedron (`4000/3`) and a chamfered cube (`4000`) (the pin's `:628`, `:640`):
//!   faceted, one face per flat, at the truth exactly.
//! - Octahedra with a cavity and a disjoint shell (the pin's `:770`): `4/3·(10³ − 2³ + 3³)`.
//! - A box far from the origin (the pin's `:932`): an extrusion, its vertices the mesh's.
//! - Refusals and endings, typed: a deviation below the resolution, an open mesh, no
//!   triangles, more than [`MAX_TRIANGLES`], a spent budget and a stop.
//!
//! The other pin cases are the forms' own tests (`extrusion.rs`, `parts.rs`,
//! `faceted.rs`); the collinear sliver (`:721`) is the weld's refusal of a triangle of no
//! area, and the cap triangulation cases (`:540`, `:581`) are scx-tess's.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{PI, TAU};
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Span, prism};
use scx_mass::{RelAccuracy, faceted_volume, volume};
use scx_mesh::{
    Form, MAX_TRIANGLES, MeshError, MeshRefusal, NotExtrusion, NotParts, Proof, Reconstructed,
    TriMesh, Weld, reconstruct, vertex_distances, weld,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, hypot, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_tess::{TessSpec, tessellate};
use scx_testkit::profile::Seg;
use scx_testkit::solid;

const FIT: f64 = 0.05;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

const fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn mesh(soup: &[[Point3; 3]]) -> TriMesh {
    weld(soup, Weld::Exact, &doc()).unwrap()
}

fn run(
    mesh: &TriMesh,
    fit: f64,
    settings: &Settings,
    stop: &Stop,
) -> Result<Reconstructed, MeshError> {
    let doc = doc();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
    reconstruct(mesh, scx_mesh::Fit { deviation: mm(fit) }, &mut cx)
}

fn rebuild(mesh: &TriMesh) -> Reconstructed {
    run(mesh, FIT, &Settings::new(), &Stop::new()).unwrap()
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

/// The proven deviation; panics when the proof is not within the fit.
fn proven(r: &Reconstructed) -> f64 {
    match r.proof {
        Proof::Proven { deviation, .. } if deviation.mm() <= FIT => deviation.mm(),
        ref other => panic!("not proven within the fit: {other:?}"),
    }
}

/// Every triangle in exactly one face's list, one list per face, and every mesh vertex
/// within the fit of the body.
fn assert_sound(r: &Reconstructed, mesh: &TriMesh) {
    let mut all: Vec<usize> = r
        .faces
        .iter()
        .flat_map(|s| s.triangles.iter().map(|t| t.index()))
        .collect();
    all.sort_unstable();
    assert_eq!(all, (0..mesh.triangles().len()).collect::<Vec<_>>());
    assert_eq!(r.faces.len(), r.body.faces().len());
    let d = vertex_distances(mesh, &r.body, &Stop::new()).unwrap();
    let worst = d.iter().map(|d| d.upper.mm()).fold(0.0, f64::max);
    assert!(worst <= FIT, "a vertex {worst} from the body");
}

// The truth row: prisms tessellated and reconstructed.

fn line(a: [f64; 2], b: [f64; 2]) -> Seg {
    Seg::Line { start: a, end: b }
}

fn rect(a: [f64; 2], b: [f64; 2]) -> Vec<Seg> {
    let pts = [a, [b[0], a[1]], b, [a[0], b[1]]];
    (0..4).map(|i| line(pts[i], pts[(i + 1) % 4])).collect()
}

fn circle(c: [f64; 2], r: f64, ccw: bool) -> Vec<Seg> {
    let s = [c[0] + r, c[1]];
    vec![Seg::Arc {
        centre: c,
        start: s,
        end: s,
        ccw,
    }]
}

/// A region as truth loops (outer counter-clockwise, holes clockwise) to the planar
/// layer's.
fn region(loops: &[Vec<Seg>]) -> Region {
    let seg = |s: &Seg| match *s {
        Seg::Line { start, end } => Segment::line(Point2::from(start), Point2::from(end)),
        Seg::Arc {
            centre,
            start,
            end,
            ccw,
        } => {
            let sense = if ccw { Sense::Forward } else { Sense::Reversed };
            if start == end {
                let r = hypot(start[0] - centre[0], start[1] - centre[1]);
                Segment::circle(Point2::from(centre), r, sense)
            } else {
                Segment::arc(
                    Point2::from(centre),
                    Point2::from(start),
                    Point2::from(end),
                    sense,
                )
            }
        }
    };
    Region::new(
        loops[0].iter().map(seg).collect(),
        loops[1..]
            .iter()
            .map(|h| h.iter().map(seg).collect())
            .collect(),
        doc().resolution(),
    )
    .unwrap()
}

/// A plate with a round hole, a disc island in the hole, a disc beside the plate and a
/// triangle far off.
fn field() -> Vec<Vec<Vec<Seg>>> {
    vec![
        vec![
            rect([0.0, 0.0], [10.0, 10.0]),
            circle([5.0, 5.0], 3.0, false),
        ],
        vec![circle([5.0, 5.0], 2.0, true)],
        vec![circle([20.0, 5.0], 4.0, true)],
        vec![vec![
            line([30.0, 0.0], [40.0, 0.0]),
            line([40.0, 0.0], [30.0, 8.0]),
            line([30.0, 8.0], [30.0, 0.0]),
        ]],
    ]
}

fn frames() -> [Frame; 2] {
    [
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Frame::new(
            p(125.0, -212.5, 60.0),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(-3.0, 0.5, 1.0),
        )
        .unwrap(),
    ]
}

const CHORD: f64 = 0.01;

/// The prism of `shapes` in `frame`, `h` high, tessellated within [`CHORD`] and welded,
/// with each triangle's face of the prism.
fn tessellated(shapes: &[Vec<Vec<Seg>>], frame: &Frame, h: f64) -> (TriMesh, Vec<usize>) {
    let doc = doc();
    let regions: Vec<Region> = shapes.iter().map(|s| region(s)).collect();
    let span = Span {
        start: mm(0.0),
        end: mm(h),
    };
    let made = prism(&regions, frame, span, &mut PlainCx::new().cx(&doc)).unwrap();
    let spec = TessSpec::new(mm(CHORD), doc.resolution()).unwrap();
    let t = tessellate(&made.body, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let soup: Vec<[Point3; 3]> = t
        .triangles
        .iter()
        .map(|c| c.map(|i| t.positions[i as usize]))
        .collect();
    let mut ids: Vec<_> = t.face_of.clone();
    ids.sort_unstable();
    ids.dedup();
    let face_of = t
        .face_of
        .iter()
        .map(|f| ids.binary_search(f).unwrap())
        .collect();
    (mesh(&soup), face_of)
}

fn assert_round_trip(shapes: &[Vec<Vec<Seg>>], h: f64) {
    let (truth, area) = shapes.iter().fold((0.0, 0.0), |(v, a), s| {
        let t = solid::extrusion(s, h).unwrap();
        (v + t.volume(), a + t.area)
    });
    for frame in frames() {
        let (mesh, face_of) = tessellated(shapes, &frame, h);
        let r = rebuild(&mesh);
        assert!(
            matches!(r.form, Form::Extrusion { .. }),
            "not an extrusion: {:?}",
            r.form
        );
        let deviation = proven(&r);
        assert_sound(&r, &mesh);
        // Every point of the body within the deviation of the mesh, and the mesh within the
        // chord of the prism: the volumes differ by at most the area times both, to first
        // order (doubled for the second-order terms).
        let v = volume_of(&r.body);
        let bound = 2.0 * area * (deviation + CHORD);
        assert!(
            (v - truth).abs() <= bound,
            "volume {v}, truth {truth}, bound {bound}"
        );
        // Each recognised face stands for the triangles of one tessellated face, and each
        // tessellated face's triangles go to one recognised face.
        let mut pairs: Vec<(usize, usize)> = Vec::new();
        for (k, s) in r.faces.iter().enumerate() {
            let mut origins: Vec<usize> = s.triangles.iter().map(|t| face_of[t.index()]).collect();
            origins.sort_unstable();
            origins.dedup();
            assert!(
                origins.len() <= 1,
                "face {k} spans tessellated faces {origins:?}"
            );
            pairs.extend(origins.into_iter().map(|o| (o, k)));
        }
        let mut origins: Vec<usize> = pairs.iter().map(|&(o, _)| o).collect();
        origins.sort_unstable();
        let n = origins.len();
        origins.dedup();
        assert_eq!(origins.len(), n, "a tessellated face split between faces");
    }
}

#[test]
fn a_box_round_trips_as_an_extrusion() {
    assert_round_trip(&[vec![rect([0.0, 0.0], [20.0, 10.0])]], 4.0);
}

#[test]
fn a_disc_round_trips_as_an_extrusion() {
    assert_round_trip(&[vec![circle([1.0, 2.0], 6.0, true)]], 3.0);
}

#[test]
fn a_plate_with_a_hole_round_trips_as_an_extrusion() {
    assert_round_trip(
        &[vec![
            rect([0.0, 0.0], [30.0, 20.0]),
            circle([12.0, 9.0], 4.0, false),
        ]],
        5.0,
    );
}

#[test]
fn a_field_of_regions_round_trips_as_an_extrusion() {
    assert_round_trip(&field(), 2.0);
}

// Stepped cylinders: shoulder parts.

/// A stack of cylinders as one closed mesh: `rings` of `(radius, z, phase)` from the bottom,
/// `n` points each at angles `(i + phase)·τ/n`, `x, y` rounded to `f32`.
fn stepped(n: usize, rings: &[(f64, f64, f64)]) -> Vec<[Point3; 3]> {
    let f = |x: f64| f64::from(x as f32);
    let ring: Vec<Vec<Point3>> = rings
        .iter()
        .map(|&(r, z, phase)| {
            (0..n)
                .map(|i| {
                    let a = (i as f64 + phase) * TAU / n as f64;
                    p(f(r * cos(a)), f(r * sin(a)), z)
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
    let b = p(0.0, 0.0, rings[0].1);
    let t = p(0.0, 0.0, rings[rings.len() - 1].1);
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

/// `soup` turned by 0.43 about `(1, 2, 3)` and moved by `(13, -9, 7)`, rounded to `f32`.
fn turned(soup: &[[Point3; 3]]) -> Vec<[Point3; 3]> {
    let k = Vec3::new(1.0, 2.0, 3.0).normalized().unwrap().as_vec();
    let (c, s) = (cos(0.43), sin(0.43));
    let f = |x: f64| f64::from(x as f32);
    soup.iter()
        .map(|t| {
            t.map(|q| {
                let v = q.to_vec();
                let r = v * c + k.cross(v) * s + k * (k.dot(v) * (1.0 - c));
                p(f(r.x + 13.0), f(r.y - 9.0), f(r.z + 7.0))
            })
        })
        .collect()
}

/// Shoulder parts of `pieces` at `truth`: the 96-gons' points on the circles within the
/// rounding, so the fitted radii are within 5e-5 and the volume within `Σ 2π·r·h·5e-5`.
fn assert_parts(soup: &[[Point3; 3]], pieces: usize, truth: f64, steps: &[(f64, f64)]) {
    let mesh = mesh(soup);
    let r = rebuild(&mesh);
    match &r.form {
        Form::Parts {
            pieces: found,
            cuts,
            extrusion,
        } => {
            assert_eq!(found.len(), pieces);
            assert_eq!(cuts.len(), pieces - 1);
            assert!(
                !matches!(extrusion, NotExtrusion::Exceeds { .. }),
                "{extrusion:?}"
            );
        }
        other => panic!("not parts: {other:?}"),
    }
    proven(&r);
    assert_sound(&r, &mesh);
    let bound: f64 = steps.iter().map(|&(rad, h)| TAU * rad * h * 5e-5).sum();
    let v = volume_of(&r.body);
    assert!((v - truth).abs() <= bound, "volume {v}, truth {truth}");
}

#[test]
fn stepped_cylinders_are_shoulder_parts() {
    let two = [(12.0, 4.0), (8.0, 5.0)];
    let three = [(12.0, 4.0), (10.0, 3.0), (8.0, 3.0)];
    assert_parts(&stepped(96, &TWO_STEPS), 2, 896.0 * PI, &two);
    assert_parts(&stepped(96, &THREE_STEPS), 3, 1068.0 * PI, &three);
    assert_parts(&turned(&stepped(96, &TWO_STEPS)), 2, 896.0 * PI, &two);
    assert_parts(&turned(&stepped(96, &THREE_STEPS)), 3, 1068.0 * PI, &three);
}

// Faceted bodies.

/// The exact signed volume of a closed soup, `Σ a·(b × c)/6`.
fn soup_volume(soup: &[[Point3; 3]]) -> f64 {
    soup.iter()
        .map(|[a, b, c]| a.to_vec().dot(b.to_vec().cross(c.to_vec())) / 6.0)
        .sum()
}

fn assert_faceted(soup: &[[Point3; 3]], truth: f64, faces: Option<usize>) -> Reconstructed {
    let mesh = mesh(soup);
    let r = rebuild(&mesh);
    assert!(
        matches!(r.form, Form::Faceted { .. }),
        "not faceted: {:?}",
        r.form
    );
    proven(&r);
    assert_sound(&r, &mesh);
    if let Some(n) = faces {
        assert_eq!(r.body.faces().len(), n);
    }
    let v = faceted_volume(&r.body).unwrap();
    assert!(
        (v - truth).abs() <= 1e-9 * truth.abs(),
        "volume {v}, truth {truth}"
    );
    r
}

#[test]
fn radial_damage_past_the_fit_is_faceted() {
    let mut soup = stepped(96, &TWO_STEPS);
    // The first ring's first point, pushed 0.4 out along x: every triangle at it moves.
    let at = soup[0][0];
    let moved = p(at.x + 0.4, at.y, at.z);
    for t in &mut soup {
        for q in t.iter_mut() {
            if *q == at {
                *q = moved;
            }
        }
    }
    let r = assert_faceted(&soup, soup_volume(&soup), None);
    match r.form {
        Form::Faceted {
            extrusion, parts, ..
        } => {
            assert!(!matches!(extrusion, NotExtrusion::NoCaps), "{extrusion:?}");
            assert!(!matches!(parts, NotParts::NoShoulder), "{parts:?}");
        }
        other => panic!("{other:?}"),
    }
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

fn octahedron(r: f64, at: Point3) -> Vec<[Point3; 3]> {
    let mut faces = Vec::new();
    for sx in [-r, r] {
        for sy in [-r, r] {
            for sz in [-r, r] {
                faces.push(vec![
                    p(at.x + sx, at.y, at.z),
                    p(at.x, at.y + sy, at.z),
                    p(at.x, at.y, at.z + sz),
                ]);
            }
        }
    }
    polyhedron(&faces, at)
}

#[test]
fn an_octahedron_and_a_chamfered_cube_are_faceted() {
    // Eight tetrahedra of legs 10: 8·10³/6.
    assert_faceted(&octahedron(10.0, Point3::ORIGIN), 4000.0 / 3.0, Some(8));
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
    // The cube [0, 20]³ below x + y + z = 30: the simplex 30³/6 less three corners 10³/6.
    let truth = 30.0 * 30.0 * 30.0 / 6.0 - 3.0 * 1000.0 / 6.0;
    assert_faceted(&polyhedron(&faces, p(5., 5., 5.)), truth, Some(7));
}

#[test]
fn a_cavity_and_a_disjoint_shell_keep_their_material() {
    let mut soup = octahedron(10.0, Point3::ORIGIN);
    soup.extend(
        octahedron(2.0, Point3::ORIGIN)
            .into_iter()
            .map(|[a, b, c]| [a, c, b]),
    );
    soup.extend(octahedron(3.0, p(30.0, 0.0, 0.0)));
    // An octahedron of half-diagonal r is 4r³/3.
    assert_faceted(&soup, 4.0 / 3.0 * (1000.0 - 8.0 + 27.0), Some(24));
}

#[test]
fn a_box_far_from_the_origin_is_an_extrusion() {
    let o = 1e9;
    let faces = vec![
        vec![
            p(o, o, o),
            p(o + 10., o, o),
            p(o + 10., o + 10., o),
            p(o, o + 10., o),
        ],
        vec![
            p(o, o, o + 10.),
            p(o + 10., o, o + 10.),
            p(o + 10., o + 10., o + 10.),
            p(o, o + 10., o + 10.),
        ],
        vec![
            p(o, o, o),
            p(o + 10., o, o),
            p(o + 10., o, o + 10.),
            p(o, o, o + 10.),
        ],
        vec![
            p(o, o + 10., o),
            p(o + 10., o + 10., o),
            p(o + 10., o + 10., o + 10.),
            p(o, o + 10., o + 10.),
        ],
        vec![
            p(o, o, o),
            p(o, o + 10., o),
            p(o, o + 10., o + 10.),
            p(o, o, o + 10.),
        ],
        vec![
            p(o + 10., o, o),
            p(o + 10., o + 10., o),
            p(o + 10., o + 10., o + 10.),
            p(o + 10., o, o + 10.),
        ],
    ];
    let mesh = mesh(&polyhedron(&faces, p(o + 5., o + 5., o + 5.)));
    let r = rebuild(&mesh);
    match r.form {
        Form::Extrusion { span, .. } => {
            assert!(((span.end.mm() - span.start.mm()).abs() - 10.0).abs() < 1e-6);
        }
        ref other => panic!("not an extrusion: {other:?}"),
    }
    proven(&r);
    assert_sound(&r, &mesh);
    assert_eq!(r.body.faces().len(), 6);
    // Each face two triangles of its own plane.
    assert!(r.faces.iter().all(|s| s.triangles.len() == 2));
}

#[test]
fn refusals_and_endings_are_typed() {
    let soup = stepped(96, &TWO_STEPS);
    let m = mesh(&soup);
    let go = |m: &TriMesh, fit: f64| run(m, fit, &Settings::new(), &Stop::new());
    assert!(matches!(
        go(&m, 1e-7),
        Err(MeshError::Refused(MeshRefusal::DeviationBelowResolution))
    ));
    assert!(matches!(
        go(&m, f64::NAN),
        Err(MeshError::Refused(MeshRefusal::DeviationBelowResolution))
    ));
    assert!(matches!(
        go(&mesh(&soup[1..]), FIT),
        Err(MeshError::Refused(MeshRefusal::OpenEdge { .. }))
    ));
    assert!(matches!(
        go(&mesh(&[]), FIT),
        Err(MeshError::Refused(MeshRefusal::Empty))
    ));
    // 8n triangles: n = MAX_TRIANGLES / 8 + 1 is past the bound.
    let big = mesh(&stepped(MAX_TRIANGLES / 8 + 1, &TWO_STEPS));
    assert!(matches!(
        go(&big, FIT),
        Err(MeshError::Refused(MeshRefusal::TooManyTriangles { triangles })) if triangles > MAX_TRIANGLES
    ));
    assert!(matches!(
        run(&m, FIT, &Settings::new().with_budget(1000), &Stop::new()),
        Err(MeshError::Exhausted(_))
    ));
    let stop = Stop::new();
    stop.set();
    assert!(matches!(
        run(&m, FIT, &Settings::new(), &stop),
        Err(MeshError::Stopped)
    ));
}
