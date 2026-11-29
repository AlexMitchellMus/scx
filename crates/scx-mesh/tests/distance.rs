// Written for solidcorex. Apache-2.0.
//! The two-sided distance proof (research 78 ME11, R13): a cube's mesh against the cube
//! proven at 0 plus rounding, both sides; a mesh displaced by a known `d` inside one face
//! bounded in `[d, d + slack]`; a face moved by `d` measured as `d` by the face side; an
//! inscribed prism against its cylinder at the closed-form sagitta; sampled Hausdorff
//! oracles never above the reported bounds; mesh to mesh both ways; and each refusal and
//! ending (a deviation below the resolution, an unsupported face, an empty mesh, a spent
//! budget, a stop) typed.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::TAU;

use scx_brep::{Brep, Document};
use scx_mesh::{
    Aim, Fit, MeshCause, MeshError, MeshRefusal, Proof, Short, TriMesh, Weld, face_to_mesh,
    mesh_hausdorff, mesh_to_mesh, prove_fit, vertex_distances, weld,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder, sphere};

const fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3 { x, y, z }
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

fn cube_body(s: f64) -> Brep {
    block(&Frame::WORLD, [mm(s), mm(s), mm(s)], &doc())
        .unwrap()
        .body
}

fn cylinder_body(r: f64, h: f64) -> Brep {
    cylinder(&Frame::WORLD, mm(r), mm(h), &doc()).unwrap().body
}

fn mesh(soup: &[[Point3; 3]]) -> TriMesh {
    weld(soup, Weld::Exact, &doc()).unwrap()
}

/// Each quad's corners counter-clockwise from outside, as two triangles.
fn quads(q: &[[Point3; 4]]) -> Vec<[Point3; 3]> {
    q.iter()
        .flat_map(|&[a, b, c, d]| [[a, b, c], [a, c, d]])
        .collect()
}

/// The cube `[0, s]³`'s six faces as quads, the top (`z = s`) last; the top's corners
/// raised by `lift`.
fn cube_quads(s: f64, lift: f64) -> Vec<[Point3; 4]> {
    let t = s + lift;
    vec![
        [
            p(0.0, 0.0, 0.0),
            p(0.0, s, 0.0),
            p(s, s, 0.0),
            p(s, 0.0, 0.0),
        ],
        [
            p(0.0, 0.0, 0.0),
            p(s, 0.0, 0.0),
            p(s, 0.0, t),
            p(0.0, 0.0, t),
        ],
        [p(0.0, s, 0.0), p(0.0, s, t), p(s, s, t), p(s, s, 0.0)],
        [
            p(0.0, 0.0, 0.0),
            p(0.0, 0.0, t),
            p(0.0, s, t),
            p(0.0, s, 0.0),
        ],
        [p(s, 0.0, 0.0), p(s, s, 0.0), p(s, s, t), p(s, 0.0, t)],
        [p(0.0, 0.0, t), p(s, 0.0, t), p(s, s, t), p(0.0, s, t)],
    ]
}

/// The cube's mesh with its top face a pyramid of four triangles about an apex `d` above
/// the face's centre.
fn cube_with_apex(s: f64, d: f64) -> TriMesh {
    let mut q = cube_quads(s, 0.0);
    let [a, b, c, e] = q.pop().unwrap();
    let mut soup = quads(&q);
    let apex = p(0.5 * s, 0.5 * s, s + d);
    soup.extend([[a, b, apex], [b, c, apex], [c, e, apex], [e, a, apex]]);
    mesh(&soup)
}

/// The prism of `n` sides inscribed in the cylinder of radius `r` from 0 to `h`, its
/// corners on the rims at angles `2 pi k / n`.
fn prism(r: f64, h: f64, n: usize) -> TriMesh {
    let at = |k: usize, z: f64| {
        let a = TAU * (k % n) as f64 / n as f64;
        p(r * cos(a), r * sin(a), z)
    };
    let (c0, c1) = (p(0.0, 0.0, 0.0), p(0.0, 0.0, h));
    let mut soup = Vec::new();
    for k in 0..n {
        soup.push([at(k, 0.0), at(k + 1, 0.0), at(k + 1, h)]);
        soup.push([at(k, 0.0), at(k + 1, h), at(k, h)]);
        soup.push([c0, at(k + 1, 0.0), at(k, 0.0)]);
        soup.push([c1, at(k, h), at(k + 1, h)]);
    }
    mesh(&soup)
}

fn proven(r: Proof) -> (f64, f64) {
    match r {
        Proof::Proven { deviation, lower } => (deviation.mm(), lower.mm()),
        other => panic!("not proven: {other:?}"),
    }
}

fn big() -> Budget {
    Budget::new(1 << 22)
}

// ---- An independent oracle ---------------------------------------------------------------

/// The distance from `q` to the triangle `abc`: Ericson's closest-point regions (Real-Time
/// Collision Detection §5.1.5), in plain floating point, independent of the crate's
/// interval code.
fn oracle_triangle(q: Point3, [a, b, c]: [Point3; 3]) -> f64 {
    let (ab, ac, aq) = (b - a, c - a, q - a);
    let (d1, d2) = (ab.dot(aq), ac.dot(aq));
    if d1 <= 0.0 && d2 <= 0.0 {
        return q.distance(a);
    }
    let bq = q - b;
    let (d3, d4) = (ab.dot(bq), ac.dot(bq));
    if d3 >= 0.0 && d4 <= d3 {
        return q.distance(b);
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        return q.distance(a + ab * (d1 / (d1 - d3)));
    }
    let cq = q - c;
    let (d5, d6) = (ab.dot(cq), ac.dot(cq));
    if d6 >= 0.0 && d5 <= d6 {
        return q.distance(c);
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        return q.distance(a + ac * (d2 / (d2 - d6)));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return q.distance(b + (c - b) * w);
    }
    let denom = 1.0 / (va + vb + vc);
    q.distance(a + ab * (vb * denom) + ac * (vc * denom))
}

fn oracle_mesh(q: Point3, m: &TriMesh) -> f64 {
    m.triangles()
        .iter()
        .map(|t| {
            let c = t.map(|v| m.positions()[v.index()]);
            oracle_triangle(q, c)
        })
        .fold(f64::INFINITY, f64::min)
}

/// The largest distance to `to` over a barycentric grid of `k` steps on each of `from`'s
/// triangles: a lower estimate of the one-sided Hausdorff distance.
fn sampled(from: &TriMesh, to: &TriMesh, k: usize) -> f64 {
    let mut worst: f64 = 0.0;
    for t in from.triangles() {
        let [a, b, c] = t.map(|v| from.positions()[v.index()]);
        for i in 0..=k {
            for j in 0..=k - i {
                let (u, v) = (i as f64 / k as f64, j as f64 / k as f64);
                let q = a + (b - a) * u + (c - a) * v;
                worst = worst.max(oracle_mesh(q, to));
            }
        }
    }
    worst
}

// ---- The cube ----------------------------------------------------------------------------

#[test]
fn cube_mesh_against_the_cube_is_proven_at_zero() {
    let body = cube_body(10.0);
    let m = mesh(&quads(&cube_quads(10.0, 0.0)));
    let stop = Stop::new();
    for v in vertex_distances(&m, &body, &stop).unwrap() {
        assert!(
            v.lower.mm() <= v.upper.mm() && v.upper.mm() <= 1e-11,
            "{v:?}"
        );
    }
    let mut budget = big();
    let (dev, lower) =
        proven(face_to_mesh(&body, &m, Aim::Below(mm(1e-9)), &mut budget, &stop).unwrap());
    assert!(dev <= 1e-11 && lower == 0.0, "{dev} {lower}");
    // One piece per face: each lies over its two triangles, bounded by rounding alone.
    assert_eq!(budget.used(), 6);
    let mut budget = big();
    let (dev, _) = proven(
        prove_fit(
            &m,
            &body,
            Fit {
                deviation: mm(1e-4),
            },
            &doc(),
            &mut budget,
            &stop,
        )
        .unwrap(),
    );
    assert!(dev <= 1e-11);
    let mut budget = big();
    let (dev, _) =
        proven(mesh_hausdorff(&m, &m, Aim::Within(mm(1e-9)), &mut budget, &stop).unwrap());
    assert!(dev <= 1e-11);
    assert_eq!(budget.used(), 24);
}

#[test]
fn an_apex_displaced_by_d_inside_a_face_is_bounded_in_d_and_d_plus_slack() {
    let (s, d, slack) = (10.0, 0.01, 1e-4);
    let body = cube_body(s);
    let m = cube_with_apex(s, d);
    let stop = Stop::new();
    let vertices = vertex_distances(&m, &body, &stop).unwrap();
    let lower = vertices.iter().map(|v| v.lower.mm()).fold(0.0, f64::max);
    let upper = vertices.iter().map(|v| v.upper.mm()).fold(0.0, f64::max);
    assert!(
        lower <= d && d <= upper && upper - lower < 1e-11,
        "{lower} {upper}"
    );
    let mut budget = big();
    let (face_dev, face_lower) =
        proven(face_to_mesh(&body, &m, Aim::Within(mm(slack)), &mut budget, &stop).unwrap());
    // The face's centre lies 5d / sqrt(25 + d²) from the pyramid's sides, below d.
    let centre = 5.0 * d / (25.0 + d * d).sqrt();
    assert!(
        face_lower <= centre + 1e-12 && centre <= face_dev,
        "{face_lower} {face_dev}"
    );
    assert!(face_dev - face_lower <= slack);
    // Both sides: at least d, at most d plus the slack.
    let bound = upper.max(face_dev);
    assert!(bound >= d * (1.0 - 1e-12) && bound <= d + slack, "{bound}");
    // The fit.
    let fit = |x: f64| {
        prove_fit(
            &m,
            &body,
            Fit { deviation: mm(x) },
            &doc(),
            &mut big(),
            &stop,
        )
        .unwrap()
    };
    let (dev, low) = proven(fit(2.0 * d));
    assert!(low <= d && d <= dev && dev <= 2.0 * d);
    assert!(matches!(fit(0.5 * d), Proof::Exceeds { at_least } if at_least.mm() > 0.5 * d));
}

#[test]
fn a_face_moved_by_d_is_measured_as_d_from_the_face_side() {
    let (s, d, slack) = (10.0, 0.25, 1e-6);
    let body = cube_body(s);
    let m = mesh(&quads(&cube_quads(s, d)));
    let stop = Stop::new();
    let mut budget = big();
    let (dev, lower) =
        proven(face_to_mesh(&body, &m, Aim::Within(mm(slack)), &mut budget, &stop).unwrap());
    assert!(
        lower <= d && d <= dev && dev - lower <= slack,
        "{lower} {dev}"
    );
    println!("moved face: {} pieces", budget.used());
    // Below a bound under d: refuted by a genuine lower bound.
    let r = face_to_mesh(&body, &m, Aim::Below(mm(0.9 * d)), &mut big(), &stop).unwrap();
    assert!(matches!(r, Proof::Exceeds { at_least } if at_least.mm() > 0.9 * d));
}

// ---- The cylinder ------------------------------------------------------------------------

#[test]
fn an_inscribed_prism_against_its_cylinder_is_the_sagitta() {
    let (r, h, n, slack) = (5.0, 10.0, 16, 1e-3);
    let body = cylinder_body(r, h);
    let m = prism(r, h, n);
    let stop = Stop::new();
    for v in vertex_distances(&m, &body, &stop).unwrap() {
        assert!(v.upper.mm() <= 1e-11, "{v:?}");
    }
    let sagitta = r * (1.0 - cos(core::f64::consts::PI / n as f64));
    let mut budget = big();
    let (dev, lower) =
        proven(face_to_mesh(&body, &m, Aim::Within(mm(slack)), &mut budget, &stop).unwrap());
    assert!(
        lower <= sagitta && sagitta <= dev && dev - lower <= slack,
        "{lower} {sagitta} {dev}"
    );
    println!("prism {n}: {} pieces", budget.used());
    let (dev, _) = proven(
        prove_fit(
            &m,
            &body,
            Fit {
                deviation: mm(2.0 * sagitta),
            },
            &doc(),
            &mut big(),
            &stop,
        )
        .unwrap(),
    );
    assert!(sagitta <= dev && dev <= 2.0 * sagitta);
    let r = prove_fit(
        &m,
        &body,
        Fit {
            deviation: mm(0.5 * sagitta),
        },
        &doc(),
        &mut big(),
        &stop,
    );
    assert!(matches!(r, Ok(Proof::Exceeds { .. })), "{r:?}");
}

// ---- Oracles -----------------------------------------------------------------------------

/// A small seeded generator (`SplitMix64`), so the oracle cases are fixed.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / (1_u64 << 53) as f64
    }
}

/// An octahedron about `c` with its six corners each moved by up to `jitter`.
fn octahedron(c: Point3, r: f64, jitter: f64, rng: &mut Rng) -> TriMesh {
    let mut j = |v: Vec3| {
        c + v * r + Vec3::new(rng.next() - 0.5, rng.next() - 0.5, rng.next() - 0.5) * jitter
    };
    let x = [j(Vec3::new(1.0, 0.0, 0.0)), j(Vec3::new(-1.0, 0.0, 0.0))];
    let y = [j(Vec3::new(0.0, 1.0, 0.0)), j(Vec3::new(0.0, -1.0, 0.0))];
    let z = [j(Vec3::new(0.0, 0.0, 1.0)), j(Vec3::new(0.0, 0.0, -1.0))];
    let mut soup = Vec::new();
    for (i, &xi) in x.iter().enumerate() {
        for (k, &yk) in y.iter().enumerate() {
            for (l, &zl) in z.iter().enumerate() {
                // Outward: flip when an odd number of the axes point negative.
                if (i + k + l) % 2 == 0 {
                    soup.push([xi, yk, zl]);
                } else {
                    soup.push([xi, zl, yk]);
                }
            }
        }
    }
    mesh(&soup)
}

#[test]
fn sampled_mesh_to_mesh_oracle_never_exceeds_the_bound() {
    let mut rng = Rng(7);
    let stop = Stop::new();
    for case in 0..12 {
        let a = octahedron(p(0.0, 0.0, 0.0), 3.0, 0.8, &mut rng);
        let shift = p(rng.next() - 0.5, rng.next() - 0.5, rng.next() - 0.5);
        let b = octahedron(shift, 2.0 + rng.next(), 1.5, &mut rng);
        for (from, to) in [(&a, &b), (&b, &a)] {
            let truth = sampled(from, to, 40);
            let slack = 1e-3;
            let mut budget = big();
            let (dev, lower) =
                proven(mesh_to_mesh(from, to, Aim::Within(mm(slack)), &mut budget, &stop).unwrap());
            assert!(
                truth <= dev * (1.0 + 1e-12),
                "case {case}: sampled {truth} above {dev}"
            );
            assert!(
                lower <= dev && dev - lower <= slack,
                "case {case}: {lower} {dev}"
            );
            // The grid misses at most its spacing.
            assert!(
                lower <= truth + 3.0 * 6.0 / 40.0,
                "case {case}: {lower} {truth}"
            );
        }
        let (both, _) =
            proven(mesh_hausdorff(&a, &b, Aim::Within(mm(1e-3)), &mut big(), &stop).unwrap());
        assert!(both >= sampled(&a, &b, 20).max(sampled(&b, &a, 20)));
    }
}

#[test]
fn sampled_face_oracle_never_exceeds_the_bound() {
    let mut rng = Rng(11);
    let body = cube_body(10.0);
    let stop = Stop::new();
    for case in 0..6 {
        // The cube's mesh with every corner moved by up to a tenth.
        let mut q = cube_quads(10.0, 0.0);
        let mut moved = std::collections::BTreeMap::new();
        for quad in &mut q {
            for v in quad.iter_mut() {
                let key = (v.x as i64, v.y as i64, v.z as i64);
                let off = *moved.entry(key).or_insert_with(|| {
                    Vec3::new(rng.next() - 0.5, rng.next() - 0.5, rng.next() - 0.5) * 0.2
                });
                *v += off;
            }
        }
        let m = mesh(&quads(&q));
        let slack = 1e-3;
        let (dev, lower) =
            proven(face_to_mesh(&body, &m, Aim::Within(mm(slack)), &mut big(), &stop).unwrap());
        // The cube's faces sampled on a grid.
        let mut truth: f64 = 0.0;
        let k = 40_u32;
        for i in 0..=k {
            for j in 0..=k {
                let (u, v) = (
                    10.0 * f64::from(i) / f64::from(k),
                    10.0 * f64::from(j) / f64::from(k),
                );
                for q in [
                    p(u, v, 0.0),
                    p(u, v, 10.0),
                    p(u, 0.0, v),
                    p(u, 10.0, v),
                    p(0.0, u, v),
                    p(10.0, u, v),
                ] {
                    truth = truth.max(oracle_mesh(q, &m));
                }
            }
        }
        assert!(
            truth <= dev * (1.0 + 1e-12),
            "case {case}: sampled {truth} above {dev}"
        );
        assert!(
            dev - lower <= slack && lower <= truth + 0.25 * 1.5,
            "case {case}"
        );
    }
}

// ---- Refusals and endings ----------------------------------------------------------------

#[test]
fn a_deviation_below_the_resolution_is_refused() {
    let body = cube_body(10.0);
    let m = mesh(&quads(&cube_quads(10.0, 0.0)));
    let tiny = Resolution::DEFAULT.zone().mm() * 0.5;
    for d in [tiny, f64::NAN, f64::INFINITY] {
        let r = prove_fit(
            &m,
            &body,
            Fit { deviation: mm(d) },
            &doc(),
            &mut big(),
            &Stop::new(),
        );
        assert_eq!(
            r,
            Err(MeshError::Refused(MeshRefusal::DeviationBelowResolution))
        );
        assert_eq!(r.unwrap_err().name(), "deviation_below_resolution");
    }
}

#[test]
fn a_face_with_no_closed_form_is_unsupported_by_name() {
    let made = sphere(&Frame::WORLD, mm(5.0), &doc()).unwrap();
    let m = mesh(&quads(&cube_quads(10.0, 0.0)));
    let r = vertex_distances(&m, &made.body, &Stop::new());
    match r {
        Err(e @ MeshError::Unsupported(MeshCause::FaceKind { face })) => {
            assert!(made.body.face(face).is_some());
            assert_eq!(e.name(), "unsupported_face_kind");
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn an_empty_mesh_is_refused() {
    let body = cube_body(10.0);
    let m = mesh(&[]);
    let r = face_to_mesh(&body, &m, Aim::Below(mm(1.0)), &mut big(), &Stop::new());
    assert_eq!(r, Err(MeshError::Refused(MeshRefusal::Empty)));
}

#[test]
fn a_spent_budget_is_unproven_with_no_deviation() {
    let body = cylinder_body(5.0, 10.0);
    let m = prism(5.0, 10.0, 32);
    let mut budget = Budget::new(5);
    let r = face_to_mesh(&body, &m, Aim::Within(mm(1e-9)), &mut budget, &Stop::new()).unwrap();
    assert!(
        matches!(
            r,
            Proof::Unproven {
                why: Short::Exhausted(_)
            }
        ),
        "{r:?}"
    );
}

#[test]
fn a_stop_is_an_error() {
    let body = cube_body(10.0);
    let m = mesh(&quads(&cube_quads(10.0, 0.0)));
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        face_to_mesh(&body, &m, Aim::Below(mm(1.0)), &mut big(), &stop),
        Err(MeshError::Stopped)
    );
    assert_eq!(vertex_distances(&m, &body, &stop), Err(MeshError::Stopped));
}

#[test]
fn the_search_is_deterministic() {
    let body = cylinder_body(5.0, 10.0);
    let m = prism(5.0, 10.0, 12);
    let run = || {
        let mut budget = big();
        let r = face_to_mesh(&body, &m, Aim::Within(mm(1e-2)), &mut budget, &Stop::new());
        (r, budget.used())
    };
    assert_eq!(run(), run());
}
