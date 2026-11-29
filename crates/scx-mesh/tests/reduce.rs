// Written for solidcorex. Apache-2.0. Invariant tests ported from solidcore at
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8, `mesh_reduce.rs`.
//! Reduction (research 78 ME7): a planar grid keeps its area, boundary, plane and winding;
//! an interior fan collapses to two triangles whose corner normals follow their vertices;
//! normal seams, including a seam at one end of an edge, are kept while a change of length
//! alone is not a seam; the reported deviation is never below a sampled Hausdorff oracle,
//! both ways, and is zero when nothing changed; `Report::Nothing` gives `None`; the result
//! is deterministic; and each refusal and ending (normals miscounted or not finite, a
//! precision not positive, a stop, a spent budget) is typed.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::Document;
use scx_mesh::{MeshError, MeshRefusal, Reduced, Report, Target, TriMesh, Weld, reduce, weld};
use scx_num::budget::{Budget, Stop};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};

const fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3 { x, y, z }
}

fn mesh(soup: &[[Point3; 3]]) -> TriMesh {
    weld(
        soup,
        Weld::Exact,
        &Document::with_resolution(Resolution::DEFAULT),
    )
    .unwrap()
}

/// An `n` by `n` grid of unit cells, two counter-clockwise triangles each, lifted by `z`.
fn grid(n: u32, z: impl Fn(f64, f64) -> f64) -> Vec<[Point3; 3]> {
    let at = |x: u32, y: u32| {
        let (x, y) = (f64::from(x), f64::from(y));
        p(x, y, z(x, y))
    };
    let mut soup = Vec::new();
    for y in 0..n {
        for x in 0..n {
            soup.push([at(x, y), at(x + 1, y), at(x + 1, y + 1)]);
            soup.push([at(x, y), at(x + 1, y + 1), at(x, y + 1)]);
        }
    }
    soup
}

fn flat(_: f64, _: f64) -> f64 {
    0.0
}

fn run(m: &TriMesh, normals: Option<&[[Vec3; 3]]>, target: usize, report: Report) -> Reduced {
    reduce(
        m,
        normals,
        Target::Triangles(target),
        report,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn corners(m: &TriMesh) -> impl Iterator<Item = [Point3; 3]> + '_ {
    m.triangles()
        .iter()
        .map(|t| t.map(|v| m.positions()[v.index()]))
}

/// The area projected on the xy plane, signed by winding.
fn area_xy(m: &TriMesh) -> f64 {
    corners(m)
        .map(|[a, b, c]| (b - a).cross(c - a).z / 2.0)
        .sum()
}

/// The edges one triangle alone uses, as sorted coordinate pairs.
fn boundary(m: &TriMesh) -> Vec<[[u64; 3]; 2]> {
    let key = |q: Point3| [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()];
    let mut edges: Vec<[[u64; 3]; 2]> = corners(m)
        .flat_map(|t| (0..3).map(move |i| (t[i], t[(i + 1) % 3])))
        .map(|(a, b)| {
            let (a, b) = (key(a), key(b));
            [a.min(b), a.max(b)]
        })
        .collect();
    edges.sort_unstable();
    let mut once = Vec::new();
    for group in edges.chunk_by(|a, b| a == b) {
        if group.len() == 1 {
            once.push(group[0]);
        }
    }
    once
}

/// The boundary's vertices.
fn boundary_points(m: &TriMesh) -> Vec<[u64; 3]> {
    let mut v: Vec<[u64; 3]> = boundary(m).into_iter().flatten().collect();
    v.sort_unstable();
    v.dedup();
    v
}

#[test]
fn a_planar_grid_keeps_its_area_boundary_plane_and_winding() {
    let m = mesh(&grid(8, flat));
    let r = run(&m, None, 80, Report::Nothing);
    let out = &r.mesh;
    assert!(out.triangles().len() >= 80 && out.triangles().len() < 128);
    assert!(out.positions().len() < m.positions().len());
    assert_eq!(area_xy(out), 64.0);
    assert!(corners(out).all(|[a, b, c]| (b - a).cross(c - a).z > 0.0));
    assert!(out.positions().iter().all(|q| q.z == 0.0));
    // Every boundary vertex stays; the boundary's edges may only be split, never moved.
    assert_eq!(boundary_points(out), boundary_points(&m));
    let length = |m: &TriMesh| -> f64 {
        boundary(m)
            .iter()
            .map(|[a, b]| {
                let q = |k: [u64; 3]| {
                    p(
                        f64::from_bits(k[0]),
                        f64::from_bits(k[1]),
                        f64::from_bits(k[2]),
                    )
                };
                q(*a).distance(q(*b))
            })
            .sum()
    };
    assert_eq!(length(out), 32.0);
    assert_eq!(r.normals, None);
    assert_eq!(r.deviation, None);
}

#[test]
fn a_tilted_plane_keeps_its_plane_from_the_input_positions() {
    let m = mesh(&grid(6, |x, y| (3.0 * x - y) / 2.0));
    let r = run(&m, None, 0, Report::Nothing);
    assert!(r.mesh.triangles().len() < m.triangles().len());
    for q in r.mesh.positions() {
        assert!(m.positions().contains(q));
        assert_eq!(2.0 * q.z, 3.0 * q.x - q.y);
    }
}

fn fan() -> Vec<[Point3; 3]> {
    let (c, s) = (
        p(1.0, 1.0, 0.0),
        [p(0., 0., 0.), p(2., 0., 0.), p(2., 2., 0.), p(0., 2., 0.)],
    );
    (0..4).map(|i| [s[i], s[(i + 1) % 4], c]).collect()
}

#[test]
fn an_interior_fan_collapses_and_corner_normals_follow_their_vertices() {
    let soup = fan();
    let m = mesh(&soup);
    // Each vertex's normal points up with a length of its own, so a corner normal shows
    // which vertex it came from.
    let length = |q: Point3| 1.0 + q.x + 3.0 * q.y;
    let normals: Vec<[Vec3; 3]> = soup
        .iter()
        .map(|t| t.map(|q| Vec3::new(0.0, 0.0, length(q))))
        .collect();
    let r = run(&m, Some(&normals), 2, Report::Nothing);
    assert_eq!(r.mesh.triangles().len(), 2);
    let mut kept: Vec<Point3> = r.mesh.positions().to_vec();
    kept.sort_by(|a, b| a.x.total_cmp(&b.x).then(a.y.total_cmp(&b.y)));
    assert_eq!(
        kept,
        [p(0., 0., 0.), p(0., 2., 0.), p(2., 0., 0.), p(2., 2., 0.)]
    );
    assert_eq!(area_xy(&r.mesh), 4.0);
    assert_eq!(boundary_points(&r.mesh), boundary_points(&m));
    assert_eq!(boundary(&r.mesh).len(), 4);
    let out = r.normals.unwrap();
    assert_eq!(out.len(), 2);
    for (t, n) in corners(&r.mesh).zip(&out) {
        for (q, n) in t.iter().zip(n) {
            assert_eq!(*n, Vec3::new(0.0, 0.0, length(*q)));
        }
    }
}

#[test]
fn normal_seams_are_kept() {
    let soup = grid(5, flat);
    let m = mesh(&soup);
    let normals: Vec<[Vec3; 3]> = (0..soup.len())
        .map(|t| [0, 1, 2].map(|c| Vec3::new((3 * t + c) as f64, 0.0, 1.0)))
        .collect();
    let r = run(
        &m,
        Some(&normals),
        0,
        Report::Deviation {
            within: Length::from_mm(1e-6),
        },
    );
    assert_eq!(r.mesh, m);
    assert_eq!(r.normals.as_deref(), Some(normals.as_slice()));
    assert_eq!(r.deviation, Some(Length::ZERO));
}

#[test]
fn a_seam_at_one_end_of_an_edge_is_kept_but_a_length_change_is_not_a_seam() {
    let soup = fan();
    let m = mesh(&soup);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let mut normals = vec![[up; 3]; 4];
    // Corner 1 of face 0 is the square's corner (2, 0): a seam there, on the edge to the
    // centre, protects the centre.
    normals[0][1] = Vec3::new(0.6, 0.0, 0.8);
    let r = run(&m, Some(&normals), 0, Report::Nothing);
    assert_eq!(r.mesh, m);
    normals[0][1] = Vec3::new(0.0, 0.0, 2.0);
    let r = run(&m, Some(&normals), 0, Report::Nothing);
    assert_eq!(r.mesh.triangles().len(), 2);
    assert_eq!(area_xy(&r.mesh), 4.0);
}

fn scan() -> TriMesh {
    mesh(&grid(8, |x, y| {
        0.01 * ((x - 4.0) * (x - 4.0) + (y - 4.0) * (y - 4.0))
    }))
}

#[test]
fn a_gently_curved_scan_reduces_to_its_target() {
    let m = scan();
    let r = run(&m, None, 80, Report::Nothing);
    let n = r.mesh.triangles().len();
    assert!((80..128).contains(&n), "{n}");
    assert_eq!(boundary_points(&r.mesh), boundary_points(&m));
}

// ---- The deviation ----------------------------------------------------------------------

/// The distance from `q` to the triangle `abc`: Ericson's closest-point regions (Real-Time
/// Collision Detection, 5.1.5), a formula independent of the crate's.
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

/// The largest distance to `to` over a barycentric grid of `k` steps on each of `from`'s
/// triangles: a lower estimate of the one-sided Hausdorff distance.
fn sampled(from: &TriMesh, to: &TriMesh, k: usize) -> f64 {
    let mut worst: f64 = 0.0;
    for [a, b, c] in corners(from) {
        for i in 0..=k {
            for j in 0..=k - i {
                let (u, v) = (i as f64 / k as f64, j as f64 / k as f64);
                let q = a + (b - a) * u + (c - a) * v;
                let d = corners(to)
                    .map(|t| oracle_triangle(q, t))
                    .fold(f64::INFINITY, f64::min);
                worst = worst.max(d);
            }
        }
    }
    worst
}

#[test]
fn the_reported_deviation_is_never_below_a_sampled_oracle_both_ways() {
    let m = scan();
    let within = 1e-4;
    for target in [100, 60, 20] {
        let r = run(
            &m,
            None,
            target,
            Report::Deviation {
                within: Length::from_mm(within),
            },
        );
        assert!(r.mesh.triangles().len() < m.triangles().len());
        let bound = r.deviation.expect("proven").mm();
        let truth = sampled(&m, &r.mesh, 12).max(sampled(&r.mesh, &m, 12));
        assert!(truth > 0.0);
        assert!(
            truth <= bound,
            "target {target}: oracle {truth} above bound {bound}"
        );
        // The enclosure is tight up to `within` plus what sampling misses.
        assert!(
            bound <= truth + within + 0.05 * truth,
            "target {target}: {bound} vs {truth}"
        );
    }
}

#[test]
fn report_nothing_gives_none_and_the_mesh_is_the_same() {
    let m = scan();
    let plain = run(&m, None, 60, Report::Nothing);
    let proven = run(
        &m,
        None,
        60,
        Report::Deviation {
            within: Length::from_mm(1e-4),
        },
    );
    assert_eq!(plain.deviation, None);
    assert!(proven.deviation.is_some());
    assert_eq!(plain.mesh, proven.mesh);
}

#[test]
fn reduction_is_deterministic() {
    let m = scan();
    let a = run(&m, None, 40, Report::Nothing);
    let b = run(&m, None, 40, Report::Nothing);
    assert_eq!(a, b);
}

// ---- Refusals and endings -----------------------------------------------------------------

#[test]
fn malformed_normals_and_precisions_are_refused() {
    let m = mesh(&fan());
    let up = Vec3::new(0.0, 0.0, 1.0);
    let go = |normals: &[[Vec3; 3]], report| {
        reduce(
            &m,
            Some(normals),
            Target::Triangles(0),
            report,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    assert_eq!(
        go(&[[up; 3]; 3], Report::Nothing),
        Err(MeshError::Refused(MeshRefusal::NormalsCount {
            triangles: 4,
            normals: 3
        }))
    );
    let mut bad = [[up; 3]; 4];
    bad[2][1] = Vec3::new(f64::NAN, 0.0, 1.0);
    assert!(matches!(
        go(&bad, Report::Nothing),
        Err(MeshError::Refused(MeshRefusal::NormalNotFinite { .. }))
    ));
    for within in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            go(
                &[[up; 3]; 4],
                Report::Deviation {
                    within: Length::from_mm(within)
                }
            ),
            Err(MeshError::Refused(MeshRefusal::PrecisionNotPositive))
        );
    }
}

#[test]
fn a_stop_and_a_spent_budget_end_the_reduction() {
    let m = scan();
    let stop = Stop::new();
    stop.set();
    let r = reduce(
        &m,
        None,
        Target::Triangles(0),
        Report::Nothing,
        &mut Budget::unlimited(),
        &stop,
    );
    assert_eq!(r, Err(MeshError::Stopped));
    let r = reduce(
        &m,
        None,
        Target::Triangles(0),
        Report::Nothing,
        &mut Budget::new(3),
        &Stop::new(),
    );
    assert!(matches!(r, Err(MeshError::Exhausted(_))), "{r:?}");
}

#[test]
fn a_budget_spent_in_the_proof_gives_no_deviation() {
    let m = scan();
    // Enough for the reduction, measured, but not for the proof after it.
    let mut probe = Budget::new(u64::MAX);
    let first = reduce(
        &m,
        None,
        Target::Triangles(60),
        Report::Nothing,
        &mut probe,
        &Stop::new(),
    )
    .unwrap();
    let used = u64::MAX - probe.remaining();
    let r = reduce(
        &m,
        None,
        Target::Triangles(60),
        Report::Deviation {
            within: Length::from_mm(1e-4),
        },
        &mut Budget::new(used + 1),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(r.mesh, first.mesh);
    assert_eq!(r.deviation, None);
}
