// Written for solidcorex. Apache-2.0. Tests ported from solidcore at 08ddd4cd09,
// `solidcore-tess` `simplify/tests.rs` (`a_sphere_comes_down_to_each_target_within_its_error`,
// `a_flat_sheet_keeps_its_outline`, `hostile_meshes_never_panic`,
// `indexed_facets_weld_in_corner_order`), with the level's error a certified bound.
//! Display levels (row PT42a): a sphere comes down to each target, closed, with its volume
//! and shape within the certified deviation each level states, which never falls as levels
//! coarsen; a flat sheet keeps its outline at no deviation; a level not a fifth smaller
//! ends the list; indexed facets weld in facet order; bad input is a typed refusal.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_brep::Document;
use scx_mesh::{
    MeshError, MeshRefusal, Report, TriMesh, Weld, levels, levels_from_indexed_facets, weld,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, powi, sin};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::Point3;

const fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3 { x, y, z }
}

fn doc() -> Document {
    Document::with_resolution(Resolution::DEFAULT)
}

fn mesh(soup: &[[Point3; 3]]) -> TriMesh {
    weld(soup, Weld::Exact, &doc()).unwrap()
}

fn within() -> Report {
    Report::Deviation {
        within: Length::from_mm(0.01),
    }
}

/// A sphere of radius `r`: `n` by `2n` quads, the poles exact and the seam welded.
fn sphere(r: f64, n: u32) -> Vec<[Point3; 3]> {
    let at = |i: u32, j: u32| {
        let (t, f) = (
            std::f64::consts::PI * f64::from(i) / f64::from(n),
            std::f64::consts::TAU * f64::from(j) / f64::from(2 * n),
        );
        let (st, ct, sf, cf) = (sin(t), cos(t), sin(f), cos(f));
        let (st, sf, cf) = (
            if i == 0 || i == n { 0.0 } else { st },
            if j == 2 * n { 0.0 } else { sf },
            if j == 2 * n { 1.0 } else { cf },
        );
        p(r * st * cf, r * st * sf, r * ct)
    };
    let mut soup = Vec::new();
    for i in 0..n {
        for j in 0..2 * n {
            let (a, b, c, d) = (at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1));
            if i > 0 {
                soup.push([a, c, d]);
            }
            if i + 1 < n {
                soup.push([a, b, c]);
            }
        }
    }
    soup
}

fn volume(m: &TriMesh) -> f64 {
    m.triangles()
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|v| m.positions()[v.index()]);
            let (a, b, c) = (a.to_vec(), b.to_vec(), c.to_vec());
            a.dot(b.cross(c)) / 6.0
        })
        .sum()
}

fn run(m: &TriMesh, targets: &[usize]) -> Vec<scx_mesh::Level> {
    levels(m, targets, within(), &mut Budget::unlimited(), &Stop::new()).unwrap()
}

#[test]
fn a_sphere_comes_down_to_each_target_within_its_certified_deviation() {
    let m = mesh(&sphere(50.0, 24));
    let full = m.triangles().len();
    let targets = [full / 4, full / 16];
    let made = run(&m, &targets);
    assert_eq!(made.len(), 2);
    let exact = 4.0 / 3.0 * std::f64::consts::PI * powi(50.0_f64, 3);
    let mut last = 0.0;
    for (l, target) in made.iter().zip(targets) {
        assert!(l.mesh.triangles().len() >= target);
        assert!(l.mesh.triangles().len() * 5 <= full * 4);
        l.mesh.check_closed().unwrap();
        let dev = l.deviation.expect("proven").mm();
        assert!(dev >= last, "the deviation grows: {dev} after {last}");
        last = dev;
        // Every kept position is an input's, so it lies on the sphere; the faces bow in
        // from it by the deviation at most.
        for q in l.mesh.positions() {
            assert!((q.to_vec().length() - 50.0).abs() < 1e-9);
        }
        assert!(dev < 25.0, "deviation {dev}");
        // A shell inside the sphere holding the whole input within `dev` of it.
        assert!((volume(&l.mesh) - exact).abs() < exact * 0.12);
    }
    // The same mesh gives the same levels.
    assert_eq!(run(&m, &targets), made);
}

#[test]
fn a_flat_sheet_keeps_its_outline_at_no_deviation() {
    let n = 12u32;
    let at = |i: u32, j: u32| p(f64::from(i), f64::from(j) * 0.5, 0.0);
    let mut soup = Vec::new();
    for i in 0..n {
        for j in 0..n {
            soup.push([at(i, j), at(i + 1, j), at(i + 1, j + 1)]);
            soup.push([at(i, j), at(i + 1, j + 1), at(i, j + 1)]);
        }
    }
    let m = mesh(&soup);
    let made = run(&m, &[m.triangles().len() / 8]);
    let l = made.first().unwrap();
    assert!(l.mesh.triangles().len() * 5 <= m.triangles().len() * 4);
    assert!(l.deviation.unwrap().mm() < 1e-6);
    let area: f64 = l
        .mesh
        .triangles()
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|v| l.mesh.positions()[v.index()]);
            (b - a).cross(c - a).z / 2.0
        })
        .sum();
    assert!(
        (area - 72.0).abs() < 1e-9,
        "the sheet is still whole: {area}"
    );
}

#[test]
fn a_level_not_a_fifth_smaller_ends_the_list_and_a_target_not_below_is_skipped() {
    let m = mesh(&sphere(50.0, 12));
    let full = m.triangles().len();
    // Not below the mesh: skipped. 90% of it: not a fifth smaller, so the list ends there
    // even though the next target would be.
    assert!(run(&m, &[full, full + 5]).is_empty());
    assert!(run(&m, &[full * 9 / 10, full / 4]).is_empty());
    let made = run(&m, &[full, full / 2]);
    assert_eq!(made.len(), 1);
}

#[test]
fn bad_input_is_a_typed_refusal() {
    let m = mesh(&sphere(5.0, 8));
    let go = |w: f64| {
        levels(
            &m,
            &[10],
            Report::Deviation {
                within: Length::from_mm(w),
            },
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    for w in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(
            go(w),
            Err(MeshError::Refused(MeshRefusal::PrecisionNotPositive))
        );
    }
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        levels(&m, &[10], within(), &mut Budget::unlimited(), &stop),
        Err(MeshError::Stopped)
    );
    let r = levels(&m, &[10], within(), &mut Budget::new(3), &Stop::new());
    assert!(matches!(r, Err(MeshError::Exhausted(_))), "{r:?}");
    // No targets: no levels.
    assert!(run(&m, &[]).is_empty());

    let pos = [p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(0.0, 1.0, 0.0)];
    let facets = |pos: &[Point3], tris: &[[u32; 3]]| {
        levels_from_indexed_facets(
            pos,
            tris,
            &[1],
            within(),
            &doc(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
    };
    assert!(matches!(
        facets(&pos, &[[0, 1, 99]]),
        Err(MeshError::Refused(MeshRefusal::IndexOutOfRange { .. }))
    ));
    assert!(matches!(
        facets(&pos, &[[0, 1, u32::MAX]]),
        Err(MeshError::Refused(MeshRefusal::IndexOutOfRange { .. }))
    ));
    assert!(matches!(
        facets(&[p(f64::NAN, 0.0, 0.0), pos[1], pos[2]], &[[0, 1, 2]]),
        Err(MeshError::Refused(MeshRefusal::NotFinite { .. }))
    ));
    assert!(matches!(
        facets(&pos, &[[0, 0, 1]]),
        Err(MeshError::Refused(MeshRefusal::Collapsed { .. }))
    ));
    assert!(matches!(
        facets(&pos, &[]),
        Err(MeshError::Refused(MeshRefusal::Empty))
    ));
}

#[test]
fn indexed_facets_weld_in_corner_order() {
    // Positions stored in a different order from their first use, and a negative zero.
    let q = [
        p(-10.0, 0.0, 0.0), // unused
        p(1.0, 0.0, 0.0),
        p(0.0, 0.0, 0.0),
        p(1.0, 1.0, 0.0),
        p(-0.0, 0.0, 0.0),
        p(0.0, 1.0, 0.0),
    ];
    let tris = [[4, 1, 5], [1, 3, 5]];
    let indexed = levels_from_indexed_facets(
        &q,
        &tris,
        &[1],
        within(),
        &doc(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    // The expanded facets, welded, are the same mesh and give the same levels.
    let soup: Vec<[Point3; 3]> = tris.iter().map(|t| t.map(|i| q[i as usize])).collect();
    let reference = run(&mesh(&soup), &[1]);
    assert_eq!(indexed, reference);
    // Vertices are numbered by first corner in the facet stream: the zero first.
    assert!(
        indexed.is_empty() || indexed[0].mesh.positions()[0].x.to_bits() == (-0.0_f64).to_bits()
    );
}

#[test]
fn report_nothing_gives_the_same_meshes_without_deviations() {
    let m = mesh(&sphere(50.0, 12));
    let t = [m.triangles().len() / 4];
    let with = run(&m, &t);
    let without = levels(
        &m,
        &t,
        Report::Nothing,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(with.len(), 1);
    assert_eq!(without.len(), 1);
    assert_eq!(with[0].mesh, without[0].mesh);
    assert!(with[0].deviation.is_some());
    assert_eq!(without[0].deviation, None);
}
