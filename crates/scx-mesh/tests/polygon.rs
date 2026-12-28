// Written for solidcorex. Apache-2.0.
//! The triangles of a mesh file's polygon, against plain areas (the pin's #37681).
#![allow(clippy::unwrap_used, clippy::float_cmp, clippy::indexing_slicing)]

use scx_mesh::{PolygonRefusal, polygon_triangles};
use scx_num::budget::Budget;
use scx_num::fmath::{cos, sin};
use scx_num::vector3d::{Point3, Vec3};

fn split(corners: &[Point3]) -> Result<Vec<[u32; 3]>, PolygonRefusal> {
    polygon_triangles(corners, &mut Budget::unlimited())
}

/// Each triangle's area along the polygon's own way `up`.
fn areas(corners: &[Point3], up: Vec3) -> Vec<f64> {
    let triangles = split(corners).unwrap();
    let of = |t: [u32; 3]| {
        let [a, b, c] = t.map(|i| corners[i as usize]);
        (b - a).cross(c - a).dot(up) / 2.0
    };
    triangles.into_iter().map(of).collect()
}

fn flat(corners: &[[f64; 2]]) -> Vec<Point3> {
    corners
        .iter()
        .map(|&[x, y]| Point3::new(x, y, 0.0))
        .collect()
}

const ELL: [[f64; 2]; 6] = [
    [0.0, 0.0],
    [2.0, 0.0],
    [2.0, 1.0],
    [1.0, 1.0],
    [1.0, 2.0],
    [0.0, 2.0],
];

/// An L of area 3 across each axis and in a slanted plane, either way round and from each of its
/// corners: four triangles turned its way, 3 in all.
#[test]
fn an_l_is_filled_to_its_own_area_from_every_corner() {
    let o = Point3::new(5.0, -3.0, 2.0);
    let slanted = Vec3::new(0.6, 0.0, 0.8);
    for (u, v) in [
        (Vec3::X, Vec3::Y),
        (Vec3::Y, Vec3::Z),
        (Vec3::Z, Vec3::X),
        (Vec3::Y, Vec3::X),
        (slanted, Vec3::Y),
        (Vec3::Y, slanted),
    ] {
        for from in 0..6 {
            let mut corners: Vec<Point3> = ELL.iter().map(|&[x, y]| o + u * x + v * y).collect();
            corners.rotate_left(from);
            for up in [u.cross(v), v.cross(u)] {
                let got = areas(&corners, up);
                assert_eq!(got.len(), 4);
                assert!(got.iter().all(|a| *a > 0.0), "{from}: {got:?}");
                assert!(
                    (got.iter().sum::<f64>() - 3.0).abs() < 1e-12,
                    "{from}: {got:?}"
                );
                corners.reverse();
            }
        }
    }
}

/// A convex polygon, and a concave one whose first corner sees all the others, keep the fan about it.
#[test]
fn a_polygon_its_first_corner_sees_whole_is_a_fan() {
    let six: Vec<Point3> = (0..6)
        .map(|i| core::f64::consts::FRAC_PI_3 * f64::from(i))
        .map(|a| Point3::new(cos(a), 1.0, sin(a)))
        .collect();
    let fan = |n: u32| (1..n - 1).map(|i| [0, i, i + 1]).collect::<Vec<_>>();
    assert_eq!(split(&six).unwrap(), fan(6));
    let mut notch = flat(&ELL);
    notch.rotate_left(3);
    assert_eq!(split(&notch).unwrap(), fan(6));
    let square = flat(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]);
    assert_eq!(split(&square).unwrap(), fan(4));
}

/// A comb of 40 teeth, 80 x 1 under teeth of as much again, and a quad with a corner pushed in.
#[test]
fn a_comb_and_a_dart_are_filled() {
    let teeth = (0..40).rev().flat_map(|k| {
        let x = f64::from(2 * k);
        [[x + 1.0, 1.0], [x, 3.0]]
    });
    let comb: Vec<[f64; 2]> = [[80.0, 0.0], [80.0, 3.0]]
        .into_iter()
        .chain(teeth)
        .collect();
    let comb = [comb, vec![[0.0, 0.0]]].concat();
    let dart = vec![[4.0, 0.0], [1.0, 1.0], [0.0, 4.0], [0.0, 0.0]];
    for (corners, want) in [(comb, 160.0), (dart, 4.0)] {
        let got = areas(&flat(&corners), Vec3::Z);
        assert_eq!(got.len(), corners.len() - 2);
        assert!(got.iter().all(|a| *a > 0.0), "{got:?}");
        assert!((got.iter().sum::<f64>() - want).abs() < 1e-9, "{got:?}");
    }
}

/// Corners written twice, at the end or all of them, give the L's own four triangles; a corner in the
/// middle of a side has triangles with area; and a square ring, its hole joined to its outline by a cut
/// run both ways, is 16 - 4.
#[test]
fn repeated_corners_and_a_joined_hole_leave_no_flat_triangle() {
    let ell = flat(&ELL[1..]).into_iter().chain(flat(&ELL[..1]));
    let ell: Vec<Point3> = ell.collect();
    let closed = [ell.clone(), vec![ell[0], ell[0]]].concat();
    let doubled: Vec<Point3> = ell.iter().flat_map(|p| [*p, *p]).collect();
    let middle = flat(&[[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [2.0, 1.5], [0.0, 1.5]]);
    let ring = flat(&[
        [0.0, 0.0],
        [4.0, 0.0],
        [4.0, 4.0],
        [0.0, 4.0],
        [0.0, 0.0],
        [1.0, 1.0],
        [1.0, 3.0],
        [3.0, 3.0],
        [3.0, 1.0],
        [1.0, 1.0],
    ]);
    for (corners, count, want) in [
        (ell, 4, 3.0),
        (closed, 4, 3.0),
        (doubled, 4, 3.0),
        (middle, 3, 3.0),
        (ring, 8, 12.0),
    ] {
        let got = areas(&corners, Vec3::Z);
        assert_eq!(got.len(), count, "{got:?}");
        assert!(got.iter().all(|a| *a > 0.0), "{got:?}");
        assert!((got.iter().sum::<f64>() - want).abs() < 1e-12, "{got:?}");
    }
}

#[test]
fn what_no_triangles_fill_is_refused_by_name() {
    use PolygonRefusal as R;
    let refused = |c: &[[f64; 2]]| split(&flat(c)).unwrap_err();
    assert_eq!(refused(&[]), R::NoArea);
    assert_eq!(refused(&[[0.0, 0.0], [1.0, 0.0]]), R::NoArea);
    assert_eq!(refused(&[[0.0, 0.0], [1.0, 1.0], [2.0, 2.0]]), R::NoArea);
    // A bow tie with one wing larger, one whose wings meet at a corner, and a star in one stroke.
    assert_eq!(
        refused(&[[0.0, 0.0], [4.0, 3.0], [4.0, 0.0], [0.0, 1.0]]),
        R::Crosses
    );
    let wings = [
        [0.0, 0.0],
        [2.0, -2.0],
        [2.0, 2.0],
        [0.0, 0.0],
        [-1.0, -1.0],
        [-1.0, 1.0],
    ];
    let wound: Vec<[f64; 2]> = wings.to_vec();
    assert_eq!(refused(&wound), R::Crosses);
    let star: Vec<[f64; 2]> = (0..5)
        .map(|i| core::f64::consts::TAU * f64::from(2 * i) / 5.0)
        .map(|a| [cos(a), sin(a)])
        .collect();
    assert_eq!(refused(&star), R::Crosses);
    let mut bad = flat(&ELL);
    bad[2].z = f64::NAN;
    assert_eq!(split(&bad), Err(R::NotFinite { corner: 2 }));
    let ell = flat(&ELL[1..]);
    let spent = polygon_triangles(&[ell, flat(&ELL[..1])].concat(), &mut Budget::new(1));
    assert!(matches!(spent, Err(R::Exhausted(_))), "{spent:?}");
}

/// One triangle traced twice and the one across the middle once the other way: the signed area, 1/2, is that
/// of the second triangle alone, but no triangles have this outline.
#[test]
fn an_outline_round_a_part_of_itself_twice_is_refused() {
    let (o, x, y) = ([0.0, 0.0], [1.0, 0.0], [0.0, 1.0]);
    let walk = [o, x, y, o, x, y, o, [0.0, -1.0], [-1.0, 0.0]];
    for from in 0..walk.len() {
        let mut corners = flat(&walk);
        corners.rotate_left(from);
        assert_eq!(split(&corners), Err(PolygonRefusal::Crosses), "{from}");
        corners.reverse();
        assert_eq!(split(&corners), Err(PolygonRefusal::Crosses), "{from} back");
    }
}

/// A spur out of a square and back is no part of its outline, whether its way back stops on the way or not.
#[test]
fn a_spur_run_both_ways_adds_nothing() {
    let square = [[2.0, 2.0], [0.0, 2.0], [0.0, 0.0], [2.0, 0.0]];
    for spur in [vec![[4.0, 0.0]], vec![[4.0, 0.0], [3.0, 0.0]]] {
        let corners = flat(&[&square[..], &spur, &square[3..]].concat());
        let got = areas(&corners, Vec3::Z);
        assert!(got.iter().all(|a| *a > 0.0), "{got:?}");
        assert_eq!(got.iter().sum::<f64>(), 4.0);
    }
}

/// Every corner given is a unit of the budget, on a fan, among repeats and once only in the triangulation.
#[test]
fn every_corner_is_charged_once() {
    let square = flat(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]);
    let twice = |c: &[Point3]| c.iter().flat_map(|p| [*p, *p]).collect::<Vec<_>>();
    for corners in [square.clone(), twice(&square)] {
        let n = corners.len() as u64;
        let short = polygon_triangles(&corners, &mut Budget::new(n - 1));
        assert!(
            matches!(short, Err(PolygonRefusal::Exhausted(_))),
            "{short:?}"
        );
        assert!(polygon_triangles(&corners, &mut Budget::new(n)).is_ok());
    }
    let mut ell = flat(&ELL);
    ell.rotate_left(1);
    let used = |c: &[Point3]| {
        let mut budget = Budget::unlimited();
        polygon_triangles(c, &mut budget).unwrap();
        budget.used()
    };
    assert_eq!(used(&twice(&ell)), used(&ell) + 6);
}

/// A square with a spur down x = 0 whose way back stops once, there at x = 0 of either sign: the square's
/// two triangles, from every corner and both ways round.
#[test]
fn a_zero_of_either_sign_is_one_zero() {
    for x in [0.0, -0.0] {
        let mut corners = flat(&[
            [2.0, 2.0],
            [0.0, 2.0],
            [0.0, 0.0],
            [0.0, -3.0],
            [0.0, -2.0],
            [x, -1.0],
            [0.0, 0.0],
            [2.0, 0.0],
        ]);
        for up in [Vec3::Z, -Vec3::Z] {
            for from in 0..corners.len() {
                assert_eq!(areas(&corners, up), [2.0; 2], "{x:?} {from}");
                corners.rotate_left(1);
            }
            corners.reverse();
        }
    }
}
