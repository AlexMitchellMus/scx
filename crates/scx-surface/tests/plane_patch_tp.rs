// Written for solidcorex. Apache-2.0.
//! A flat NURBS patch's feet against closed forms (TP-src-a, research 81 §50): the pin's
//! `intersect_drop_respects_its_tolerance_with_or_without_a_guess`, `drop_point_uses_the_fast_drop_of_a_plane`
//! and `new_point_solver_projects_to_the_plane`. The unit patch `z = 0` over `[0, 1]^2` has the
//! foot of a point `(x, y, z)` at `(clamp x, clamp y)`, a distance `hypot(x - clamp x, y - clamp y, z)`
//! away; the foot never depends on where the search starts.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;

fn unit_patch() -> Surface {
    let k = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let points = vec![
        [0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
    ];
    Surface::from(NurbsSurface::new(k(), k(), Net::new(2, 2, points).unwrap(), None).unwrap())
}

fn foot(s: &Surface, p: Point3, guess: Option<Point2>) -> (Point2, f64) {
    let mut budget = Budget::new(1_000_000);
    let f = s
        .invert(p, guess, None, &mut budget, &Stop::new())
        .unwrap()
        .into_foot();
    (f.at, f.distance)
}

/// Above the patch, past its edge and past its corner, at a gap that is half and one and a half
/// of any tolerance: the foot is the clamped point and its distance the closed form, from every
/// start (none, the foot itself, a moved one, a far one).
#[test]
fn a_flat_patch_gives_the_clamped_foot_and_its_distance_from_any_start() {
    let s = unit_patch();
    for g in [5e-7, 1.5e-6, 1e-3] {
        let cases = [
            (Point3::new(0.5, 0.5, g), (0.5, 0.5), g),
            (Point3::new(-g, 0.5, 0.0), (0.0, 0.5), g),
            (Point3::new(1.0 + g, 0.25, 0.0), (1.0, 0.25), g),
            (Point3::new(0.3, -g, -g), (0.3, 0.0), g * 2f64.sqrt()),
            (
                Point3::new(1.0 + g, 1.0 + g, 0.0),
                (1.0, 1.0),
                g * 2f64.sqrt(),
            ),
        ];
        for (p, want, dist) in cases {
            for guess in [
                None,
                Some(Point2::new(want.0, want.1)),
                Some(Point2::new(0.375, 0.5)),
                Some(Point2::new(0.9, 0.1)),
            ] {
                let (at, d) = foot(&s, p, guess);
                assert!(
                    (at.x - want.0).abs() < 1e-9 && (at.y - want.1).abs() < 1e-9,
                    "{p:?} from {guess:?}: {at:?}"
                );
                assert!(
                    (d - dist).abs() < 1e-12 * (1.0 + dist),
                    "{p:?}: {d} vs {dist}"
                );
            }
        }
    }
}

/// The foot of a point `1.5` above the middle of a plane is the middle, `1.5` away; the
/// patch's middle is its own point at that parameter.
#[test]
fn a_point_over_the_middle_drops_to_the_middle() {
    let s = unit_patch();
    let (at, d) = foot(&s, Point3::new(0.5, 0.5, 1.5), None);
    assert!((at.x - 0.5).abs() < 1e-12 && (at.y - 0.5).abs() < 1e-12 && (d - 1.5).abs() < 1e-12);
}
