// Written for solidcorex. Apache-2.0.
//! The pin's coincidence tests of two saddles (`surface::p8` `quarter_turned_saddles`, #19957),
//! asked of the general intersection, which replaces `Surface::coincidence_check` (row PT65):
//! the pin asks whether two surfaces coincide anywhere, scx asks where they meet and gets the
//! shared region with the rest.

use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::super::{SharedRegion, intersect_sampled};
use super::{acc, mm};

/// The pin's tolerance for these cases.
const TOL: f64 = 1e-5;

type Patch = (Surface, Extent2d);

/// The bilinear patch through the corners `p00, p10, p01, p11` over the unit square.
fn bilinear(c: [[f64; 3]; 4]) -> Patch {
    let [p00, p10, p01, p11] = c;
    let n = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(2, 2, [p00, p01, p10, p11].to_vec()).unwrap(),
        None,
    )
    .unwrap();
    (
        Surface::Nurbs(Arc::new(n)),
        Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap(),
    )
}

/// The strip along x, `z = -xy/100` (|x| <= 50, |y| <= 1), and the one along y, `z = xy/100`
/// (|x| <= 1, |y| <= 50): bilinear patches are exact saddles.
fn quarter_turned_saddles() -> [Patch; 2] {
    [
        bilinear([
            [-50.0, -1.0, -0.5],
            [50.0, -1.0, 0.5],
            [-50.0, 1.0, 0.5],
            [50.0, 1.0, -0.5],
        ]),
        bilinear([
            [-1.0, -50.0, 0.5],
            [1.0, -50.0, -0.5],
            [-1.0, 50.0, -0.5],
            [1.0, 50.0, 0.5],
        ]),
    ]
}

fn meet(a: &Patch, b: &Patch) -> Result<super::super::Traced, crate::SsiError> {
    intersect_sampled(
        &a.0,
        &a.1,
        &b.0,
        &b.1,
        acc(),
        Resolution::new(mm(TOL)).unwrap(),
        mm(1e-3),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|(t, _)| t)
}

/// `saddles_that_cross_at_a_point_are_not_coincident`: the saddles meet along the axes only,
/// where they cross, and part by `2|xy|/100` (0.02 at the corners of their common square).
/// They share no region in either order: the answer is curves along the axes only.
#[test]
fn saddles_that_cross_meet_along_the_axes_only() {
    let [a, b] = quarter_turned_saddles();
    for (p, q) in [(&a, &b), (&b, &a)] {
        let t = meet(p, q).unwrap();
        assert!(t.coincident.is_empty(), "{t:?}");
        assert!(!t.branches.is_empty(), "{t:?}");
        for b in &t.branches {
            let (lo, hi) = b.curve.knot_vector().ends();
            for i in 0..=8 {
                let s = lo + (hi - lo) * f64::from(i) / 8.0;
                let x = b.curve.point(s, scx_nurbs::Approach::Below).unwrap();
                assert!(
                    x[0].abs().min(x[1].abs()) < 1e-3 && x[2].abs() < 1e-3,
                    "{x:?}"
                );
            }
        }
    }
}

/// `a_saddle_is_coincident_with_itself_reparameterised`: the first saddle with its
/// parameters swapped is one surface with it, so the two share their whole square, in either
/// order, and nothing else is found.
#[test]
fn a_saddle_reparameterised_shares_its_whole_square() {
    let [a, _] = quarter_turned_saddles();
    let swapped = bilinear([
        [-50.0, -1.0, -0.5],
        [-50.0, 1.0, 0.5],
        [50.0, -1.0, 0.5],
        [50.0, 1.0, -0.5],
    ]);
    for (p, q) in [(&a, &swapped), (&swapped, &a)] {
        let t = meet(p, q).unwrap();
        assert!(t.branches.is_empty() && t.touches.is_empty(), "{t:?}");
        let [SharedRegion::InBothFaces(at)] = &t.coincident[..] else {
            panic!("{t:?}");
        };
        for [u, v] in at {
            assert!((p.0.point(*u) - q.0.point(*v)).length() < TOL);
        }
    }
}

/// Row PF1859 (the pin's #25935 join, `singular_splits::end_curves_at_singular_points`): a
/// bilinear wall `y = 20 (1 - v) (u - 0.5)` (`x = 100 u`, `z = 100 v`) whose top side `v = 1`
/// lies in the plane `y = 0`, as does its ruling `u = 0.5`. The plane is tangent to the wall
/// where the two meet, `(50, 0, 100)` on the wall's side, so the field has a saddle there
/// with zero value and gradient. The answer is the side and the ruling, each within the
/// tolerance of its closed form, meeting at that point; in either order.
#[test]
fn a_wall_whose_side_and_ruling_lie_in_a_plane_meets_it_along_both() {
    let wall = bilinear([
        [0.0, -10.0, 0.0],
        [100.0, 10.0, 0.0],
        [0.0, 0.0, 100.0],
        [100.0, 0.0, 100.0],
    ]);
    let plane = (
        Surface::Plane(Plane::new(
            Frame::new(
                Point3::new(0.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
        )),
        Extent2d::from_bounds(-10.0, -110.0, 110.0, 10.0).unwrap(),
    );
    // How far a point lies from the side or the ruling, whichever is nearer.
    let off = |x: [f64; 3]| {
        let side = hypot(x[1], x[2] - 100.0) + (x[0].clamp(0.0, 100.0) - x[0]).abs();
        let ruling = hypot(x[0] - 50.0, x[1]) + (x[2].clamp(0.0, 100.0) - x[2]).abs();
        side.min(ruling)
    };
    for (p, q) in [(&wall, &plane), (&plane, &wall)] {
        let t = meet(p, q).unwrap();
        assert!(t.coincident.is_empty(), "{t:?}");
        let mut ends = Vec::new();
        let mut length = 0.0;
        for b in &t.branches {
            let (lo, hi) = b.curve.knot_vector().ends();
            let mut last = None;
            for i in 0..=64 {
                let s = lo + (hi - lo) * f64::from(i) / 64.0;
                let x = b.curve.point(s, scx_nurbs::Approach::Below).unwrap();
                assert!(off(x) < TOL, "{x:?}");
                if let Some(l) = last {
                    length += dist(l, x);
                }
                last = Some(x);
            }
            ends.push(b.curve.point(lo, scx_nurbs::Approach::Above).unwrap());
            ends.push(b.curve.point(hi, scx_nurbs::Approach::Below).unwrap());
        }
        // The side and the ruling, each once: 100 mm apiece.
        assert!((length - 200.0).abs() < 1e-3, "{length} {t:?}");
        for e in [
            [0.0, 0.0, 100.0],
            [100.0, 0.0, 100.0],
            [50.0, 0.0, 0.0],
            [50.0, 0.0, 100.0],
        ] {
            assert!(ends.iter().any(|x| dist(*x, e) < TOL), "{e:?} {ends:?}");
        }
    }
}

fn dist(p: [f64; 3], q: [f64; 3]) -> f64 {
    let d = [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
    (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
}
