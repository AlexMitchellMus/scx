// Written for solidcorex. Apache-2.0.
//! The plate of row `PF1982` (`tests/chamfers_join_across_arcs.rs`): top outline an arc of
//! radius 50 about `c1` into `v`, then one of radius 40 about `c2` turning `k` further, 2
//! thick; each top arc chamfered `d`, a 45 degree cone about its arc's axis.

use core::f64::consts::FRAC_PI_4;
use std::sync::Arc;

use scx_curve::Curve;

use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};

use super::*;

/// The chamfer cone of the top arc of radius `big` about `c`: radius `big - d` on the top
/// (z 2), `big` at the wall's foot (z `2 - d`).
fn chamfer(c: Point2, big: f64, d: f64) -> Cone {
    let frame = Frame::new(Point3::new(c.x, c.y, 2.0), Vec3::Z, Vec3::X).unwrap();
    Cone::new(frame, Length::from_mm(big - d), -FRAC_PI_4, Sense::Forward).unwrap()
}

/// The cones, the wall point `v - d z` and the top rails' crossing.
fn plate(k_deg: f64, d: f64) -> ([Cone; 2], [Point3; 2]) {
    let k = k_deg.to_radians();
    let c1 = Point2::new(0.0, 50.0);
    let c2 = Point2::new(-40.0 * fmath::sin(k), 40.0 * fmath::cos(k));
    let (r1, r2) = (50.0 - d, 40.0 - d);
    // the circles' crossing near v: along c1 -> c2 at `a`, off it by `h`
    let dc = c2 - c1;
    let l = dc.length();
    let a = (r1 * r1 - r2 * r2 + l * l) / (2.0 * l);
    let h = (r1 * r1 - a * a).max(0.0).sqrt();
    let (u, w) = (dc * (1.0 / l), Vec2::new(-dc.y / l, dc.x / l));
    let pick = |s: f64| c1 + u * a + w * (s * h);
    let t = [pick(1.0), pick(-1.0)]
        .into_iter()
        .min_by(|p, q| {
            (*p - Point2::ORIGIN)
                .length()
                .total_cmp(&(*q - Point2::ORIGIN).length())
        })
        .unwrap();
    (
        [chamfer(c1, 50.0, d), chamfer(c2, 40.0, d)],
        [Point3::new(0.0, 0.0, 2.0 - d), Point3::new(t.x, t.y, 2.0)],
    )
}

/// How far `p` stands from `cone` (its form over its gradient).
fn off(cone: &Cone, p: Point3) -> f64 {
    let f = about(cone, p);
    f.value.abs() / f.grad.length()
}

fn res() -> Resolution {
    Resolution::default()
}

#[test]
fn equal_chamfers_on_arcs_meet_on_a_plane_through_both_ends() {
    for (k, d) in [(1e-3, 0.3), (0.02, 1.0), (0.1, 0.5), (3.0, 1.0)] {
        let ([a, b], ends) = plate(k, d);
        let frame = common_plane(&a, &b, Point3::new(0.0, 0.0, 2.0), 2.0 * d, res()).unwrap();
        let n = Vec3::from(frame.z());
        for p in ends {
            assert!(
                off(&a, p) <= 1e-12 && off(&b, p) <= 1e-12,
                "k {k} d {d}: {p:?}"
            );
            assert!(
                (p - frame.origin()).dot(n).abs() <= 1e-12,
                "k {k} d {d}: {p:?}"
            );
        }
    }
}

#[test]
fn the_conic_between_the_ends_lies_on_both_cones() {
    for (k, d) in [
        (1e-3, 0.3),
        (1e-3, 0.1),
        (0.02, 1.0),
        (0.1, 0.5),
        (3.0, 1.0),
        (30.0, 1.0),
    ] {
        let ([a, b], ends) = plate(k, d);
        let frame = common_plane(&a, &b, Point3::new(0.0, 0.0, 2.0), 2.0 * d, res()).unwrap();
        for (one, other) in [(&a, &b), (&b, &a)] {
            let curve = Curve::Nurbs(Arc::new(
                conic_between(one, &frame, ends, 0.0)
                    .unwrap()
                    .curve(ends[0])
                    .unwrap(),
            ));
            let [s, e] = [0.0, 1.0].map(|t| curve.point(t));
            assert!((s - ends[0]).length() <= 1e-14 && (e - ends[1]).length() <= 1e-14);
            for i in 0..=64 {
                let p = curve.point(f64::from(i) / 64.0);
                assert!(off(one, p) <= 1e-13, "k {k} d {d} at {i}: {}", off(one, p));
                assert!(
                    off(other, p) <= 1e-13,
                    "k {k} d {d} at {i}: {}",
                    off(other, p)
                );
            }
        }
        // the first chamfer's section (its ruling from the wall point to its top foot
        // `v + d n1`) stands off the second cone, more than the resolution past 1 degree
        let top = Point3::new(0.0, d, 2.0);
        let ruling = (1..64)
            .map(|i| off(&b, ends[0] + (top - ends[0]) * (f64::from(i) / 64.0)))
            .fold(0.0, f64::max);
        if k >= 1.0 {
            assert!(ruling > res().approx().mm(), "k {k} d {d}: {ruling}");
        }
    }
}

#[test]
fn cones_of_different_slopes_have_no_common_plane() {
    let ([a, _], _) = plate(0.02, 1.0);
    let frame = Frame::new(Point3::new(0.0, 40.0, 2.0), Vec3::Z, Vec3::X).unwrap();
    let steep = Cone::new(frame, Length::from_mm(39.0), -0.7, Sense::Forward).unwrap();
    assert!(common_plane(&a, &steep, Point3::new(0.0, 0.0, 2.0), 2.0, res()).is_none());
    // one cone twice: no plane
    assert!(common_plane(&a, &a, Point3::new(0.0, 0.0, 2.0), 2.0, res()).is_none());
}

/// The conic run from either end is one curve: the faces on both sides of the joint take
/// it from their own rail ends, the parameter reversed between them.
#[test]
fn the_conic_runs_from_either_end_as_one_curve() {
    let ([a, b], ends) = plate(0.1, 0.5);
    let frame = common_plane(&a, &b, Point3::new(0.0, 0.0, 2.0), 1.0, res()).unwrap();
    let conic = conic_between(&a, &frame, ends, 0.0).unwrap();
    let [fore, back] = [ends[0], ends[1]].map(|p| Curve::Nurbs(Arc::new(conic.curve(p).unwrap())));
    for i in 0..=16 {
        let t = f64::from(i) / 16.0;
        assert!(
            (fore.point(t) - back.point(1.0 - t)).length() <= 1e-14,
            "at {i}"
        );
    }
}
