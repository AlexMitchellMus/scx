// Written for solidcorex. Apache-2.0.
//! The sign of a 3x3 determinant is exact (research 81 §40, TP-geom-a): the determinant of
//! three vectors is zero exactly when they are dependent, and one unit in the last place off
//! dependence is not zero. `orient3d` with the last point at the origin is the determinant of
//! the other three points. The truth is the algebra: a repeated vector gives zero, and moving
//! one vector by `d` along `z` changes the determinant by `d` times the `z` of the other two's
//! cross product, whose sign is known.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::disallowed_methods
)]

use core::cmp::Ordering;

use scx_num::predicates::orient3d;
use scx_num::vector3d::Point3;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// `orient3d(a, b, c, o)` is the determinant of the rows `a`, `b`, `c` (its rows are the points
/// less the last one, here the origin).
fn det_sign(a: Point3, b: Point3, c: Point3) -> Ordering {
    orient3d(a, b, c, p(0.0, 0.0, 0.0))
}

#[test]
fn a_determinant_is_zero_exactly_only_for_dependent_vectors() {
    let a = p(0.1, 0.7, 0.3);
    let b = p(0.9, 0.2, 0.4);
    // A repeated vector: dependent in every arrangement.
    assert_eq!(det_sign(a, b, a), Ordering::Equal);
    assert_eq!(det_sign(a, a, b), Ordering::Equal);
    assert_eq!(det_sign(b, a, a), Ordering::Equal);
    // One last place off the repeat, in z: det(a, b, a + d z) = d (a x b).z, and
    // (a x b).z = 0.1 * 0.2 - 0.7 * 0.9 < 0, so a step up is Less and a step down Greater.
    let up = p(a.x, a.y, a.z.next_up());
    let down = p(a.x, a.y, a.z.next_down());
    assert_eq!(det_sign(a, b, up), Ordering::Less);
    assert_eq!(det_sign(a, b, down), Ordering::Greater);
    // Off a repeat of b, along x: det(a, b, b + d x) = d (a x b).x, and
    // (a x b).x = 0.7 * 0.4 - 0.3 * 0.2 > 0.
    let bx = p(b.x.next_up(), b.y, b.z);
    assert_eq!(det_sign(a, b, bx), Ordering::Greater);
    // Scaled far from the unit by a power of two, nothing rounds: the same signs.
    for e in [-300, -100, 100, 300] {
        let s = 2.0_f64.powi(e);
        let sc = |q: Point3| p(q.x * s, q.y * s, q.z * s);
        assert_eq!(det_sign(sc(a), sc(b), sc(a)), Ordering::Equal, "2^{e}");
        assert_eq!(det_sign(sc(a), sc(b), sc(up)), Ordering::Less, "2^{e}");
        assert_eq!(det_sign(sc(a), sc(b), sc(down)), Ordering::Greater, "2^{e}");
    }
}
