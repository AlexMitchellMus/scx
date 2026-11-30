// Written for solidcorex. Apache-2.0.
//! The operators of `Vec3` and `Vec2` are component-wise (the pin's `vec.rs` test of the
//! application's wire vectors, kept for the arithmetic; their serde array form is not ported,
//! research 01 §7.4).

#![allow(missing_docs, clippy::pedantic)]

use scx_num::vector3d::Vec3;

#[test]
fn the_operators_are_component_wise_and_exact_on_small_dyadics() {
    let (a, b) = (Vec3::new(1.0, 2.0, 3.0), Vec3::new(-4.0, 0.5, 8.0));
    assert_eq!(a + b, Vec3::new(-3.0, 2.5, 11.0));
    assert_eq!(a - b, Vec3::new(5.0, 1.5, -5.0));
    assert_eq!(a * 2.0, Vec3::new(2.0, 4.0, 6.0));
    assert_eq!(b / 2.0, Vec3::new(-2.0, 0.25, 4.0));
    assert_eq!(-a, Vec3::new(-1.0, -2.0, -3.0));
    let mut c = a;
    c += b;
    c -= a;
    assert_eq!(c, b);
    assert!(a.is_finite());
    assert!(!Vec3::new(f64::NAN, 0.0, 0.0).is_finite());
    assert!(!Vec3::new(0.0, f64::INFINITY, 0.0).is_finite());
}
