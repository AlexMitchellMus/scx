// Written for solidcorex. Apache-2.0.
//! The wire solve's numbers, public for SolidCraft's wire sketches (kernel `wire_solve`,
//! `wire_dual`), which write residuals over them as they did over the pin's
//! `eval::constraint::{Num, N}`: one residual gives its value over `f64` and its exact
//! gradient over [`Dual`].

use scx_sketch::wire::num::{Dual, N, Num, V};

/// The length of `b - a`, written once over [`Num`].
fn length<T: Num>(a: V<T>, b: V<T>) -> T {
    (b - a).len()
}

#[test]
fn a_residual_over_duals_gives_its_value_and_gradient() {
    assert_eq!(N, 18);
    let plain = length(V::<f64>::of([0.0; 3]), V::of([3.0, 4.0, 0.0]));
    let a = V {
        x: Dual::var(0.0, 0),
        y: Dual::var(0.0, 1),
        z: Dual::var(0.0, 2),
    };
    let b = V {
        x: Dual::var(3.0, 3),
        y: Dual::var(4.0, 4),
        z: Dual::var(0.0, 5),
    };
    let dual = length(a, b);
    assert_eq!(plain.val(), 5.0);
    assert_eq!(dual.val(), 5.0);
    // d|b - a| / d(a, b) = (-(b - a), b - a) / |b - a|
    let want = [-0.6, -0.8, 0.0, 0.6, 0.8, 0.0];
    for (i, w) in want.iter().enumerate() {
        assert!((dual.d[i] - w).abs() <= 1e-15, "{i}: {}", dual.d[i]);
    }
    assert!(dual.d[6..].iter().all(|&d| d == 0.0));
}
