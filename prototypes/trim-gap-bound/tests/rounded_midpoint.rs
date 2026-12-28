//! Report 55, #971. On a one-ulp piece the evaluation point is an endpoint.

use scx_trim_gap_bound::curve::Hermite;
use scx_trim_gap_bound::gap::{Method, Problem, Stop};
use scx_trim_gap_bound::surface::{Bezier, HermiteNet};

const K: f64 = (1_u64 << 32) as f64;
const END: f64 = 1.0 + 1.0 / K;
const STEP: f64 = f64::EPSILON;
const GAP: f64 = STEP * K; // 2^-20 mm

/// S(u,v) = (3u, 3v, 0). The edge follows the trim image except for its height.
fn plane(height: impl Fn(f64) -> (f64, f64)) -> Problem<Bezier> {
    let p = std::array::from_fn(|i| std::array::from_fn(|j| [i as f64, j as f64, 0.0]));
    let trim = Hermite::fit(|t| ([0.25 + (t - 1.0), 0.5], [1.0, 0.0]), 1.0, END, 1);
    let edge = Hermite::fit(
        |t| {
            let (z, dz) = height(t);
            ([0.75 + 3.0 * (t - 1.0), 1.5, z], [3.0, 0.0, dz])
        },
        1.0,
        END,
        1,
    );
    Problem {
        surf: Bezier { p },
        d: 0.0,
        trim,
        edge,
    }
}

#[test]
fn lipschitz_covers_either_far_end() {
    // Ties round to the left on the first piece and to the right on the next.
    for (a, zero) in [(1.0, 1.0), (1.0 + STEP, 1.0 + 2.0 * STEP)] {
        let p = plane(|t| (K * (t - zero), K));
        let up = p.piece_bound(a, a + STEP, Method::Lipschitz);
        assert!(up.is_finite() && up >= GAP, "zero at {zero}, bound {up}");
    }
    // With two steps the midpoint is exact. Using the full width would give 3 * GAP.
    let p = plane(|t| (K * (t - 1.0), K));
    let up = p.piece_bound(1.0, 1.0 + 2.0 * STEP, Method::Lipschitz);
    assert!((2.0 * GAP..3.0 * GAP).contains(&up), "bound {up}");
}

#[test]
fn offset_at_a_patch_line_needs_the_same_reach() {
    // The trim starts on the net's u = 1/4 line. Both second-order methods
    // must use the first-order fallback on this offset, even on a flat net.
    let p = plane(|t| (1.0 + K * (t - 1.0), K));
    let net = Problem {
        surf: HermiteNet::of(&p.surf, 4, 1),
        d: 1.0,
        trim: p.trim,
        edge: p.edge,
    };
    for method in [Method::Second, Method::Centred] {
        let up = net.piece_bound(1.0, 1.0 + STEP, method);
        assert!(up.is_finite() && up >= GAP, "{method:?} bound {up}");
    }
}

#[test]
fn centred_derivative_reaches_the_other_end() {
    // z = ((t - 1) / STEP)^3. At the rounded midpoint z'' is zero, but
    // sup |z''| = 6 / STEP^2. The endpoint term is 1 and the interpolation
    // remainder in this formula is 6/8. Half the reach gives only 3/8.
    let p = plane(|t| {
        let x = (t - 1.0) / STEP;
        (x * x * x, 3.0 * x * x / STEP)
    });
    let up = p.piece_bound(1.0, 1.0 + STEP, Method::Centred);
    assert!((1.75..2.0).contains(&up), "bound {up}");
}

#[test]
fn an_interior_peak_between_samples_is_covered() {
    // z = s(1 - s)^2, s = K(t - 1). Its maximum is at s = 1/3.
    let p = plane(|t| (0.0, if t == 1.0 { K } else { 0.0 }));
    let result = p.certify(Method::Centred, Stop::Tight);
    assert!(result.resolved && result.bound >= 4.0 / 27.0, "{result:?}");
}
