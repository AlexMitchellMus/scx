// Written for solidcorex. Apache-2.0.
//! The pin's cases (`fold_certificate.rs` tests: a cubic continued past a cusp, a pole side
//! whose continuation turns back, a sheet that does not fold) against their closed forms.

use scx_nurbs::KnotVector;

use super::*;
use crate::Net;

const MID: f64 = core::f64::consts::FRAC_1_SQRT_2;

fn bx(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

/// The Bernstein coefficients on [0, 1] of the cubic `a[0] + a[1] u + a[2] u^2 + a[3] u^3`.
fn cubic(a: [f64; 4]) -> [f64; 4] {
    let mut b = [0.0; 4];
    for (i, slot) in b.iter_mut().enumerate() {
        for (j, aj) in a.iter().enumerate().take(i + 1) {
            *slot += choose(i, j) / choose(3, j) * aj;
        }
    }
    b
}

fn choose(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |c, i| c * f(n - i) / f(i + 1))
}

fn f(n: usize) -> f64 {
    f64::from(u32::try_from(n).unwrap())
}

/// `S(u, v) = (x(u), v, z(u))` for the cubics `x`, `z` on [0, 1]^2, continued to `to`.
fn sheet(x: [f64; 4], z: [f64; 4], to: Extent2d) -> NurbsSurface<3> {
    let (bx_, bz) = (cubic(x), cubic(z));
    let points: Vec<[f64; 3]> = (0..4)
        .flat_map(|i| [[bx_[i], 0.0, bz[i]], [bx_[i], 1.0, bz[i]]])
        .collect();
    NurbsSurface::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(4, 2, points).unwrap(),
        None,
    )
    .unwrap()
    .extended(to)
    .unwrap()
}

const UNIT: [f64; 4] = [0.0, 1.0, 0.0, 0.0];

#[test]
fn a_sheet_whose_continuation_turns_smoothly_is_proved() {
    // x = u, z = u^2: N = (-2u, 0, 1), never zero.
    let to = bx(-1.0, -1.0, 2.0, 2.0);
    let s = sheet(UNIT, [0.0, 0.0, 1.0, 0.0], to);
    assert_eq!(
        s.certify_no_fold(bx(0.0, 0.0, 1.0, 1.0), to).unwrap(),
        FoldCertificate::Proved
    );
}

#[test]
fn a_continuation_past_a_cusp_is_not_proved_and_short_of_it_is() {
    // x = u - u^2 / 3, z = (u - 3/2)^3: x' and z' both vanish at u = 3/2, so N does.
    let x = [0.0, 1.0, -1.0 / 3.0, 0.0];
    let z = [-3.375, 6.75, -4.5, 1.0];
    let natural = bx(0.0, 0.0, 1.0, 1.0);
    let far = bx(0.0, 0.0, 2.0, 1.0);
    let s = sheet(x, z, far);
    match s.certify_no_fold(natural, far).unwrap() {
        FoldCertificate::NotProved { reason, at } => {
            assert!(
                matches!(reason, NotProvedReason::Fold | NotProvedReason::Precision),
                "{reason:?}"
            );
            assert!((at[0] - 1.5).abs() < 0.1, "{at:?}");
        }
        FoldCertificate::Proved => panic!("a cusp at u = 1.5 was proved"),
    }
    let near = bx(0.0, 0.0, 1.25, 1.0);
    assert_eq!(
        s.certify_no_fold(natural, near).unwrap(),
        FoldCertificate::Proved
    );
}

#[test]
fn a_pole_side_whose_continuation_turns_back_is_a_reversal() {
    // x = u^2, z = u^3: N = u (-3u, 0, 2) vanishes on u = 0 and reverses across it.
    let to = bx(-1.0, 0.0, 1.0, 1.0);
    let s = sheet([0.0, 0.0, 1.0, 0.0], [0.0, 0.0, 0.0, 1.0], to);
    let got = s.certify_no_fold(bx(0.0, 0.0, 1.0, 1.0), to).unwrap();
    assert!(
        matches!(got, FoldCertificate::NotProved { reason: NotProvedReason::Reversal, at } if at[0] < 0.0),
        "{got:?}"
    );
    // The same side continued the other way (x = u^2 - ..., N not reversing) is proved:
    // x = u, z = u^3, N = (-3u^2, 0, 1).
    let t = sheet(UNIT, [0.0, 0.0, 0.0, 1.0], to);
    assert_eq!(
        t.certify_no_fold(bx(0.0, 0.0, 1.0, 1.0), to).unwrap(),
        FoldCertificate::Proved
    );
}

#[test]
fn a_rational_arc_continued_is_proved() {
    // A quarter cylinder: u the rational arc, v the height; continued half a parameter
    // each way the weight stays positive and the normal radial.
    let arc = [([1.0, 0.0], 1.0), ([1.0, 1.0], MID), ([0.0, 1.0], 1.0)];
    let points: Vec<[f64; 3]> = arc
        .iter()
        .flat_map(|([x, y], _)| [[*x, *y, 0.0], [*x, *y, 1.0]])
        .collect();
    let weights: Vec<f64> = arc.iter().flat_map(|(_, w)| [*w, *w]).collect();
    let to = bx(-0.5, -0.5, 1.5, 1.5);
    let s = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, points).unwrap(),
        Some(Net::new(3, 2, weights).unwrap()),
    )
    .unwrap()
    .extended(to)
    .unwrap();
    assert_eq!(
        s.certify_no_fold(bx(0.0, 0.0, 1.0, 1.0), to).unwrap(),
        FoldCertificate::Proved
    );
}

#[test]
fn a_merge_domain_past_the_continuation_is_refused() {
    let to = bx(-1.0, -1.0, 2.0, 2.0);
    let s = sheet(UNIT, [0.0, 0.0, 1.0, 0.0], to);
    let err = s
        .certify_no_fold(bx(0.0, 0.0, 1.0, 1.0), bx(-2.0, 0.0, 1.0, 1.0))
        .unwrap_err();
    assert_eq!(err.name(), "restrict_box_outside_domain", "{err}");
}
