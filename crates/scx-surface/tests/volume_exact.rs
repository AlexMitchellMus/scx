// Written for solidcorex. Apache-2.0.
//! The volume maps' derivatives and Jacobian against exact arithmetic (DF3, research 75 §13.73).
//!
//! The check has no rounding of its own. A central difference of the map is formed over
//! exact rationals and certified enclosures of sine, cosine and square root (`scx-testkit`),
//! at a step of `h = 2^-20`; the only gap left to the closed-form `push` and `jacobian` is the
//! difference's truncation, `h^2 / 6` times a third derivative that each test states, plus
//! the `f64` rounding of the closed form itself (`1e-13`). A wrong sign, a missing `1 / d` or
//! a swapped column is off by order one and fails every bound; a bound is never widened to
//! pass.
//!
//! The frames are axis aligned with doubles for origin, so the local coordinates of a world
//! point are exact. Chains are checked by the chain rule over the exactly checked single maps.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Bend, Twist, VolumeMap};
use scx_testkit::bound::{self, Bound};
use scx_testkit::rat::Rat;

const BITS: u32 = 200;
/// The step `2^-20`.
const H_EXP: i64 = -20;
/// The step as a double, `2^-20` exactly.
const H_F64: f64 = 1.0 / 1_048_576.0;
/// The `f64` rounding allowed the closed form.
const ROUND: f64 = 1e-13;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(origin: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn bend(f: Frame, d: f64) -> VolumeMap {
    VolumeMap::Bend(Bend::new(f, mm(d)).unwrap())
}
fn unbend(f: Frame, d: f64) -> VolumeMap {
    VolumeMap::Unbend(Bend::new(f, mm(d)).unwrap())
}
fn twist(f: Frame, pitch: f64) -> VolumeMap {
    VolumeMap::Twist(Twist::new(f, mm(pitch)).unwrap())
}

fn r(x: f64) -> Rat {
    Rat::from_f64(x).unwrap()
}
fn h() -> Rat {
    Rat::one().scale(H_EXP)
}
fn exact(x: &Rat) -> Bound {
    Bound::exact(x.clone())
}
fn rd(b: Bound) -> Bound {
    b.rounded(BITS)
}

/// `(sin a, cos a)` of an exact rational `|a| <= 4`: a double `A` nearest it, then the angle
/// sum with the series of the tiny rest `s = a - A`, whose remainder past `s^5` is bounded by
/// `|s|^7 / 7!` both ways.
fn sin_cos(a: &Rat) -> (Bound, Bound) {
    let big = a.to_f64();
    let s = a - &r(big);
    let (sa, ca) = bound::sin_cos(big, BITS).unwrap();
    let s2 = &s * &s;
    // The terms past s^5 (sine) and s^4 (cosine) are under |s|^6 / 720 for |s| < 1.
    let rem = {
        let b = &(&(&s2 * &s2) * &s2) * &Rat::from(1).checked_div(&Rat::from(720)).unwrap();
        Bound::new(-&b, b).unwrap()
    };
    let sixth = Rat::from(1).checked_div(&Rat::from(6)).unwrap();
    let c24 = Rat::from(1).checked_div(&Rat::from(24)).unwrap();
    let c120 = Rat::from(1).checked_div(&Rat::from(120)).unwrap();
    let s3 = &s2 * &s;
    let s4 = &s2 * &s2;
    let s5 = &s4 * &s;
    // sin s = s - s^3/6 + s^5/120 + rem; cos s = 1 - s^2/2 + s^4/24 + rem (s^6/720 is under
    // the same remainder).
    let sin_s = rd(exact(&(&(&s - &(&s3 * &sixth)) + &(&s5 * &c120))).add(&rem));
    let cos_s = rd(exact(&(&(&Rat::one() - &s2.scale(-1)) + &(&s4 * &c24))).add(&rem));
    let sin = rd(sa.mul(&cos_s).add(&ca.mul(&sin_s)));
    let cos = rd(ca.mul(&cos_s).sub(&sa.mul(&sin_s)));
    (sin, cos)
}

/// `atan(t)` of an exact rational `|t| < 1e-3`, by its alternating series to `t^19` (the
/// next term bounds the rest).
fn atan_small(t: &Rat) -> Bound {
    assert!(t.abs() < Rat::one().scale(-10));
    let t2 = t * t;
    let mut power = t.clone();
    let mut sum = Rat::zero();
    for k in 0..10i64 {
        let term = &power * &Rat::from(1).checked_div(&Rat::from(2 * k + 1)).unwrap();
        sum = if k % 2 == 0 {
            &sum + &term
        } else {
            &sum - &term
        };
        power = &power * &t2;
    }
    // The rest is under the next term, t^21 / 21.
    let bound_rest = &power.abs() * &Rat::from(1).checked_div(&Rat::from(21)).unwrap();
    rd(exact(&sum).add(&Bound::new(-&bound_rest, bound_rest).unwrap()))
}

type Local = [Rat; 3];
type LocalB = [Bound; 3];

/// The bend of local `c` at neutral distance `d`, exactly.
fn bend_exact(c: &Local, d: &Rat) -> LocalB {
    let theta = c[1].checked_div(d).unwrap();
    let (s, co) = sin_cos(&theta);
    [rd(co.mul_rat(&c[0])), rd(s.mul_rat(&c[0])), exact(&c[2])]
}

/// The twist of local `c` at `rate` per unit `w`, exactly.
fn twist_exact(c: &Local, rate: &Rat) -> LocalB {
    let (s, co) = sin_cos(&(rate * &c[2]));
    let (u, v) = (&c[0], &c[1]);
    [
        rd(co.mul_rat(u).sub(&s.mul_rat(v))),
        rd(s.mul_rat(u).add(&co.mul_rat(v))),
        exact(&c[2]),
    ]
}

/// The central difference `(f(p + h e) - f(p - h e)) / 2h` of the bend or twist, as an
/// enclosure per world component.
fn central(f: &dyn Fn(&Local) -> LocalB, p: &Local, axis: usize) -> [Bound; 3] {
    let shift = |sign: i64| -> Local {
        let mut q = p.clone();
        let step = if sign > 0 { h() } else { -&h() };
        q[axis] = &q[axis] + &step;
        q
    };
    let (hi, lo) = (f(&shift(1)), f(&shift(-1)));
    let two_h_inv = Rat::one().scale(-H_EXP - 1);
    [0, 1, 2].map(|i| rd(hi[i].sub(&lo[i]).mul_rat(&two_h_inv)))
}

/// The unbend's central difference: `r` from certified square roots, the angle's difference
/// from `atan` of the cross over the dot of the two end vectors.
fn central_unbend(d: &Rat, p: &Local, axis: usize) -> [Bound; 3] {
    let plus = |sign: i64| -> Local {
        let mut q = p.clone();
        let step = if sign > 0 { h() } else { -&h() };
        q[axis] = &q[axis] + &step;
        q
    };
    let (a, b) = (plus(-1), plus(1));
    let radius = |q: &Local| exact(&(&q[0] * &q[0] + &q[1] * &q[1])).sqrt(BITS).unwrap();
    let dr = rd(radius(&b).sub(&radius(&a)));
    let cross = &(&a[0] * &b[1]) - &(&a[1] * &b[0]);
    let dot = &(&a[0] * &b[0]) + &(&a[1] * &b[1]);
    let dtheta = atan_small(&cross.checked_div(&dot).unwrap());
    let dv = rd(dtheta.mul_rat(d));
    let dw = exact(&(&b[2] - &a[2]));
    let two_h_inv = Rat::one().scale(-H_EXP - 1);
    [dr, dv, dw].map(|x| rd(x.mul_rat(&two_h_inv)))
}

fn local_of(p: [f64; 3]) -> Local {
    p.map(r)
}

/// Whether `j` lies in `fd` widened by `slack` each way.
#[track_caller]
fn within(j: f64, fd: &Bound, slack: f64, what: &str) {
    let s = r(slack);
    let lo = fd.lo() - &s;
    let hi = fd.hi() + &s;
    let x = r(j);
    assert!(
        x >= lo && x <= hi,
        "{what}: closed form {j}, exact difference {:?}..{:?}, slack {slack:e}",
        fd.lo().to_f64(),
        fd.hi().to_f64()
    );
}

/// The columns of `m.jacobian(p)` against exact differences, for a map with local frame
/// `origin` and the local exact difference `diff(axis)`.
#[track_caller]
fn columns(
    m: &VolumeMap,
    origin: [f64; 3],
    local: [f64; 3],
    diff: &dyn Fn(usize) -> [Bound; 3],
    slack: [f64; 3],
    what: &str,
) {
    let world = Point3::new(
        origin[0] + local[0],
        origin[1] + local[1],
        origin[2] + local[2],
    );
    let jac = m.jacobian(world);
    for axis in 0..3 {
        let fd = diff(axis);
        let col = [jac[axis].x, jac[axis].y, jac[axis].z];
        for i in 0..3 {
            within(
                col[i],
                &fd[i],
                ROUND + slack[axis],
                &format!("{what}, d/d{axis} component {i}"),
            );
        }
    }
}

/// Truncation of a central difference: `h^2 / 6 * third`, as a double.
fn trunc(third: f64) -> f64 {
    H_F64 * H_F64 / 6.0 * third
}

#[test]
fn the_bend_jacobian_is_exact_to_the_differences_truncation() {
    let origin = [1.0, 2.0, 3.0];
    for d in [0.5, 1.5, 2.0, 7.0] {
        // The angle v / d stays within the bend's range (and the certified sine's, |a| <= 4).
        for (u, theta, w) in [
            (0.7, -0.4, 0.9),
            (3.0, 2.0, -1.0),
            (0.3, -3.0, 0.0),
            (12.0, 0.0, 5.0),
        ] {
            let local = [u, theta * d, w];
            let dr = r(d);
            let f = |c: &Local| bend_exact(c, &dr);
            let p = local_of(local);
            // Third derivatives of (u cos(v/d), u sin(v/d)): along v, u / d^3; none along u, w.
            let slack = [0.0, trunc((local[0] + 1.0) / (d * d * d)), 0.0];
            columns(
                &bend(frame(origin), d),
                origin,
                local,
                &|axis| central(&f, &p, axis),
                slack,
                &format!("bend d={d} at {local:?}"),
            );
        }
    }
}

#[test]
fn the_twist_jacobian_is_exact_to_the_differences_truncation() {
    let origin = [1.0, 2.0, 3.0];
    for pitch in [3.0, 4.0, -5.0, 100.0] {
        for local in [[0.7, -0.4, 0.9], [3.0, 2.0, -0.4], [-1.0, 1.0, 0.0]] {
            let rate = r(2.0 * PI / pitch);
            let f = |c: &Local| twist_exact(c, &rate);
            let p = local_of(local);
            // Along w the third derivative is rate^3 times the distance to the axis.
            let k = (2.0 * PI / pitch).abs();
            let reach = (local[0] * local[0] + local[1] * local[1]).sqrt();
            let slack = [0.0, 0.0, trunc(k * k * k * reach)];
            columns(
                &twist(frame(origin), pitch),
                origin,
                local,
                &|axis| central(&f, &p, axis),
                slack,
                &format!("twist pitch={pitch} at {local:?}"),
            );
        }
    }
}

#[test]
fn the_unbend_jacobian_is_exact_to_the_differences_truncation() {
    let origin = [1.0, 2.0, 3.0];
    for d in [0.5, 1.5, 2.0, 7.0] {
        for local in [
            [0.7, -0.4, 0.9],
            [3.0, 2.0, -1.0],
            [-0.3, -3.0, 0.0],
            [12.0, 0.5, 5.0],
        ] {
            let dr = r(d);
            let p = local_of(local);
            // r is homogeneous of degree 1 and the angle of degree 0 in (x, y): their third
            // derivatives are under 6 / r^2 and 24 / r^3 (the angle scaled by d).
            let rho = (local[0] * local[0] + local[1] * local[1]).sqrt() - H_F64;
            let t_r = trunc(6.0 / (rho * rho));
            let t_v = trunc(24.0 * d / (rho * rho * rho));
            let slack_for = |axis: usize| -> [f64; 3] {
                // the same bound for both in-plane directions, per component
                let _ = axis;
                [t_r.max(t_v), t_r.max(t_v), 0.0]
            };
            let m = unbend(frame(origin), d);
            let world = Point3::new(
                origin[0] + local[0],
                origin[1] + local[1],
                origin[2] + local[2],
            );
            let jac = m.jacobian(world);
            for (axis, column) in jac.iter().enumerate() {
                let fd = central_unbend(&dr, &p, axis);
                let col = [column.x, column.y, column.z];
                for i in 0..3 {
                    let slack = if axis == 2 { 0.0 } else { slack_for(axis)[i] };
                    within(
                        col[i],
                        &fd[i],
                        ROUND + slack,
                        &format!("unbend d={d} at {local:?}, d/d{axis} component {i}"),
                    );
                }
            }
        }
    }
}

#[test]
fn the_exact_difference_is_sharp() {
    // The harness must be able to fail: a Jacobian off by one part in a thousand, or with a
    // column swapped, is outside the bound that the true one meets by 1e-9.
    let (d, local) = (2.0, [3.0, 2.0, -1.0]);
    let dr = r(d);
    let f = |c: &Local| bend_exact(c, &dr);
    let p = local_of(local);
    let fd = central(&f, &p, 1);
    let truth = bend(frame([0.0; 3]), d).jacobian(Point3::new(3.0, 2.0, -1.0));
    let v = truth[1];
    let slack = ROUND + trunc((local[0] + 1.0) / (d * d * d));
    within(v.x, &fd[0], slack, "x");
    for wrong in [v.x * 1.001, v.x + 1e-6, v.y] {
        let s = r(slack);
        let off = r(wrong) < (fd[0].lo() - &s) || r(wrong) > (fd[0].hi() + &s);
        assert!(off, "{wrong} passed as d/dv x");
    }
}

#[test]
fn the_jacobian_determinant_is_u_over_d_one_and_d_over_r() {
    let det = |j: [Vec3; 3]| j[0].dot(j[1].cross(j[2]));
    for f in [frame([0.0; 3]), frame([1.0, 2.0, 3.0]), skew()] {
        let local = |c: [f64; 3]| {
            let o = f.origin();
            o + *f.x() * c[0] + *f.y() * c[1] + *f.z() * c[2]
        };
        for d in [0.5, 2.0, 9.0] {
            for c in [[0.3, -1.0, 0.5], [2.0, 0.7, -2.0], [20.0, -3.0, 1.0]] {
                let b = bend(f, d);
                let dj = det(b.jacobian(local(c)));
                assert!(
                    (dj - c[0] / d).abs() <= 1e-13 * (1.0 + c[0] / d),
                    "bend det {dj} vs {}",
                    c[0] / d
                );
                // the bent point, unbent: d / r with r = u
                let q = b.map(local(c));
                let uj = det(unbend(f, d).jacobian(q));
                assert!(
                    (uj - d / c[0]).abs() <= 1e-12 * (1.0 + d / c[0]),
                    "unbend det {uj} vs {}",
                    d / c[0]
                );
            }
        }
        for pitch in [2.0, -7.0] {
            let tj = det(twist(f, pitch).jacobian(local([1.3, -0.2, 4.0])));
            assert!((tj - 1.0).abs() <= 1e-13, "twist det {tj}");
        }
    }
}

fn skew() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(1.0, 1.0, 2.0),
        Vec3::new(1.0, -1.0, 0.0),
    )
    .unwrap()
}

#[test]
fn a_chains_push_is_the_product_of_its_steps_jacobians() {
    // The pin's compound-volume chain rule (volume/p1 `lifts_match_the_chain_rule...`,
    // `wr45_compound_volume...`): the chain's derivative at p along t is the last step's at
    // the image of the earlier ones, along the earlier ones' pushes. Each step is checked
    // exactly above, so the composition is what is under test here.
    let steps = [
        bend(skew(), 2.0),
        twist(frame([1.0, 2.0, 3.0]), -3.0),
        unbend(skew(), 1.5),
    ];
    let chain = VolumeMap::Chain(Arc::from(steps.clone()));
    for local in [[3.0, 0.4, 0.2], [2.5, -1.0, 1.0]] {
        let o = skew();
        let p = o.origin() + *o.x() * local[0] + *o.y() * local[1] + *o.z() * local[2];
        for t in [
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.3, -0.7, 0.5),
            Vec3::new(0.0, 0.0, 1.0),
        ] {
            let mut at = p;
            let mut along = t;
            for s in &steps {
                along = s.push(at, along);
                at = s.map(at);
            }
            let got = chain.push(p, t);
            assert!((got - along).length() <= 1e-12, "{got:?} vs {along:?}");
            // and the exact reading: the chain's map is the steps' in order
            assert!(chain.map(p).distance(at) <= 1e-12);
        }
    }
    // bend then unbend is the identity map, so its derivative is the identity.
    let id = VolumeMap::Chain(Arc::from([bend(skew(), 2.0), unbend(skew(), 2.0)]));
    let o = skew();
    let p = o.origin() + *o.x() * 3.0 + *o.y() * -1.2 + *o.z() * 0.5;
    for (k, e) in [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    ]
    .into_iter()
    .enumerate()
    {
        assert!((id.push(p, e) - e).length() <= 1e-12, "column {k}");
    }
}
