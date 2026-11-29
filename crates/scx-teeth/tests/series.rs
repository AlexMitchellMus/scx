// Written for solidcorex (docs/research/79-layer4-sketch-teeth-dxf.md TE1 truths; TE3 removed
// the series' tests with the series, 79 §24).
//! The involute's two functions against references built here: `tan a - a` and `u - atan u`
//! summed in double-double arithmetic from their Taylor series, far past `f64`'s digits.

use scx_num::eft::{two_prod, two_sum};
use scx_num::fmath;
use scx_teeth::{inv, roll_angle};

/// A double-double: `hi + lo`, `|lo| <= ulp(hi)/2`.
#[derive(Clone, Copy, Debug)]
struct Dd(f64, f64);

impl Dd {
    fn add(self, o: Dd) -> Dd {
        let (s, e) = two_sum(self.0, o.0);
        let (hi, lo) = two_sum(s, e + self.1 + o.1);
        Dd(hi, lo)
    }

    fn neg(self) -> Dd {
        Dd(-self.0, -self.1)
    }

    fn mul(self, o: Dd) -> Dd {
        let (p, e) = two_prod(self.0, o.0);
        let (hi, lo) = two_sum(p, e + self.0 * o.1 + self.1 * o.0);
        Dd(hi, lo)
    }

    fn div(self, o: Dd) -> Dd {
        let q1 = self.0 / o.0;
        let r = self.add(o.mul(Dd(q1, 0.0)).neg());
        let q2 = r.0 / o.0;
        let r = r.add(o.mul(Dd(q2, 0.0)).neg());
        let q3 = r.0 / o.0;
        let (hi, lo) = two_sum(q1, q2);
        Dd(hi, lo).add(Dd(q3, 0.0))
    }

    fn of(x: f64) -> Dd {
        Dd(x, 0.0)
    }
}

/// `tan a - a = (sin a - a cos a) / cos a` with `sin a - a cos a = sum_{k>=1} (-1)^(k+1) 2k
/// a^(2k+1) / (2k+1)!`, both series summed until their terms are below `1e-40`, for
/// `|a| <= 1`.
fn inv_reference(a: f64) -> Dd {
    let x = Dd::of(a).mul(Dd::of(a));
    // t = a^(2k+1)/(2k+1)!, c = a^(2k)/(2k)!.
    let mut t = Dd::of(a);
    let mut c = Dd::of(1.0);
    let mut num = Dd::of(0.0);
    let mut cos = Dd::of(1.0);
    for k in 1..60_u32 {
        let k2 = f64::from(2 * k);
        c = c.mul(x).div(Dd::of(k2 * (k2 - 1.0)));
        t = t.mul(x).div(Dd::of(k2 * (k2 + 1.0)));
        let sign = if k % 2 == 1 { 1.0 } else { -1.0 };
        num = num.add(t.mul(Dd::of(sign * k2)));
        cos = cos.add(c.mul(Dd::of(-sign)));
        if t.0.abs() < 1e-40 {
            break;
        }
    }
    num.div(cos)
}

/// `u - atan u = sum_{j>=1} (-1)^(j+1) u^(2j+1)/(2j+1)` for `|u| <= 1/4`, to `1e-40`.
fn roll_reference(u: f64) -> Dd {
    let x = Dd::of(u).mul(Dd::of(u));
    let mut p = Dd::of(u);
    let mut sum = Dd::of(0.0);
    for j in 1..80_u32 {
        p = p.mul(x);
        let sign = if j % 2 == 1 { 1.0 } else { -1.0 };
        sum = sum.add(p.div(Dd::of(sign * f64::from(2 * j + 1))));
        if p.0.abs() < 1e-40 {
            break;
        }
    }
    sum
}

/// The spacing of doubles at `x` (positive, normal).
fn ulp(x: f64) -> f64 {
    let x = x.abs();
    f64::from_bits(x.to_bits() + 1) - x
}

#[test]
fn the_reference_is_right_where_it_can_be_checked() {
    // tan(1/4) - 1/4 = 0.0053419212210363 to sixteen places, and the reference agrees with
    // the f64 closed form to its rounding.
    let r = inv_reference(0.25);
    assert!((r.0 - (fmath::tan(0.25) - 0.25)).abs() < 3e-17, "{r:?}");
    assert!((r.0 - 0.005_341_921_221_036_3).abs() < 1e-15, "{r:?}");
    // u - atan u at 1/4: 0.25 - 0.244978663126864...
    let q = roll_reference(0.25);
    assert!(
        (q.0 - (0.25 - 0.244_978_663_126_864_15)).abs() < 1e-16,
        "{q:?}"
    );
}

/// The written bound: `fmath::tan` is correctly rounded and on `[1°, 50°]` the subtraction
/// `tan a - a` is exact (Sterbenz, `a <= tan a <= 2a`), so `inv(a)` is within half an ulp of
/// `tan a` of the truth. In ulps of `inv(a)` that is up to `2^13` near 1°, where `inv` is
/// small: the f64 function keeps the closed form (79 TE1).
#[test]
fn f64_inv_is_within_half_an_ulp_of_tan_on_one_to_fifty_degrees() {
    let (lo, hi) = (1_f64.to_radians(), 50_f64.to_radians());
    let n = 4000;
    let mut worst_tan_ulps = 0.0_f64;
    let mut worst_inv_ulps = 0.0_f64;
    for i in 0..=n {
        let a = lo + (hi - lo) * f64::from(i) / f64::from(n);
        let got = inv(a);
        let truth = inv_reference(a);
        let err = Dd::of(got).add(truth.neg());
        let err = (err.0 + err.1).abs();
        let tan_ulp = ulp(fmath::tan(a));
        assert!(
            err <= 0.5 * tan_ulp * (1.0 + 1e-9),
            "a = {a}: {err} > ulp(tan)/2"
        );
        worst_tan_ulps = worst_tan_ulps.max(err / tan_ulp);
        worst_inv_ulps = worst_inv_ulps.max(err / ulp(got));
    }
    // Measured: printed for the record (nextest shows it with --no-capture).
    println!(
        "inv on [1°, 50°]: worst {worst_tan_ulps:.3} ulp of tan, {worst_inv_ulps:.1} ulp of inv"
    );
    assert!(worst_inv_ulps <= 8192.0);
}

/// `roll_angle(u) = u - atan u`: `fmath::atan` is correctly rounded and on `(0, 1/4]` (where
/// the reference converges) the subtraction is exact (Sterbenz, `u/2 <= atan u <= u`), so it
/// is within half an ulp of `atan u` of the truth.
#[test]
fn f64_roll_angle_is_within_half_an_ulp_of_atan_near_the_base_circle() {
    let n = 4000;
    for i in 1..=n {
        let u = 0.25 * f64::from(i) / f64::from(n);
        let err = Dd::of(roll_angle(u)).add(roll_reference(u).neg());
        let err = (err.0 + err.1).abs();
        assert!(
            err <= 0.5 * ulp(fmath::atan(u)) * (1.0 + 1e-9),
            "u = {u}: {err}"
        );
    }
}
