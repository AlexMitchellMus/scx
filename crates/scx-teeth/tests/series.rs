// Written for solidcorex (docs/research/79-layer4-sketch-teeth-dxf.md TE1 truths).
//! The involute's two functions against references built here: `tan a - a` and `u - atan u`
//! summed in double-double arithmetic from their Taylor series, far past `f64`'s digits.

use scx_num::eft::{two_prod, two_sum};
use scx_num::fmath;
use scx_num::interval::Ivl;
use scx_num::jet::Jet2;
use scx_num::trig::{Ranged, Trig};
use scx_teeth::series::{inv_over, roll_angle_over};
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

fn contains(i: Ivl, x: f64) -> bool {
    i.lo <= x && x <= i.hi
}

fn width(i: Ivl) -> f64 {
    i.hi - i.lo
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

#[test]
fn f64_generic_forms_match_the_functions() {
    for i in 1..=200 {
        let a = 0.008 * f64::from(i);
        let generic = inv_over(a);
        assert!(
            (generic - inv(a)).abs() <= 2.0 * ulp(fmath::tan(a)),
            "a = {a}"
        );
        assert_eq!(
            roll_angle_over(a).to_bits(),
            roll_angle(a).to_bits(),
            "u = {a}"
        );
    }
}

/// The closed form `sin/cos - a` over an interval, as the generic form computes it away from
/// zero.
fn inv_closed(a: Ivl) -> Ivl {
    let (s, c) = a.sin_cos();
    s / c - a
}

fn roll_closed(u: Ivl) -> Ivl {
    u - Ivl::atan2(u, Ivl::from(1.0))
}

const STARTS: [f64; 5] = [1e-3, 0.01, 0.1, 0.2, 0.249];
const WIDTHS: [f64; 3] = [1e-9, 1e-6, 1e-3];

#[test]
fn the_series_hold_the_closed_form_and_are_narrower_near_zero() {
    for &a in &STARTS {
        for &w in &WIDTHS {
            let i = Ivl::new(a, (a + w).min(0.25));
            let (inv_s, roll_s) = (inv_over(i), roll_angle_over(i));
            for k in 0..=8 {
                let t = i.lo + (i.hi - i.lo) * f64::from(k) / 8.0;
                let truth = inv_reference(t);
                assert!(contains(inv_s, truth.0), "inv: {t} not in {inv_s:?}");
                // The f64 functions are not the truth: each is within half an ulp of its
                // correctly rounded `tan` or `atan` (an exact subtraction), and no closer.
                let off = (Dd::of(inv(t)).add(truth.neg())).0.abs();
                assert!(off <= 0.5 * ulp(fmath::tan(t)), "inv f64 at {t}: {off}");
                let truth = roll_reference(t);
                assert!(contains(roll_s, truth.0), "roll: {t} not in {roll_s:?}");
                let off = (Dd::of(roll_angle(t)).add(truth.neg())).0.abs();
                assert!(off <= 0.5 * ulp(fmath::atan(t)), "roll f64 at {t}: {off}");
            }
            let (inv_c, roll_c) = (inv_closed(i), roll_closed(i));
            assert!(
                width(inv_s) < width(inv_c),
                "inv at {a} + {w}: {inv_s:?} vs {inv_c:?}"
            );
            assert!(
                width(roll_s) < width(roll_c),
                "roll at {a} + {w}: {roll_s:?} vs {roll_c:?}"
            );
            println!(
                "a {a:e} w {w:e}: inv width {:.3e} vs closed {:.3e}; roll {:.3e} vs {:.3e}",
                width(inv_s),
                width(inv_c),
                width(roll_s),
                width(roll_c)
            );
        }
    }
}

#[test]
fn the_series_hold_across_zero_and_away_from_it_the_closed_form_is_kept() {
    let i = Ivl::new(-0.1, 0.05);
    let (s, r) = (inv_over(i), roll_angle_over(i));
    for k in 0..=30 {
        let t = -0.1 + 0.005 * f64::from(k);
        assert!(contains(s, inv_reference(t).0), "{t}");
        assert!(contains(r, roll_reference(t).0), "{t}");
    }
    // Past the reach of the series the closed form is taken, bit for bit.
    let far = Ivl::new(0.3, 0.31);
    assert_eq!(inv_over(far), inv_closed(far));
    assert_eq!(roll_angle_over(far), roll_closed(far));
}

/// The derivatives a jet carries hold the true ones, for the variable itself and for an
/// argument that is not affine in it (the tail's second-derivative term, module doc).
#[test]
fn jets_through_the_series_hold_the_derivatives() {
    let tan = fmath::tan;
    for &(t0, w) in &[(1e-3, 1e-6), (0.05, 1e-4), (0.2, 1e-3), (0.24, 5e-3)] {
        let t = Ivl::new(t0, t0 + w);
        // inv(t): (tan^2 t, 2 tan t sec^2 t); roll(t): (t^2/(1+t^2), 2t/(1+t^2)^2).
        let j = inv_over(Jet2::variable(t));
        let q = roll_angle_over(Jet2::variable(t));
        // inv(t^2) and roll(t^2), with the chain rule.
        let a = Jet2::variable(t).sqr();
        let j2 = inv_over(a);
        let q2 = roll_angle_over(a);
        for k in 0..=8 {
            let x = t.lo + (t.hi - t.lo) * f64::from(k) / 8.0;
            let slack = 1e-15;
            let near = |i: Ivl, v: f64| {
                i.lo - slack * v.abs() - 1e-300 <= v && v <= i.hi + slack * v.abs() + 1e-300
            };
            let (tn, sec2) = (tan(x), 1.0 + tan(x) * tan(x));
            assert!(near(j.d1, tn * tn), "inv' at {x}: {:?}", j.d1);
            assert!(near(j.d2, 2.0 * tn * sec2), "inv'' at {x}: {:?}", j.d2);
            let d = 1.0 + x * x;
            assert!(near(q.d1, x * x / d), "roll' at {x}");
            assert!(near(q.d2, 2.0 * x / (d * d)), "roll'' at {x}");
            let y = x * x;
            let (ty, sy) = (tan(y), 1.0 + tan(y) * tan(y));
            assert!(
                near(j2.d1, ty * ty * 2.0 * x),
                "inv(t^2)' at {x}: {:?}",
                j2.d1
            );
            let inv2 = 2.0 * ty * sy * 4.0 * x * x + ty * ty * 2.0;
            assert!(
                near(j2.d2, inv2),
                "inv(t^2)'' at {x}: {:?} vs {inv2}",
                j2.d2
            );
            let dy = 1.0 + y * y;
            let roll2 = 2.0 * y / (dy * dy) * 4.0 * x * x + y * y / dy * 2.0;
            assert!(
                near(q2.d2, roll2),
                "roll(t^2)'' at {x}: {:?} vs {roll2}",
                q2.d2
            );
            assert!(near(q2.d1, y * y / dy * 2.0 * x), "roll(t^2)' at {x}");
        }
        let (lo, hi) = j.ends();
        assert!(lo <= hi);
    }
}
