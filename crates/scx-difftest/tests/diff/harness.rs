// Written for solidcorex. Apache-2.0.
//! The differential harness: input pools, a seeded generator, a fingerprint of every
//! result, and the `diff!` macro that runs one expression against scx-num and against the
//! pinned solidcore.
//!
//! Two checks per input (owner's rule of 2026-11-26: correct and deterministic, not bit
//! for bit with solidcore):
//! - **Deterministic:** scx-num's result, computed twice, is the same to the bit.
//! - **Agrees with solidcore:** the same shape (variants, errors, integers, lengths,
//!   panics) and every float within [`Tol`]. Exact agreement is counted separately, so
//!   drift from the pin is visible even where it is allowed.
//!
//! Where the pin itself is wrong, a [`PinDefect`] (listed in `pin_defects.rs`) names the
//! inputs by a predicate: those are not compared with the pin, and scx's result must pass
//! the defect's own check against the true value instead. Where scx proves what the pin
//! left unproved, a [`Better`] judges each disagreeing input against the truth and labels
//! it, and every input labelled `better` is listed.

use std::fmt::Debug;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::Once;

/// SplitMix64 (Steele, Lea and Flood 2014), written out so the inputs depend on nothing.
#[derive(Clone)]
pub struct SplitMix64(pub u64);

impl SplitMix64 {
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    pub fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % n as u64) as usize
    }
    /// Uniform in `[lo, hi)`.
    pub fn uniform(&mut self, lo: f64, hi: f64) -> f64 {
        let u = (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64;
        lo + (hi - lo) * u
    }
}

/// A seed from a test name (FNV-1a), so every test draws its own fixed inputs.
pub fn seed_of(name: &str) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in name.bytes() {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    h
}

/// The edge-case scalars every pool starts from.
pub fn edge_f64() -> Vec<f64> {
    vec![
        0.0,
        -0.0,
        f64::from_bits(1), // smallest denormal
        -f64::from_bits(1),
        f64::from_bits(0x000F_FFFF_FFFF_FFFF), // largest denormal
        f64::MIN_POSITIVE,
        1.0e-300,
        1.0e-13,
        1.0e-12,
        -1.0e-12,
        1.2e-8,
        1.0e-6,
        1.0e-5,
        2.0e-5,
        0.5,
        1.0,
        -1.0,
        2.0,
        3.0,
        -2.5,
        core::f64::consts::PI,
        10.0,
        1000.0,
        1234567.0,
        -1234567.0,
        1.0e20,
        1.0e300,
        -1.0e300,
        f64::MAX,
        f64::MIN,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NAN,
        -f64::NAN,
    ]
}

/// The thresholds scx-num compares against: each tolerance and numerical zero, the
/// size-relative zeros `EFF_ZERO * (1 + |d|)` at sizes the pools use, the default zone and
/// its half and double. Standing rule (README, "Differential tests"): every threshold a
/// moved function compares with is listed here, so the pools hold it and one ulp either side.
pub fn thresholds() -> Vec<f64> {
    use scx_num::certified::UNDERFLOW_ROOT;
    use scx_num::consts::{EPS_PARAM, PARALLEL_ANGLE_RAD, ZONE_DEFAULT};
    use scx_num::math::{
        BIG_DOUBLE, EFF_ZERO, EFF_ZERO_DEG, EFF_ZERO_RAD, EFF_ZERO_SQ, EFF_ZERO_SQRT, TWO_PI,
    };
    // (each one ulp either side too: `threshold_f64`)
    vec![
        EFF_ZERO,
        EFF_ZERO_SQ,
        EFF_ZERO_SQRT,
        EFF_ZERO_DEG,
        EFF_ZERO_RAD,
        EPS_PARAM,
        EFF_ZERO * (1.0 + 1.0),
        EFF_ZERO * (1.0 + TWO_PI),
        EFF_ZERO * (1.0 + 10.0),
        EFF_ZERO * (1.0 + 50.0),
        ZONE_DEFAULT,
        ZONE_DEFAULT / 2.0,
        2.0 * ZONE_DEFAULT,
        PARALLEL_ANGLE_RAD,
        1.0e-9, // the pin's 2D arc helpers' length floor (`unit_2d`, `three_point_circle_2d`)
        // the pin's `SM_UNDEF_DOUBLE` sentinel (scx: none; an unset value is an `Option`)
        PIN_UNDEF_DOUBLE,
        UNDERFLOW_ROOT,
        BIG_DOUBLE,
        // the pin's `SM_INFINITE_PARAMETER` end marker (scx: none; an extent's ends are
        // finite values, and no value marks a missing end)
        PIN_INFINITE_PARAMETER,
        // the pin's `SM_USE_DEFAULT`, which its `*_tol3d` helpers replace (scx: `None`)
        PIN_USE_DEFAULT,
    ]
}

/// The pin's sentinel values the pools hold (`solidcore::math::UNDEF_DOUBLE`,
/// `solidcore::math::INFINITE_PARAMETER`, `solidcore::geom::tol::USE_DEFAULT`), written out so
/// the pools need no pin; the recorder's build checks them against the pin's.
pub const PIN_UNDEF_DOUBLE: f64 = 1.23456e-61;
pub const PIN_INFINITE_PARAMETER: f64 = 1234567.0;
pub const PIN_USE_DEFAULT: f64 = 9876543.21;
#[cfg(scx_pin_recorder)]
const _: () = assert!(
    PIN_UNDEF_DOUBLE.to_bits() == solidcore::math::UNDEF_DOUBLE.to_bits()
        && PIN_INFINITE_PARAMETER.to_bits() == solidcore::math::INFINITE_PARAMETER.to_bits()
        && PIN_USE_DEFAULT.to_bits() == solidcore::geom::tol::USE_DEFAULT.to_bits()
);

/// Each threshold, and one ulp below and above it (the zone and `EFF_ZERO` with both signs).
pub fn threshold_f64() -> Vec<f64> {
    let mut v = Vec::new();
    for t in thresholds() {
        v.extend([t.next_down(), t, t.next_up()]);
    }
    for t in [scx_num::math::EFF_ZERO, scx_num::consts::ZONE_DEFAULT] {
        v.extend([-t.next_down(), -t, -t.next_up()]);
    }
    v
}

/// A type the harness can draw inputs of.
pub trait Gen: Sized + Clone + Debug {
    fn pool(rng: &mut SplitMix64) -> Vec<Self>;
}

impl Gen for f64 {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        let mut v = edge_f64();
        v.extend(threshold_f64());
        for _ in 0..6 {
            v.push(rng.uniform(-10.0, 10.0));
        }
        v
    }
}

impl Gen for bool {
    fn pool(_: &mut SplitMix64) -> Vec<Self> {
        vec![false, true]
    }
}

/// Indices and sizes: small (also indexing the fixed case lists, of at most 13), plus one
/// past any 2D/3D/4D component, and large.
impl Gen for usize {
    fn pool(_: &mut SplitMix64) -> Vec<Self> {
        (0..=12).chain([64]).collect()
    }
}

/// Seeds: zero, one, all ones, the default seed and SplitMix64's increment (the state
/// wraps to zero after one step from its negation), plus random words.
impl Gen for u64 {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        let mut v = vec![
            0,
            1,
            u64::MAX,
            0x5EED_5EED_5EED_5EED,
            0x9E37_79B9_7F4A_7C15,
            0x9E37_79B9_7F4A_7C15_u64.wrapping_neg(),
        ];
        for _ in 0..6 {
            v.push(rng.next_u64());
        }
        v
    }
}

impl Gen for i32 {
    fn pool(_: &mut SplitMix64) -> Vec<Self> {
        vec![-1, 0, 1, 2, 3, 4, 5, 6, 100, i32::MIN, i32::MAX]
    }
}

impl<T: Gen> Gen for Option<T> {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        let mut v = vec![None];
        v.extend(T::pool(rng).into_iter().map(Some));
        v
    }
}

fn vec_pool<const N: usize>(rng: &mut SplitMix64, special: &[[f64; N]]) -> Vec<[f64; N]> {
    let e = edge_f64();
    let mut v: Vec<[f64; N]> = e.iter().map(|&x| [x; N]).collect();
    v.extend_from_slice(special);
    for t in [
        scx_num::math::EFF_ZERO,
        1.0e-9,
        scx_num::consts::ZONE_DEFAULT,
        scx_num::math::EFF_ZERO_SQRT,
    ] {
        for x in [t.next_down(), t, t.next_up()] {
            let mut a = [0.0; N];
            a[0] = x;
            v.push(a);
        }
    }
    for _ in 0..40 {
        let mut a = [0.0; N];
        for c in &mut a {
            *c = e[rng.below(e.len())];
        }
        v.push(a);
    }
    for _ in 0..30 {
        let mut a = [0.0; N];
        for c in &mut a {
            *c = rng.uniform(-10.0, 10.0);
        }
        v.push(a);
    }
    v
}

impl Gen for [f64; 2] {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        vec_pool(
            rng,
            &[
                [1.0, 0.0],
                [0.0, 1.0],
                [-1.0, 0.0],
                [0.0, -0.0],
                [3.0, 4.0],
                [0.6, 0.8],
                [1.0, 1.0e-13],
                [1.0e-13, 1.0],
                [1.0, 1.0e-9],
            ],
        )
    }
}

impl Gen for [f64; 3] {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        vec_pool(
            rng,
            &[
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
                [-1.0, 0.0, 0.0],
                [0.0, 0.0, -1.0],
                [-0.0, 0.0, -0.0],
                [3.0, 4.0, 0.0],
                [0.6, 0.8, 0.0],
                [1.0, 2.0, 3.0],
                [1.0, 1.0e-13, 0.0],
                [1.0, 0.0, 1.0e-9],
                [1.0, 1.0, 1.0],
                [1.0e-7, 0.0, 0.0],
                // the empty periodic extent (`min = BIG_DOUBLE`, `max = -BIG_DOUBLE`)
                [1.0e20, -1.0e20, core::f64::consts::TAU],
                [1.0e20, -1.0e20, 1.0],
            ],
        )
    }
}

impl Gen for [f64; 4] {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        vec_pool(
            rng,
            &[
                [0.0, 0.0, 1.0, 1.0],
                [1.0, 1.0, 0.0, 0.0],
                [-1.0, -2.0, 3.0, 4.0],
                [0.0, 0.0, 0.0, 0.0],
                [0.0, 1.0, 1.0, 1.0],
            ],
        )
    }
}

impl Gen for [f64; 6] {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        vec_pool(
            rng,
            &[
                [0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                [1.0, 1.0, 1.0, 0.0, 0.0, 0.0],
                [-1.0, -2.0, -3.0, 4.0, 5.0, 6.0],
                [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                [0.0, 0.0, 0.0, 1.0, 0.0, 1.0],
                [-1.0e20, -1.0e20, -1.0e20, 1.0e20, 1.0e20, 1.0e20],
            ],
        )
    }
}

impl Gen for [[f64; 4]; 4] {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        let id = [
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ];
        let mut v = vec![id, [[0.0; 4]; 4], [[1.0; 4]; 4]];
        let mut t = id;
        t[3] = [1.0, 2.0, 3.0, 1.0];
        v.push(t);
        let mut r = id;
        r[0] = [0.0, 1.0, 0.0, 0.0];
        r[1] = [-1.0, 0.0, 0.0, 0.0];
        v.push(r);
        let mut s = id;
        s[0][0] = 2.0;
        s[1][1] = 3.0;
        s[2][2] = -1.0;
        v.push(s);
        let mut flat = id;
        flat[2] = [0.0, 0.0, 0.0, 0.0];
        v.push(flat);
        let mut tiny = id;
        tiny[0][0] = 1.0e-13;
        v.push(tiny);
        // an affine map with a zero linear part, one with a subnormal-scaled linear part,
        // and the identity scaled to EFF_ZERO and one ulp either side
        let mut zero_linear = [[0.0; 4]; 4];
        zero_linear[3][3] = 1.0;
        v.push(zero_linear);
        for s in [
            1.0e-310,
            f64::from_bits(1),
            scx_num::math::EFF_ZERO.next_down(),
            scx_num::math::EFF_ZERO,
            scx_num::math::EFF_ZERO.next_up(),
        ] {
            let mut m = id;
            for (i, row) in m.iter_mut().enumerate().take(3) {
                row[i] = s;
            }
            v.push(m);
        }
        let e = edge_f64();
        for &x in &e {
            let mut m = id;
            m[1][2] = x;
            m[3][0] = x;
            v.push(m);
        }
        for _ in 0..20 {
            let mut m = id;
            for row in m.iter_mut().take(3) {
                for c in row.iter_mut().take(3) {
                    *c = rng.uniform(-3.0, 3.0);
                }
            }
            for c in m[3].iter_mut().take(3) {
                *c = rng.uniform(-10.0, 10.0);
            }
            v.push(m);
        }
        for _ in 0..10 {
            let mut m = [[0.0; 4]; 4];
            for row in &mut m {
                for c in row.iter_mut() {
                    *c = rng.uniform(-3.0, 3.0);
                }
            }
            v.push(m);
        }
        v
    }
}

/// A dense matrix recipe: `(rows, cols, row-major entries)`.
#[derive(Clone, Debug)]
pub struct MatR(pub usize, pub usize, pub Vec<f64>);

impl Gen for MatR {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        let mut v = vec![
            MatR(0, 0, vec![]),
            MatR(1, 1, vec![0.0]),
            MatR(1, 1, vec![2.0]),
        ];
        for n in 1..=4 {
            let mut id = vec![0.0; n * n];
            for i in 0..n {
                id[i * n + i] = 1.0;
            }
            v.push(MatR(n, n, id));
            v.push(MatR(n, n, vec![1.0; n * n]));
        }
        v.push(MatR(
            3,
            3,
            vec![2.0, 1.0, 0.0, 1.0, 3.0, 1.0, 0.0, 1.0, 4.0],
        ));
        v.push(MatR(
            3,
            3,
            vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0],
        ));
        v.push(MatR(
            3,
            3,
            vec![1.0, 2.0, 3.0, 2.0, 4.0, 6.0, 1.0, 0.0, 1.0],
        ));
        v.push(MatR(2, 3, vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0]));
        v.push(MatR(3, 2, vec![1.0, 2.0, 3.0, 4.0, 5.0, 6.0]));
        v.push(MatR(4, 2, vec![1.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, -1.0]));
        let e = edge_f64();
        for &x in &e {
            v.push(MatR(2, 2, vec![x, 1.0, 1.0, x]));
            v.push(MatR(3, 3, vec![1.0, x, 0.0, x, 2.0, 0.0, 0.0, 0.0, 3.0]));
        }
        for _ in 0..30 {
            let r = 1 + rng.below(4);
            let c = 1 + rng.below(4);
            let d = (0..r * c).map(|_| rng.uniform(-5.0, 5.0)).collect();
            v.push(MatR(r, c, d));
        }
        for _ in 0..20 {
            let n = 1 + rng.below(4);
            let mut d = vec![0.0; n * n];
            for i in 0..n {
                for j in i..n {
                    let x = rng.uniform(-5.0, 5.0);
                    d[i * n + j] = x;
                    d[j * n + i] = x;
                }
            }
            v.push(MatR(n, n, d));
        }
        v
    }
}

/// A short list of scalars (point sets, right-hand sides, values to clamp).
#[derive(Clone, Debug)]
pub struct List<T>(pub Vec<T>);

impl<T: Gen> Gen for List<T> {
    fn pool(rng: &mut SplitMix64) -> Vec<Self> {
        let p = T::pool(rng);
        let mut v = vec![List(vec![])];
        for x in p.iter().take(12) {
            v.push(List(vec![x.clone()]));
        }
        for _ in 0..40 {
            let n = 1 + rng.below(6);
            v.push(List(
                (0..n).map(|_| p[rng.below(p.len())].clone()).collect(),
            ));
        }
        v
    }
}

/// Argument tuples drawn from the pools: every pair for two arguments (when that is
/// at most 10000 cases), else the diagonal and 3000 seeded draws.
pub trait Args: Sized + Clone + Debug {
    fn cases(rng: &mut SplitMix64) -> Vec<Self>;
}

impl Args for () {
    fn cases(_: &mut SplitMix64) -> Vec<Self> {
        vec![()]
    }
}

impl<A: Gen> Args for (A,) {
    fn cases(rng: &mut SplitMix64) -> Vec<Self> {
        A::pool(rng).into_iter().map(|a| (a,)).collect()
    }
}

impl<A: Gen, B: Gen> Args for (A, B) {
    fn cases(rng: &mut SplitMix64) -> Vec<Self> {
        let pa = A::pool(rng);
        let pb = B::pool(rng);
        if pa.len() * pb.len() <= 10000 {
            let mut v = Vec::new();
            for a in &pa {
                for b in &pb {
                    v.push((a.clone(), b.clone()));
                }
            }
            v
        } else {
            let n = pa.len().max(pb.len());
            let mut v: Vec<_> = (0..n)
                .map(|i| (pa[i % pa.len()].clone(), pb[i % pb.len()].clone()))
                .collect();
            for _ in 0..3000 {
                v.push((
                    pa[rng.below(pa.len())].clone(),
                    pb[rng.below(pb.len())].clone(),
                ));
            }
            v
        }
    }
}

macro_rules! args_tuple {
    ($($t:ident $p:ident),+) => {
        impl<$($t: Gen),+> Args for ($($t,)+) {
            fn cases(rng: &mut SplitMix64) -> Vec<Self> {
                $(let $p = $t::pool(rng);)+
                let n = [$($p.len()),+].into_iter().max().unwrap_or(0);
                let mut v: Vec<Self> = (0..n).map(|i| ($($p[i % $p.len()].clone(),)+)).collect();
                for _ in 0..3000 {
                    v.push(($($p[rng.below($p.len())].clone(),)+));
                }
                v
            }
        }
    };
}
args_tuple!(A a, B b, C c);
args_tuple!(A a, B b, C c, D d);
args_tuple!(A a, B b, C c, D d, E e);
args_tuple!(A a, B b, C c, D d, E e, F f);
args_tuple!(A a, B b, C c, D d, E e, F f, G g);

// The fingerprint, which the records hold (80 QK11).
// pin driver: begin
/// One scalar of a fingerprint: a float (by its bits) or an integer.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Item {
    F(u64),
    I(u64),
}

impl Debug for Item {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Item::F(b) => write!(f, "{:e}", f64::from_bits(*b)),
            Item::I(i) => write!(f, "{i}"),
        }
    }
}

/// The fingerprint of a result: every float and integer in it, in order, plus text for
/// the parts that are not numbers (enum variants, error classes and operations).
/// `==` is bit-exact.
#[derive(Default, PartialEq, Eq, Debug)]
pub struct Out {
    pub bits: Vec<Item>,
    pub text: String,
}

/// How far a float may move from the pinned solidcore's. Two floats agree when they are
/// equal as numbers (so `0.0` and `-0.0` agree), are both NaN (any payload), or are both
/// finite and differ by at most `max(abs, rel * max(|a|, |b|))`. Infinities agree only
/// with the same infinity.
#[derive(Clone, Copy, Debug)]
pub struct Tol {
    pub rel: f64,
    pub abs: f64,
}

impl Tol {
    /// The default: a few rounding errors of drift, no more.
    pub const DEFAULT: Tol = Tol {
        rel: 1e-12,
        abs: 1e-300,
    };

    pub fn floats_agree(self, a: f64, b: f64) -> bool {
        if a == b || (a.is_nan() && b.is_nan()) {
            return true;
        }
        if !a.is_finite() || !b.is_finite() {
            return false;
        }
        (a - b).abs() <= self.abs.max(self.rel * a.abs().max(b.abs()))
    }

    /// Same shape and every float within the tolerance.
    pub fn agree(self, x: &Out, s: &Out) -> bool {
        x.text == s.text
            && x.bits.len() == s.bits.len()
            && x.bits.iter().zip(&s.bits).all(|p| match p {
                (Item::F(a), Item::F(b)) => {
                    self.floats_agree(f64::from_bits(*a), f64::from_bits(*b))
                }
                (Item::I(a), Item::I(b)) => a == b,
                _ => false,
            })
    }
}

impl Out {
    pub fn tag(&mut self, s: &str) {
        self.text.push_str(s);
        self.text.push('|');
    }
}

pub trait Bits {
    fn bits(&self, o: &mut Out);
}

/// A float by its bits, except that every NaN is one NaN (`f64::NAN`): Rust leaves the sign
/// and payload of a NaN that arithmetic makes unspecified, and they move with codegen (an
/// incremental build splits codegen units differently and flips the sign of some NaNs:
/// 87 QK16), so they are no part of any answer.
impl Bits for f64 {
    fn bits(&self, o: &mut Out) {
        let b = if self.is_nan() {
            f64::NAN.to_bits()
        } else {
            self.to_bits()
        };
        o.bits.push(Item::F(b));
    }
}
macro_rules! int_bits {
    ($($t:ty),*) => {$(
        impl Bits for $t {
            fn bits(&self, o: &mut Out) {
                o.bits.push(Item::I(*self as u64));
            }
        }
    )*};
}
int_bits!(bool, usize, u32, u64, i32, i64);
impl Bits for () {
    fn bits(&self, _: &mut Out) {}
}
impl Bits for &str {
    fn bits(&self, o: &mut Out) {
        o.tag(self);
    }
}
impl<T: Bits + ?Sized> Bits for &T {
    fn bits(&self, o: &mut Out) {
        (**self).bits(o);
    }
}
impl<T: Bits + ?Sized> Bits for &mut T {
    fn bits(&self, o: &mut Out) {
        (**self).bits(o);
    }
}
impl<T: Bits> Bits for Option<T> {
    fn bits(&self, o: &mut Out) {
        match self {
            None => o.tag("None"),
            Some(x) => {
                o.tag("Some");
                x.bits(o);
            }
        }
    }
}
impl<T: Bits, E: Bits> Bits for Result<T, E> {
    fn bits(&self, o: &mut Out) {
        match self {
            Ok(x) => {
                o.tag("Ok");
                x.bits(o);
            }
            Err(e) => {
                o.tag("Err");
                e.bits(o);
            }
        }
    }
}
impl<T: Bits> Bits for [T] {
    fn bits(&self, o: &mut Out) {
        o.bits.push(Item::I(self.len() as u64));
        for x in self {
            x.bits(o);
        }
    }
}
impl<T: Bits> Bits for Vec<T> {
    fn bits(&self, o: &mut Out) {
        self.as_slice().bits(o);
    }
}
impl<T: Bits, const N: usize> Bits for [T; N] {
    fn bits(&self, o: &mut Out) {
        self.as_slice().bits(o);
    }
}
macro_rules! tuple_bits {
    ($($t:ident $i:tt),+) => {
        impl<$($t: Bits),+> Bits for ($($t,)+) {
            fn bits(&self, o: &mut Out) {
                $(self.$i.bits(o);)+
            }
        }
    };
}
tuple_bits!(A 0);
tuple_bits!(A 0, B 1);
tuple_bits!(A 0, B 1, C 2);
tuple_bits!(A 0, B 1, C 2, D 3);
tuple_bits!(A 0, B 1, C 2, D 3, E 4);
tuple_bits!(A 0, B 1, C 2, D 3, E 4, F 5);
tuple_bits!(A 0, B 1, C 2, D 3, E 4, F 5, G 6);

/// Fingerprint the value, or the fact that it panicked.
pub fn shot<R: Bits>(f: impl FnOnce() -> R) -> Out {
    let mut o = Out::default();
    match catch_unwind(AssertUnwindSafe(f)) {
        Ok(r) => r.bits(&mut o),
        Err(_) => o.tag("PANIC"),
    }
    o
}

// pin driver: end

static QUIET: Once = Once::new();

/// A known defect of the pin on some inputs of one test. `applies` picks the inputs (a
/// predicate, never a list); on those the pin is not compared, and scx's result must pass
/// `check` against the true value instead. A defect that applies to no input fails the
/// test, so a stale one cannot stay.
pub struct PinDefect<A, R> {
    pub reason: &'static str,
    pub applies: Applies<A>,
    /// `Err` with what is wrong when scx's result is not the true value.
    pub check: fn(&A, &R) -> Result<(), String>,
}

/// A known defect of the pin judged by an oracle: on the inputs `applies` picks, the pin is
/// not compared, and scx's result must agree (at the test's tolerance) with `truth`, the
/// true result fingerprinted as the test's body fingerprints its own (see [`want`]). For a
/// result whose truth is easier to compute than to test piecewise.
pub struct TruthDefect<A> {
    pub reason: &'static str,
    pub applies: Applies<A>,
    pub truth: fn(&A) -> Out,
}

/// The fingerprint of a true value, for [`TruthDefect::truth`].
pub fn want<R: Bits>(r: R) -> Out {
    let mut o = Out::default();
    r.bits(&mut o);
    o
}

/// A rule of scx that goes on where the pin stops (`04-decisions`: results may change
/// where they are equally or more correct): on every input where scx and the pin disagree,
/// `check` sees both results and labels the difference, or fails it. Each [`Verdict::Better`]
/// input is listed, and each label counted. A rule that applies to no input fails the test.
pub struct Better<A, RX, RS> {
    pub reason: &'static str,
    pub check: fn(&A, &RX, &RS) -> Result<Verdict, String>,
}

/// How a covered input passed its check.
pub enum Verdict {
    /// scx's result is the true value where the pin's is not ([`PinDefect`], [`TruthDefect`]).
    Defect,
    /// scx proves, true, what the pin left unproved; the text says what.
    Better(String),
    /// scx's result differs from the pin's and is no worse, for the reason named.
    Labelled(&'static str),
}

/// Which inputs a [`PinDefect`] or [`TruthDefect`] covers.
pub enum Applies<A> {
    /// The inputs this predicate picks.
    Inputs(fn(&A) -> bool),
    /// The inputs on which scx and the pin disagree past the tolerance: where scx moved to a
    /// different correct answer (`04-decisions`: results are validated against the truth,
    /// not the pin), and the check holds it to that truth.
    Disagreeing,
}

/// Run `xf` and `sf` on every case, at the default tolerance.
pub fn run<A: Args, RX: Bits, RS: Bits>(name: &str, xf: impl Fn(A) -> RX, sf: impl Fn(A) -> RS) {
    run_tol(name, Tol::DEFAULT, xf, sf);
}

/// [`run`], with a known defect of the pin.
pub fn run_defect<A: Args, RX: Bits, RS: Bits>(
    name: &str,
    defect: &PinDefect<A, RX>,
    xf: impl Fn(A) -> RX,
    sf: impl Fn(A) -> RS,
) {
    let check = |c: &A, r: &RX, _: &RS, _: &Out| (defect.check)(c, r).map(|()| Verdict::Defect);
    run_with(
        name,
        Tol::DEFAULT,
        Some((defect.reason, &defect.applies, &check)),
        xf,
        sf,
    );
}

/// [`run_defect`], at the tolerance `tol`.
pub fn run_defect_tol<A: Args, RX: Bits, RS: Bits>(
    name: &str,
    tol: Tol,
    defect: &PinDefect<A, RX>,
    xf: impl Fn(A) -> RX,
    sf: impl Fn(A) -> RS,
) {
    let check = |c: &A, r: &RX, _: &RS, _: &Out| (defect.check)(c, r).map(|()| Verdict::Defect);
    run_with(
        name,
        tol,
        Some((defect.reason, &defect.applies, &check)),
        xf,
        sf,
    );
}

/// [`run_defect`] on shard `index` of `of` of the pool that `seed` names (see
/// [`run_with_shard`]); [`PinDefect`]'s `check` and `applies` are the whole test's.
pub fn run_defect_shard<A: Args, RX: Bits, RS: Bits>(
    name: &str,
    seed: &str,
    shard: (usize, usize),
    defect: &PinDefect<A, RX>,
    xf: impl Fn(A) -> RX,
    sf: impl Fn(A) -> RS,
) {
    let check = |c: &A, r: &RX, _: &RS, _: &Out| (defect.check)(c, r).map(|()| Verdict::Defect);
    run_with_shard(
        name,
        seed,
        shard,
        Tol::DEFAULT,
        Some((defect.reason, &defect.applies, &check)),
        xf,
        sf,
    );
}

/// [`run`], with a known defect of the pin judged by an oracle.
pub fn run_truth<A: Args, RX: Bits, RS: Bits>(
    name: &str,
    defect: &TruthDefect<A>,
    xf: impl Fn(A) -> RX,
    sf: impl Fn(A) -> RS,
) {
    let check = |c: &A, _: &RX, _: &RS, ox: &Out| {
        let w = (defect.truth)(c);
        if Tol::DEFAULT.agree(ox, &w) {
            Ok(Verdict::Defect)
        } else {
            Err(format!("the truth is {w:?}"))
        }
    };
    run_with(
        name,
        Tol::DEFAULT,
        Some((defect.reason, &defect.applies, &check)),
        xf,
        sf,
    );
}

/// [`run`], with a rule of scx that proves where the pin stops.
pub fn run_better<A: Args, RX: Bits, RS: Bits>(
    name: &str,
    better: &Better<A, RX, RS>,
    xf: impl Fn(A) -> RX,
    sf: impl Fn(A) -> RS,
) {
    let check = |c: &A, rx: &RX, rs: &RS, _: &Out| (better.check)(c, rx, rs);
    run_with(
        name,
        Tol::DEFAULT,
        Some((better.reason, &Applies::Disagreeing, &check)),
        xf,
        sf,
    );
}

/// Run `xf` twice and `sf` once on every case; fail if `xf` is not deterministic or does
/// not agree with `sf` within `tol`.
pub fn run_tol<A: Args, RX: Bits, RS: Bits>(
    name: &str,
    tol: Tol,
    xf: impl Fn(A) -> RX,
    sf: impl Fn(A) -> RS,
) {
    run_with(name, tol, None, xf, sf);
}

/// A defect's reason, the inputs it covers, and its check of scx's result, the pin's and
/// scx's fingerprint.
type Defect<'a, A, RX, RS> = (
    &'static str,
    &'a Applies<A>,
    &'a dyn Fn(&A, &RX, &RS, &Out) -> Result<Verdict, String>,
);

fn run_with<A: Args, RX: Bits, RS: Bits>(
    name: &str,
    tol: Tol,
    defect: Option<Defect<'_, A, RX, RS>>,
    xf: impl Fn(A) -> RX,
    sf: impl Fn(A) -> RS,
) {
    run_with_shard(name, name, (0, 1), tol, defect, xf, sf);
}

/// [`run_with`] on every `of`-th input from `index` of the pool `seed` draws, so the shards
/// of one test (each its own `#[test]`, which nextest runs in parallel) together judge
/// exactly the inputs the whole test would, with the same pool and the same checks.
fn run_with_shard<A: Args, RX: Bits, RS: Bits>(
    name: &str,
    seed: &str,
    (index, of): (usize, usize),
    tol: Tol,
    defect: Option<Defect<'_, A, RX, RS>>,
    xf: impl Fn(A) -> RX,
    sf: impl Fn(A) -> RS,
) {
    QUIET.call_once(|| std::panic::set_hook(Box::new(|_| {})));
    let mut rng = SplitMix64(seed_of(seed));
    let cases: Vec<A> = A::cases(&mut rng)
        .into_iter()
        .skip(index)
        .step_by(of)
        .collect();
    let (mut exact, mut unstable, mut bad) = (0usize, Vec::new(), Vec::new());
    let (mut defects, mut applied) = (0usize, 0usize);
    let mut better = Vec::new();
    let mut labelled = std::collections::BTreeMap::<&str, usize>::new();
    let mut drift: Option<String> = None;
    for c in &cases {
        let ox = shot(|| xf(c.clone()));
        let ox2 = shot(|| xf(c.clone()));
        let os = shot(|| sf(c.clone()));
        if ox != ox2 {
            unstable.push(format!("{c:?}\n    run 1: {ox:?}\n    run 2: {ox2:?}"));
        }
        let covered = |d: &Defect<'_, A, RX, RS>| match d.1 {
            Applies::Inputs(f) => f(c),
            Applies::Disagreeing => ox != os && !tol.agree(&ox, &os),
        };
        if let Some((reason, _, check)) = defect.filter(covered) {
            applied += 1;
            let checked = catch_unwind(AssertUnwindSafe(|| {
                check(c, &xf(c.clone()), &sf(c.clone()), &ox)
            }))
            .unwrap_or_else(|_| Err("scx or the pin panicked".to_owned()));
            match checked {
                Ok(Verdict::Defect) => defects += 1,
                Ok(Verdict::Better(what)) => better.push(format!("{c:?}\n    {what}")),
                Ok(Verdict::Labelled(why)) => *labelled.entry(why).or_default() += 1,
                Err(why) => bad.push(format!(
                    "{c:?}\n    pin defect ({reason}), check failed: {why}\n    scx: {ox:?}"
                )),
            }
        } else if ox == os {
            exact += 1;
        } else if tol.agree(&ox, &os) {
            drift.get_or_insert_with(|| {
                format!("{c:?}\n    scx:       {ox:?}\n    solidcore: {os:?}")
            });
        } else {
            bad.push(format!(
                "{c:?}\n    scx:       {ox:?}\n    solidcore: {os:?}"
            ));
        }
    }
    println!(
        "difftest {name}: {} inputs, {exact} exact, {} within tolerance, {defects} pin defects, {} mismatches, {} nondeterministic",
        cases.len(),
        cases.len() - exact - defects - better.len() - labelled.values().sum::<usize>() - bad.len(),
        bad.len(),
        unstable.len()
    );
    if !better.is_empty() || !labelled.is_empty() {
        println!(
            "difftest {name}: {} better (proved where the pin left unproved)",
            better.len()
        );
        for (why, n) in &labelled {
            println!("difftest {name}: {n} differ, no worse: {why}");
        }
        for b in &better {
            println!("difftest {name}: better: {b}");
        }
    }
    if let Some(d) = &drift {
        println!("difftest {name}: first input within tolerance only:\n{d}");
    }
    assert!(
        unstable.is_empty(),
        "{name}: {} of {} inputs are not deterministic; first:\n{}",
        unstable.len(),
        cases.len(),
        unstable
            .iter()
            .take(3)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
    if let Some((reason, ..)) = defect {
        assert!(
            applied > 0,
            "{name}: the pin defect ({reason}) applies to no input; remove it"
        );
    }
    // The quiet panic hook swallows the assertion's text: print the first ones first.
    for b in bad.iter().take(3) {
        println!("difftest {name}: differs:\n{b}");
    }
    assert!(
        bad.is_empty(),
        "{name}: {} of {} inputs differ; first:\n{}",
        bad.len(),
        cases.len(),
        bad.iter().take(3).cloned().collect::<Vec<_>>().join("\n")
    );
}

/// The inputs of shard `index` of `of` of the pool that `seed` names.
pub fn shard_cases<A: Args>(seed: &str, (index, of): (usize, usize)) -> Vec<A> {
    let mut rng = SplitMix64(seed_of(seed));
    A::cases(&mut rng)
        .into_iter()
        .skip(index)
        .step_by(of)
        .collect()
}

/// The fingerprint of a result held by reference.
fn fingerprint<R: Bits>(r: &R) -> Out {
    let mut o = Out::default();
    r.bits(&mut o);
    o
}

/// The fingerprint of a panic, as [`shot`] gives it.
fn panic_out() -> Out {
    let mut o = Out::default();
    o.tag("PANIC");
    o
}

// ---------------------------------------------------------------------------------------
// Laws: scx's result judged against a truth, with no pin (80 QK11).
// ---------------------------------------------------------------------------------------

/// A truth that scx's result must hold on every input (80 QK11): a closed form, an
/// invariant (a root's residual within its stated bound, a round trip) or a law, judged on
/// scx's result alone, with no pin. `check` gets the input and scx's result; `panics` picks
/// the inputs on which scx must panic, and a panic on any other input fails.
pub struct Law<A, R> {
    pub reason: &'static str,
    /// `Err` with what is wrong when scx's result breaks the truth.
    pub check: fn(&A, &R) -> Result<(), String>,
    pub panics: fn(&A) -> bool,
}

fn never<A>(_: &A) -> bool {
    false
}

impl<A, R> Law<A, R> {
    /// A law on every input, none of which may panic.
    pub const fn new(reason: &'static str, check: fn(&A, &R) -> Result<(), String>) -> Self {
        Self {
            reason,
            check,
            panics: never::<A>,
        }
    }
}

/// Run `xf` twice on every case of shard `shard` of the pool `seed` names; fail if it is not
/// deterministic, panics where `law` does not say it must (or not where it must), or breaks
/// `law`'s check.
pub fn run_law<A: Args, R: Bits>(
    name: &str,
    seed: &str,
    shard: (usize, usize),
    law: &Law<A, R>,
    xf: impl Fn(A) -> R,
) {
    QUIET.call_once(|| std::panic::set_hook(Box::new(|_| {})));
    let cases: Vec<A> = shard_cases(seed, shard);
    let (mut held, mut panicked, mut unstable, mut bad) = (0usize, 0usize, Vec::new(), Vec::new());
    for c in &cases {
        let r = catch_unwind(AssertUnwindSafe(|| xf(c.clone())));
        let ox = r.as_ref().map_or_else(|_| panic_out(), fingerprint);
        let ox2 = shot(|| xf(c.clone()));
        if ox != ox2 {
            unstable.push(format!("{c:?}\n    run 1: {ox:?}\n    run 2: {ox2:?}"));
        }
        let verdict = match (r, (law.panics)(c)) {
            (Err(_), true) => {
                panicked += 1;
                continue;
            }
            (Ok(_), true) => Err("scx returned where the law says it panics".to_owned()),
            (Err(_), false) => Err("scx panicked".to_owned()),
            (Ok(r), false) => catch_unwind(AssertUnwindSafe(|| (law.check)(c, &r)))
                .unwrap_or_else(|_| Err("the check panicked".to_owned())),
        };
        match verdict {
            Ok(()) => held += 1,
            Err(why) => bad.push(format!("{c:?}\n    {why}\n    scx: {ox:?}")),
        }
    }
    println!(
        "difftest {name}: {} inputs, {held} hold ({}), {panicked} panic as the law says, {} fail, {} nondeterministic",
        cases.len(),
        law.reason,
        bad.len(),
        unstable.len()
    );
    report(name, cases.len(), &unstable, &bad);
}

/// Fails the test on any nondeterministic or failed input, first printing the first few
/// (the quiet panic hook swallows the assertion's text).
fn report(name: &str, n: usize, unstable: &[String], bad: &[String]) {
    assert!(
        unstable.is_empty(),
        "{name}: {} of {n} inputs are not deterministic; first:\n{}",
        unstable.len(),
        unstable
            .iter()
            .take(3)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
    for b in bad.iter().take(3) {
        println!("difftest {name}: differs:\n{b}");
    }
    assert!(
        bad.is_empty(),
        "{name}: {} of {n} inputs differ; first:\n{}",
        bad.len(),
        bad.iter().take(3).cloned().collect::<Vec<_>>().join("\n")
    );
}

// ---------------------------------------------------------------------------------------
// Recorded: scx's result against the pin's answer read from a record (80 QK11).
// pin driver: begin
// ---------------------------------------------------------------------------------------

/// One recorded `diff!` test: where its inputs come from, and the pin expression it
/// records (its text is part of the input hash, so editing it asks for a re-record).
pub struct Rec {
    /// The module, as the test binary names it (`diff::t_nurbs`).
    pub module: String,
    /// The test's name in its module: the row of the module's record.
    pub test: &'static str,
    /// The seed's name (the test's own, or a sharded pool's).
    pub seed: String,
    pub shard: (usize, usize),
    /// The argument types and the pin's body, as written.
    pub driver: &'static str,
}

/// Inputs per hash in a record: the exact answers are kept as one hash per this many inputs.
pub const CHUNK: usize = 64;

impl Rec {
    /// `path` is the test's `module_path!()`, in the test binary or the recorder (whose
    /// module paths add a prefix before `diff::`); `seed` is `test` or a shard's pool name.
    pub fn new(
        path: &str,
        test: &'static str,
        seed: &str,
        shard: (usize, usize),
        driver: &'static str,
    ) -> Self {
        let module = path.find("diff::").map_or(path, |i| &path[i..]).to_owned();
        Self {
            seed: format!("{module}::{seed}"),
            module,
            test,
            shard,
            driver,
        }
    }

    /// The test's full name, as its summary line prints it.
    pub fn name(&self) -> String {
        format!("{}::{}", self.module, self.test)
    }

    /// The recorder's name for the module's record, and its file.
    fn file(&self) -> (&str, String) {
        let short = self.module.rsplit("::").next().unwrap_or(&self.module);
        (short, format!("{short}_pin.txt"))
    }

    pub fn cases<A: Args>(&self) -> Vec<A> {
        shard_cases(&self.seed, self.shard)
    }

    /// The hash of what the pin is asked: the driver text, the shard and every input.
    pub fn inputs<A: Debug>(&self, cases: &[A]) -> u64 {
        let mut s = format!("{}|{:?}|{}|", self.driver, self.shard, cases.len());
        for c in cases {
            s.push_str(&format!("{c:?};"));
        }
        crate::pin_cache::hash(&s)
    }

    /// The module's record (`tests/diff/<module>_pin.txt`), opened once per module.
    pub fn pins(&self) -> std::sync::Arc<crate::pin_cache::Pins> {
        use std::collections::HashMap;
        use std::sync::{Arc, Mutex, OnceLock};
        static OPEN: OnceLock<Mutex<HashMap<String, Arc<crate::pin_cache::Pins>>>> =
            OnceLock::new();
        let (name, file) = self.file();
        let mut open = OPEN
            .get_or_init(Default::default)
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        open.entry(file.clone())
            .or_insert_with(|| Arc::new(crate::pin_cache::Pins::open(name, &file, &REC_DRIVERS)))
            .clone()
    }
}

/// The sources whose marked regions drive every recorded `diff!` test: the facade's pin
/// side and this encoder. A change there re-records every module.
pub const REC_DRIVERS: [&str; 2] = ["facade.rs", "harness.rs"];

/// One recorded test's answers: the input count; per [`CHUNK`] of inputs, the hash of the
/// pin's answers on the inputs it answered exactly as scx did when recorded (`None` where
/// there were none); the pin's answer in full on every other compared input whose verdict
/// reads it; and only the hash of the pin's answer ([`out_hash`] from [`CHUNK_SEED`]) where
/// it differed beyond the tolerance and the judge, a [`PinDefect`] or [`TruthDefect`] that
/// never reads the pin's answer, accepted scx's (80 QK12b).
#[derive(Debug, Default, PartialEq)]
pub struct RecRow {
    pub n: usize,
    pub chunks: Vec<Option<u64>>,
    pub full: std::collections::BTreeMap<usize, Out>,
    pub hashed: std::collections::BTreeMap<usize, u64>,
}

/// The hash of input `i`'s answer `o`, fed into a chunk's hash `h`.
pub fn out_hash(h: u64, i: usize, o: &Out) -> u64 {
    let mut s = format!("{i}|{}|", o.text);
    for item in &o.bits {
        match item {
            Item::F(b) => s.push_str(&format!("f{b:x},")),
            Item::I(v) => s.push_str(&format!("i{v},")),
        }
    }
    s.bytes()
        .fold(h, |h, b| (h ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3))
}

/// The start of every chunk's hash.
pub const CHUNK_SEED: u64 = 0xcbf2_9ce4_8422_2325;

impl RecRow {
    /// Reads a row's tokens.
    pub fn decode(d: &mut crate::pin_cache::Dec<'_>) -> Result<Self, String> {
        let n = d.u()? as usize;
        let k = d.u()? as usize;
        let mut chunks = Vec::with_capacity(k);
        for _ in 0..k {
            let t = d.w()?;
            chunks.push(if t == "-" {
                None
            } else {
                Some(u64::from_str_radix(&t, 16).map_err(|_| format!("`{t}` is no hash"))?)
            });
        }
        let mut full = std::collections::BTreeMap::new();
        for _ in 0..d.u()? {
            let i = d.u()? as usize;
            let text = d.s()?;
            let mut bits = Vec::new();
            for _ in 0..d.u()? {
                let t = d.w()?;
                let bad = || format!("`{t}` is no item");
                bits.push(match t.split_at_checked(1) {
                    Some(("f", h)) => Item::F(u64::from_str_radix(h, 16).map_err(|_| bad())?),
                    Some(("i", v)) => Item::I(v.parse().map_err(|_| bad())?),
                    _ => return Err(bad()),
                });
            }
            full.insert(i, Out { bits, text });
        }
        // the hashed answers (80 QK12b), absent from older rows
        let mut hashed = std::collections::BTreeMap::new();
        if let Some(t) = d.0.next() {
            let k: usize = t.parse().map_err(|_| format!("`{t}` is not an integer"))?;
            for _ in 0..k {
                let i = d.u()? as usize;
                let t = d.w()?;
                let h = u64::from_str_radix(&t, 16).map_err(|_| format!("`{t}` is no hash"))?;
                hashed.insert(i, h);
            }
        }
        Ok(Self {
            n,
            chunks,
            full,
            hashed,
        })
    }

    /// Writes a row's tokens.
    #[cfg(scx_pin_recorder)]
    pub fn encode(&self) -> String {
        let mut e = crate::pin_cache::Enc::default();
        e.u(self.n as u64);
        e.u(self.chunks.len() as u64);
        for c in &self.chunks {
            match c {
                Some(h) => e.w(&format!("{h:016x}")),
                None => e.w("-"),
            }
        }
        e.u(self.full.len() as u64);
        for (i, o) in &self.full {
            e.u(*i as u64);
            e.s(&o.text);
            e.u(o.bits.len() as u64);
            for item in &o.bits {
                match item {
                    Item::F(b) => e.w(&format!("f{b:x}")),
                    Item::I(v) => e.w(&format!("i{v}")),
                }
            }
        }
        if !self.hashed.is_empty() {
            e.u(self.hashed.len() as u64);
            for (i, h) in &self.hashed {
                e.u(*i as u64);
                e.w(&format!("{h:016x}"));
            }
        }
        e.0
    }
}

/// A [`Better`] for a recorded test: the check sees the pin's recorded fingerprint, not its
/// typed result.
pub struct RecBetter<A, RX> {
    pub reason: &'static str,
    pub check: fn(&A, &RX, &Out) -> Result<Verdict, String>,
}

/// How a recorded test judges the inputs its pin answer does not settle.
pub enum RecJudge<'a, A, RX> {
    /// Every input against the pin's answer.
    Pin,
    Defect(&'a PinDefect<A, RX>),
    Truth(&'a TruthDefect<A>),
    Better(&'a RecBetter<A, RX>),
}

impl<A, RX> RecJudge<'_, A, RX> {
    /// The inputs never compared with the pin (a defect's [`Applies::Inputs`]): the
    /// record holds nothing for them.
    pub fn skips(&self, c: &A) -> bool {
        match self {
            RecJudge::Defect(PinDefect {
                applies: Applies::Inputs(f),
                ..
            })
            | RecJudge::Truth(TruthDefect {
                applies: Applies::Inputs(f),
                ..
            }) => f(c),
            _ => false,
        }
    }

    fn reason(&self) -> Option<&'static str> {
        match self {
            RecJudge::Pin => None,
            RecJudge::Defect(d) => Some(d.reason),
            RecJudge::Truth(d) => Some(d.reason),
            RecJudge::Better(d) => Some(d.reason),
        }
    }

    /// Whether the judge covers a compared input on which scx and the pin disagree.
    fn disagreeing(&self) -> bool {
        match self {
            RecJudge::Pin => false,
            RecJudge::Defect(d) => matches!(d.applies, Applies::Disagreeing),
            RecJudge::Truth(d) => matches!(d.applies, Applies::Disagreeing),
            RecJudge::Better(_) => true,
        }
    }

    /// Whether the record may keep only the hash of the pin's answer `os` on `c`: the
    /// judge never reads it (a [`PinDefect`] or [`TruthDefect`] on disagreeing inputs), the
    /// answers differ beyond the tolerance, and the judge accepts scx's answer `ox`.
    #[cfg(scx_pin_recorder)]
    fn excuses(&self, c: &A, rx: impl FnOnce() -> RX, ox: &Out, os: &Out) -> bool {
        matches!(self, RecJudge::Defect(_) | RecJudge::Truth(_))
            && self.disagreeing()
            && !Tol::DEFAULT.agree(ox, os)
            && catch_unwind(AssertUnwindSafe(|| self.check(c, &rx(), ox, None)))
                .is_ok_and(|v| matches!(v, Ok(Verdict::Defect)))
    }

    /// The judge's check of a covered input; `pin` is the pin's answer where recorded.
    fn check(&self, c: &A, rx: &RX, ox: &Out, pin: Option<&Out>) -> Result<Verdict, String> {
        match self {
            RecJudge::Pin => Err("not covered".to_owned()),
            RecJudge::Defect(d) => (d.check)(c, rx).map(|()| Verdict::Defect),
            RecJudge::Truth(d) => {
                let w = (d.truth)(c);
                if Tol::DEFAULT.agree(ox, &w) {
                    Ok(Verdict::Defect)
                } else {
                    Err(format!("the truth is {w:?}"))
                }
            }
            RecJudge::Better(d) => match pin {
                Some(pin) => (d.check)(c, rx, pin),
                None => Err("no recorded pin answer".to_owned()),
            },
        }
    }
}

/// Records one test's answers: runs scx and the pin on every input the judge compares,
/// keeps the pin's answer in full where it differs from scx's and the verdict reads it, its
/// hash alone where the judge accepts scx's without reading it, and hashes the rest by
/// chunk.
#[cfg(scx_pin_recorder)]
pub fn record_rec<A: Args, RX: Bits, RS: Bits>(
    pins: &crate::pin_cache::Pins,
    rec: &Rec,
    judge: RecJudge<'_, A, RX>,
    xf: impl Fn(A) -> RX,
    sf: impl Fn(A) -> RS,
) {
    QUIET.call_once(|| std::panic::set_hook(Box::new(|_| {})));
    let cases: Vec<A> = rec.cases();
    let live = || {
        let mut row = RecRow {
            n: cases.len(),
            chunks: vec![None; cases.len().div_ceil(CHUNK)],
            ..RecRow::default()
        };
        for (i, c) in cases.iter().enumerate() {
            if judge.skips(c) {
                continue;
            }
            let os = shot(|| sf(c.clone()));
            let ox = shot(|| xf(c.clone()));
            if ox == os {
                let h = &mut row.chunks[i / CHUNK];
                *h = Some(out_hash(h.unwrap_or(CHUNK_SEED), i, &os));
            } else if judge.excuses(c, || xf(c.clone()), &ox, &os) {
                row.hashed.insert(i, out_hash(CHUNK_SEED, i, &os));
            } else {
                row.full.insert(i, os);
            }
        }
        row
    };
    pins.record(rec.test, rec.inputs(&cases), live, RecRow::encode);
}

// pin driver: end

/// Runs a recorded test: reads its row from the module's record and judges scx against it.
pub fn run_recorded<A: Args, RX: Bits>(
    rec: &Rec,
    judge: RecJudge<'_, A, RX>,
    xf: impl Fn(A) -> RX,
) {
    let cases: Vec<A> = rec.cases();
    let pins = rec.pins();
    let (short, _) = rec.file();
    assert!(
        pins.has(rec.test),
        "{} is not in the pin record of {short}: list it in the module's `diff_recorder!` and \
         regenerate the record with `{}`",
        rec.name(),
        crate::pin_cache::regen(short)
    );
    let row = pins.answer(rec.test, rec.inputs(&cases), RecRow::decode);
    judge_recorded(&rec.name(), short, &cases, &row, &judge, xf);
}

/// Judges scx on `cases` against the recorded `row` (a separate step so the controls can
/// hand it a row of their own): deterministic; on the inputs whose pin answer is recorded in
/// full, as [`run_with_shard`] judges a live answer; on the rest, every chunk's hash equal to
/// the recorded one, so scx still answers them exactly as the pin did. A chunk that moved
/// fails, naming the re-record that keeps those answers in full and judges them within
/// the tolerance.
pub fn judge_recorded<A: Args, RX: Bits>(
    name: &str,
    recorder: &str,
    cases: &[A],
    row: &RecRow,
    judge: &RecJudge<'_, A, RX>,
    xf: impl Fn(A) -> RX,
) {
    QUIET.call_once(|| std::panic::set_hook(Box::new(|_| {})));
    let tol = Tol::DEFAULT;
    let (mut exact, mut unstable, mut bad) = (0usize, Vec::new(), Vec::new());
    let (mut defects, mut applied) = (0usize, 0usize);
    let mut better = Vec::new();
    let mut labelled = std::collections::BTreeMap::<&str, usize>::new();
    let mut drift: Option<String> = None;
    // Inputs, and chunks, whose recorded exact answers moved.
    let (mut moved, mut moved_chunks) = (0usize, 0usize);
    if row.n != cases.len() || row.chunks.len() != cases.len().div_ceil(CHUNK) {
        bad.push(format!(
            "the record has {} inputs in {} chunks, the test {}",
            row.n,
            row.chunks.len(),
            cases.len()
        ));
    }
    let mut chunk: (u64, usize, bool) = (CHUNK_SEED, 0, false);
    for (i, c) in cases.iter().enumerate() {
        let ox = shot(|| xf(c.clone()));
        let ox2 = shot(|| xf(c.clone()));
        if ox != ox2 {
            unstable.push(format!("{c:?}\n    run 1: {ox:?}\n    run 2: {ox2:?}"));
        }
        let pin = row.full.get(&i);
        // a hashed pin answer: scx's differs from it unless the hashes match
        let hashed = row
            .hashed
            .get(&i)
            .map(|h| out_hash(CHUNK_SEED, i, &ox) != *h);
        let covered = judge.skips(c)
            || (judge.disagreeing()
                && (pin.is_some_and(|os| ox != *os && !tol.agree(&ox, os))
                    || hashed == Some(true)));
        if covered {
            applied += 1;
            let checked = catch_unwind(AssertUnwindSafe(|| {
                judge.check(c, &xf(c.clone()), &ox, pin)
            }))
            .unwrap_or_else(|_| Err("scx panicked".to_owned()));
            let reason = judge.reason().unwrap_or("");
            match checked {
                Ok(Verdict::Defect) => defects += 1,
                Ok(Verdict::Better(what)) => better.push(format!("{c:?}\n    {what}")),
                Ok(Verdict::Labelled(why)) => *labelled.entry(why).or_default() += 1,
                Err(why) => bad.push(format!(
                    "{c:?}\n    pin defect ({reason}), check failed: {why}\n    scx: {ox:?}{}",
                    if hashed.is_some() {
                        format!(
                            "\n    (the record keeps only the pin's answer's hash here; \
                             rerun the recorder (`{}`) if scx's answer changed)",
                            crate::pin_cache::regen(recorder)
                        )
                    } else {
                        String::new()
                    }
                )),
            }
        } else if hashed == Some(false) {
            exact += 1;
        } else if let Some(os) = pin {
            if ox == *os {
                exact += 1;
            } else if tol.agree(&ox, os) {
                drift.get_or_insert_with(|| {
                    format!("{c:?}\n    scx:       {ox:?}\n    solidcore: {os:?}")
                });
            } else {
                bad.push(format!(
                    "{c:?}\n    scx:       {ox:?}\n    solidcore: {os:?}"
                ));
            }
        } else {
            chunk = (out_hash(chunk.0, i, &ox), chunk.1 + 1, true);
        }
        if (i + 1) % CHUNK == 0 || i + 1 == cases.len() {
            let k = i / CHUNK;
            let want = row.chunks.get(k).copied().flatten();
            let got = chunk.2.then_some(chunk.0);
            if want == got {
                exact += chunk.1;
            } else {
                moved += chunk.1;
                moved_chunks += 1;
                bad.push(format!(
                    "inputs {} to {i}: {} of them no longer give the pin's answers, which scx \
                     matched exactly when recorded; rerun the recorder (`{}`) to keep those \
                     answers in full and judge them within the tolerance",
                    k * CHUNK,
                    chunk.1,
                    crate::pin_cache::regen(recorder)
                ));
            }
            chunk = (CHUNK_SEED, 0, false);
        }
    }
    let n = cases.len();
    let judged = exact + defects + better.len() + labelled.values().sum::<usize>();
    let mismatched = bad.len() - moved_chunks + moved;
    println!(
        "difftest {name}: {n} inputs, {exact} exact, {} within tolerance, {defects} pin defects, {} mismatches, {} nondeterministic (recorded)",
        n.saturating_sub(judged + mismatched),
        mismatched,
        unstable.len()
    );
    if !better.is_empty() || !labelled.is_empty() {
        println!(
            "difftest {name}: {} better (proved where the pin left unproved)",
            better.len()
        );
        for (why, k) in &labelled {
            println!("difftest {name}: {k} differ, no worse: {why}");
        }
        for b in &better {
            println!("difftest {name}: better: {b}");
        }
    }
    if let Some(d) = &drift {
        println!("difftest {name}: first input within tolerance only:\n{d}");
    }
    if let Some(reason) = judge.reason()
        && unstable.is_empty()
    {
        assert!(
            applied > 0,
            "{name}: the pin defect ({reason}) applies to no input; remove it"
        );
    }
    report(name, n, &unstable, &bad);
}

/// Records every recorded `diff!` test of a module (`diff_recorder!`), on all cores.
#[cfg(scx_pin_recorder)]
pub fn record_module(path: &str, tests: &[fn(&crate::pin_cache::Pins)]) {
    let probe = Rec::new(path, "", "", (0, 1), "");
    let (name, file) = probe.file();
    let pins = crate::pin_cache::Pins::open(name, &file, &REC_DRIVERS);
    crate::pin_cache::par(tests, || {}, |t| t(&pins));
    pins.finish();
}

/// `holds!(name, law, |a: T, ...| body)` runs `body` (with `m` naming scx's modules, as in
/// `diff!`) twice on every input of the pool `diff!` would draw for `name`, and judges it by
/// the [`Law`] `law()` alone: no pin (80 QK11). `holds!(name, law, shard = (i, n, "seed"),
/// |...| body)` judges every `n`-th input from `i` of the pool named `seed`.
#[macro_export]
macro_rules! holds {
    ($name:ident, $law:path, || $body:expr) => {
        $crate::holds!($name, $law, | | $body);
    };
    ($name:ident, $law:path, |$($a:ident : $t:ty),*| $body:expr) => {
        $crate::holds!(@go $name, $law, (stringify!($name), (0, 1)), |$($a: $t),*| $body);
    };
    ($name:ident, $law:path, shard = ($i:expr, $n:expr, $seed:literal), |$($a:ident : $t:ty),*| $body:expr) => {
        $crate::holds!(@go $name, $law, ($seed, ($i, $n)), |$($a: $t),*| $body);
    };
    (@go $name:ident, $law:path, ($seed:expr, $shard:expr), |$($a:ident : $t:ty),*| $body:expr) => {
        #[test]
        #[allow(unused_variables, unused_mut, clippy::redundant_closure_call)]
        fn $name() {
            $crate::harness::run_law::<($($t,)*), _>(
                concat!(module_path!(), "::", stringify!($name)),
                concat!(module_path!(), "::", $seed),
                $shard,
                &$law(),
                |($($a,)*): ($($t,)*)| {
                    #[allow(unused_imports)]
                    use $crate::facade::x as m;
                    #[allow(unused_imports)]
                    use m::ext::*;
                    $body
                },
            );
        }
    };
}

/// Lists a module's recorded `diff!` tests for the recorder: `diff_recorder!(a, b, ...)`
/// gives the module a `record()` (under `cfg(scx_pin_recorder)`) that `scx-pin-record`'s
/// `examples/record.rs` runs by the module's name (80 QK11).
#[macro_export]
macro_rules! diff_recorder {
    ($($test:ident),* $(,)?) => {
        /// Records this module's recorded `diff!` tests (80 QK11).
        #[cfg(scx_pin_recorder)]
        pub fn record() {
            $crate::harness::record_module(module_path!(), &[$($test::record),*]);
        }
    };
}

/// `diff!(name, |a: T, ...| body)` runs `body` with `m` naming scx-num's modules and again
/// with `m` naming solidcore's, on the same inputs; `diff!(name, |...| xbody, sbody)`
/// takes the two bodies separately (for the signatures that changed);
/// `diff!(name, pin_defect = f, shard = (i, n, "seed"), |...| body)` judges every `n`-th
/// input from `i` of the pool the test named `seed` (in this module) draws, so `n` such tests
/// together judge what one whole test would;
/// `diff!(name, pin_defect = f, |...| body)` (or `xbody, sbody`) excuses the inputs of the
/// [`PinDefect`] `f()`; `truth_defect = f` likewise for a [`TruthDefect`], and `better = f`
/// labels every disagreeing input by the [`Better`] `f()`.
#[macro_export]
macro_rules! diff {
    // Recorded (80 QK11): `diff!(name, recorded[, pin_defect = f | truth_defect = f |
    // better = f][, shard = (i, n, "seed")], |...| body[, sbody])`. The test reads the pin's
    // answers from `tests/diff/pin/<module>.txt` and never builds the pin side; the recorder
    // builds it (`cfg(scx_pin_recorder)`) through the module's `diff_recorder!` list.
    ($name:ident, recorded, $($rest:tt)*) => {
        $crate::diff!(@rec $name, (), (), $($rest)*);
    };
    (@rec $name:ident, (), $s:tt, pin_defect = $d:path, $($rest:tt)*) => {
        $crate::diff!(@rec $name, (Defect $d), $s, $($rest)*);
    };
    (@rec $name:ident, (), $s:tt, truth_defect = $d:path, $($rest:tt)*) => {
        $crate::diff!(@rec $name, (Truth $d), $s, $($rest)*);
    };
    (@rec $name:ident, (), $s:tt, better = $d:path, $($rest:tt)*) => {
        $crate::diff!(@rec $name, (Better $d), $s, $($rest)*);
    };
    (@rec $name:ident, $j:tt, (), shard = ($i:expr, $n:expr, $seed:literal), $($rest:tt)*) => {
        $crate::diff!(@rec $name, $j, ($seed, ($i, $n)), $($rest)*);
    };
    (@rec $name:ident, $j:tt, $s:tt, || $($rest:tt)*) => {
        $crate::diff!(@rec $name, $j, $s, | | $($rest)*);
    };
    (@rec $name:ident, $j:tt, $s:tt, |$($a:ident : $t:ty),*| $body:expr) => {
        $crate::diff!(@rec $name, $j, $s, |$($a: $t),*| $body, $body);
    };
    (@rec $name:ident, $j:tt, $s:tt, |$($a:ident : $t:ty),*| $xb:expr, $sb:expr) => {
        #[test]
        #[allow(unused_variables, unused_mut, clippy::redundant_closure_call)]
        fn $name() {
            $crate::harness::run_recorded::<($($t,)*), _>(
                &$crate::diff!(@spec module_path!(), $name, $s, ($($t),*), $sb),
                $crate::diff!(@judge $j),
                |($($a,)*): ($($t,)*)| {
                    #[allow(unused_imports)]
                    use $crate::facade::x as m;
                    #[allow(unused_imports)]
                    use m::ext::*;
                    $xb
                },
            );
        }
        /// The recorder's side of the test of this name (80 QK11).
        #[cfg(scx_pin_recorder)]
        pub mod $name {
            #[allow(unused_imports)]
            use super::*;
            #[allow(unused_variables, unused_mut, clippy::redundant_closure_call)]
            pub fn record(pins: &$crate::pin_cache::Pins) {
                $crate::harness::record_rec::<($($t,)*), _, _>(
                    pins,
                    // The module of the test, not this one beside it.
                    &$crate::diff!(
                        @spec
                        module_path!()
                            .strip_suffix(concat!("::", stringify!($name)))
                            .unwrap_or(module_path!()),
                        $name, $s, ($($t),*), $sb
                    ),
                    $crate::diff!(@judge $j),
                    |($($a,)*): ($($t,)*)| {
                        #[allow(unused_imports)]
                        use $crate::facade::x as m;
                        #[allow(unused_imports)]
                        use m::ext::*;
                        $xb
                    },
                    |($($a,)*): ($($t,)*)| {
                        #[allow(unused_imports)]
                        use $crate::facade::s as m;
                        #[allow(unused_imports)]
                        use m::ext::*;
                        $sb
                    },
                );
            }
        }
    };
    (@spec $path:expr, $name:ident, (), $t:tt, $sb:expr) => {
        $crate::harness::Rec::new(
            $path,
            stringify!($name),
            stringify!($name),
            (0, 1),
            concat!(stringify!($t), " => ", stringify!($sb)),
        )
    };
    (@spec $path:expr, $name:ident, ($seed:literal, $shard:expr), $t:tt, $sb:expr) => {
        $crate::harness::Rec::new(
            $path,
            stringify!($name),
            $seed,
            $shard,
            concat!(stringify!($t), " => ", stringify!($sb)),
        )
    };
    (@judge ()) => { $crate::harness::RecJudge::Pin };
    (@judge (Defect $d:path)) => { $crate::harness::RecJudge::Defect(&$d()) };
    (@judge (Truth $d:path)) => { $crate::harness::RecJudge::Truth(&$d()) };
    (@judge (Better $d:path)) => { $crate::harness::RecJudge::Better(&$d()) };
    ($name:ident, better = $d:path, |$($a:ident : $t:ty),*| $body:expr) => {
        $crate::diff!($name, better = $d, |$($a: $t),*| $body, $body);
    };
    ($name:ident, better = $d:path, |$($a:ident : $t:ty),*| $xb:expr, $sb:expr) => {
        #[test]
        #[allow(unused_variables, unused_mut, clippy::redundant_closure_call)]
        fn $name() {
            $crate::harness::run_better::<($($t,)*), _, _>(
                concat!(module_path!(), "::", stringify!($name)),
                &$d(),
                |($($a,)*): ($($t,)*)| {
                    #[allow(unused_imports)]
                    use $crate::facade::x as m;
                    #[allow(unused_imports)]
                    use m::ext::*;
                    $xb
                },
                |($($a,)*): ($($t,)*)| {
                    #[allow(unused_imports)]
                    use $crate::facade::s as m;
                    #[allow(unused_imports)]
                    use m::ext::*;
                    $sb
                },
            );
        }
    };
    ($name:ident, truth_defect = $d:path, |$($a:ident : $t:ty),*| $body:expr) => {
        $crate::diff!($name, truth_defect = $d, |$($a: $t),*| $body, $body);
    };
    ($name:ident, truth_defect = $d:path, |$($a:ident : $t:ty),*| $xb:expr, $sb:expr) => {
        #[test]
        #[allow(unused_variables, unused_mut, clippy::redundant_closure_call)]
        fn $name() {
            $crate::harness::run_truth::<($($t,)*), _, _>(
                concat!(module_path!(), "::", stringify!($name)),
                &$d(),
                |($($a,)*): ($($t,)*)| {
                    #[allow(unused_imports)]
                    use $crate::facade::x as m;
                    #[allow(unused_imports)]
                    use m::ext::*;
                    $xb
                },
                |($($a,)*): ($($t,)*)| {
                    #[allow(unused_imports)]
                    use $crate::facade::s as m;
                    #[allow(unused_imports)]
                    use m::ext::*;
                    $sb
                },
            );
        }
    };
    ($name:ident, || $body:expr) => {
        $crate::diff!($name, | | $body, $body);
    };
    ($name:ident, || $xb:expr, $sb:expr) => {
        $crate::diff!($name, | | $xb, $sb);
    };
    ($name:ident, |$($a:ident : $t:ty),*| $body:expr) => {
        $crate::diff!($name, |$($a: $t),*| $body, $body);
    };
    ($name:ident, pin_defect = $d:path, |$($a:ident : $t:ty),*| $body:expr) => {
        $crate::diff!($name, pin_defect = $d, |$($a: $t),*| $body, $body);
    };
    ($name:ident, pin_defect = $d:path, |$($a:ident : $t:ty),*| $xb:expr, $sb:expr) => {
        #[test]
        #[allow(unused_variables, unused_mut, clippy::redundant_closure_call)]
        fn $name() {
            $crate::harness::run_defect::<($($t,)*), _, _>(
                concat!(module_path!(), "::", stringify!($name)),
                &$d(),
                |($($a,)*): ($($t,)*)| {
                    #[allow(unused_imports)]
                    use $crate::facade::x as m;
                    #[allow(unused_imports)]
                    use m::ext::*;
                    $xb
                },
                |($($a,)*): ($($t,)*)| {
                    #[allow(unused_imports)]
                    use $crate::facade::s as m;
                    #[allow(unused_imports)]
                    use m::ext::*;
                    $sb
                },
            );
        }
    };
    ($name:ident, pin_defect = $d:path, shard = ($i:expr, $n:expr, $seed:literal), |$($a:ident : $t:ty),*| $body:expr) => {
        $crate::diff!($name, pin_defect = $d, shard = ($i, $n, $seed), |$($a: $t),*| $body, $body);
    };
    ($name:ident, pin_defect = $d:path, shard = ($i:expr, $n:expr, $seed:literal), |$($a:ident : $t:ty),*| $xb:expr, $sb:expr) => {
        #[test]
        #[allow(unused_variables, unused_mut, clippy::redundant_closure_call)]
        fn $name() {
            $crate::harness::run_defect_shard::<($($t,)*), _, _>(
                concat!(module_path!(), "::", stringify!($name)),
                concat!(module_path!(), "::", $seed),
                ($i, $n),
                &$d(),
                |($($a,)*): ($($t,)*)| {
                    #[allow(unused_imports)]
                    use $crate::facade::x as m;
                    #[allow(unused_imports)]
                    use m::ext::*;
                    $xb
                },
                |($($a,)*): ($($t,)*)| {
                    #[allow(unused_imports)]
                    use $crate::facade::s as m;
                    #[allow(unused_imports)]
                    use m::ext::*;
                    $sb
                },
            );
        }
    };
    ($name:ident, |$($a:ident : $t:ty),*| $xb:expr, $sb:expr) => {
        #[test]
        #[allow(unused_variables, unused_mut, clippy::redundant_closure_call)]
        fn $name() {
            $crate::harness::run::<($($t,)*), _, _>(
                concat!(module_path!(), "::", stringify!($name)),
                |($($a,)*): ($($t,)*)| {
                    #[allow(unused_imports)]
                    use $crate::facade::x as m;
                    #[allow(unused_imports)]
                    use m::ext::*;
                    $xb
                },
                |($($a,)*): ($($t,)*)| {
                    #[allow(unused_imports)]
                    use $crate::facade::s as m;
                    #[allow(unused_imports)]
                    use m::ext::*;
                    $sb
                },
            );
        }
    };
}
