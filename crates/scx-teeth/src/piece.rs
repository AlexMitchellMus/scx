// Derived from solidcore `solidcore/crates/solidcore/src/teeth/involute.rs` at commit
// 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (none at the pin; its first module-doc paragraph, verbatim): Involute splines:
// the teeth of the shaft and the tooth spaces of its hub.
// Changes: `Flank::point`, `Fillet::point` and `HubFlank::point` became one evaluator each,
// generic over `Trig` (`CurveFn<2>`), so `f64` gives the point and `Ivl` or a jet gives its
// enclosure and derivatives; the hand-written `bend`, `held` and `off` enclosures and the
// `teeth::bound` series they used are gone with it. The fillet is written as
// `R(phi) (r + vc lam, -w lam)` (the pin's doc form) rather than through the point of the
// round, and its length is `sqrt(w^2 + vc^2)` rather than `hypot`; the hub flank's radius is
// `sqrt(L^2 + rb^2)` and its turn takes `roll_angle_over` (the series near the base circle).
// The pieces carry their parameter range as an `Extent1d` and no count of teeth.
//! The exact pieces of an involute tooth: [`Flank`], [`Fillet`] and [`HubFlank`], each a
//! [`CurveFn<2>`] evaluated with [`fmath`](scx_num::fmath) over any [`Trig`] ring.
//!
//! Each piece is defined by the doubles it stores: an enclosure over [`Ivl`](scx_num::interval::Ivl)
//! holds the true curve those doubles define. The upper piece of a tooth (or space) is
//! given; the lower is its mirror in the x axis.

use scx_num::extent1d::Extent1d;
use scx_num::trig::Trig;
use scx_nurbs::fit::CurveFn;

use crate::series::roll_angle_over;

/// `R(phi) (a, b)`.
fn turned<T: Trig>(phi: T, a: T, b: T) -> [T; 2] {
    let (sn, cs) = phi.sin_cos();
    [a * cs - b * sn, a * sn + b * cs]
}

/// The upper flank of an external tooth: the involute the rack's straight flank cuts, by the
/// height `v` above the line of rolling of the rack point that cuts it.
///
/// With `r` the pitch radius, `s` the tooth thickness on the pitch circle and `a` the pressure
/// angle, the point is `R(phi) (r + v, v cos a / sin a)`, `phi = (s/2 - v/(sin a cos a))/r`:
/// the rack point touches the tooth when its normal passes through the point of rolling
/// contact.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Flank {
    r: f64,
    s: f64,
    sin: f64,
    cos: f64,
    domain: Extent1d,
}

impl Flank {
    pub(crate) const fn new(r: f64, s: f64, sin: f64, cos: f64, domain: Extent1d) -> Self {
        Self {
            r,
            s,
            sin,
            cos,
            domain,
        }
    }

    /// The point at height `v` in the rack.
    #[must_use]
    pub fn point(&self, v: f64) -> [f64; 2] {
        self.eval(v)
    }

    /// The pitch radius.
    #[must_use]
    pub const fn pitch_radius(&self) -> f64 {
        self.r
    }

    /// The sine and cosine of the pressure angle, as stored.
    #[must_use]
    pub const fn sin_cos(&self) -> (f64, f64) {
        (self.sin, self.cos)
    }
}

impl CurveFn<2> for Flank {
    fn domain(&self) -> Extent1d {
        self.domain
    }

    fn breaks(&self) -> &[f64] {
        &[]
    }

    fn eval<T: Trig>(&self, v: T) -> [T; 2] {
        let (phi, a, b) = self.unturned(v);
        turned(phi, a, b)
    }
}

impl Flank {
    /// The point at height `v` as `R(phi) (a, b)`: `(phi, a, b)`.
    fn unturned<T: Trig>(&self, v: T) -> (T, T, T) {
        let l = T::lift;
        let phi = (l(self.s) * l(0.5) - v / (l(self.sin) * l(self.cos))) / l(self.r);
        let along = v * l(self.cos) / l(self.sin);
        (phi, l(self.r) + v, along)
    }

    /// The square of the radius and the polar angle of the point at height `v`, from the
    /// evaluator's own operations: `(a^2 + b^2, phi + atan2(b, a))`.
    pub(crate) fn polar<T: Trig>(&self, v: T) -> (T, T) {
        let (phi, a, b) = self.unturned(v);
        (a.sqr() + b.sqr(), phi + T::atan2(b, a))
    }

    /// The height at which the flank's radius squared is `q`, on the flank's side of the
    /// cusp: with `k = cos a / sin a`, the root of `(r + v)^2 + (v k)^2 = q` at or above
    /// `-r / (1 + k^2)`, `v = (sqrt(d) - r) / (1 + k^2)`, `d = (1 + k^2) q - k^2 r^2`. Returns
    /// `(d, v)`: a radius inside the cusp's has `d < 0`.
    pub(crate) fn height_at<T: Trig>(&self, q: T) -> (T, T) {
        let l = T::lift;
        let k2 = (l(self.cos) / l(self.sin)).sqr();
        let one_k2 = l(1.0) + k2;
        let r = l(self.r);
        let d = one_k2 * q - k2 * r.sqr();
        (d, (d.sqrt() - r) / one_k2)
    }
}

/// The upper root fillet of an external tooth: the trochoid the rack's tip round cuts, by the
/// angle of rolling `phi`.
///
/// With `r` the pitch radius, `(uc, vc)` the round's centre in the rack (along and across the
/// line of rolling, `vc < 0`) and `rho` its radius: `w = r phi - uc`,
/// `lam = 1 + rho / sqrt(w^2 + vc^2)`, and the point is `R(phi) (r + vc lam, -w lam)`, the point
/// of the round on the far side of its centre from the point of rolling contact.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Fillet {
    r: f64,
    uc: f64,
    vc: f64,
    rho: f64,
    domain: Extent1d,
}

impl Fillet {
    pub(crate) const fn new(r: f64, uc: f64, vc: f64, rho: f64, domain: Extent1d) -> Self {
        Self {
            r,
            uc,
            vc,
            rho,
            domain,
        }
    }

    /// The point at the angle of rolling `phi`.
    #[must_use]
    pub fn point(&self, phi: f64) -> [f64; 2] {
        self.eval(phi)
    }

    /// The round's centre in the rack, `(uc, vc)`, and its radius.
    #[must_use]
    pub const fn round(&self) -> ([f64; 2], f64) {
        ([self.uc, self.vc], self.rho)
    }
}

impl CurveFn<2> for Fillet {
    fn domain(&self) -> Extent1d {
        self.domain
    }

    fn breaks(&self) -> &[f64] {
        &[]
    }

    fn eval<T: Trig>(&self, phi: T) -> [T; 2] {
        let (a, b) = self.unturned(phi);
        turned(phi, a, b)
    }
}

impl Fillet {
    /// The point at `phi` as `R(phi) (a, b)`: `(a, b)`.
    fn unturned<T: Trig>(&self, phi: T) -> (T, T) {
        let l = T::lift;
        let w = l(self.r) * phi - l(self.uc);
        let len = (w.sqr() + l(self.vc).sqr()).sqrt();
        let lam = l(1.0) + l(self.rho) / len;
        (l(self.r) + l(self.vc) * lam, -(w * lam))
    }

    /// The square of the radius and the polar angle of the point at `phi`, from the
    /// evaluator's own operations: `(a^2 + b^2, phi + atan2(b, a))`.
    pub(crate) fn polar<T: Trig>(&self, phi: T) -> (T, T) {
        let (a, b) = self.unturned(phi);
        (a.sqr() + b.sqr(), phi + T::atan2(b, a))
    }
}

/// The upper flank of a hub's tooth space: the involute of the base circle, by the length `L`
/// unwound from it.
///
/// With `rb` the base radius and `c` half the angle the space would span on the base circle,
/// the point is `rho (cos psi, sin psi)`, `rho = sqrt(L^2 + rb^2)`,
/// `psi = c - (L/rb - atan(L/rb))`. Over a range near the base circle the turn takes the
/// series ([`crate::series`]), which keeps the enclosure as narrow as the point is still.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HubFlank {
    rb: f64,
    half_at_base: f64,
    domain: Extent1d,
}

impl HubFlank {
    pub(crate) const fn new(rb: f64, half_at_base: f64, domain: Extent1d) -> Self {
        Self {
            rb,
            half_at_base,
            domain,
        }
    }

    /// The point where the length `roll` is unwound.
    #[must_use]
    pub fn point(&self, roll: f64) -> [f64; 2] {
        self.eval(roll)
    }

    /// The base radius.
    #[must_use]
    pub const fn base_radius(&self) -> f64 {
        self.rb
    }

    /// Half the angle the space would span on the base circle.
    #[must_use]
    pub const fn half_at_base(&self) -> f64 {
        self.half_at_base
    }
}

impl CurveFn<2> for HubFlank {
    fn domain(&self) -> Extent1d {
        self.domain
    }

    fn breaks(&self) -> &[f64] {
        &[]
    }

    fn eval<T: Trig>(&self, roll: T) -> [T; 2] {
        let l = T::lift;
        let psi = l(self.half_at_base) - roll_angle_over(roll / l(self.rb));
        let rho = (roll.sqr() + l(self.rb).sqr()).sqrt();
        let (sn, cs) = psi.sin_cos();
        [rho * cs, rho * sn]
    }
}
