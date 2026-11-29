// Written for solidcorex (docs/research/79-layer4-sketch-teeth-dxf.md §3.3, TE1; TE3 removed
// the generic forms' series, 79 §24).
//! The two functions an involute is written with, in `f64`:
//!
//! - [`inv`]`(a) = tan a - a`, the involute function of the pressure angle `a`;
//! - [`roll_angle`]`(u) = u - atan u`, how far an involute has turned from its start on the
//!   base circle when the length unwound is `u` base radii.
//!
//! Each is the closed form with [`fmath`]'s correctly rounded `tan` and `atan`, one
//! subtraction after. On `[1°, 50°]` that subtraction is exact (Sterbenz: `tan a` lies in
//! `[a, 2a]` there), so [`inv`] is within half an ulp of `tan a`, and the test measures it
//! against a double-double reference in ulps of the result.
//!
//! The pieces' generic evaluators write the same closed forms over their ring
//! ([`HubFlank`](crate::HubFlank) takes `u - atan2(u, 1)`, which over `f64` is [`roll_angle`]
//! bit for bit). TE1 took a series with a bounded tail over a range near zero, which keeps an
//! enclosure there narrow; TE3 measured that it does not pay for itself (79 §24) and removed it.

use scx_num::fmath;

/// `tan a - a`, the involute function of `a` (radians), with [`fmath::tan`].
#[must_use]
pub fn inv(a: f64) -> f64 {
    fmath::tan(a) - a
}

/// `u - atan u`, with [`fmath::atan`]: the angle an involute has turned through from its
/// start on the base circle when `u` base radii are unwound.
#[must_use]
pub fn roll_angle(u: f64) -> f64 {
    u - fmath::atan(u)
}
