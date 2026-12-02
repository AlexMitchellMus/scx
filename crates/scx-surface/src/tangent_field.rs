// Written for solidcorex. Apache-2.0.
//! [`TangentField`]: the cross-boundary tangents of a surface boundary, blended from a start
//! vector to an end vector along a parameter-space curve and taken into the surface's tangent
//! plane there (research 86 IN3; the pin's `curve::tangent_field`, upstream `SmTangentField`,
//! which the pin makes only as a temporary of a corner blend).
//!
//! The value at `t` (the pin's `EvaluatePoint`): the stored start (end) vector within `1e-8`
//! of the start (end) of the interval; elsewhere, with `s` the normalised parameter and
//! `T = (1 + cos(pi s)) / 2` (zero slope at both ends, so the field has no twist there),
//! `v = T start + (1 - T) end` projected along the unit normal `n` of the surface at
//! `uv(t)`: `v - n (n . v)`.
//!
//! | scx                           | pin                                                  |
//! |-------------------------------|------------------------------------------------------|
//! | [`TangentField::new`]         | `TangentField::new` (the data constructor)           |
//! | [`TangentField::create`]      | `TangentField::create` (`SmTangentField::Create`)    |
//! | [`TangentField::value`]       | `evaluate_point`                                     |
//! | [`TangentField::jet`]         | `evaluate` (`num_derivs <= 1`)                       |
//! | [`TangentField::fit_jet`]     | `approximate_tangent_field`'s nonzero-tangent walk   |
//!
//! Differences from the pin, in scx idiom: the uv curve and the surface are shared, the
//! interval is given with the uv curve (scx's curves are unbounded); only the pin's one
//! supported direction kind (`Interpolate`) exists, so the type has no kind; the
//! derivative is the exact chain rule of the value (the normal's derivative from the
//! surface's second partials), where the pin takes a forward difference of step `1e-8`;
//! the pin's equality, database reader and type codes have no counterpart. The normal is
//! read from below in both directions, as the pin's (`Left`, `Left`).

use std::cmp::Ordering;
use std::sync::Arc;

use scx_curve::{Curve, Curve2};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::math::{EFF_ZERO, EFF_ZERO_SQ, PI};
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;

use crate::Surface;

/// The parameter distance from an end within which the field is the stored end vector.
const END_TOL: f64 = 1.0e-8;

/// A curve meeting the boundary at one end, whose tangent there is the field's end vector
/// ([`TangentField::create`]).
#[derive(Debug, Clone, Copy)]
pub struct CurveEnd<'c> {
    /// The curve.
    pub curve: &'c Curve,
    /// The parameter of the meeting point on `curve`.
    pub param: f64,
    /// The field's vector is minus the curve's tangent (the pin's `SM_OT_OPPOSITE`).
    pub opposite: bool,
}

/// Why [`TangentField::create`] or an evaluation gives no field.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum TangentFieldError {
    /// The start curve's point is this far from the boundary's start, past the tolerance.
    StartsApart {
        /// The gap.
        gap: f64,
    },
    /// The end curve's point is this far from the boundary's end, past the tolerance.
    EndsApart {
        /// The gap.
        gap: f64,
    },
    /// The interval is a point.
    Interval,
    /// The surface has no normal at the field's point.
    NoNormal,
}

/// A tangent field along `uv` over `over` on `surface` (module docs).
#[derive(Debug, Clone)]
pub struct TangentField {
    uv: Curve2,
    over: Extent1d,
    surface: Arc<Surface>,
    start: Vec3,
    end: Vec3,
}

impl TangentField {
    /// The field from `start` to `end` along `uv` over `over` on `surface`.
    ///
    /// # Errors
    ///
    /// [`TangentFieldError::Interval`] for an interval that is a point.
    pub fn new(
        uv: Curve2,
        over: Extent1d,
        surface: impl Into<Arc<Surface>>,
        start: Vec3,
        end: Vec3,
    ) -> Result<Self, TangentFieldError> {
        if over.min() >= over.max() {
            return Err(TangentFieldError::Interval);
        }
        Ok(Self {
            uv,
            over,
            surface: surface.into(),
            start,
            end,
        })
    }

    /// The field whose end vectors are the tangents of `start` and `end` (negated where
    /// `opposite`), whose points must lie within `tol` of the ends of `boundary` over
    /// `boundary_over`; the field runs along `uv` over the same interval.
    ///
    /// # Errors
    ///
    /// [`TangentFieldError::StartsApart`] or [`TangentFieldError::EndsApart`] when an end's
    /// point is past `tol` from the boundary's (a NaN gap too); those of [`TangentField::new`].
    pub fn create(
        tol: Length,
        boundary: &Curve,
        boundary_over: Extent1d,
        uv: Curve2,
        surface: impl Into<Arc<Surface>>,
        start: CurveEnd<'_>,
        end: CurveEnd<'_>,
    ) -> Result<Self, TangentFieldError> {
        let tol = tol.mm();
        let tangent = |e: &CurveEnd<'_>| {
            let j = e.curve.jet::<1>(e.param, Approach::Below);
            let [d] = j.d;
            (j.point, if e.opposite { -d } else { d })
        };
        let (p, s) = tangent(&start);
        let gap = p.distance(boundary.point(boundary_over.evaluate(0.0)));
        if !matches!(
            gap.partial_cmp(&tol),
            Some(Ordering::Less | Ordering::Equal)
        ) {
            return Err(TangentFieldError::StartsApart { gap });
        }
        let (p, e) = tangent(&end);
        let gap = p.distance(boundary.point(boundary_over.evaluate(1.0)));
        if !matches!(
            gap.partial_cmp(&tol),
            Some(Ordering::Less | Ordering::Equal)
        ) {
            return Err(TangentFieldError::EndsApart { gap });
        }
        Self::new(uv, boundary_over, surface, s, e)
    }

    /// The interval.
    #[must_use]
    pub const fn over(&self) -> Extent1d {
        self.over
    }

    /// The start vector.
    #[must_use]
    pub const fn start(&self) -> Vec3 {
        self.start
    }

    /// The end vector.
    #[must_use]
    pub const fn end(&self) -> Vec3 {
        self.end
    }

    /// The field's vector at `t`.
    ///
    /// # Errors
    ///
    /// [`TangentFieldError::NoNormal`] where the surface has no normal at `uv(t)`.
    pub fn value(&self, t: f64) -> Result<Vec3, TangentFieldError> {
        self.jet(t).map(|(v, _)| v)
    }

    /// The field's vector at `t` and its derivative in `t` (zero at the stored ends).
    ///
    /// # Errors
    ///
    /// [`TangentFieldError::NoNormal`] where the surface has no normal at `uv(t)`.
    pub fn jet(&self, t: f64) -> Result<(Vec3, Vec3), TangentFieldError> {
        let ivl = self.over;
        if t < ivl.min() + END_TOL + EFF_ZERO {
            return Ok((self.start, Vec3::splat(0.0)));
        }
        if t > ivl.max() - END_TOL - EFF_ZERO {
            return Ok((self.end, Vec3::splat(0.0)));
        }
        let len = ivl.max() - ivl.min();
        let a = (t - ivl.min()) / len * PI;
        let (sin, cos) = fmath::sin_cos(a);
        let blend = 0.5 * cos + 0.5;
        let blend_d = -0.5 * sin * PI / len;
        let v = self.start * blend + self.end * (1.0 - blend);
        let v_d = (self.start - self.end) * blend_d;
        let c = self.uv.jet::<1>(t, Approach::Below);
        let [uv_d] = c.d;
        let s = self
            .surface
            .jet::<2>(c.point, [Approach::Below, Approach::Below]);
        let part = |i: usize, j: usize| s.get(i, j).ok_or(TangentFieldError::NoNormal);
        let (su, sv) = (part(1, 0)?, part(0, 1)?);
        let (suu, suv, svv) = (part(2, 0)?, part(1, 1)?, part(0, 2)?);
        let big = su.cross(sv);
        let size = big.length();
        if !(size.is_finite() && size > 0.0) {
            return Err(TangentFieldError::NoNormal);
        }
        let n = big * (1.0 / size);
        // d(Su x Sv)/dt, and the unit normal's derivative: its part square to n over |N|.
        let su_d = suu * uv_d.x + suv * uv_d.y;
        let sv_d = suv * uv_d.x + svv * uv_d.y;
        let big_d = su_d.cross(sv) + su.cross(sv_d);
        let n_d = (big_d - n * n.dot(big_d)) * (1.0 / size);
        let value = v - n * n.dot(v);
        let deriv = v_d - n_d * n.dot(v) - n * (n_d.dot(v) + n.dot(v_d));
        Ok((value, deriv))
    }

    /// [`Self::jet`] at `t` as a Hermite fit of the field takes it at a break of the span
    /// from `t` to `toward` (the pin's `approximate_tangent_field`): where the derivative
    /// is nearly zero (at a stored end), the derivative is read instead at
    /// `t + step (toward - t)`, `step` from `1e-4` doubling up to `0.5`, until it is not;
    /// the vector stays the one at `t`.
    ///
    /// # Errors
    ///
    /// [`TangentFieldError::NoNormal`] where the surface has no normal at a point read.
    pub fn fit_jet(&self, t: f64, toward: f64) -> Result<(Vec3, Vec3), TangentFieldError> {
        let (value, mut deriv) = self.jet(t)?;
        let mut step = 1.0e-4;
        while deriv.length_squared() < EFF_ZERO_SQ * 1.0e5 && step <= 0.5 {
            deriv = self.jet(t + step * (toward - t))?.1;
            step *= 2.0;
        }
        Ok((value, deriv))
    }
}
