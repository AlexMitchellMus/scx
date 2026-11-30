// Written for solidcorex. Apache-2.0.
//! The bend's image of a slanted line on a cylinder about its axis: a helix, exactly
//! (research 86, task `FE5a`: the wrap core).
//!
//! A line in the plane `u = u0 > 0` of the bend's frame, running neither along the axis nor
//! round it, is `(u0, v0 + a s, w0 + b s)` with `a, b != 0`. The bend takes it to
//! `(u0 cos(v/d), u0 sin(v/d), w)`: the angle `theta = (v0 + a s) / d` and the height
//! `w0 + b s` are both affine in `s`, so the image is the helix of radius `u0` about the axis,
//! rising `2 pi d b / a` a turn. That is the wrap of a sketch line onto a cylinder when the
//! sketch plane is tangent to it (`u0 = d`), and the wrap raised or sunk to another radius
//! (`u0 != d`, an emboss's cap).
//!
//! No 3-D curve kind of `scx-curve` is a helix (it is not rational), so the image is a
//! curve on a surface ([`HelixImage::curve`]): the [`AngleLine2`] `(arcs(t), other + rate t)` on the cylinder, `t` the
//! angle in radians. That uv curve is the helix's pcurve on the cylinder the bend gives the
//! plane `u = u0` ([`VolumeMap::image`](crate::VolumeMap::image)'s rule, the same frame and
//! sense), so a body built from the image can keep its pcurve exact. A body's edge needs a
//! [`scx_curve::Curve`]; until a helix kind exists, the edge is a certified fit of this curve
//! (DF2's path), and this curve is what the fit is checked against.
//!
//! The axial line (`a = 0`) and the round line (`b = 0`) keep their own rules
//! ([`VolumeMap::image_curve`](crate::VolumeMap::image_curve): a line and a circle); this rule
//! gives `None` for them, and for a line not in a plane `u = u0`.

use std::f64::consts::PI;
use std::sync::Arc;

use scx_curve::{AngleAxis, AngleLine2, Curve2, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector3d::Point3;

use super::super::{ALIGNED, Bend, along_axis_over, frame_at, leans_within, norm};
use super::{CurveNot, CurveParam, line_local};
use crate::any_curve::CurveOnSurface;
use crate::{Cylinder, Surface};

/// The helix a bend makes of a slanted line: its cylinder, its uv line there, its span, and
/// its parameter against the line's.
#[derive(Clone, Debug, PartialEq)]
pub struct HelixImage {
    /// The cylinder about the bend's axis, radius `u0`, on the bend's frame.
    pub cylinder: Cylinder,
    /// The helix's uv line on [`HelixImage::cylinder`] (its pcurve there), `t` the angle in
    /// radians from the frame's x.
    pub uv: AngleLine2,
    /// The span, in the helix's parameter.
    pub over: Extent1d,
    /// The helix's parameter against the line's: `t = scale s + shift`, `scale = a / d`,
    /// `shift = v0 / d` (a negative scale runs the other way).
    pub param: CurveParam,
}

impl HelixImage {
    /// The helix as a curve on its cylinder.
    #[must_use]
    pub fn curve(&self) -> CurveOnSurface {
        CurveOnSurface::new(
            Curve2::AngleLine(self.uv),
            Arc::new(Surface::Cylinder(self.cylinder)),
        )
    }

    /// The point at the line's parameter `s`.
    #[must_use]
    pub fn at_source(&self, s: f64) -> Point3 {
        let (k, c) = self.param.parts();
        self.curve().point(k * s + c)
    }

    /// The rise along the cylinder's axis (in its own sense) per turn, signed.
    #[must_use]
    pub fn pitch(&self) -> f64 {
        2.0 * PI * self.uv.rate()
    }
}

impl Bend {
    /// The image of `line` over `over` when it lies in a plane `u = u0` of the bend's frame
    /// at a slant: the helix of radius `u0` about the axis, exact, on the cylinder of
    /// `sense` (the sense [`VolumeMap::image`](crate::VolumeMap::image) gives the plane by
    /// its normal: `Forward` where it points away from the axis). `None` where the line is
    /// not in such a plane, or runs along the axis or round it (the line and circle rules).
    ///
    /// # Errors
    ///
    /// [`CurveNot::BadSpan`] for a span not finite; [`CurveNot::MeetsAxis`] for `u0 <= 0`
    /// (the bend folds there); [`CurveNot::OutsideDomain`] where the span leaves
    /// `|v| <= pi d`.
    pub fn helix_image(
        &self,
        line: &Line,
        over: Extent1d,
        sense: Sense,
    ) -> Result<Option<HelixImage>, CurveNot> {
        if !(over.min().is_finite() && over.max().is_finite()) {
            return Err(CurveNot::BadSpan);
        }
        let (m, d) = (&self.frame, self.neutral);
        let (o, dir, n, scale) = line_local(m, line);
        let reach = norm(dir) * over.min().abs().max(over.max().abs());
        // In a plane `u = u0`, and neither along the axis nor round it.
        if !leans_within(n[0], reach, scale)
            || along_axis_over(n, 1, reach, scale)
            || along_axis_over(n, 2, reach, scale)
        {
            return Ok(None);
        }
        let [ou, ov, ow] = o;
        let [_, a, b] = dir;
        if ou <= ALIGNED * scale {
            return Err(CurveNot::MeetsAxis);
        }
        let (va, vb) = (ov + a * over.min(), ov + a * over.max());
        if va.abs().max(vb.abs()) > PI * d {
            return Err(CurveNot::OutsideDomain);
        }
        let param = CurveParam::Affine {
            scale: a / d,
            shift: ov / d,
        };
        let Some(image_over) = param.over(over) else {
            return Err(CurveNot::BadSpan);
        };
        // Height at angle t: w0 + b (t d - v0) / a. Reversed, the cylinder's height runs
        // down its frame's z.
        let k = sense.sign();
        let (other, rate) = (k * (ow - b * ov / a), k * (b * d / a));
        let Some(frame) = frame_at(m, [0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]) else {
            return Ok(None);
        };
        let Ok(cylinder) = Cylinder::new(frame, Length::from_mm(ou), sense) else {
            return Ok(None);
        };
        let Ok(uv) = AngleLine2::new(
            cylinder.arcs(),
            AngleAxis::U,
            0.0,
            Sense::Forward,
            other,
            rate,
        ) else {
            return Ok(None);
        };
        Ok(Some(HelixImage {
            cylinder,
            uv,
            over: image_over,
            param,
        }))
    }
}

#[cfg(test)]
mod tests;
