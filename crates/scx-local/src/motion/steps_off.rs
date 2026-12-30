// Written for solidcorex. Apache-2.0.
//! Whether a move straight on takes a surface off itself: one rule for every caller that asks.

use scx_num::Resolution;
use scx_num::tol::least_apart_along;
use scx_surface::Surface;

use super::Motion;

impl Motion {
    /// Whether this move straight on takes `surface` off itself: by the resolution `res` or more
    /// (D190). It is read from the translation asked for and the direction the surface keeps, never
    /// from places. So it is one answer wherever the body stands: far out the rounding of a stored
    /// place can hide a step of the resolution, or make one of less.
    ///
    /// What counts is the part of the translation that moves the surface: along a plane's normal,
    /// square to a cylinder's axis, all of it for a cone, a sphere or a torus. That part is a rounded
    /// product, so on a leaning normal a step of exactly the resolution can come out a last digit under
    /// it. What is under by no more than the rounding of that product counts as at it
    /// ([`least_apart_along`] of the translation's own coordinates).
    ///
    /// `None` for a turn, an offset, and a spline or procedural surface: they are not judged here.
    #[must_use]
    pub fn steps_off(self, surface: &Surface, res: Resolution) -> Option<bool> {
        let t = self.translation()?;
        let by = [t.x.abs(), t.y.abs(), t.z.abs()];
        let (across, by) = match surface {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                (z * t.dot(z), by)
            }
            // The part square to the axis is a difference: each of its coordinates is rounded by all
            // of the translation.
            Surface::Cylinder(c) => {
                let z = c.frame().z().as_vec();
                (t - z * t.dot(z), [t.length(); 3])
            }
            Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => (t, by),
            _ => return None,
        };
        let step = across.length();
        Some(
            step >= res.zone().mm()
                || least_apart_along(res, across, by).is_some_and(|least| step >= least.mm()),
        )
    }
}
