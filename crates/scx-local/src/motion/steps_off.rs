// Written for solidcorex. Apache-2.0.
//! Whether a move straight on takes a surface off itself: one rule for every caller that asks.

use scx_brep::Brep;
use scx_num::tol::least_apart_along;
use scx_surface::Surface;

use super::Motion;

/// The vertices read on one charge.
const VERTICES: usize = 64;

/// The least share of the resolution at which a step can still count as it: the rounding that
/// [`least_apart_along`] lets off is under a sixteenth.
const NEARLY: f64 = 15.0 / 16.0;

impl Motion {
    /// Whether this is a move straight on that takes `surface`, a face's of `body`, off itself: by
    /// the resolution or more (D190), or by less only through the rounding of the places it is drawn
    /// between ([`least_apart_along`]). It is read from the translation asked for, never from two
    /// stored places, whose rounding can hide such a step.
    ///
    /// What counts is the part of the translation that moves the surface: along a plane's normal,
    /// square to a cylinder's axis, all of it for a cone, a sphere or a torus. `false` for a turn, an
    /// offset, and a spline or procedural surface: they are not judged here.
    ///
    /// `pay` is told how many vertices are read next. Only a step just under the resolution reads any.
    ///
    /// # Errors
    ///
    /// `pay`'s, at once.
    pub fn steps_off<E>(
        self,
        surface: &Surface,
        body: &Brep,
        mut pay: impl FnMut(u64) -> Result<(), E>,
    ) -> Result<bool, E> {
        let Some(t) = self.translation() else {
            return Ok(false);
        };
        let (across, flat) = match surface {
            Surface::Plane(p) => {
                let z = p.frame().z().as_vec();
                (z * t.dot(z), true)
            }
            Surface::Cylinder(c) => {
                let z = c.frame().z().as_vec();
                (t - z * t.dot(z), false)
            }
            Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_) => (t, false),
            _ => return Ok(false),
        };
        let res = body.resolution();
        let (zone, step) = (res.zone().mm(), across.length());
        if step >= zone {
            return Ok(true);
        }
        if step < zone * NEARLY {
            return Ok(false);
        }
        let mut at = [0.0_f64; 3];
        let mut vertices = body.vertices();
        while vertices.len() > 0 {
            let some = vertices.by_ref().take(VERTICES);
            pay(some.len() as u64)?;
            for v in some {
                let p = v.point();
                for (a, c) in at.iter_mut().zip([p.x, p.y, p.z]) {
                    *a = a.max(c.abs());
                }
            }
        }
        for (a, c) in at.iter_mut().zip([t.x, t.y, t.z]) {
            *a += c.abs();
        }
        // The normal of a plane is its own; the way a curved surface goes is itself a difference,
        // rounded by all of the translation.
        if !flat {
            at = [at.into_iter().fold(0.0, f64::max); 3];
        }
        Ok(least_apart_along(res, across, at).is_some_and(|least| step >= least.mm()))
    }
}
