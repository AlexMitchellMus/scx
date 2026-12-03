// Written for solidcorex (88 "PF655 as built", the joints of a continued base). Apache-2.0.
//! Whether a partial steps across a knot line ([`scx_nurbs::step`]).

use crate::{Net, NurbsSurface, NurbsSurfaceError, ParamAxis, Result};

impl<const D: usize> NurbsSurface<D> {
    /// Whether a partial of order 1 to `N` along `axis` steps anywhere on the line `axis = t`:
    /// `false` where `t` is no inner knot, or one the surface is smooth across to rounding, as
    /// the knot [`Self::extended`] leaves at an old end. Decided on every line of the net
    /// ([`scx_nurbs::step`]). For choosing where to cut, never a premise of a bound.
    ///
    /// # Errors
    ///
    /// [`NurbsSurfaceError::Basis`], as [`Self::point`].
    pub fn steps<const N: usize>(&self, axis: ParamAxis, t: f64) -> Result<bool> {
        let basis = |cause| NurbsSurfaceError::Basis { axis, cause };
        let Some(across) = self.knot_vector(axis).across::<N>(t).map_err(basis)? else {
            return Ok(false);
        };
        let along = self.knot_vector(match axis {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        });
        let any = |value: &dyn Fn(usize, usize) -> Option<f64>, size: f64| {
            (0..along.point_count()).any(|j| {
                let at = |i| match axis {
                    ParamAxis::U => value(i, j),
                    ParamAxis::V => value(j, i),
                };
                across.steps(at, size, Some(along.held(j)))
            })
        };
        let points: &Net<[f64; D]> = self.weighted_points().unwrap_or_else(|| self.points());
        let size = largest(points.points().iter().flatten());
        Ok(
            (0..D).any(|k| any(&|i, j| points.get(i, j)?.get(k).copied(), size))
                || self
                    .weights()
                    .is_some_and(|w| any(&|i, j| w.get(i, j).copied(), largest(w.points()))),
        )
    }
}

fn largest<'a>(values: impl IntoIterator<Item = &'a f64>) -> f64 {
    values.into_iter().fold(0.0, |m, x| m.max(x.abs()))
}
