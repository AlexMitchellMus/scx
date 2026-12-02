// Written for solidcorex. Apache-2.0.
//! [`IsoCurve`]: the constant-`u` or constant-`v` curve of a surface, `C(t) = S(uv(t))`,
//! evaluated from the surface without building a curve (research 86 IN3; the pin's
//! `curve::iso_curve`, upstream `SmIsoCurve`).
//!
//! | scx                          | pin                                              |
//! |------------------------------|--------------------------------------------------|
//! | [`IsoCurve::new`]            | `IsoCurve::new`, `from_surface` (clamped or not) |
//! | [`IsoCurve::point`]          | `evaluate_point`                                 |
//! | [`IsoCurve::jet`]            | `evaluate`                                       |
//! | [`IsoCurve::domain`]         | `natural_interval`                               |
//! | [`IsoCurve::knots`]          | `knots`                                          |
//! | [`IsoCurve::uv_line`]        | `create_uv_iso_line`                             |
//! | [`IsoCurve::on_surface`]     | (the iso curve as an [`AnyCurve`](crate::AnyCurve) arm)           |
//!
//! Differences from the pin, in scx idiom: the surface is shared (`Arc`), never copied; the
//! side at a knot line of the fixed coordinate is an [`Approach`] (the pin's `from_left`,
//! `Below`); the uv line runs from a zero varying origin along the varying coordinate, the
//! pin's own (WR-30) shape; `knots` reads a NURBS surface's knots only (an analytic kind's
//! pieces are its `to_nurbs` image's, which its caller builds over a box); the pin's
//! equality, database reader, type codes and continuity query (unported there) have no
//! counterpart. [`IsoCurve::on_surface`] gives the iso curve as a [`CurveOnSurface`], so it
//! joins [`AnyCurve`](crate::AnyCurve) as `OnSurface` with a line uv: no arm of its own.

use std::sync::Arc;

use scx_curve::{Curve2, Line2};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::jet::CurveJet;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;

use crate::{CurveOnSurface, Surface};

/// The constant-`u` (`fixed` is [`ParamAxis::U`]) or constant-`v` curve of a surface.
#[derive(Clone, Debug)]
pub struct IsoCurve {
    surface: Arc<Surface>,
    fixed: ParamAxis,
    at: f64,
    side: Approach,
}

impl IsoCurve {
    /// The curve of `surface` where the `fixed` coordinate is `at`, read from `side` where
    /// `at` is a knot line of the surface. `clamp` takes `at` into the surface's domain
    /// along `fixed` where that is bounded (the pin's `bClampInput`).
    #[must_use]
    pub fn new(
        surface: impl Into<Arc<Surface>>,
        fixed: ParamAxis,
        at: f64,
        side: Approach,
        clamp: bool,
    ) -> Self {
        let surface = surface.into();
        let mut at = at;
        if clamp {
            let d = surface.domain();
            let along = match fixed {
                ParamAxis::U => d.u,
                ParamAxis::V => d.v,
            };
            if let ParamDomain::Bounded(e) = along {
                at = at.clamp(e.min(), e.max());
            }
        }
        Self {
            surface,
            fixed,
            at,
            side,
        }
    }

    /// The surface.
    #[must_use]
    pub const fn surface(&self) -> &Arc<Surface> {
        &self.surface
    }

    /// The fixed coordinate.
    #[must_use]
    pub const fn fixed(&self) -> ParamAxis {
        self.fixed
    }

    /// The fixed coordinate's value.
    #[must_use]
    pub const fn at(&self) -> f64 {
        self.at
    }

    /// The side the fixed coordinate is read from at a knot line.
    #[must_use]
    pub const fn side(&self) -> Approach {
        self.side
    }

    /// The surface's parameter at curve parameter `t`.
    #[must_use]
    pub const fn uv(&self, t: f64) -> Point2 {
        match self.fixed {
            ParamAxis::U => Point2::new(self.at, t),
            ParamAxis::V => Point2::new(t, self.at),
        }
    }

    /// `S(uv(t))`.
    #[must_use]
    pub fn point(&self, t: f64) -> Point3 {
        self.surface.point(self.uv(t))
    }

    /// The point and the first `D` derivatives at `t`: the surface's partials along the
    /// varying coordinate, that coordinate read from `side` and the fixed one from the
    /// curve's own side.
    #[must_use]
    pub fn jet<const D: usize>(&self, t: f64, side: Approach) -> CurveJet<D> {
        let sides = match self.fixed {
            ParamAxis::U => [self.side, side],
            ParamAxis::V => [side, self.side],
        };
        let s = self.surface.jet::<D>(self.uv(t), sides);
        let nan = Vec3::splat(f64::NAN);
        let partial = |k: usize| match self.fixed {
            ParamAxis::U => s.get(0, k),
            ParamAxis::V => s.get(k, 0),
        };
        let p = partial(0).unwrap_or(nan);
        CurveJet {
            point: Point3::new(p.x, p.y, p.z),
            d: std::array::from_fn(|i| partial(i + 1).unwrap_or(nan)),
        }
    }

    /// The parameter's domain: the surface's along the varying coordinate.
    #[must_use]
    pub fn domain(&self) -> ParamDomain {
        let d = self.surface.domain();
        match self.fixed {
            ParamAxis::U => d.v,
            ParamAxis::V => d.u,
        }
    }

    /// The distinct knots of a NURBS surface along the varying coordinate with their
    /// multiplicities, those in `within` when given; `None` for an analytic kind.
    #[must_use]
    pub fn knots(&self, within: Option<Extent1d>) -> Option<Vec<(f64, usize)>> {
        let Surface::Nurbs(n) = &*self.surface else {
            return None;
        };
        let varying = match self.fixed {
            ParamAxis::U => ParamAxis::V,
            ParamAxis::V => ParamAxis::U,
        };
        let mut out: Vec<(f64, usize)> = Vec::new();
        for &k in n.knots(varying) {
            if within.is_some_and(|e| k < e.min() || k > e.max()) {
                continue;
            }
            match out.last_mut() {
                Some((last, m)) if *last == k => *m += 1,
                _ => out.push((k, 1)),
            }
        }
        Some(out)
    }

    /// The iso line in the surface's parameter plane, `uv(t)` for every `t`: the pin's
    /// `create_uv_iso_line`; `None` where `at` is not finite.
    #[must_use]
    pub fn uv_line(&self) -> Option<Line2> {
        let (o, d) = match self.fixed {
            ParamAxis::U => (Point2::new(self.at, 0.0), Vec2::new(0.0, 1.0)),
            ParamAxis::V => (Point2::new(0.0, self.at), Vec2::new(1.0, 0.0)),
        };
        Line2::new(o, d).ok()
    }

    /// The iso curve as a curve on its surface (a line uv), its points [`IsoCurve::point`]'s
    /// bit for bit; `None` where `at` is not finite.
    #[must_use]
    pub fn on_surface(&self) -> Option<CurveOnSurface> {
        Some(CurveOnSurface::new(
            Curve2::Line(self.uv_line()?),
            Arc::clone(&self.surface),
        ))
    }
}
