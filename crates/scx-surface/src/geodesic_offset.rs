// Written for solidcorex. Apache-2.0.
//! A curve on a surface offset along the surface (research 86 IN3; the pin's
//! `curve::geodesic_offset`, ported in its method): the curve whose points lie a given
//! geodesic distance from the curve, each reached by the geodesic that leaves the curve
//! square to it in the surface's tangent plane. A band of constant width on the surface, as a
//! chamfer's or a shoulder's boundary needs.
//!
//! The construction, every step the surface's own derivatives:
//! - Stations at even steps of the curve's interval asked, its ends included. At each, the
//!   curve's point dropped onto the surface (its foot `(u, v)`), the unit normal
//!   `n = S_u x S_v / |S_u x S_v|`, the curve's tangent taken into the tangent plane, and the
//!   direction square to it there, `w = n x t` ([`Side::Left`]) or `-w` ([`Side::Right`]).
//! - From the foot along `w`, the geodesic of length `distance`: in arc length,
//!   `[E F; F G] (u'', v'') = -(S_u . Q, S_v . Q)` with
//!   `Q = S_uu u'^2 + 2 S_uv u'v' + S_vv v'^2`, each derivative read on the pieces the geodesic
//!   runs into (a rational sphere's quarters differ at their knots), integrated by the
//!   classical fourth-order Runge-Kutta rule. The step count doubles from 16 until two
//!   successive end points lie within a tenth of the tolerance of each other (at most
//!   [`MAX_STEPS`]). A geodesic crosses a periodic surface's seam; one leaving the parameter
//!   box elsewhere is refused.
//! - The offset is the cubic B-spline interpolating the geodesics' end points at the stations'
//!   own parameters. It is measured at the middle of every span (the geodesic shot from the
//!   curve there against the spline's point there); while the worst is past the tolerance the
//!   stations double (from 17, at most [`MAX_STATIONS`]).
//!
//! What holds: at every station the offset passes through the geodesic's end (to the
//! integration's settling); between stations its distance from the shot ends is measured at
//! the span middles and returned ([`GeodesicOffset::worst`]). Measured, not proved: the result
//! is [`Basis::Sampled`] owing [`Owed::GeodesicOffset`].
//!
//! Differences from the pin, in scx idiom: typed errors; a [`Budget`] and a [`Stop`] for the
//! feet; a periodic direction is the kind's own period where the box spans it (a NURBS
//! surface's box is bounded, never wrapped, where the pin asks the surface whether it closes
//! over the box); the fit is scx's interpolation with free ends at the stations' parameters
//! (the pin's `ChordLength` method names the parameters it was given).

use std::sync::Arc;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, FitError, interpolate};
use scx_nurbs::{Approach, NurbsError};

use crate::{Inversion, Surface, SurfaceError};

/// The most Runge-Kutta steps along one geodesic.
pub const MAX_STEPS: usize = 4096;
/// The most stations along the curve.
pub const MAX_STATIONS: usize = 1025;
/// The stations the construction starts from.
const FIRST_STATIONS: usize = 17;
/// The steps the integration starts from.
const FIRST_STEPS: usize = 16;

/// Which side of a curve on a surface the offset lies on, about the surface's own normal
/// (`S_u x S_v`): to the left of the curve's direction of travel (`n x t`), or to the right.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Side {
    /// `n x t`.
    Left,
    /// `-(n x t)`.
    Right,
}

/// A curve offset along a surface ([`geodesic_offset`]).
#[derive(Clone, Debug)]
pub struct GeodesicOffset {
    /// The offset, a cubic B-spline on the curve's own parameters.
    pub curve: Curve,
    /// The largest distance found, at the middle of each span, between the offset and the end
    /// of the geodesic shot from the curve there.
    pub worst: Length,
    /// The stations the offset was built through.
    pub stations: usize,
    /// Always [`Basis::Sampled`] owing [`Owed::GeodesicOffset`]: `worst` is measured.
    pub basis: Basis,
}

/// Why [`geodesic_offset`] gives no offset.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub enum GeodesicOffsetError {
    /// The distance is not finite and positive.
    Distance,
    /// The tolerance is not finite and positive.
    Tolerance,
    /// The curve's interval is not finite and increasing.
    Interval,
    /// A station of the curve with no foot inside the surface's box.
    NoFoot,
    /// The surface is singular on the offset's way (`S_u x S_v` vanishes).
    Singular,
    /// The curve has no tangent along the surface at a station.
    NoTangent,
    /// A geodesic runs out of the surface's parameter box (not across a periodic seam).
    LeavesSurface,
    /// A geodesic's end did not settle within [`MAX_STEPS`] steps.
    NotSettled,
    /// The surface's search for a foot (budget, stop, a defect).
    Surface(SurfaceError),
    /// The interpolation of the ends.
    Fit(FitError),
    /// The interpolant's curve.
    Nurbs(NurbsError),
}

impl From<SurfaceError> for GeodesicOffsetError {
    fn from(e: SurfaceError) -> Self {
        Self::Surface(e)
    }
}

/// `curve` over `interval` offset `distance` along `surface` (over its parameter box
/// `domain`) to `side`, within `tolerance` where the measure allows (module notes).
///
/// # Errors
///
/// [`GeodesicOffsetError`]: a distance or a tolerance not finite and positive, an interval
/// not finite and increasing, a station with no foot or where the surface is singular, a
/// curve with no tangent at a station, a geodesic leaving the box, one that does not settle,
/// and the feet's and the fit's errors.
#[allow(clippy::too_many_arguments)] // the pin's inputs, plus the budget and the stop
pub fn geodesic_offset(
    surface: &Surface,
    domain: &Extent2d,
    curve: &Curve,
    interval: Extent1d,
    distance: Length,
    side: Side,
    tolerance: Length,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<GeodesicOffset, GeodesicOffsetError> {
    let (distance, tolerance) = (distance.mm(), tolerance.mm());
    if !(distance.is_finite() && distance > 0.0) {
        return Err(GeodesicOffsetError::Distance);
    }
    if !(tolerance.is_finite() && tolerance > 0.0) {
        return Err(GeodesicOffsetError::Tolerance);
    }
    let ivl = interval;
    if !(ivl.min().is_finite() && ivl.max().is_finite() && ivl.min() < ivl.max()) {
        return Err(GeodesicOffsetError::Interval);
    }
    let kinds = surface.domain();
    let period = |d: ParamDomain, side: Extent1d| match d {
        ParamDomain::Periodic { period, .. }
            if (side.length() - period).abs() <= 8.0 * f64::EPSILON * period =>
        {
            side.length()
        }
        _ => 0.0,
    };
    let mut shoot = Shoot {
        surface,
        domain,
        periods: (
            period(kinds.u, domain.x_interval()),
            period(kinds.v, domain.y_interval()),
        ),
        curve,
        distance,
        side,
        settle: tolerance * 0.1,
        budget,
        stop,
    };
    let mut count = FIRST_STATIONS;
    loop {
        let steps = count - 1;
        #[allow(clippy::cast_precision_loss)] // at most MAX_STATIONS
        let at = |i: usize| ivl.evaluate(i as f64 / steps as f64);
        let params: Vec<f64> = (0..count).map(at).collect();
        let mut ends = Vec::with_capacity(count);
        for &t in &params {
            ends.push(shoot.end_at(t)?.to_array());
        }
        let fit = interpolate(&ends, &params, 3, &End::Point, &End::Point)
            .map_err(GeodesicOffsetError::Fit)?
            .into_curve()
            .map_err(GeodesicOffsetError::Nurbs)?;
        let fit = Curve::Nurbs(Arc::new(fit));
        let mut worst = 0.0_f64;
        for (a, b) in params.iter().zip(params.iter().skip(1)) {
            let mid = 0.5 * (a + b);
            let truth = shoot.end_at(mid)?;
            worst = worst.max(fit.point(mid).distance(truth));
        }
        if worst <= tolerance || count >= MAX_STATIONS {
            return Ok(GeodesicOffset {
                curve: fit,
                worst: Length::from_mm(worst),
                stations: count,
                basis: Basis::Sampled {
                    owed: Owed::GeodesicOffset,
                },
            });
        }
        count = (2 * count - 1).min(MAX_STATIONS);
    }
}

/// One offset's geodesics: what each shot needs.
struct Shoot<'a> {
    surface: &'a Surface,
    domain: &'a Extent2d,
    /// The surface's period along u and v over `domain` (0: not periodic).
    periods: (f64, f64),
    curve: &'a Curve,
    distance: f64,
    side: Side,
    /// How close two successive end points must lie for the integration to have settled.
    settle: f64,
    budget: &'a mut Budget,
    stop: &'a Stop,
}

/// The surface's derivatives to second order at a point.
struct Derivs {
    p: Point3,
    su: Vec3,
    sv: Vec3,
    suu: Vec3,
    suv: Vec3,
    svv: Vec3,
}

impl Derivs {
    /// `E G - F^2`, refused where not positive (NaN included).
    fn det(&self) -> Result<(f64, f64, f64, f64), GeodesicOffsetError> {
        let (e, f, g) = (
            self.su.dot(self.su),
            self.su.dot(self.sv),
            self.sv.dot(self.sv),
        );
        let det = e * g - f * f;
        if det > 0.0 {
            Ok((e, f, g, det))
        } else {
            Err(GeodesicOffsetError::Singular)
        }
    }
}

impl Shoot<'_> {
    /// `uv` taken into the parameter box, across a periodic surface's seam where it runs over
    /// one; refused where it lies outside the box.
    fn inside(&self, uv: Point2) -> Result<Point2, GeodesicOffsetError> {
        let (inside, at) =
            self.domain
                .contains_periodic_point(uv, self.periods.0, self.periods.1, 0.0);
        if inside {
            Ok(at)
        } else {
            Err(GeodesicOffsetError::LeavesSurface)
        }
    }

    /// The derivatives at `uv`, read on the pieces a line moving along `(a, b)` runs into.
    fn derivs(&self, uv: Point2, (a, b): (f64, f64)) -> Result<Derivs, GeodesicOffsetError> {
        let side = |d: f64| {
            if d < 0.0 {
                Approach::Below
            } else {
                Approach::Above
            }
        };
        let jet = self.surface.jet::<2>(uv, [side(a), side(b)]);
        let at = |i: usize, j: usize| -> Result<Vec3, GeodesicOffsetError> {
            jet.get(i, j)
                .filter(|v| v.x.is_finite() && v.y.is_finite() && v.z.is_finite())
                .ok_or(GeodesicOffsetError::Singular)
        };
        let p = at(0, 0)?;
        Ok(Derivs {
            p: Point3::new(p.x, p.y, p.z),
            su: at(1, 0)?,
            sv: at(0, 1)?,
            suu: at(2, 0)?,
            suv: at(1, 1)?,
            svv: at(0, 2)?,
        })
    }

    /// The parameter direction `(a, b)` with `S_u a + S_v b = w`, by its normal equations.
    fn parameter_direction(d: &Derivs, w: Vec3) -> Result<(f64, f64), GeodesicOffsetError> {
        let (e, f, g, det) = d.det()?;
        let (wu, wv) = (w.dot(d.su), w.dot(d.sv));
        Ok(((g * wu - f * wv) / det, (e * wv - f * wu) / det))
    }

    /// The geodesic equation's right-hand side at state `(u, v, a, b)`: `(a, b, a', b')`.
    fn rate(&self, s: [f64; 4]) -> Result<[f64; 4], GeodesicOffsetError> {
        let [u, v, a, b] = s;
        let d = self.derivs(self.inside(Point2::new(u, v))?, (a, b))?;
        let q = d.suu * (a * a) + d.suv * (2.0 * a * b) + d.svv * (b * b);
        let (e, f, g, det) = d.det()?;
        let (ru, rv) = (-d.su.dot(q), -d.sv.dot(q));
        Ok([a, b, (g * ru - f * rv) / det, (e * rv - f * ru) / det])
    }

    /// The end of the geodesic of length `distance` from state `start` in `steps` equal steps
    /// of the classical Runge-Kutta rule.
    fn integrate(&self, start: [f64; 4], steps: usize) -> Result<Point2, GeodesicOffsetError> {
        #[allow(clippy::cast_precision_loss)] // at most MAX_STEPS
        let h = self.distance / steps as f64;
        let add = |s: [f64; 4], r: [f64; 4], f: f64| {
            let mut out = s;
            for (x, r) in out.iter_mut().zip(r) {
                *x += r * f;
            }
            out
        };
        let mut s = start;
        for _ in 0..steps {
            let k1 = self.rate(s)?;
            let k2 = self.rate(add(s, k1, 0.5 * h))?;
            let k3 = self.rate(add(s, k2, 0.5 * h))?;
            let k4 = self.rate(add(s, k3, h))?;
            let mut next = s;
            for (((x, a), (b, c)), d) in next.iter_mut().zip(k1).zip(k2.into_iter().zip(k3)).zip(k4)
            {
                *x += h / 6.0 * (a + 2.0 * b + 2.0 * c + d);
            }
            s = next;
        }
        let [u, v, _, _] = s;
        self.inside(Point2::new(u, v))
    }

    /// The end of the geodesic of length `distance` leaving the curve at its parameter `t`,
    /// square to it, to the side asked.
    fn end_at(&mut self, t: f64) -> Result<Point3, GeodesicOffsetError> {
        let c = self.curve.jet::<1>(t, Approach::Above);
        let (p, [tangent]) = (c.point, c.d);
        let foot = match self
            .surface
            .invert(p, None, Some(self.domain), self.budget, self.stop)?
        {
            Inversion::Inside(f) => f.at,
            Inversion::Outside(_) => return Err(GeodesicOffsetError::NoFoot),
        };
        let d = self.derivs(foot, (0.0, 0.0))?;
        let n: Vec3 =
            d.su.cross(d.sv)
                .normalized()
                .ok_or(GeodesicOffsetError::Singular)?
                .into();
        let across: Vec3 = n
            .cross(tangent - n * tangent.dot(n))
            .normalized()
            .ok_or(GeodesicOffsetError::NoTangent)?
            .into();
        let w = match self.side {
            Side::Left => across,
            Side::Right => -across,
        };
        let (a, b) = Self::parameter_direction(&d, w)?;
        let start = [foot.x, foot.y, a, b];
        let mut steps = FIRST_STEPS;
        let mut last = self.derivs(self.integrate(start, steps)?, (0.0, 0.0))?.p;
        while steps < MAX_STEPS {
            steps *= 2;
            let next = self.derivs(self.integrate(start, steps)?, (0.0, 0.0))?.p;
            if next.distance(last) <= self.settle {
                return Ok(next);
            }
            last = next;
        }
        Err(GeodesicOffsetError::NotSettled)
    }
}
