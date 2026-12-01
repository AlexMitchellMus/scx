// Written for solidcorex. Apache-2.0.
//! The blend's rails as certified cubic pieces (row BL6): what the trace marches with.
//!
//! A rail is the path of one foot in its support's uv, by spine parameter. Between two
//! stations at `a` and `b` (`h = b - a`) the trace stores, per unknown of
//! `x = (u1, v1, u2, v2)`, the cubic Hermite interpolant of the feet's parameters, as a
//! cubic Bézier: `x(a)`, `x(a) + h x'(a) / 3`, `x(b) - h x'(b) / 3`, `x(b)`. Its certificate
//! is the net's (row BL3) read one level down:
//!
//! 1. At each end, Krawczyk's test at the point `t` and the station's series give `x` and
//!    `x'` enclosed ([`Blend::rail_knot`]); the stored values are the station's `f64` root
//!    and the middle of the enclosed derivative.
//! 2. Over `[a, b]`, Krawczyk's test with the spine enclosed over the span proves a box `X`
//!    holding the only root at every `t` of it, and the series gives `x_4` (the fourth
//!    derivative over 24) enclosed over `X` and the span.
//! 3. The Hermite remainder `|x - H| <= h^4 / 16 |x_4|`, and the stored Bézier coefficients
//!    against the exact Hermite data's (enclosed from the ends), bound the stored rail's
//!    distance from the exact foot's parameters at every `t`, per unknown.
//! 4. Both ends' proved boxes lie in `X`, so the root `X` holds is the one each end's station
//!    proved: the span cannot pass to another branch of the system between its ends.
//! 5. The partials enclosed over `X` widened by that distance turn it into a distance in
//!    space: the stored rail's point is within [`RailSpan::bound`] of the exact foot.
//!
//! Nothing here retries. A span whose certificate is not reached is a typed
//! [`RailError`]; a span whose bound is over a caller's tolerance is still a certified span,
//! and the caller decides what to do with the bound (R16).

// `!(x < bound)` is the test that refutes a NaN too.
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use core::fmt;
use std::sync::Arc;

use scx_curve::Curve2;
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::trig::Ranged;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::ParamAxis;

use super::net::{K, feet_coefficients};
use super::station::{self, Over};
use super::{Blend, Station, StationError, TangentClose};
use crate::patch::Patch;

/// How far past each end, as a fraction of the span, the span's box is proved: the end
/// stations' boxes are proved at their own `t` with the spine there rounded outward, so a
/// box over exactly the span can miss them by a rounding (the branch test is containment).
const MARGIN: f64 = 1.0 / 1_048_576.0;

/// The length of the span about a knot whose box test's contraction gives
/// [`RailKnot::rate`].
const PROBE: f64 = 1.0 / 1024.0;

/// A span's box radius for a component whose feet reach `reach` from the box's middle `m`:
/// twice the reach, and a rounding more. The centred first sum spans about the reach, so
/// the test passes while the contraction over the box stays well below a half; a component
/// that does not move keeps a box of a few roundings, widened by the test where it pokes
/// out.
fn sweep(reach: f64, m: f64) -> f64 {
    2.0 * reach + 1e-12 * (1.0 + m.abs())
}

/// A rail's end at one station: the station, the feet's parameters and their derivative
/// along `t` as stored, both enclosed, and the fourth coefficient's size there (the step
/// rule reads it).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RailKnot {
    station: Station,
    dx: [f64; 4],
    xe: [Ivl; 4],
    dxe: [Ivl; 4],
    fourth: [f64; 4],
    rate: f64,
    probe_met_knot_line: bool,
}

impl RailKnot {
    /// The station.
    #[must_use]
    pub const fn station(&self) -> &Station {
        &self.station
    }

    /// The spine parameter.
    #[must_use]
    pub const fn t(&self) -> f64 {
        self.station.t()
    }

    /// The feet's parameters as stored: `u1, v1, u2, v2`.
    #[must_use]
    pub fn x(&self) -> [f64; 4] {
        station_x(&self.station)
    }

    /// The feet's parameters' derivatives along `t`, as stored.
    #[must_use]
    pub const fn velocity(&self) -> [f64; 4] {
        self.dx
    }

    /// An upper bound on `|x_4|` per unknown at this station (the fourth derivative over
    /// 24): the Hermite remainder's factor, from which a caller sizes the next span.
    #[must_use]
    pub const fn fourth(&self) -> [f64; 4] {
        self.fourth
    }

    /// How fast the contraction of a span's box test grows with the span's length from
    /// this knot: Krawczyk's `||I - C F'||` over a short span about the knot, on the box its
    /// feet sweep, over the span's length. A span of length `h` has a contraction of about
    /// `h` times this, and its test passes only below 1 (the step rule reads it).
    #[must_use]
    pub const fn rate(&self) -> f64 {
        self.rate
    }

    /// Why [`RailKnot::rate`] is infinite where its probe (a span of [`PROBE`] about the
    /// knot) met a NURBS support's interior knot line: [`RailError::KnotLine`] over the
    /// probe. The step rule then gives no step from this knot, and the cause is the knot
    /// line, not an empty span (research 80, `BL45`). `None` where the probe met none.
    #[must_use]
    pub fn rate_knot_line(&self) -> Option<RailError> {
        let t = self.t();
        self.probe_met_knot_line.then_some(RailError::KnotLine {
            t: [t - 0.5 * PROBE, t + 0.5 * PROBE],
        })
    }

    /// The stored rails' points at `t` between the knots `a` and `b` (the cubic Hermite
    /// interpolant; outside `[a, b]` its extension).
    #[must_use]
    pub fn between(a: &Self, b: &Self, t: f64) -> [Point2; 2] {
        let x = hermite(a, b, t);
        let [u1, v1, u2, v2] = x;
        [Point2::new(u1, v1), Point2::new(u2, v2)]
    }

    /// The rails' points `h` along `t` from this knot by its velocity (the first-order
    /// prediction a march seeds the next station with).
    #[must_use]
    pub fn ahead(&self, h: f64) -> [Point2; 2] {
        let x = self.x();
        let p: [f64; 4] = core::array::from_fn(|i| at4(x, i) + h * at4(self.dx, i));
        let [u1, v1, u2, v2] = p;
        [Point2::new(u1, v1), Point2::new(u2, v2)]
    }
}

/// One certified span of both rails (module docs).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RailSpan {
    t: [f64; 2],
    controls: [[Point2; 4]; 2],
    cells: [Extent2d; 2],
    deviation: [f64; 4],
    bound: [f64; 2],
}

impl RailSpan {
    /// The span's spine parameters, start and end.
    #[must_use]
    pub const fn t(&self) -> [f64; 2] {
        self.t
    }

    /// Each rail's cubic Bézier control points in its support's uv.
    #[must_use]
    pub const fn controls(&self) -> [[Point2; 4]; 2] {
        self.controls
    }

    /// Per rail, a uv box holding both the exact foot's parameters and the stored rail over
    /// the span.
    #[must_use]
    pub const fn cells(&self) -> [Extent2d; 2] {
        self.cells
    }

    /// Per unknown (`u1, v1, u2, v2`), a certified upper bound on the stored rail's distance
    /// from the exact foot's parameter at every `t` of the span.
    #[must_use]
    pub const fn deviation(&self) -> [f64; 4] {
        self.deviation
    }

    /// Per rail, a certified upper bound on the distance in space from the stored rail's
    /// point to the exact foot at every `t` of the span.
    #[must_use]
    pub const fn bound(&self) -> [f64; 2] {
        self.bound
    }
}

/// One rail's motion over part of a span ([`Blend::rail_sweep`]): boxes holding the exact
/// foot's parameters and their derivatives along the spine parameter, at every `t` of it.
/// An interval Newton step on a function of the foot reads both (row `BL7a`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RailSweep {
    uv: [Ivl; 2],
    slope: [Ivl; 2],
}

impl RailSweep {
    /// The foot's parameters `u, v`, enclosed.
    #[must_use]
    pub const fn uv(&self) -> [Ivl; 2] {
        self.uv
    }

    /// Their derivatives `du/dt, dv/dt`, enclosed.
    #[must_use]
    pub const fn slope(&self) -> [Ivl; 2] {
        self.slope
    }
}

/// Why a rail knot or span is not certified.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum RailError {
    /// The span's ends are not in increasing order of spine parameter, or not finite.
    Order {
        /// The span's parameters as given.
        t: [f64; 2],
    },
    /// Krawczyk's test over the span (or at the knot) does not prove a box.
    NoBox {
        /// The span's parameters (a knot's twice).
        t: [f64; 2],
    },
    /// A NURBS support's knot line meets the feet's parameters over the span: the series is
    /// read one polynomial piece at a time.
    KnotLine {
        /// The span's parameters.
        t: [f64; 2],
    },
    /// The station's series is not enclosed (its Jacobian not invertible over the box).
    NoSeries {
        /// The span's parameters.
        t: [f64; 2],
    },
    /// An end's proved box does not lie in the span's: the span may pass to another root of
    /// the station's system between its ends.
    Branch {
        /// The span's parameters.
        t: [f64; 2],
    },
    /// A tangent end's closing piece ([`Blend::tangent_close`]) does not hold its balls
    /// within the tolerance of tangent to both supports: the end is not where the supports
    /// meet tangentially, or the gap to it is too long to close straight.
    Open {
        /// The piece's parameters, start and end in increasing order.
        t: [f64; 2],
        /// The bound on the offset points' distance over the first cell, cut as often as
        /// allowed, that stays above the tolerance (infinite where it has none).
        gap: f64,
    },
}

impl RailError {
    /// The cause's kind (research 62 §10).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::Order { .. } => ErrorKind::Refused,
            _ => ErrorKind::Unsupported,
        }
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::Order { .. } => "rail_order",
            Self::NoBox { .. } => "rail_no_box",
            Self::KnotLine { .. } => "rail_knot_line",
            Self::NoSeries { .. } => "rail_no_series",
            Self::Branch { .. } => "rail_branch",
            Self::Open { .. } => "rail_tangent_open",
        }
    }
}

impl fmt::Display for RailError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let span = |f: &mut fmt::Formatter<'_>, t: &[f64; 2], what: &str| {
            let [a, b] = t;
            write!(f, "the rails over t in [{a}, {b}]: {what}")
        };
        match self {
            Self::Order { t } => span(f, t, "the ends are not increasing and finite"),
            Self::NoBox { t } => span(f, t, "Krawczyk's test proves no box"),
            Self::KnotLine { t } => span(f, t, "a NURBS support's knot line is crossed"),
            Self::NoSeries { t } => span(f, t, "the station's series is not enclosed"),
            Self::Branch { t } => span(f, t, "an end's root is not the span's"),
            Self::Open { t, gap } => span(
                f,
                t,
                &format!("the closing piece's balls stand {gap} off tangent to both supports"),
            ),
        }
    }
}

impl std::error::Error for RailError {}

fn at4<T: Copy + Default>(x: [T; 4], i: usize) -> T {
    x.get(i).copied().unwrap_or_default()
}

/// A knot line of one support's NURBS surface, which a rail may cross: the support (`0`
/// or `1`), the parameter it fixes and its value. A support's patches are read one
/// polynomial piece at a time, so a rail crossing a line `C0` (or of any continuity) needs
/// its crossing proved across both pieces ([`Blend::knot_crossing`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KnotLine {
    /// The support whose surface the line is on.
    pub support: usize,
    /// The parameter the line fixes: `U` for the line `u = knot`.
    pub axis: ParamAxis,
    /// The knot.
    pub knot: f64,
}

/// Where the rails cross a [`KnotLine`], proved by Krawczyk's test on the pinned system
/// (research 80, `BL45b`, `BL45c`): the station's equations with the line's support's
/// foot held on the line, unknowns the spine parameter and the three other feet's
/// parameters. That support's jets there are the hull of its two pieces' (its normal
/// narrowed to the arc between theirs), so the boxes hold every crossing of every surface
/// between the pieces: one point where the line is smooth, and across a `C0` line the
/// short run of stations whose foot rests on the crease.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KnotCrossing {
    /// The crossing's spine parameters.
    pub t: Ivl,
    /// The feet's parameters `u1, v1, u2, v2` there, the line's the knot exactly.
    pub x: [Ivl; 4],
}

impl Blend {
    /// The rails' crossing of `line` near the station `s` ([`KnotCrossing`]): Newton's
    /// root of the pinned system from `s`, then Krawczyk's test about it.
    ///
    /// # Errors
    ///
    /// [`RailError::KnotLine`] where a box the test tried met another knot line, and
    /// [`RailError::NoBox`] where the support is not `0` or `1`, Newton does not
    /// converge, or the test does not prove a box (the foot rests on the line for a run
    /// too long for one box, as on a sharp convex crease); both at `s`'s parameter.
    pub fn knot_crossing(&self, line: KnotLine, s: &Station) -> Result<KnotCrossing, RailError> {
        let t = s.t();
        if line.support > 1 || !line.knot.is_finite() {
            return Err(RailError::NoBox { t: [t, t] });
        }
        station::pinned_over(self, line, t, station_x(s)).map_err(|miss| match miss {
            station::Miss::KnotLine => RailError::KnotLine { t: [t, t] },
            station::Miss::NoBox => RailError::NoBox { t: [t, t] },
        })
    }
}

fn station_x(s: &Station) -> [f64; 4] {
    let [p, q] = s.uv();
    [p.x, p.y, q.x, q.y]
}

/// The cubic Hermite interpolant of the stored data at `t`.
fn hermite(a: &RailKnot, b: &RailKnot, t: f64) -> [f64; 4] {
    let h = b.t() - a.t();
    let s = (t - a.t()) / h;
    let (s2, s3) = (s * s, s * s * s);
    let h00 = 2.0 * s3 - 3.0 * s2 + 1.0;
    let h10 = s3 - 2.0 * s2 + s;
    let h01 = -2.0 * s3 + 3.0 * s2;
    let h11 = s3 - s2;
    let (xa, xb) = (a.x(), b.x());
    core::array::from_fn(|i| {
        h00 * at4(xa, i) + h10 * h * at4(a.dx, i) + h01 * at4(xb, i) + h11 * h * at4(b.dx, i)
    })
}

/// Whether `inner` lies in `outer`, every component.
fn within(inner: [Ivl; 4], outer: [Ivl; 4]) -> bool {
    inner
        .iter()
        .zip(&outer)
        .all(|(i, o)| o.lo <= i.lo && i.hi <= o.hi)
}

impl Blend {
    /// The station at `t` with Newton started at `seed` (each support's uv) in place of the
    /// rails' points (the trace seeds from the rail it is building).
    ///
    /// # Errors
    ///
    /// As [`Blend::station_in`].
    pub fn station_from(&self, t: f64, seed: [Point2; 2]) -> Result<Station, StationError> {
        let [p, q] = seed;
        station::solve_from(self, t, [p.x, p.y, q.x, q.y])
    }

    /// The rail's end at the station `s`: the feet's parameters and their derivative along
    /// `t`, enclosed from the station's series at the point (module docs, step 1).
    ///
    /// # Errors
    ///
    /// [`RailError::NoBox`] or [`RailError::NoSeries`] where the series at the point is not
    /// reached; [`RailError::KnotLine`] where the proof's box met a NURBS support's interior
    /// knot line.
    pub fn rail_knot(&self, s: &Station) -> Result<RailKnot, RailError> {
        let t = s.t();
        let x = station_x(s);
        let ts = Ivl::from(t);
        let ov = station::over_met(self, ts, x).map_err(|miss| match miss {
            station::Miss::KnotLine => RailError::KnotLine { t: [t, t] },
            station::Miss::NoBox => RailError::NoBox { t: [t, t] },
        })?;
        let c = feet_coefficients(self, ts, x, &ov).ok_or(RailError::NoSeries { t: [t, t] })?;
        let coef = |i: usize, k: usize| -> Ivl {
            c.get(i)
                .and_then(|r| r.get(k))
                .copied()
                .unwrap_or_else(Ivl::whole)
        };
        let xe: [Ivl; 4] = core::array::from_fn(|i| coef(i, 0));
        let dxe: [Ivl; 4] = core::array::from_fn(|i| coef(i, 1));
        let fourth: [f64; 4] = core::array::from_fn(|i| coef(i, K - 1).mag());
        let finite =
            xe.iter().chain(&dxe).all(|v| v.is_finite()) && fourth.iter().all(|v| v.is_finite());
        if !finite {
            return Err(RailError::NoSeries { t: [t, t] });
        }
        let dx = dxe.map(Ivl::mid);
        let probe = Ivl::new(t - 0.5 * PROBE, t + 0.5 * PROBE);
        let radius: [f64; 4] =
            core::array::from_fn(|i| sweep(0.5 * PROBE * at4(dx, i).abs(), at4(x, i)));
        let contraction = station::contraction_over(self, probe, x, radius);
        let rate = contraction.map_or(f64::INFINITY, |q| q / PROBE);
        Ok(RailKnot {
            station: *s,
            dx,
            rate,
            probe_met_knot_line: contraction == Err(station::Miss::KnotLine),
            xe,
            dxe,
            fourth,
        })
    }

    /// The certified span of both rails between the knots `a` and `b` (module docs).
    ///
    /// # Errors
    ///
    /// [`RailError::Order`] unless `a.t() < b.t()`; [`RailError::NoBox`],
    /// [`RailError::KnotLine`], [`RailError::NoSeries`] or [`RailError::Branch`] where the
    /// certificate is not reached.
    pub fn rail_span(&self, a: &RailKnot, b: &RailKnot) -> Result<RailSpan, RailError> {
        let t = [a.t(), b.t()];
        if !(a.t() < b.t() && b.t().is_finite() && a.t().is_finite()) {
            return Err(RailError::Order { t });
        }
        let h = b.t() - a.t();
        let (xa, xb) = (a.x(), b.x());
        // the stored Bézier coefficients and the exact Hermite data's, enclosed
        let stored: [[f64; 4]; 4] = [
            xa,
            core::array::from_fn(|i| at4(xa, i) + h / 3.0 * at4(a.dx, i)),
            core::array::from_fn(|i| at4(xb, i) - h / 3.0 * at4(b.dx, i)),
            xb,
        ];
        let hi = Ivl::from(b.t()) - Ivl::from(a.t());
        let h3 = hi / Ivl::from(3.0);
        let exact: [[Ivl; 4]; 4] = [
            a.xe,
            core::array::from_fn(|i| at4i(a.xe, i) + h3 * at4i(a.dxe, i)),
            core::array::from_fn(|i| at4i(b.xe, i) - h3 * at4i(b.dxe, i)),
            b.xe,
        ];
        let mut gap = [0.0_f64; 4];
        for (s, e) in stored.iter().zip(&exact) {
            for (g, (&sv, &ev)) in gap.iter_mut().zip(s.iter().zip(e)) {
                *g = g.max((Ivl::from(sv) - ev).mag());
            }
        }

        // the span's box, its series, and the branch
        let mid = hermite(a, b, 0.5 * (a.t() + b.t()));
        let ts = Ivl::new(a.t() - h * MARGIN, b.t() + h * MARGIN);
        let radius: [f64; 4] = core::array::from_fn(|i| {
            let (p, q) = (at4i(a.station.proved(), i), at4i(b.station.proved(), i));
            let m = at4(mid, i);
            sweep(
                (p.lo.min(q.lo) - m).abs().max((p.hi.max(q.hi) - m).abs()),
                m,
            )
        });
        let ov = match station::over_box_met(self, ts, mid, radius) {
            Ok(ov) => ov,
            Err(miss) => {
                return Err(
                    if miss == station::Miss::KnotLine || self.crosses(xa, xb, mid) {
                        RailError::KnotLine { t }
                    } else {
                        RailError::NoBox { t }
                    },
                );
            }
        };
        // the ends' stations on the run's branch: each proved inside the box the run's
        // test ran on, where the run's system has one root (its tight enclosure `root` can
        // be narrower than a station's own in a component that does not move)
        if !(within(a.station.proved(), ov.region) && within(b.station.proved(), ov.region)) {
            return Err(RailError::Branch { t });
        }
        let c = feet_coefficients(self, ts, mid, &ov).ok_or(RailError::NoSeries { t })?;
        let h4 = (hi.sqr().sqr() / Ivl::from(16.0)).hi;
        let deviation: [f64; 4] = core::array::from_fn(|i| {
            let x4 = c
                .get(i)
                .and_then(|r| r.get(K - 1))
                .map_or(f64::INFINITY, |v| v.mag());
            (Ivl::from(at4(gap, i)) + Ivl::from(h4) * Ivl::from(x4)).hi
        });
        if !deviation.iter().all(|d| d.is_finite()) {
            return Err(RailError::NoSeries { t });
        }

        let (cells, bound) = self.cells_and_bound(&ov, mid, deviation, t)?;
        let ctrl = |j: usize| -> [Point2; 4] {
            stored.map(|s| Point2::new(at4(s, 2 * j), at4(s, 2 * j + 1)))
        };
        Ok(RailSpan {
            t,
            controls: [ctrl(0), ctrl(1)],
            cells,
            deviation,
            bound,
        })
    }

    /// Per rail, a uv box holding the exact foot's parameters at every `t` of `sub` (inside
    /// the span `a..b`, Krawczyk's test seeded at the stored rails' middle); `None` where it
    /// is not proved. The trace reads it against the faces.
    #[must_use]
    pub fn rail_cells(&self, a: &RailKnot, b: &RailKnot, sub: [f64; 2]) -> Option<[Extent2d; 2]> {
        let [lo, hi] = sub;
        if !(lo <= hi) {
            return None;
        }
        let mid = hermite(a, b, 0.5 * (lo + hi));
        let (xl, xh) = (hermite(a, b, lo), hermite(a, b, hi));
        let radius: [f64; 4] = core::array::from_fn(|i| {
            let m = at4(mid, i);
            sweep((at4(xl, i) - m).abs().max((at4(xh, i) - m).abs()), m)
        });
        let ov = station::over_box(self, Ivl::new(lo, hi), mid, radius)?;
        let [u1, v1, u2, v2] = ov.root;
        Some([
            Extent2d::from_bounds(u1.lo, v1.lo, u1.hi, v1.hi)?,
            Extent2d::from_bounds(u2.lo, v2.lo, u2.hi, v2.hi)?,
        ])
    }

    /// Per rail, the foot's parameters and their derivatives along `t` enclosed at every `t`
    /// of `sub` (inside the span `a..b`): the box [`Blend::rail_cells`] proves, met with the
    /// series' first two coefficients over `sub` (the rail certificate's series, module docs
    /// step 2). `None` where the box or the series is not proved.
    #[must_use]
    pub fn rail_sweep(&self, a: &RailKnot, b: &RailKnot, sub: [f64; 2]) -> Option<[RailSweep; 2]> {
        let [lo, hi] = sub;
        if !(lo <= hi) {
            return None;
        }
        let mid = hermite(a, b, 0.5 * (lo + hi));
        let (xl, xh) = (hermite(a, b, lo), hermite(a, b, hi));
        let radius: [f64; 4] = core::array::from_fn(|i| {
            let m = at4(mid, i);
            sweep((at4(xl, i) - m).abs().max((at4(xh, i) - m).abs()), m)
        });
        let ts = Ivl::new(lo, hi);
        let ov = station::over_box(self, ts, mid, radius)?;
        let c = feet_coefficients(self, ts, mid, &ov)?;
        let part = |i: usize, k: usize| {
            c.get(i)
                .and_then(|r| r.get(k))
                .copied()
                .unwrap_or_else(Ivl::whole)
        };
        let meet = |p: Ivl, q: Ivl| Ivl::new(p.lo.max(q.lo), p.hi.min(q.hi));
        let one = |j: usize| {
            let (iu, iv) = (2 * j, 2 * j + 1);
            RailSweep {
                uv: [
                    meet(at4i(ov.root, iu), part(iu, 0)),
                    meet(at4i(ov.root, iv), part(iv, 0)),
                ],
                slope: [part(iu, 1), part(iv, 1)],
            }
        };
        let out = [one(0), one(1)];
        out.iter()
            .all(|r| {
                r.uv.iter()
                    .chain(&r.slope)
                    .all(|x| x.lo <= x.hi && x.is_finite())
            })
            .then_some(out)
    }

    /// Whether the hull of the feet's parameters at `xa`, `xb` and `mid` leaves a NURBS
    /// support's home piece.
    fn crosses(&self, xa: [f64; 4], xb: [f64; 4], mid: [f64; 4]) -> bool {
        let hull = |i: usize| {
            let (p, q, r) = (at4(xa, i), at4(xb, i), at4(mid, i));
            Ivl::new(p.min(q).min(r), p.max(q).max(r))
        };
        let [s1, s2] = self.supports();
        let [h0, h1, h2, h3] = mid;
        !(station::in_piece(s1.surface(), Point2::new(h0, h1), hull(0), hull(1))
            && station::in_piece(s2.surface(), Point2::new(h2, h3), hull(2), hull(3)))
    }

    /// Per rail, the box `X` widened by the deviation (the cell), and the deviation in space
    /// through the partials enclosed over the cell (module docs, step 5).
    fn cells_and_bound(
        &self,
        ov: &Over,
        mid: [f64; 4],
        deviation: [f64; 4],
        t: [f64; 2],
    ) -> Result<([Extent2d; 2], [f64; 2]), RailError> {
        let mut cells = [None, None];
        let mut bound = [f64::INFINITY; 2];
        for (j, (support, (cell, b))) in self
            .supports()
            .iter()
            .zip(cells.iter_mut().zip(bound.iter_mut()))
            .enumerate()
        {
            let (iu, iv) = (2 * j, 2 * j + 1);
            let widen = |i: usize| {
                let r = at4i(ov.root, i);
                let d = at4(deviation, i);
                Ivl::new(
                    (Ivl::from(r.lo) - Ivl::from(d)).lo,
                    (Ivl::from(r.hi) + Ivl::from(d)).hi,
                )
            };
            let (u, v) = (widen(iu), widen(iv));
            let home = Point2::new(at4(mid, iu), at4(mid, iv));
            let s = support.surface();
            if !station::in_piece(s, home, u, v) {
                return Err(RailError::KnotLine { t });
            }
            let jet = Patch::at(s, home)
                .and_then(|p| p.jet(u, v))
                .ok_or(RailError::NoSeries { t })?;
            let norm = |w: Vec3<Ivl>| (w.x.sqr() + w.y.sqr() + w.z.sqr()).sqrt();
            let d = norm(jet.su) * Ivl::from(at4(deviation, iu))
                + norm(jet.sv) * Ivl::from(at4(deviation, iv));
            if !d.is_finite() {
                return Err(RailError::NoSeries { t });
            }
            *b = d.hi;
            *cell = Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi);
        }
        match cells {
            [Some(c0), Some(c1)] => Ok(([c0, c1], bound)),
            _ => Err(RailError::NoBox { t }),
        }
    }
}

fn at4i(x: [Ivl; 4], i: usize) -> Ivl {
    x.get(i).copied().unwrap_or_else(Ivl::whole)
}

/// One rail (`support` 0 or 1) over consecutive certified `spans` as a cubic NURBS curve in
/// its support's uv, `C1` at every interior knot (each knot's derivative is shared by the
/// spans either side of it); `None` for no spans, a support other than 0 or 1, spans that
/// do not follow one another, or a curve the NURBS layer refuses.
#[must_use]
pub fn rail_curve(spans: &[RailSpan], support: usize) -> Option<Curve2> {
    rail_curve_closed(spans, &[], support)
}

/// [`rail_curve`] run on over the closing pieces `closes` ([`Blend::tangent_close`]), each
/// beginning where the spans end or begin: a piece's rail is its straight feet, one cubic
/// span with its control points a third of the way apart (research 80 `BL52d`). The rail is
/// `C0` where a piece meets the spans. `None` as for [`rail_curve`], and for a piece that
/// does not begin at an end of the spans.
#[must_use]
pub fn rail_curve_closed(
    spans: &[RailSpan],
    closes: &[TangentClose],
    support: usize,
) -> Option<Curve2> {
    if support > 1 {
        return None;
    }
    let mut pieces: Vec<([f64; 2], [Point2; 4])> = Vec::new();
    for s in spans {
        pieces.push((s.t, s.controls.get(support).copied()?));
    }
    for c in closes {
        let [t0, t1] = c.t();
        let (a, b) = (*c.from().get(support)?, *c.to().get(support)?);
        let third = |k: f64| a + (b - a) * (k / 3.0);
        let line = [a, third(1.0), third(2.0), b];
        let first = pieces.first().map(|p| p.0[0]);
        let last = pieces.last().map(|p| p.0[1]);
        if last == Some(t0) && t1 > t0 {
            pieces.push(([t0, t1], line));
        } else if first == Some(t0) && t1 < t0 {
            let [p0, p1, p2, p3] = line;
            pieces.insert(0, ([t1, t0], [p3, p2, p1, p0]));
        } else {
            return None;
        }
    }
    let (&([t0, _], [p0, ..]), _) = pieces.split_first()?;
    let mut knots = vec![t0; 4];
    let mut points = vec![[p0.x, p0.y]];
    let mut last = t0;
    for &([a, b], [_, p1, p2, p3]) in &pieces {
        if a != last {
            return None;
        }
        points.extend([[p1.x, p1.y], [p2.x, p2.y], [p3.x, p3.y]]);
        knots.extend([b; 3]);
        last = b;
    }
    knots.push(last);
    let kv = KnotVector::new(3, knots).ok()?;
    let curve = NurbsCurve::new(kv, points, None).ok()?;
    Some(Curve2::Nurbs(Arc::new(curve)))
}
