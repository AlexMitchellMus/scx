// Written for solidcorex. Apache-2.0.
//! The fixed meridian at a station two pieces of one offset screw flank share: the pin's
//! `meridian_separator` (`surface::procedural_sweep::meridian_separator`, #27927), in scx's
//! shape (row PF4481).
//!
//! A thread's flank cut into pieces at a station keeps, after an offset, one physical split:
//! the exact offset of the flank meets the half-plane through the axis at that station's
//! angle in one curve, the meridian. Each piece's offset is the screw of the offset generator
//! `C(t)` (`super::section`), which is turned off its own half-plane by its angular phase
//! `phi(t)` and lifted by `lambda phi`, so the meridian is `C`'s screw-invariant coordinates
//! (radius, height less `lambda phi`) placed on the station's half-plane. Between the two
//! cylinders that bound the flank (the radii the caller reads off the moved lands) the line
//! parameter runs between two proved roots of the radius ([`super::order::Flank::inverse`]).
//!
//! The rail is a degree-1 curve through the meridian's points at the ends of cells of the
//! line parameter. A cell is kept when the chord's enclosure (the widths of the radius and
//! height rates over it, times its width over 4) plus the chart's second-order term (the
//! turn parameter's curvature in `t` times the surface's speed along the turn) is within a
//! quarter of what the tolerance leaves past the targets' stored bounds; otherwise it is
//! halved, up to the pin's depth 32 and 4096 cells. The stored points' rounding, the roots'
//! widths along the meridian and the degree-1 basis's evaluation rounding must then stay
//! within half of it.
//!
//! The chart (`Chart`) is the target screw's own turn parameter on the span that holds every
//! angle the meridian reaches (`station - phi`): `t = m + tan((theta - m) / 2) / a` with
//! `a = 2 tan(w / 4) / w` ([`Screw::param_at`]), written in `q = tan(-phi / 2)` as the pin
//! does, so its series in the line parameter comes from `q`'s.
//!
//! Deviations: the pin also stores each piece's `uv` trim along the rail (the chart's
//! parameter and the generator's `v` at each knot) with its rounding; scx takes the rail as a
//! given edge curve and fits each face's curve itself, so the trims and their rounding terms
//! are not made. The cell rule keeps the chart's term, so the knots are the pin's where the
//! meridian's angles lie on a target's own turn; past it, the chart is the span of the target
//! continued by scx's own continuation (`Screw::turned_to`), where the pin's spans are those
//! of its targets continued by the operation's reach, so the cells may differ there. The pin
//! reads the targets' stored bound and floor; here the caller gives each target's bound from
//! the exact offset ([`Separator::stored`]). The pin checks its canonical curve is stored
//! unchanged; a [`NurbsCurve`] keeps what it is given.

use core::f64::consts::TAU;

use scx_num::budget::{Budget, Stop};
use scx_num::certified::{UNIT, gamma};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::trig::Trig;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};

use super::order::{Affine, Flank};
use super::section::LineSection;
use crate::blend::tay::Tay;
use crate::procedural::Screw;

/// The pin's cell cap and depth for the rail's subdivision.
const MAX_CELLS: usize = 4096;
const MAX_DEPTH: u32 = 32;

/// The turn parameter on one span of a target's screw (the pin's `Chart`).
#[derive(Clone, Copy)]
struct Chart {
    center: Ivl,
    width: Ivl,
    center_tangent: Ivl,
    phase_tangent: Ivl,
}

/// `tan(x)`, enclosed.
fn tan(x: Ivl) -> Ivl {
    let (s, c) = x.sin_cos();
    s / c
}

/// The span of `screw`'s stations that holds every angle `station - correction`, as a chart
/// (the pin's `chart`); `None` where none does or its tangents are not proved finite. Where
/// the angles run past the screw's turn, the span is the one of the screw continued over them
/// (`Screw::turned_to`, the continuation scx extends the surface by; the pin's targets are
/// continued by the operation's reach before the rail is built).
fn chart(screw: &Screw, station: f64, correction: Ivl) -> Option<Chart> {
    let station = Ivl::from(station);
    let angle = station - correction;
    let holds = |stations: &[f64]| {
        stations
            .array_windows::<2>()
            .find(|&&[a, b]| a <= angle.lo && angle.hi <= b)
            .copied()
    };
    let span = if let Some(span) = holds(screw.stations()) {
        span
    } else {
        let (&lo, &hi) = (screw.stations().first()?, screw.stations().last()?);
        let to = Extent1d::new(angle.lo.min(lo), angle.hi.max(hi))?;
        holds(screw.turned_to(to).ok()??.stations())?
    };
    let [first, last] = span;
    let (first, last) = (Ivl::from(first), Ivl::from(last));
    let center = (first + last) / Ivl::from(2.0);
    let width = last - first;
    // the pin's stored half angle of the span is half its width
    let center_tangent = tan(width / Ivl::from(4.0));
    let phase_tangent = tan((station - center) / Ivl::from(2.0));
    if !center_tangent.lo.is_finite()
        || center_tangent.lo <= 0.0
        || !center_tangent.hi.is_finite()
        || !phase_tangent.mag().is_finite()
    {
        return None;
    }
    Some(Chart {
        center,
        width,
        center_tangent,
        phase_tangent,
    })
}

impl Chart {
    /// The turn parameter as a series, from `q = tan(-phase / 2)`'s (the pin's
    /// `Chart::parameter`).
    fn parameter(self, q: Tay<Ivl, 5>) -> Result<Tay<Ivl, 5>, &'static str> {
        let constant = Tay::<Ivl, 5>::constant;
        let a = constant(self.phase_tangent);
        let d = constant(Ivl::from(1.0)) - a * q;
        if d.at(0).lo <= 0.0 {
            return Err("the fixed meridian has no regular angular chart");
        }
        Ok(constant(self.center)
            + constant(self.width / (Ivl::from(2.0) * self.center_tangent)) * (a + q) / d)
    }
}

fn coordinate(v: Vec3) -> [Ivl; 3] {
    [Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z)]
}

/// Whether every point of `points` lies within `tolerance` of the half-plane through the
/// axis (`origin`, `axis`) at the angle `station` from `radial`, on its positive side (the
/// pin's `controls_in_meridian`). A spline with positive weights lies in its control points'
/// hull, so it inherits the bound when they pass.
#[must_use]
pub fn controls_in_meridian(
    points: &[Point3],
    [origin, axis, radial]: [Vec3; 3],
    station: f64,
    tolerance: f64,
) -> bool {
    let (sin, cos) = Ivl::from(station).sin_cos();
    let angular = axis.cross(radial);
    let origin = coordinate(origin);
    !points.is_empty()
        && points.iter().all(|p| {
            let p = coordinate(p.to_vec());
            let dot = |e: Vec3| {
                p.iter()
                    .zip(origin)
                    .zip(coordinate(e))
                    .fold(Ivl::from(0.0), |sum, ((&p, o), e)| sum + (p - o) * e)
            };
            let (x, y) = (dot(radial), dot(angular));
            (y * cos - x * sin).mag() <= tolerance && (x * cos + y * sin).lo > 0.0
        })
}

/// The nearest float of `value` and how far the value may stand from it (the pin's
/// `closest`).
fn closest(value: Ivl) -> (f64, f64) {
    let mid = value.mid();
    (mid, (value - Ivl::from(mid)).mag())
}

/// The rounding of a degree-1 basis's quotient over a knot span of width `width` (the pin's
/// `nurbs::knots::linear_basis_quotient_rounding`): the whole line where the width is not
/// proved positive.
fn linear_basis_quotient_rounding(width: Ivl) -> Ivl {
    if width.lo <= 0.0 || !width.lo.is_finite() || !width.hi.is_finite() {
        return Ivl::whole();
    }
    let tiny = Ivl::from(f64::from_bits(1));
    let unit = Ivl::from(UNIT);
    let g = gamma(2);
    let edelta = Ivl::new(g, g) * width + Ivl::from(4.0) * tiny;
    let numerator = unit * width + tiny;
    let delta = width - edelta;
    if delta.lo < f64::MIN_POSITIVE || !(width + edelta).hi.is_finite() {
        return Ivl::whole();
    }
    (numerator + edelta) / delta + unit * (width + numerator) / delta + tiny
}

/// What the meridian is built from: the two targets' screws (the offsets of the two pieces,
/// on the source's stations) and the section their generators were fitted from.
pub struct Separator<'a> {
    /// The two pieces' offsets' screws.
    pub targets: [&'a Screw; 2],
    /// Each target's bound from the exact offset at the same `uv` (its fit's, plus its net's
    /// where read on the net: the pin's stored `bound` and `floor`).
    pub stored: [f64; 2],
    /// The direction of the source line's half-plane from the axis, cardinal.
    pub radial: Vec3,
    /// The station the pieces share, radians from `radial`.
    pub station: f64,
    /// The radii of the two cylinders the meridian runs between, first the start's.
    pub radii: [Ivl; 2],
    /// The tolerance the rail must keep from both targets.
    pub tolerance: f64,
    /// How far (mm) past the source line's ends the targets are continued, so the meridian
    /// may run there (the pin's continued targets' extent).
    pub reach: f64,
}

/// The rail between the two pieces: the degree-1 curve and the bound of its distance from
/// both targets at every point.
#[derive(Debug, Clone)]
pub struct Rail {
    /// The curve, on the line parameter `t` of the source's generator.
    pub curve: NurbsCurve<3>,
    /// The bound of the rail's distance from the exact meridian (the rounding, the chords
    /// and the roots), to which each target's stored bound adds.
    pub bound: f64,
}

impl Separator<'_> {
    /// The rail on the meridian of `section` (the pieces' common offset section) at the
    /// station (the pin's `build_meridian_separator`): `Ok(None)` where the pieces' screws
    /// differ, the axis or `radial` is not cardinal, no span chart holds the meridian, the
    /// tolerance leaves nothing past the stored bounds, or the rounding is past half of it.
    ///
    /// # Errors
    ///
    /// A section not proved regular, an unproved radial root, the fit past the pin's caps, or
    /// the stop (`"stopped"`).
    pub(super) fn rail(
        &self,
        section: &LineSection,
        stop: &Stop,
    ) -> Result<Option<Rail>, &'static str> {
        let [a, b] = self.targets;
        if a.origin() != b.origin()
            || a.axis() != b.axis()
            || a.pitch() != b.pitch()
            || !self.tolerance.is_finite()
            || self.tolerance <= 0.0
        {
            return Ok(None);
        }
        let (radial, station) = (self.radial, self.station);
        let axis = a.axis().as_vec();
        let origin = a.origin();
        let lead = Ivl::from(a.pitch()) / Ivl::new(TAU, TAU);
        // The recognised source plane is cardinal; so is the axis (a unit-axis orbit with no
        // scale defect).
        let cardinals = [Vec3::X, -Vec3::X, Vec3::Y, -Vec3::Y, Vec3::Z, -Vec3::Z];
        if !cardinals.contains(&axis) || !cardinals.contains(&radial) || axis.dot(radial) != 0.0 {
            return Ok(None);
        }
        let (start, end) = section.points();
        let dot = |p: Vec3| {
            coordinate(p)
                .into_iter()
                .zip(coordinate(radial))
                .fold(Ivl::from(0.0), |sum, (x, y)| sum + x * y)
        };
        let flank = Flank {
            section,
            radius: Affine {
                origin: dot(start.to_vec()) - dot(origin.to_vec()),
                rate: dot(end.to_vec()) - dot(start.to_vec()),
            },
            distance: Affine::fixed(Ivl::from(section.distance())),
            radial,
            stop,
        };
        // the targets' common continued extent, on the line parameter (the pin's `range`)
        let length = (coordinate(end.to_vec())
            .into_iter()
            .zip(coordinate(start.to_vec()))
            .fold(Ivl::from(0.0), |sum, (q, p)| sum + (q - p) * (q - p)))
        .sqrt();
        let past = (Ivl::from(self.reach.max(0.0)) / length).hi;
        if !past.is_finite() {
            return Ok(None);
        }
        let range = Ivl::new(-past, 1.0 + past);
        let root = |radius| {
            let budget = &mut Budget::unlimited();
            flank.inverse(range, Affine::fixed(radius), Ivl::from(0.0), budget)
        };
        let (root_a, root_b) = (root(self.radii[0])?, root(self.radii[1])?);
        let range = root_a.hull(root_b);
        let phase = section.meridian_bounds(range.lo, range.hi, radial)?.phase;
        let (Some(span_a), Some(span_b)) = (chart(a, station, phase), chart(b, station, phase))
        else {
            return Ok(None);
        };
        let (s, c) = Ivl::from(station).sin_cos();
        let [rx, ry, rz] = coordinate(radial);
        let [fx, fy, fz] = coordinate(axis.cross(radial));
        let [ex, ey, ez] = [rx * c + fx * s, ry * c + fy * s, rz * c + fz * s];
        let world = |radius: Ivl, height: Ivl| {
            let [ax, ay, az] = coordinate(axis);
            let [ox, oy, oz] = coordinate(origin.to_vec());
            let h = height + lead * Ivl::from(station);
            [
                ox + ax * h + ex * radius,
                oy + ay * h + ey * radius,
                oz + az * h + ez * radius,
            ]
        };
        let stored = Ivl::from(self.stored[0].max(self.stored[1]));
        let usable = (Ivl::from(self.tolerance) - stored).lo;
        if usable.partial_cmp(&0.0) != Some(core::cmp::Ordering::Greater) {
            return Ok(None);
        }
        let [_, angular_speed] = section.speed_upper_bounds(range)?;
        let angular_rate = |chart: Chart| (Ivl::from(4.0) * chart.center_tangent / chart.width).hi;
        let time_speed = (Ivl::from(angular_speed)
            * Ivl::from(angular_rate(span_a).max(angular_rate(span_b))))
        .hi;
        let mut stack = vec![(range, 0)];
        let mut cells = Vec::new();
        while let Some((cell, depth)) = stack.pop() {
            stop.check().map_err(|_| super::order::STOPPED)?;
            let enclosure = section.meridian_bounds(cell.lo, cell.hi, radial)?;
            let q = section.half_angle_jet(cell, radial)?;
            let acc = span_a
                .parameter(q)?
                .at(2)
                .mag()
                .max(span_b.parameter(q)?.at(2).mag());
            let dx = Ivl::from(cell.hi) - Ivl::from(cell.lo);
            let q_error = Ivl::from(acc) * dx * dx / Ivl::from(4.0);
            let width = |a: Ivl| Ivl::from(a.hi) - Ivl::from(a.lo);
            let chord =
                (width(enclosure.radius_rate) + width(enclosure.height_rate)) * dx / Ivl::from(4.0);
            let error = chord + q_error * Ivl::from(time_speed);
            if error.hi <= usable * 0.25 {
                cells.push(cell);
            } else {
                let mid = cell.mid();
                if depth >= MAX_DEPTH
                    || cells.len() + stack.len() >= MAX_CELLS
                    || !(cell.lo < mid && mid < cell.hi)
                {
                    return Err("the fixed meridian fit could not be enclosed");
                }
                stack.push((Ivl::new(mid, cell.hi), depth + 1));
                stack.push((Ivl::new(cell.lo, mid), depth + 1));
            }
        }
        let knots: Vec<f64> = cells
            .iter()
            .map(|cell| cell.lo)
            .chain(core::iter::once(range.hi))
            .collect();
        let mut points = Vec::with_capacity(knots.len());
        let mut spatial_rounding = 0.0_f64;
        for &x in &knots {
            let bounds = section.meridian_bounds(x, x, radial)?;
            let [px, py, pz] = world(bounds.radius, bounds.height).map(closest);
            points.push([px.0, py.0, pz.0]);
            spatial_rounding =
                spatial_rounding.max((Ivl::from(px.1) + Ivl::from(py.1) + Ivl::from(pz.1)).hi);
        }
        // the common segment ends within each enclosed root: its uncertainty along the
        // meridian, in model units
        let mut corner = 0.0_f64;
        for root in [root_a, root_b] {
            let at = section.meridian_bounds(root.lo, root.hi, radial)?;
            let speed = Ivl::from(at.radius_rate.mag()) + Ivl::from(at.height_rate.mag());
            corner = corner.max(((Ivl::from(root.hi) - Ivl::from(root.lo)) * speed).hi);
        }
        // the degree-1 basis's rounding at each knot span, then its lift by the controls
        let mut quotient = Ivl::from(0.0);
        for &[a, b] in knots.array_windows::<2>() {
            let error = linear_basis_quotient_rounding(Ivl::from(b) - Ivl::from(a));
            if !error.hi.is_finite() || error.hi >= 0.5 {
                return Ok(None);
            }
            quotient = quotient.hull(error);
        }
        let round = gamma(24);
        let coefficient_error = Ivl::from(2.0) * quotient
            + Ivl::new(round, round) * (Ivl::from(1.0) + Ivl::from(2.0) * quotient);
        let scale = points
            .iter()
            .flat_map(|p| p.map(f64::abs))
            .fold(0.0, f64::max);
        let eval = Ivl::from(3.0) * coefficient_error * (Ivl::from(1.0) + Ivl::from(scale));
        let rounding = Ivl::from(spatial_rounding) + eval + Ivl::from(corner);
        if !rounding.hi.is_finite() || rounding.hi > usable * 0.5 {
            return Ok(None);
        }
        let mut vector = Vec::with_capacity(knots.len() + 2);
        vector.extend(knots.first());
        vector.extend_from_slice(&knots);
        vector.push(range.hi);
        let curve = KnotVector::new(1, vector)
            .and_then(|k| NurbsCurve::new(k, points, None))
            .map_err(|_| "the stored meridian curve could not be made")?;
        Ok(Some(Rail {
            curve,
            bound: rounding.hi + usable * 0.25,
        }))
    }
}

/// Why [`meridian_rail`] refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum MeridianError {
    /// The pin's refusal (its `invalid_input`), by its reason.
    Refused(&'static str),
    /// The operation's stop.
    Stopped,
}

impl core::fmt::Display for MeridianError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Refused(why) => write!(f, "the thread separator: {why}"),
            Self::Stopped => f.write_str("stopped"),
        }
    }
}

impl std::error::Error for MeridianError {}

/// The rail between the offsets by `d` of two pieces of one screw flank, each a screw sweep
/// of `source` (the pieces' common line and motion, the pin's affine screw source), on `sep`
/// (module docs; [`Separator::rail`]): `Ok(None)` where the line's section is not built or the
/// rail's guards do not pass.
///
/// # Errors
///
/// [`MeridianError::Refused`] with the pin's reason, and the stop.
pub fn meridian_rail(
    source: &super::ScrewLine,
    d: f64,
    sep: &Separator<'_>,
    stop: &Stop,
) -> Result<Option<Rail>, MeridianError> {
    let screw = &source.screw;
    let Some(section) = LineSection::new(
        (source.points[0], source.points[1]),
        source.parameters,
        (screw.origin(), screw.axis().as_vec(), screw.pitch()),
        d,
    ) else {
        return Ok(None);
    };
    sep.rail(&section, stop).map_err(|why| {
        if why == super::order::STOPPED {
            MeridianError::Stopped
        } else {
            MeridianError::Refused(why)
        }
    })
}
