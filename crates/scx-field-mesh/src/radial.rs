// Written for solidcorex.
//! Adaptive radial previews of star-shaped signed fields.
//!
//! The caller supplies a strict interior point and an enclosing sphere. The
//! intended field is continuous along every ray, with exactly one boundary
//! between the center and the sphere. We reject observed violations. Finite
//! samples cannot establish this contract or exclude an unobserved component.
//! No triangle chord, topology or mass-property error bound is implied.
#![forbid(unsafe_code)]
#![deny(missing_docs)]

use crate::Mesh;
use scx_field::{Error, Field, Vec3};
use scx_num::budget::{Budget, Stop};
use std::collections::BTreeMap;

mod refine;
#[cfg(test)]
mod tests;

/// Coordinate representation used for final positions and normal probes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Coordinates {
    /// Keep binary64 positions.
    Native,
    /// Round positions to binary32, then widen before checking the result.
    Binary32,
}

/// Deterministic limits independent of the caller's total work allowance.
#[derive(Debug, Clone, Copy)]
pub struct Limits {
    /// Final face cap in 8..=1,000,000. Refuse before a split would exceed it.
    pub triangles: usize,
    /// Maximum conforming split rounds in 7..=48.
    pub rounds: usize,
    /// Uniform subintervals checked on each new ray in 8..=256.
    pub ray_intervals: usize,
    /// Root bisections per ray in 8..=52.
    pub bisections: usize,
    /// Allowed inconclusive normal probes. Default zero. Only used at the
    /// round limit. See also `report_at_limit`.
    pub misses: usize,
    /// At the last round only, report unresolved tests
    /// under the same miss allowance. Reversed crossings always refuse.
    /// Default false, so exhausting the round limit refuses the whole mesh.
    pub report_at_limit: bool,
    /// Allowed uncertainty around numerical zeros during bisection. This also
    /// bounds a zero followed by negative samples before the final exit.
    /// Strict exterior-to-interior transitions always refuse, and so does
    /// a zero beyond a strictly exterior sample. Defaults to
    /// zero and cannot exceed the smallest probe offset.
    pub zero_span: f64,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            triangles: 500_000,
            rounds: 42,
            ray_intervals: 16,
            bisections: 36,
            misses: 0,
            report_at_limit: false,
            zero_span: 0.,
        }
    }
}

/// Geometric inputs for the preview. Distances are expressed in field coordinates.
#[derive(Debug, Clone, Copy)]
pub struct Settings {
    /// Strictly interior seed. The visible boundary must be single-valued from here.
    pub center: Vec3,
    /// All material must lie strictly inside this sphere about the center.
    pub radius: f64,
    /// Initial two-sided normal test offset. Affects refinement, not a distance bound.
    pub probe: f64,
    /// Coordinate representation for the final mesh.
    pub coordinates: Coordinates,
    /// Explicit caps. The minimum seed refinement is seven rounds.
    pub limits: Limits,
}

/// Refusals return no partial mesh.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Refusal {
    /// Invalid geometric inputs or resource limits.
    InvalidSettings,
    /// Field query failed. Cancellation and work exhaustion propagate here.
    Field(Error),
    /// A provider returned a non-finite value.
    NonFiniteSample,
    /// The seed was not strictly interior.
    Seed,
    /// A ray was not exterior at the enclosing radius.
    Unbracketed,
    /// An observed exterior or zero was followed by interior material, or
    /// an exterior by a zero.
    Reentry,
    /// Observed distinct zeros farther apart than the ray solver can resolve.
    ZeroInterval,
    /// Insufficient coordinate resolution prevented a reliable sample.
    Precision,
    /// A triangle would turn inward or collapse at the selected precision.
    Orientation,
    /// A split would exceed the face limit.
    TriangleLimit,
    /// More refinement was needed after the final allowed round.
    RoundLimit,
    /// Inconclusive normal probes exceeded the caller's allowance.
    ProbeLimit,
    /// A triangle still showed a reversed crossing at a refinement limit.
    Reversed,
    /// Allocation failed within the declared caps.
    Allocation,
    /// An internal triangulation invariant was violated.
    Topology,
}

/// A face and unresolved normal tests at the output precision.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Miss {
    /// Index in the returned geometry's triangle array.
    pub face: usize,
    /// Low bit is centroid. Bits 1..=3 are near the three opposite edges, in vertex order.
    pub mask: u8,
}

/// A sampled preview, with uncertainty separate from the indexed geometry.
#[derive(Debug)]
pub struct Preview {
    /// Indexed triangles only. There is no octree. Closure tests on this
    /// geometry do not establish agreement with the field.
    pub geometry: Mesh,
    /// Inconclusive probes. This list is empty by default.
    pub misses: Vec<Miss>,
    /// Number of conforming split rounds actually performed.
    pub rounds: usize,
    /// At least one face needed the explicit round-limit reporting policy.
    pub at_round_limit: bool,
    /// Number of metered field samples, including validation and probes.
    pub samples: u64,
    /// Count of rays with more than one distinct zero in a permitted span.
    pub repeated_zero_rays: usize,
    /// Number of rays with a zero then interior samples confined to
    /// the declared zero band. With the default policy this is always zero.
    pub zero_then_inside_rays: usize,
    /// Largest observed width of an ambiguous zero band in field coordinates.
    pub observed_zero_span: f64,
}

type Result<T> = std::result::Result<T, Refusal>;
type Face = [u32; 3];
type Edge = (u32, u32);

struct Build<'a> {
    field: &'a dyn Field,
    cfg: Settings,
    budget: &'a mut Budget,
    stop: &'a Stop,
    samples: u64,
    repeated_zero_rays: usize,
    zero_then_inside_rays: usize,
    observed_zero_span: f64,
}

fn finite(x: Vec3) -> bool {
    x.iter().all(|v| v.is_finite())
}
fn sub(a: Vec3, b: Vec3) -> Vec3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn blend(a: Vec3, b: Vec3, t: f64) -> Vec3 {
    advance(a, sub(b, a), t)
}
fn advance([x, y, z]: Vec3, [u, v, w]: Vec3, t: f64) -> Vec3 {
    [x + t * u, y + t * v, z + t * w]
}
fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn length(v: Vec3) -> f64 {
    dot(v, v).sqrt()
}
fn cross([x, y, z]: Vec3, [a, b, c]: Vec3) -> Vec3 {
    [y * c - z * b, z * a - x * c, x * b - y * a]
}

impl Settings {
    fn validate(&self) -> Result<()> {
        let limits = self.limits;
        if !(finite(self.center)
            && self.radius.is_finite()
            && 0. < self.probe
            && self.probe < self.radius
            && limits.zero_span.is_finite())
            || limits.zero_span < 0.
            || limits.zero_span > self.probe / 1024.
            || !(8..=1_000_000).contains(&limits.triangles)
            || !(7..=48).contains(&limits.rounds)
            || !(8..=256).contains(&limits.ray_intervals)
            || !(8..=52).contains(&limits.bisections)
        {
            return Err(Refusal::InvalidSettings);
        }
        if self.radius / ((1u64 << limits.bisections) as f64) > self.probe * 0.125 {
            return Err(Refusal::Precision);
        }
        for x in self.center {
            for dir in [-1., 1.] {
                let end = x + dir * self.radius;
                if !end.is_finite()
                    || end == x
                    || x + dir * self.probe == x
                    || (self.coordinates == Coordinates::Binary32 && !(end as f32).is_finite())
                {
                    return Err(Refusal::Precision);
                }
            }
        }
        Ok(())
    }
    fn cast(&self, x: Vec3) -> Vec3 {
        match self.coordinates {
            Coordinates::Native => x,
            Coordinates::Binary32 => x.map(|v| f64::from(v as f32)),
        }
    }
}

/// Build an indexed preview in deterministic order, charging the shared
/// budget and testing the stop flag throughout. Use a separate contact
/// checker if an embedded surface is required.
///
/// # Errors
/// Returns a structured refusal for invalid inputs, observed violations of
/// the single-exit contract, ambiguous orientation, faults or exhausted
/// resources. No partial mesh is returned.
pub fn mesh_with_budget(
    field: &dyn Field,
    cfg: Settings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Preview> {
    scx_field::charge(budget, stop, 1).map_err(Refusal::Field)?;
    cfg.validate()?;
    Build {
        field,
        cfg,
        budget,
        stop,
        samples: 0,
        repeated_zero_rays: 0,
        zero_then_inside_rays: 0,
        observed_zero_span: 0.,
    }
    .build()
}

impl Build<'_> {
    fn step(&mut self, units: u64) -> Result<()> {
        scx_field::charge(self.budget, self.stop, units).map_err(Refusal::Field)
    }

    // Isolate the provider's counter so that even a replacement or corrupt
    // budget cannot erase the mesher's own work. Read the actual cost back
    // before returning a failed query as well as a successful one.
    fn sample(&mut self, p: Vec3) -> Result<f64> {
        self.step(1)?;
        if !finite(p) {
            return Err(Refusal::Precision);
        }
        self.samples += 1;
        let mut local = Budget::new(self.budget.remaining());
        let result = self.field.sample_with(p, &mut local, self.stop);
        // A cancellation may have arrived during the query. Its completed
        // work still belongs to the caller, even when cancellation wins.
        let charged = self.budget.charge(local.used());
        self.stop
            .check()
            .map_err(|_| Refusal::Field(Error::Cancelled))?;
        charged.map_err(|_| Refusal::Field(Error::Limit))?;
        let value = result.map_err(Refusal::Field)?;
        if !value.is_finite() {
            return Err(Refusal::NonFiniteSample);
        }
        Ok(value)
    }

    // A complete scan of a finite set of ray samples precedes bisection.
    // Retain the sign witnesses to detect contradictions during refinement.
    fn radial(&mut self, direction: Vec3) -> Result<Vec3> {
        let c = self.cfg.center;
        // At a large center the unscaled direction can be smaller than one ulp.
        // Translate only after multiplying by the ray parameter.
        let scale = length(direction);
        if !scale.is_normal() {
            return Err(Refusal::Precision);
        }
        let full = self.cfg.radius / scale;
        let at = |t: f64| advance(c, direction, t);
        let intervals = self.cfg.limits.ray_intervals;
        let mut last_in = 0.0f64;
        let mut first_out = full;
        let mut first_positive = full;
        let mut zero = None;
        for i in 1..=intervals {
            let t = full * (i as f64 / intervals as f64);
            let f = self.sample(at(t))?;
            if i == intervals && f <= 0. {
                return Err(Refusal::Unbracketed);
            }
            if f < 0. {
                if t > first_out {
                    return Err(Refusal::Reentry);
                }
                last_in = t;
            } else {
                if f == 0. {
                    if t > first_positive {
                        return Err(Refusal::Reentry);
                    }
                    // Two samples are at least radius / 256 apart, wider
                    // than any `zero_span` that `validate` lets through.
                    if zero.is_some() {
                        return Err(Refusal::ZeroInterval);
                    }
                    zero = Some(t);
                }
                if f > 0. {
                    first_positive = first_positive.min(t);
                }
                first_out = first_out.min(t);
            }
        }
        // Exact zeros can round to a short band in finite arithmetic.
        // Track both endpoints and honor only a caller-declared allowance.
        let mut first_zero = zero;
        let mut last_zero = zero;
        let mut ambiguous = false;
        let mut low = 0.0f64;
        let mut high = full;
        for _ in 0..self.cfg.limits.bisections {
            let t = low.midpoint(high);
            if !(low < t && t < high) {
                return Err(Refusal::Precision);
            }
            let d = self.sample(at(t))?;
            if d < 0. {
                if t > first_positive {
                    return Err(Refusal::Reentry);
                }
                if t > first_out {
                    if (t - first_out) * scale > self.cfg.limits.zero_span {
                        return Err(Refusal::Reentry);
                    }
                    ambiguous = true;
                }
                low = t;
            } else if d > 0. {
                // A zero already seen further out would be a second boundary.
                if t < last_in || last_zero.is_some_and(|z| t < z) {
                    return Err(Refusal::Reentry);
                }
                high = t;
            } else {
                let a = first_zero.map_or(t, |z| z.min(t));
                let b = last_zero.map_or(t, |z| z.max(t));
                let spread = (b - a) * scale;
                if spread > self.cfg.limits.zero_span {
                    return Err(Refusal::ZeroInterval);
                }
                if t < last_in
                    || t > first_positive
                    || (t - first_out) * scale > self.cfg.limits.zero_span
                {
                    return Err(Refusal::Reentry);
                }
                first_zero = Some(a);
                last_zero = Some(b);
                first_out = first_out.min(t);
                low = t;
            }
        }
        if ambiguous {
            let width = (high - first_out) * scale;
            if width > self.cfg.limits.zero_span {
                return Err(Refusal::Reentry);
            }
            self.zero_then_inside_rays += 1;
            self.observed_zero_span = self.observed_zero_span.max(width);
        }
        if let (Some(a), Some(b)) = (first_zero, last_zero)
            && a < b
        {
            self.repeated_zero_rays += 1;
            self.observed_zero_span = self.observed_zero_span.max((b - a) * scale);
        }
        let hit = at(low.midpoint(high));
        if !finite(hit) || hit == c {
            return Err(Refusal::Precision);
        }
        Ok(hit)
    }
}
