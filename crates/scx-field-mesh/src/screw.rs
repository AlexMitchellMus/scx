// Written for solidcorex. Apache-2.0.
//! Preview a radial graph on a helical grid about the z axis.
//!
//! The caller supplies the phase stations, not a radius profile. Each
//! station is a helix clipped at both ends. The angular partition includes
//! every crossing of a station with an end plane, so even a short last
//! turn shares its boundary with both cap fans.

use super::{Mesh, MeshError, Work};
use scx_field::{Error, Field, Vec3, charge};
use scx_num::{
    budget::{Budget, Stop},
    fmath::sin_cos,
};

/// Sampling controls, in millimetres except for counts and phases.
#[derive(Debug, Clone, Copy)]
pub struct Screw<'a> {
    /// Increasing bottom and top z coordinates.
    pub ends: [f64; 2],
    /// Signed axial advance per counterclockwise turn, nonzero.
    pub pitch: f64,
    /// Strictly increasing fractions in [0,1) of the absolute pitch above
    /// the bottom on the positive x ray. Include intermediate stations
    /// wherever a curved flank needs more than one straight segment.
    pub phases: &'a [f64],
    /// At least three. Angular gaps are at most one turn divided by this.
    pub sectors: u32,
    /// Increasing nonnegative radial bracket, inside then strictly outside.
    pub radii: [f64; 2],
    /// Maximum final bisection width, positive. Not a surface error bound.
    pub width: f64,
    /// Limit on returned vertices, including both cap centres.
    pub max_vertices: u32,
}

struct Sampler<'a> {
    field: &'a dyn Field,
    budget: &'a mut Budget,
    stop: &'a Stop,
    mesh: Mesh,
}

struct Column {
    bottom: u32,
    top: u32,
    rows: Vec<u32>,
    direction: [f64; 2],
}

impl Screw<'_> {
    // Intersections with the caps split the turn into intervals. Within
    // each one the set of interior rows stays fixed. Compute crossings
    // with the same subtraction as in column(), including the last turn.
    fn events(self, turns: f64, budget: &mut Budget, stop: &Stop) -> Result<Vec<f64>, Error> {
        let [a, b] = self.ends;
        let [r, s] = self.radii;
        if !(a.is_finite()
            && b.is_finite()
            && a < b
            && self.pitch.is_finite()
            && self.pitch != 0.
            && 0. <= r
            && r < s
            && s.is_finite()
            && self.width > 0.
            && self.width < s - r
            && self.sectors >= 3
            && !self.phases.is_empty())
        {
            return Err(Error::Invalid);
        }
        let limit = f64::from(self.max_vertices);
        if turns <= 0. {
            return Err(Error::Unknown);
        }
        if turns > limit
            || 2. * f64::from(self.sectors) + 2. > limit
            || self.phases.len() > self.max_vertices as usize
        {
            return Err(Error::Limit);
        }
        let mut events = vec![0., 1.];
        let mut last = -1.;
        for &p in self.phases {
            charge(budget, stop, 1)?;
            if !(p > last && (0.0..1.0).contains(&p)) {
                return Err(Error::Invalid);
            }
            last = p;
            events.push(1. - p);
            let f = turns.fract();
            events.push(if f >= p { f - p } else { 1. + f - p });
        }
        charge(
            budget,
            stop,
            events.len() as u64 * u64::from(events.len().ilog2() + 1),
        )?;
        events.sort_unstable_by(f64::total_cmp);
        events.dedup();
        Ok(events)
    }

    /// Sample a closed preview and orient it outwards.
    ///
    /// Call only for a solid filling each radial ray continuously from
    /// the axis up to a single positive radius. The nonpositive set on a
    /// cap must likewise be the filled disc up to that ray's boundary:
    /// a field clipped by the two end planes may be zero on its caps.
    /// Between stations the radius may vary. Neither uniqueness nor
    /// geometric fidelity between samples is proved by this operation.
    ///
    /// Rejects missing brackets and indistinguishable stations. Checks
    /// triangle links and closure, not self-contact. There are no octree
    /// cells, so both cell counters in the preview are empty. All
    /// provider calls use the caller's shared work and cancellation.
    pub fn preview(
        self,
        field: &dyn Field,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Mesh, Error> {
        charge(budget, stop, 0)?;
        let [a, b] = self.ends;
        let turns = (b - a) / self.pitch.abs();
        let events = self.events(turns, budget, stop)?;
        let mut run = Sampler {
            field,
            budget,
            stop,
            mesh: Mesh::default(),
        };
        let caps = [
            run.vertex([0., 0., a], self)?,
            run.vertex([0., 0., b], self)?,
        ];
        let first = run.column(self, turns, 0.)?;
        let mut prev = None;
        for pair in events.windows(2) {
            let &[l, h] = pair else {
                return Err(Error::Defect);
            };
            let n = ((h - l) * f64::from(self.sectors)).ceil().max(1.) as u32;
            for i in 1..=n {
                let t = if i == n {
                    h
                } else {
                    l + (h - l) * (f64::from(i) / f64::from(n))
                };
                if h == 1. && i == n {
                    break;
                }
                let col = run.column(self, turns, t)?;
                run.connect(self, caps, prev.as_ref().unwrap_or(&first), &col, 0)?;
                prev = Some(col);
            }
        }
        // At one turn, helix k becomes helix k+1 on the first ray.
        run.connect(
            self,
            caps,
            prev.as_ref().ok_or(Error::Unknown)?,
            &first,
            self.phases.len(),
        )?;
        run.mesh
            .check_closed(&mut Work::Shared(run.budget, run.stop))
            .map_err(|e| match e {
                MeshError::Field(cause) => cause,
                _ => Error::Unknown,
            })?;
        charge(run.budget, run.stop, 0)?;
        Ok(run.mesh)
    }
}

impl Sampler<'_> {
    fn vertex(&mut self, p: Vec3, spec: Screw<'_>) -> Result<u32, Error> {
        let id = u32::try_from(self.mesh.vertices.len()).map_err(|_| Error::Limit)?;
        if id >= spec.max_vertices {
            return Err(Error::Limit);
        }
        self.mesh.vertices.push(p);
        Ok(id)
    }

    fn root(&mut self, spec: Screw<'_>, [c, s]: [f64; 2], z: f64, cap: bool) -> Result<u32, Error> {
        let point = |r: f64| [r * c, r * s, z];
        let mut value = |r| {
            charge(self.budget, self.stop, 1)?;
            let result = self.field.sample_with(point(r), self.budget, self.stop);
            if matches!(result, Ok(_) | Err(Error::Unknown | Error::Unsupported)) {
                charge(self.budget, self.stop, 0)?;
            }
            let v = result?;
            if !v.is_finite() {
                return Err(Error::Invalid);
            }
            Ok(v)
        };
        let [mut a, mut b] = spec.radii;
        let inside = |v: f64| v < 0. || (cap && v == 0.);
        if (a > 0. && !inside(value(0.)?)) || !inside(value(a)?) || value(b)? <= 0. {
            return Err(Error::Unknown);
        }
        while b - a > spec.width {
            let m = a.midpoint(b);
            if !(a < m && m < b) {
                return Err(Error::Unknown);
            }
            if value(m)? <= 0. { a = m } else { b = m }
        }
        let p = point(a.midpoint(b));
        if p[0] == 0. && p[1] == 0. {
            return Err(Error::Unknown);
        }
        self.vertex(p, spec)
    }

    fn column(&mut self, spec: Screw<'_>, turns: f64, t: f64) -> Result<Column, Error> {
        let (s, c) = sin_cos(core::f64::consts::TAU * t);
        let direction = [c, s * spec.pitch.signum()];
        let [a, b] = spec.ends;
        let bottom = self.root(spec, direction, a, true)?;
        let top = self.root(spec, direction, b, true)?;
        let mut rows = Vec::new();
        let mut previous = a;
        let whole = turns.floor() as i64;
        // Include an extra pitch at each end for clamping and the wrap.
        for k in -2..=whole + 1 {
            for &p in spec.phases {
                charge(self.budget, self.stop, 1)?;
                let start = -(k as f64) - p;
                let end = ((whole - k) as f64 + turns.fract()) - p;
                rows.push(if t <= start {
                    bottom
                } else if t >= end {
                    top
                } else {
                    let z = if t - start < end - t {
                        a + (t - start) * spec.pitch.abs()
                    } else {
                        b - (end - t) * spec.pitch.abs()
                    };
                    if !(previous < z && z < b) {
                        return Err(Error::Unknown);
                    }
                    previous = z;
                    self.root(spec, direction, z, false)?
                });
            }
        }
        Ok(Column {
            bottom,
            top,
            rows,
            direction,
        })
    }

    fn connect(
        &mut self,
        spec: Screw<'_>,
        caps: [u32; 2],
        l: &Column,
        r: &Column,
        skip: usize,
    ) -> Result<(), Error> {
        let det = l.direction[0] * r.direction[1] - l.direction[1] * r.direction[0];
        if det * spec.pitch.signum() <= 0. {
            return Err(Error::Unknown);
        }
        let mut tri = |mut v: [u32; 3]| {
            if spec.pitch < 0. {
                v.swap(1, 2);
            }
            self.mesh.triangles.push(v);
        };
        tri([caps[0], r.bottom, l.bottom]);
        tri([caps[1], l.top, r.top]);
        for (left, right) in l.rows.windows(2).zip(r.rows.windows(2).skip(skip)) {
            charge(self.budget, self.stop, 1)?;
            let (&[a, d], &[b, c]) = (left, right) else {
                return Err(Error::Defect);
            };
            // A clipped edge is a single indexed cap point.
            if b != c {
                tri([a, b, c]);
            }
            if a != d {
                tri([a, c, d]);
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests;
