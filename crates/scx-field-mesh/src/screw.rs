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

// Rounding in a phase or a difference of two, in turns.
const PHASE_ROUNDING: f64 = 16. * f64::EPSILON;
// The largest part of the closest phase spacing by which rounding in the
// turn count may move one cap's crossings against the other's.
const MAX_SHIFT: f64 = 1e-6;

// The number of turns, `whole + part`. `part` is in [0, 1).
#[derive(Clone, Copy)]
struct Turns {
    whole: i64,
    part: f64,
}

// An angle in turns. A line that meets a cap exactly here is named by the
// index of its phase, so a clamped row never depends on a rounded compare.
#[derive(Clone, Copy, Default)]
struct Station {
    at: f64,
    bottom: Option<usize>,
    top: Option<usize>,
}

#[derive(Clone, Copy)]
enum Crossing {
    Cut,
    Bottom(usize),
    Top(usize),
}

impl Station {
    fn add(&mut self, crossing: Crossing) -> Result<(), Error> {
        let taken = match crossing {
            Crossing::Cut => None,
            Crossing::Bottom(i) => self.bottom.replace(i),
            Crossing::Top(i) => self.top.replace(i),
        };
        // Two lines cannot cross one cap at the same angle.
        if taken.is_some() {
            return Err(Error::Unknown);
        }
        Ok(())
    }
}

struct Column {
    bottom: u32,
    top: u32,
    rows: Vec<u32>,
    direction: [f64; 2],
}

impl Screw<'_> {
    // Check the controls and count the turns. A length of 0.3 at pitch 0.1
    // is three turns, though the quotient falls just short of three. Only a
    // crossing of one cap against a crossing of the other, or against the
    // cut at angle zero, depends on this count. On one cap it cancels
    // between two phases. So take the count at which the nearest such pair
    // coincides, if that lies within the rounding of the count.
    fn turns(self, budget: &mut Budget, stop: &Stop) -> Result<Turns, Error> {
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
            && self.sectors >= 3)
        {
            return Err(Error::Invalid);
        }
        let (Some(first), Some(last)) = (self.phases.first(), self.phases.last()) else {
            return Err(Error::Invalid);
        };
        let turns = (b - a) / self.pitch.abs();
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
        let mut spacing = first + (1. - last);
        let mut previous = -1.;
        for &p in self.phases {
            charge(budget, stop, 1)?;
            if !(p > previous && (0.0..1.0).contains(&p)) {
                return Err(Error::Invalid);
            }
            spacing = spacing.min(p - previous);
            previous = p;
        }
        if spacing <= 4. * PHASE_ROUNDING {
            return Err(Error::Unknown);
        }
        let mut best = Turns {
            whole: turns.floor() as i64,
            part: turns.fract(),
        };
        let mut shift = 8. * f64::EPSILON * ((a.abs() + b.abs()) / self.pitch.abs() + 1.);
        let mut near = false;
        let search = u64::from(self.phases.len().ilog2() + 1);
        // The cut counts as a line of phase zero.
        for &p in [0.].iter().chain(self.phases) {
            charge(budget, stop, search)?;
            let line = (turns.fract() + p).fract();
            let k = self.phases.partition_point(|&q| q < line);
            let below = k.checked_sub(1).and_then(|k| self.phases.get(k));
            for &q in [below, self.phases.get(k), Some(first), Some(last)]
                .into_iter()
                .flatten()
            {
                let part = if q < p { 1. + (q - p) } else { q - p };
                let whole = (turns - part).round();
                let off = ((turns - part) - whole).abs();
                if off < shift || (off == shift && !near) {
                    best = Turns {
                        whole: whole as i64,
                        part,
                    };
                    (shift, near) = (off, true);
                }
            }
        }
        // Rounding this large could take one line's crossing for another's.
        if (best.whole == 0 && best.part == 0.)
            || best.whole < 0
            || (near && shift > MAX_SHIFT * spacing)
        {
            return Err(Error::Unknown);
        }
        Ok(best)
    }

    // The cut and every crossing of a line with a cap, in order. Within
    // each interval between them the set of interior rows stays fixed.
    fn stations(
        self,
        turns: Turns,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Station>, Error> {
        let mut events = vec![(0., Crossing::Cut), (1., Crossing::Cut)];
        for (i, &p) in self.phases.iter().enumerate() {
            charge(budget, stop, 1)?;
            events.push((1. - p, Crossing::Bottom(i)));
            let t = turns.part - p;
            events.push((if t < 0. { 1. + t } else { t }, Crossing::Top(i)));
        }
        charge(
            budget,
            stop,
            events.len() as u64 * u64::from(events.len().ilog2() + 1),
        )?;
        events.sort_unstable_by(|(s, _), (t, _)| s.total_cmp(t));
        let mut stations: Vec<Station> = Vec::with_capacity(events.len());
        let mut last = 0.;
        for (t, crossing) in events {
            if let Some(station) = stations.last_mut()
                && t - last <= PHASE_ROUNDING
            {
                station.add(crossing)?;
            } else {
                let mut station = Station {
                    at: t,
                    ..Station::default()
                };
                station.add(crossing)?;
                stations.push(station);
            }
            last = t;
        }
        // A full turn is the cut again.
        let (Some(end), Some(cut)) = (stations.pop(), stations.first_mut()) else {
            return Err(Error::Unknown);
        };
        if let Some(i) = end.bottom {
            cut.add(Crossing::Bottom(i))?;
        }
        if let Some(i) = end.top {
            cut.add(Crossing::Top(i))?;
        }
        Ok(stations)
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
    /// Rejects missing brackets and indistinguishable stations. A crossing
    /// with one cap and a crossing with the other share a station when they
    /// differ only by rounding of the ends and the pitch. Two phases never
    /// do. If that rounding is not negligible against the closest phase
    /// spacing, or two rows get the same height, returns Unknown. Checks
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
        let turns = self.turns(budget, stop)?;
        let stations = self.stations(turns, budget, stop)?;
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
        let (cut, rest) = stations.split_first().ok_or(Error::Defect)?;
        let first = run.column(self, turns, *cut)?;
        let mut prev = None;
        let mut low = cut.at;
        for next in rest.iter().map(Some).chain([None]) {
            let high = next.map_or(1., |s| s.at);
            let n = ((high - low) * f64::from(self.sectors)).ceil().max(1.) as u32;
            let between = (1..n).map(|i| Station {
                at: low + (high - low) * (f64::from(i) / f64::from(n)),
                ..Station::default()
            });
            for station in between.chain(next.copied()) {
                let col = run.column(self, turns, station)?;
                run.connect(self, caps, prev.as_ref().unwrap_or(&first), &col, 0)?;
                prev = Some(col);
            }
            low = high;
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

    fn column(&mut self, spec: Screw<'_>, turns: Turns, station: Station) -> Result<Column, Error> {
        let (s, c) = sin_cos(core::f64::consts::TAU * station.at);
        let direction = [c, s * spec.pitch.signum()];
        let [a, b] = spec.ends;
        let bottom = self.root(spec, direction, a, true)?;
        let top = self.root(spec, direction, b, true)?;
        let mut rows = Vec::new();
        let mut previous = a;
        // Include extra pitches at each end for clamping and the wrap.
        for k in -2..=turns.whole + 2 {
            for (i, &p) in spec.phases.iter().enumerate() {
                charge(self.budget, self.stop, 1)?;
                // Turns above the bottom and below the top. A line named by
                // the station is a whole number of turns from that cap.
                let rise = station.at + p;
                let up = k as f64
                    + if station.bottom == Some(i) {
                        rise.round()
                    } else {
                        rise
                    };
                let fall = turns.part - rise;
                let down = (turns.whole - k) as f64
                    + if station.top == Some(i) {
                        fall.round()
                    } else {
                        fall
                    };
                rows.push(if up <= 0. {
                    bottom
                } else if down <= 0. {
                    top
                } else {
                    let z = if up < down {
                        a + up * spec.pitch.abs()
                    } else {
                        b - down * spec.pitch.abs()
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
