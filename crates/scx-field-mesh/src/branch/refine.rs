// Written for solidcorex. Apache-2.0.
//! Collect dyadic planes in a first pass. An inserted plane spans the
//! domain, so either cell at a shared face uses the same vertices and keys.
use super::{Aabb, Build, Error, Field, Grid, MeshError, Vec3, Work, mid};
use std::collections::BTreeSet;

// Coordinates are fractions of a single parent cell. Pair searches
// descend to 1/128 of a cell. The volumetric search uses 15^3 interior
// points at most, leaving the finer ticks for the two-dimensional search.
const TICKS: u16 = 128;
const POCKET_STEP: u16 = TICKS / 16;
type Cut = (u32, u16); // Original slab index and interior tick.
pub(super) type Plan = [Vec<Cut>; 3];

pub(super) struct Search {
    pub(super) remaining: usize,
    cuts: [BTreeSet<Cut>; 3],
}

fn coordinate(lo: f64, hi: f64, tick: u16) -> f64 {
    match tick {
        0 => lo,
        TICKS => hi,
        _ => lo + (hi - lo) * (f64::from(tick) / f64::from(TICKS)),
    }
}

impl Search {
    pub(super) fn new(remaining: usize) -> Self {
        Self {
            remaining,
            cuts: Default::default(),
        }
    }

    fn probe(
        &mut self,
        work: &mut Work<'_>,
        f: &dyn Field,
        p: Vec3,
    ) -> Result<Option<f64>, MeshError> {
        if self.remaining == 0 {
            return Ok(None);
        }
        self.remaining -= 1;
        work.step()?;
        match work.sample(f, p) {
            Ok(value) if value.is_finite() => Ok(Some(value)),
            Ok(_) => Err(MeshError::InvalidInput),
            Err(Error::Unsupported | Error::Unknown) => Ok(None),
            Err(e) => Err(MeshError::Field(e)),
        }
    }

    // A hidden component, or a channel through an otherwise uniform cell.
    // Refine only directions in which both endpoints miss the interior sign.
    pub(super) fn pocket(
        &mut self,
        work: &mut Work<'_>,
        f: &dyn Field,
        cell: Aabb,
        grid: Grid,
    ) -> Result<(), MeshError> {
        // The leaf already sampled all eight corners successfully. We
        // need a known reference sign to identify an interior change.
        let Some(first) = self.probe(work, f, cell.min)? else {
            return Ok(());
        };
        for x in ticks() {
            for y in ticks() {
                for z in ticks() {
                    let mut p = cell.min;
                    for ((value, hi), tick) in p.iter_mut().zip(cell.max).zip([x, y, z]) {
                        *value = coordinate(*value, hi, tick);
                    }
                    let Some(sample) = self.probe(work, f, p)? else {
                        if self.remaining == 0 {
                            return Ok(());
                        }
                        // An unknown point says nothing about later probes.
                        continue;
                    };
                    if (first < 0.) == (sample < 0.) {
                        continue;
                    }
                    if self.bracket(work, f, cell, grid, p, sample)? {
                        return Ok(());
                    }
                }
            }
        }
        Ok(())
    }

    fn bracket(
        &mut self,
        work: &mut Work<'_>,
        f: &dyn Field,
        cell: Aabb,
        grid: Grid,
        p: Vec3,
        sample: f64,
    ) -> Result<bool, MeshError> {
        let mut found = false;
        for (axis, slab) in grid.into_iter().enumerate() {
            let mut endpoint = p;
            let mut bracketed = true;
            // A zero there counts as the other sign. The wall can lie on the
            // cell face, and without planes this cell would miss the gap
            // while its neighbor lays a second sheet on the same wall.
            for end in [cell.min, cell.max] {
                *endpoint.get_mut(axis).ok_or(MeshError::InvalidInput)? =
                    *end.get(axis).ok_or(MeshError::InvalidInput)?;
                if self
                    .probe(work, f, endpoint)?
                    .is_none_or(|v| v != 0. && (v < 0.) == (sample < 0.))
                {
                    bracketed = false;
                    break;
                }
            }
            if bracketed {
                let cuts = self.cuts.get_mut(axis).ok_or(MeshError::InvalidInput)?;
                for t in ticks() {
                    work.step()?;
                    cuts.insert((slab, t));
                }
                found = true;
            }
        }
        Ok(found)
    }

    fn add_neighbors(
        &mut self,
        work: &mut Work<'_>,
        grid: Grid,
        axis: usize,
        u: u16,
        v: u16,
    ) -> Result<(), MeshError> {
        // The third direction is the bracketing ray. Refine the other two.
        let mut ticks = [Some(u), Some(v), None];
        ticks.rotate_right(axis);
        for ((cuts, slab), tick) in self.cuts.iter_mut().zip(grid).zip(ticks) {
            let Some(t) = tick else { continue };
            cuts.insert((slab, t));
            // Both t and the dyadic steps lie in 1..128.
            let mut step = 1;
            while step < TICKS {
                work.step()?;
                for q in [t.saturating_sub(step), t + step] {
                    if (1..TICKS).contains(&q) {
                        cuts.insert((slab, q));
                    }
                }
                step *= 2;
            }
        }
        Ok(())
    }

    pub(super) fn pairs(
        &mut self,
        work: &mut Work<'_>,
        fields: &[&dyn Field],
        unknown: u64,
        cell: Aabb,
        grid: Grid,
    ) -> Result<(), MeshError> {
        let candidates = fields
            .iter()
            .enumerate()
            .filter(|(i, _)| unknown & (1u64 << i) != 0);
        for (i, &f) in candidates.clone() {
            for (j, &g) in candidates.clone() {
                if i == j {
                    continue;
                }
                for axis in 0..3 {
                    if self.remaining == 0 {
                        return Ok(());
                    }
                    let mut ray = Ray {
                        search: self,
                        work,
                        f,
                        g,
                        cell,
                        axis,
                    };
                    if let Some([u, v]) = ray.witness()? {
                        return self.add_neighbors(work, grid, axis, u, v);
                    }
                }
            }
        }
        Ok(())
    }

    pub(super) fn finish(&mut self, work: &mut Work<'_>) -> Result<Option<Plan>, MeshError> {
        if self.cuts.iter().all(BTreeSet::is_empty) {
            return Ok(None);
        }
        let mut plan = Plan::default();
        for (axis, cuts) in plan.iter_mut().zip(std::mem::take(&mut self.cuts)) {
            for cut in cuts {
                work.step()?;
                axis.push(cut);
            }
        }
        Ok(Some(plan))
    }
}

fn ticks() -> impl Iterator<Item = u16> {
    (POCKET_STEP..TICKS).step_by(usize::from(POCKET_STEP))
}

// Parameterize one surface by axis-parallel lines in a leaf. When all four
// corners give the same sign on the other field, look for the opposite sign
// between them. Failure to bracket a root is inconclusive.
struct Ray<'a, 'b> {
    search: &'a mut Search,
    work: &'a mut Work<'b>,
    f: &'a dyn Field,
    g: &'a dyn Field,
    cell: Aabb,
    axis: usize,
}

impl Ray<'_, '_> {
    fn gap(&mut self, u: u16, v: u16) -> Result<Option<f64>, MeshError> {
        let mut ticks = [Some(u), Some(v), None];
        ticks.rotate_right(self.axis);
        let mut a = self.cell.min;
        let mut b = self.cell.max;
        for ((lo, hi), t) in a.iter_mut().zip(&mut b).zip(ticks) {
            if let Some(t) = t {
                *lo = coordinate(*lo, *hi, t);
                *hi = *lo;
            }
        }
        let Some(left) = self.search.probe(self.work, self.f, a)? else {
            return Ok(None);
        };
        let Some(right) = self.search.probe(self.work, self.f, b)? else {
            return Ok(None);
        };
        if (left < 0.) == (right < 0.) {
            return Ok(None);
        }
        for _ in 0..crate::EDGE_BISECTIONS {
            let m = mid(a, b);
            if m == a || m == b {
                break;
            }
            let Some(value) = self.search.probe(self.work, self.f, m)? else {
                return Ok(None);
            };
            if (left < 0.) == (value < 0.) {
                a = m;
            } else {
                b = m;
            }
        }
        // The first zero is bracketed, not known exactly. A midpoint
        // alone can put two parallel sheets in the wrong order. Require
        // the same strict sign at both ends as well. This is still a
        // sampling test, since another crossing can lie between samples.
        let Some(value) = self.search.probe(self.work, self.g, mid(a, b))? else {
            return Ok(None);
        };
        if value == 0. {
            return Ok(None);
        }
        for endpoint in [a, b] {
            let Some(side) = self.search.probe(self.work, self.g, endpoint)? else {
                return Ok(None);
            };
            if side == 0. || (side < 0.) != (value < 0.) {
                return Ok(None);
            }
        }
        Ok(Some(value))
    }

    fn witness(&mut self) -> Result<Option<[u16; 2]>, MeshError> {
        let Some(first) = self.gap(0, 0)? else {
            return Ok(None);
        };
        let sign = first.signum();
        for (u, v) in [(0, TICKS), (TICKS, 0), (TICKS, TICKS)] {
            if !self.gap(u, v)?.is_some_and(|r| sign * r > 0.) {
                return Ok(None);
            }
        }
        // Coordinate descent on a dyadic lattice, ending strictly inside
        // the leaf. Only the final sign change justifies a refinement.
        let [mut u, mut v] = [TICKS / 2; 2];
        let mut stride = TICKS / 4;
        while stride > 0 {
            u = seek(u, stride, sign, |q| self.gap(q, v))?;
            v = seek(v, stride, sign, |q| self.gap(u, q))?;
            stride /= 2;
        }
        Ok(self.gap(u, v)?.filter(|r| r * sign < 0.).map(|_| [u, v]))
    }
}

fn seek(
    center: u16,
    stride: u16,
    sign: f64,
    mut gap: impl FnMut(u16) -> Result<Option<f64>, MeshError>,
) -> Result<u16, MeshError> {
    let mut best = f64::INFINITY;
    let mut point = center;
    // The center starts two strides from either end. After one step
    // it is still at least two of the next, halved strides from each end.
    for q in [center, center - stride, center + stride] {
        if let Some(r) = gap(q)?
            && r * sign < best
        {
            best = r * sign;
            point = q;
        }
    }
    Ok(point)
}

type Segment = (u32, f64, f64);

fn segments(
    work: &mut Work<'_>,
    cuts: &[Cut],
    slab: u32,
    lo: f64,
    hi: f64,
) -> Result<Vec<Segment>, MeshError> {
    let start = cuts.partition_point(|&(index, _)| index < slab);
    let mut id = slab
        .checked_add(u32::try_from(start).map_err(|_| MeshError::Precision)?)
        .ok_or(MeshError::Precision)?;
    let mut a = lo;
    let mut parts = Vec::new();
    let interior = cuts
        .get(start..)
        .ok_or(MeshError::Precision)?
        .iter()
        .take_while(|&&(index, _)| index == slab)
        .map(|&(_, tick)| tick);
    for tick in interior.chain([TICKS]) {
        work.step()?;
        let b = coordinate(lo, hi, tick);
        if b <= a || !b.is_finite() {
            return Err(MeshError::Precision);
        }
        parts.push((id, a, b));
        a = b;
        // The upper corner uses id+1. Reserve u32::MAX for the key sentinel.
        id = id
            .checked_add(1)
            .filter(|&i| i < u32::MAX)
            .ok_or(MeshError::Precision)?;
    }
    Ok(parts)
}

impl Build<'_, '_> {
    pub(super) fn subdivide(
        &mut self,
        cell: Aabb,
        grid: Grid,
        plan: &Plan,
    ) -> Result<(), MeshError> {
        let [x, y, z] = grid;
        let [a, b, c] = cell.min;
        let [d, e, f] = cell.max;
        let [xs, ys, zs] = plan;
        let xs = segments(&mut self.work, xs, x, a, d)?;
        let ys = segments(&mut self.work, ys, y, b, e)?;
        let zs = segments(&mut self.work, zs, z, c, f)?;
        let split = xs.len() > 1 || ys.len() > 1 || zs.len() > 1;
        for &(i, x0, x1) in &xs {
            for &(j, y0, y1) in &ys {
                for &(k, z0, z1) in &zs {
                    let part = Aabb {
                        min: [x0, y0, z0],
                        max: [x1, y1, z1],
                    };
                    if !split || self.active(part)?.is_some() {
                        self.leaf(part, [i, j, k])?;
                    }
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests;
