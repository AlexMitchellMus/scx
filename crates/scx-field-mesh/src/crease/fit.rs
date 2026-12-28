// Written for solidcorex.
//! Use field signs for projection and screening, with no distance assumption.
use super::split::{Vertex, child_direction};
use super::{MeshError, Pass, Result, Vec3, dot, norm, normal, size, sub, unit};

fn offset([x, y, z]: Vec3, [a, b, c]: Vec3, t: f64) -> Vec3 {
    [x + t * a, y + t * b, z + t * c]
}

impl Pass<'_, '_> {
    fn sample(&mut self, p: Vec3) -> Result<f64> {
        self.work.step()?;
        if !p.into_iter().all(f64::is_finite) {
            return Err(MeshError::Precision);
        }
        let v = self.work.sample(self.field, p).map_err(MeshError::Field)?;
        if !v.is_finite() {
            return Err(MeshError::InvalidInput);
        }
        Ok(v)
    }

    pub(super) fn direction(&mut self, p: Vec3) -> Result<Option<Vec3>> {
        let mut g = [0.; 3];
        let h = self.probe * 0.02;
        for (i, x) in g.iter_mut().enumerate() {
            let mut a = p;
            let mut b = p;
            *a.get_mut(i).ok_or(MeshError::InvalidInput)? -= h;
            *b.get_mut(i).ok_or(MeshError::InvalidInput)? += h;
            if a == p || b == p {
                return Ok(None);
            }
            *x = self.sample(b)? - self.sample(a)?;
        }
        Ok(unit(g))
    }

    pub(super) fn propose(&mut self, p: Vec3, q: Vec3, g: Vec3, h: Vec3) -> Result<Option<Vec3>> {
        // Smooth turns need no fold. Nearly opposed tangents give an
        // ill-conditioned bisector, as on opposite sides of a thin wall.
        let cos = dot(g, h);
        if cos <= -0.94 || cos >= 0.95 {
            return Ok(None);
        }
        let Some(axis) = unit(offset(g, h, 1.)) else {
            return Ok(None);
        };
        let d = sub(q, p);
        let width = norm(d);
        if !width.is_normal() {
            return Ok(None);
        }
        // In the chord/bisector plane, x=p+t*d+y*axis. Since the unit
        // normals have equal projection along the bisector, subtracting
        // the two tangent plane equations eliminates y.
        let l = dot(g, d);
        let r = dot(h, d);
        if (r - l).abs() <= 0.04 * width {
            return Ok(None);
        }
        let t = r / (r - l);
        let y = -l * t / dot(g, axis);
        if !(0.004 < t && t < 0.996 && y.abs() < 1.3 * width && y.abs() > 0.005 * self.probe) {
            return Ok(None);
        }
        let candidate = offset(offset(p, d, t), axis, y);
        let Some(delta) = self.project(candidate, axis, 0.18 * width)? else {
            return Ok(None);
        };
        Ok((delta.abs() < 0.28 * y.abs() + 0.025 * self.probe)
            .then(|| offset(candidate, axis, delta)))
    }

    pub(super) fn chord(&mut self, p: Vec3, q: Vec3, g: Vec3, h: Vec3) -> Result<Option<Vec3>> {
        if dot(g, h) < 0.95 {
            return Ok(None);
        }
        let Some(axis) = unit(offset(g, h, 1.)) else {
            return Ok(None);
        };
        let d = sub(q, p);
        let l = dot(g, d);
        let r = dot(h, d);
        // For a circular arc, (r-l)/8 is the first-order estimate of
        // signed midpoint displacement. On a short smooth chord the
        // two slopes should also be roughly equal and opposite.
        let sag = (r - l) * 0.125;
        let size = sag.abs();
        if !size.is_normal() || size <= 0.12 * self.probe || (r + l).abs() > 0.32 * (r - l).abs() {
            return Ok(None);
        }
        let mid = offset(p, d, 0.5);
        let limit = (0.14 * norm(d)).min(1.8 * size + 0.25 * self.probe);
        let Some(delta) = self.project(mid, axis, limit)? else {
            return Ok(None);
        };
        Ok(
            (delta.abs() > 0.2 * self.probe && (delta - sag).abs() < 0.45 * size)
                .then(|| offset(mid, axis, delta)),
        )
    }

    fn project(&mut self, candidate: Vec3, axis: Vec3, limit: f64) -> Result<Option<f64>> {
        let mut lo = -limit;
        let mut hi = limit;
        if self.sample(offset(candidate, axis, lo))? >= 0.
            || self.sample(offset(candidate, axis, hi))? <= 0.
        {
            return Ok(None);
        }
        for _ in 0..20 {
            let mid = lo.midpoint(hi);
            let v = self.sample(offset(candidate, axis, mid))?;
            if v == 0. {
                lo = mid;
                hi = mid;
                break;
            }
            if v < 0. {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Ok(Some(lo.midpoint(hi)))
    }

    // Check the centroid and one point toward each side. A smaller
    // offset can resolve a thin sheet missed at the largest offset.
    fn misses(&mut self, tri: [Vec3; 3], axis: Vec3) -> Result<(usize, bool)> {
        let [a, b, c] = tri;
        let mix = |[x, y, z]: Vec3, [u, v, w]: Vec3, [r, s, t]: Vec3, alpha: f64, beta: f64| {
            [
                alpha * x + beta * (u + r),
                alpha * y + beta * (v + s),
                alpha * z + beta * (w + t),
            ]
        };
        let mut count = 0;
        let mut reversed = false;
        for p in [
            mix(a, b, c, 1. / 3., 1. / 3.),
            mix(a, b, c, 0.1, 0.45),
            mix(b, c, a, 0.1, 0.45),
            mix(c, a, b, 0.1, 0.45),
        ] {
            let mut step = self.probe;
            let mut back = false;
            let mut ok = false;
            for _ in 0..6 {
                let l = self.sample(offset(p, axis, -step))?;
                let r = self.sample(offset(p, axis, step))?;
                if l < 0. && r > 0. {
                    ok = true;
                    break;
                }
                back |= l > 0. && r < 0.;
                step *= 0.25;
            }
            if !ok {
                count += 1;
                reversed |= back;
            }
        }
        Ok((count, reversed))
    }

    pub(super) fn accept(&mut self, before: [Vec3; 3], children: &[[Vertex; 3]]) -> Result<bool> {
        // One size for the face and its children, whose areas are compared.
        let size = size(before);
        let n = normal(before, size);
        let Some(axis) = unit(n) else {
            return Ok(false);
        };
        let (limit, _) = self.misses(before, axis)?;
        let mut count = 0;
        for tri in children {
            let after = tri.map(|v| v.p);
            let m = normal(after, size);
            let Some(dir) = child_direction(m, axis, norm(n)) else {
                return Ok(false);
            };
            let (num, back) = self.misses(after, dir)?;
            count += num;
            if back || count > limit {
                return Ok(false);
            }
        }
        Ok(true)
    }
}
