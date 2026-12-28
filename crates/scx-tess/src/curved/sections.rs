// Written for solidcorex. Apache-2.0.
//! Whole sections of a round opening quadratically from a single vertex (#700).
//!
//! A pole's many parameters name one vertex. Their spacing is for a
//! triangulation in the chart. Carrying it down the whole round can multiply
//! the number of points, and inserting a centroid into a failed triangle
//! leaves its long diagonal in place. Instead join consecutive sections
//! directly. Only the real end arc determines the number of fan triangles.
//! All of them still go through the ordinary triangle reader.

use super::{Budget, Point2, Points, Split, Stop, Surface, TessError};
use crate::shape::cuttable;

/// How many zones apart two stations on a segment may be and still be one: past the one zone
/// within which a straight edge takes no second point (`Straight::slot` in `crate::face`), as
/// the distance is read off the chord.
const NEAR: f64 = 2.0;

/// The same in units in the last place of the parameter: past what a curved edge takes for one
/// of its samples ([`crate::edge::station_slack`]).
const ULPS: f64 = 512.0;

/// Local indices on both rails, from the tip out, and along the far arc
/// from the first rail to the second. The pole runs the same way as the arc.
pub(crate) struct Sections {
    rails: [Vec<u32>; 2],
    arc: Vec<u32>,
    pole: Vec<u32>,
    reverse: bool,
}

impl Sections {
    /// The three real polylines, in loop order starting after the
    /// collapsed edge. Gather omits the last point of each use. The
    /// number of intervals, not a pcurve's representation or bounding
    /// box, therefore locates the corners. Only the two rails need an
    /// affine parameter, and only to request a missing station.
    pub(crate) fn on_wire(
        face: scx_brep::Face<'_>,
        mesh: &super::Mesh,
        lines: &super::Lines<'_>,
        s: &Points,
        zone: f64,
    ) -> Option<(Self, Vec<Split>)> {
        use scx_brep::{EdgeShape, UseGeom};
        use scx_curve::Curve2;

        let mut uses = face.uses().take(5).collect::<Vec<_>>();
        let i = uses
            .iter()
            .position(|u| matches!(u.edge().shape(), EdgeShape::Collapsed))?;
        uses.rotate_left(i);
        let [_, a, end, b] = uses.as_slice() else {
            return None;
        };
        let count = |u: &scx_brep::Use<'_>| {
            if !matches!(u.edge().shape(), EdgeShape::Curve { .. })
                || !matches!(u.geom(), UseGeom::Pcurve { .. })
            {
                return None;
            }
            let line = *lines.line_of.get(u.edge().id().index())?;
            mesh.edges.get(line)?.points.len().checked_sub(1)
        };
        let r = Self::of(s, [count(a)?, count(end)?, count(b)?])?;
        let cuts = r.align(s, zone)?;
        if !cuts.is_empty()
            && ![a, b].iter().all(|u| {
                matches!(
                    u.geom(),
                    UseGeom::Pcurve {
                        curve: Curve2::Line(_),
                        ..
                    }
                )
            })
        {
            return None;
        }
        Some((r, cuts))
    }

    /// Walk one unbroken, unconstrained ring. Keep all its points,
    /// including a trimmed end section, in their original order.
    /// The end must run strictly across the two rails and stay wholly
    /// beyond the last interior row. Any other face is filled, or refused, as before.
    pub(super) fn of(s: &Points, intervals: [usize; 3]) -> Option<Self> {
        let n = s.uv.len();
        if intervals.contains(&0)
            || s.rings.as_slice() != [(0, n)]
            || s.segments.len() != n
            || s.shape.is_some()
            || s.fan.is_some()
            || !s.guides.is_empty()
            || !s.fans.is_empty()
            || !s.creases.is_empty()
            || !s.strips.is_empty()
            || !s.apart.is_empty()
            || !s.across.is_empty()
            || s.segments
                .iter()
                .enumerate()
                .any(|(i, &[a, b])| a as usize != i || b as usize != (i + 1) % n)
        {
            return None;
        }
        let [a, width, b] = intervals;
        let far = a.checked_add(width)?;
        let last = far.checked_add(b)?;
        if last >= n || s.pole.len() != n {
            return None;
        }
        let start = (0..n)
            .find(|&i| s.pole.get(i) == Some(&true) && s.pole.get((i + 1) % n) == Some(&false))?;
        let indices = (0..=n)
            .map(|k| u32::try_from((start + k) % n).ok())
            .collect::<Option<Vec<_>>>()?;
        let point = |i: u32| s.uv.get(i as usize).copied();
        let tip = s.uv.get(start)?.x;
        let vertex = s.mesh.get(start)?.as_ref()?;
        for (k, &i) in indices.iter().enumerate() {
            let on = k == 0 || k >= last;
            if *s.pole.get(i as usize)? != on
                || (on && (point(i)?.x != tip || s.mesh.get(i as usize)?.as_ref()? != vertex))
            {
                return None;
            }
        }
        let mut bottom = indices.get(..=a)?.to_vec();
        let mut top = indices.get(far..=last)?.to_vec();
        top.reverse();
        let mut arc = indices.get(a..=far)?.to_vec();
        let mut pole = indices.get(last..)?.to_vec();
        pole.reverse();
        if point(*pole.first()?)?.y > point(*pole.last()?)?.y {
            std::mem::swap(&mut bottom, &mut top);
            arc.reverse();
            pole.reverse();
        }
        let reverse = point(*bottom.last()?)?.x < tip;
        let along = |p: Point2| if reverse { -p.x } else { p.x };
        // The far corner can be gathered from the end pcurve, with
        // a last-bit difference from the rail. Never snap that point.
        // Keep the interior v levels strictly between the two rails.
        let low = point(*bottom.first()?)?.y;
        let high = point(*top.first()?)?.y;
        let noise = 32.0 * f64::EPSILON * low.abs().max(high.abs());
        if high - low <= 2.0 * noise
            || (width > 1
                && (point(*arc.get(1)?)?.y <= low + noise
                    || point(*arc.get(width - 1)?)?.y >= high - noise))
        {
            return None;
        }
        let mut before = along(*s.uv.get(start)?);
        for rail in [&bottom, &top] {
            let v = point(*rail.first()?)?.y;
            for pair in rail.windows(2) {
                let &[i, j] = pair else { return None };
                let (p, q) = (point(i)?, point(j)?);
                if (q.y - v).abs() > noise || along(p) >= along(q) {
                    return None;
                }
                before = before.max(along(p));
            }
        }
        for side in [&pole, &arc] {
            for pair in side.windows(2) {
                let &[i, j] = pair else { return None };
                if point(i)?.y >= point(j)?.y {
                    return None;
                }
            }
        }
        for &i in &arc {
            if along(point(i)?) <= before {
                return None;
            }
        }
        Some(Self {
            rails: [bottom, top],
            arc,
            pole,
            reverse,
        })
    }

    /// Whether each of `creases` (its `v`, and how near a point is on it) runs through a sample
    /// of the end arc between its ends, so a side of the strip lies along it from the first
    /// section on and no triangle crosses it: a fan triangle's foot is at the middle of its own
    /// arc segment. Those samples are put on the crease, as [`crate::grid::Grid::constrain`]
    /// puts them.
    pub(crate) fn hold(&self, s: &mut Points, creases: &[(f64, f64)]) -> bool {
        let inner = self.arc.get(1..self.arc.len() - 1).unwrap_or(&[]);
        let mut on = Vec::with_capacity(creases.len());
        for &(v, tol) in creases {
            let near = |&&i: &&u32| s.uv.get(i as usize).is_some_and(|p| (p.y - v).abs() <= tol);
            let mut hits = inner.iter().filter(near);
            let (Some(&i), None) = (hits.next(), hits.next()) else {
                return false;
            };
            on.push((i, v));
        }
        for (i, v) in on {
            if let Some(p) = s.uv.get_mut(i as usize) {
                p.y = v;
            }
        }
        true
    }

    /// One rail can have an extra sample from the face on its other
    /// side. On straight pcurves only, the fraction in u is also the
    /// fraction of the edge parameter. Request the missing stations
    /// on the shared wire first. A station the wire would take for the
    /// sample beside it ([`NEAR`], [`ULPS`]) is that sample's: asked for
    /// again it is never put in, and the asking uses up every other
    /// face's rounds of cuts. No endpoint moves.
    pub(crate) fn align(&self, s: &Points, zone: f64) -> Option<Vec<Split>> {
        let [a, b] = &self.rails;
        let mut cuts = Vec::new();
        let x = |k: u32| {
            s.uv.get(k as usize)
                .map(|p| if self.reverse { -p.x } else { p.x })
        };
        let noise = ULPS * f64::EPSILON * x(*a.first()?)?.abs().max(x(*a.last()?)?.abs());
        for (src, dst) in [(a, b), (b, a)] {
            let mut j = 0;
            for &k in src.iter().skip(1).take(src.len() - 2) {
                let u = x(k)?;
                while x(*dst.get(j + 1)?)? < u {
                    j += 1;
                }
                let (i, l) = (*dst.get(j)?, *dst.get(j + 1)?);
                let (lo, hi) = (x(i)?, x(l)?);
                let at = (u - lo) / (hi - lo);
                let long = (*s.at.get(l as usize)? - *s.at.get(i as usize)?).length();
                if at.min(1.0 - at) * long <= NEAR * zone || u - lo <= noise || hi - u <= noise {
                    continue;
                }
                cuttable(s, i, l, zone)?;
                let ends = [
                    s.mesh.get(i as usize).copied()??,
                    s.mesh.get(l as usize).copied()??,
                ];
                cuts.push(Split { ends, at });
            }
        }
        (a.len() == b.len() || !cuts.is_empty()).then_some(cuts)
    }

    /// One point at each interior crossing, and at most one new
    /// parameter on the collapsed edge per arc segment.
    pub(crate) fn needed(&self) -> f64 {
        let sections = self.rails[0].len() - 2;
        let width = self.arc.len() - 2;
        sections as f64 * width as f64 + (width + 1) as f64
    }

    /// One triangle per arc segment on the first strip, two thereafter.
    /// Charge the complete strip before reserving any product of the counts.
    pub(super) fn join(
        &self,
        s: &mut Points,
        surface: &Surface,
        budget: &mut Budget,
        stop: &Stop,
        lost: &dyn Fn() -> TessError,
    ) -> Result<Vec<[u32; 3]>, TessError> {
        let [bottom, top] = &self.rails;
        if bottom.len() != top.len() {
            return Err(lost());
        }
        let (nu, nv) = (bottom.len() - 1, self.arc.len() - 1);
        let count = nu
            .checked_mul(2)
            .and_then(|n| (n - 1).checked_mul(nv))
            .ok_or_else(lost)?;
        budget.charge(count as u64)?;
        stop.check()?;
        let uv = |i: u32| s.uv.get(i as usize).copied().ok_or_else(lost);
        let v = |&i: &u32| Ok(uv(i)?.y);
        let vs = self
            .arc
            .iter()
            .map(v)
            .collect::<Result<Vec<_>, TessError>>()?;
        let poles = self
            .pole
            .iter()
            .map(v)
            .collect::<Result<Vec<_>, TessError>>()?;
        let mut tris = Vec::with_capacity(count);
        let mut prev = Vec::new();
        let mut row = Vec::new();
        let mut add = |s: &Points, a: u32, b: u32, c: u32| {
            let t = if self.reverse { [a, c, b] } else { [a, b, c] };
            let [Some(x), Some(y), Some(z)] = t.map(|i| s.uv.get(i as usize).copied()) else {
                return Err(lost());
            };
            if !scx_num::predicates::orient2d(x, y, z).is_gt() {
                return Err(lost());
            }
            tris.push(t);
            Ok(())
        };
        for (k, (&a, &b)) in bottom.iter().zip(top).enumerate().skip(1) {
            stop.check()?;
            row.clear();
            if k == nu {
                row.extend_from_slice(&self.arc);
            } else {
                let p = *s.uv.get(a as usize).ok_or_else(lost)?;
                let q = *s.uv.get(b as usize).ok_or_else(lost)?;
                row.push(a);
                for &y in vs.iter().skip(1).take(nv - 1) {
                    let x = p.x + (q.x - p.x) * ((y - p.y) / (q.y - p.y));
                    let uv = Point2::new(x, y);
                    row.push(u32::try_from(s.uv.len()).map_err(|_| lost())?);
                    s.push(uv, surface.point(uv), None, false);
                }
                row.push(b);
            }
            for (j, w) in row.windows(2).enumerate() {
                let &[c, d] = w else { return Err(lost()) };
                if k == 1 {
                    // The limit normal is taken at the mean v of the
                    // two off-pole corners. Read the bound through the
                    // same foot. Rounding to a fixed pole sample would
                    // leave a non-shrinking side after a cut of the arc.
                    let y =
                        s.uv.get(c as usize)
                            .ok_or_else(lost)?
                            .y
                            .midpoint(s.uv.get(d as usize).ok_or_else(lost)?.y);
                    let foot = if let Ok(i) = poles.binary_search_by(|p| p.total_cmp(&y)) {
                        *self.pole.get(i).ok_or_else(lost)?
                    } else {
                        let tip = *bottom.first().ok_or_else(lost)? as usize;
                        let p = *s.uv.get(tip).ok_or_else(lost)?;
                        let at = *s.at.get(tip).ok_or_else(lost)?;
                        let mesh = *s.mesh.get(tip).ok_or_else(lost)?;
                        let k = u32::try_from(s.uv.len()).map_err(|_| lost())?;
                        s.push(Point2::new(p.x, y), at, mesh, true);
                        k
                    };
                    add(s, foot, c, d)?;
                } else {
                    let a = *prev.get(j).ok_or_else(lost)?;
                    let b = *prev.get(j + 1).ok_or_else(lost)?;
                    add(s, a, c, d)?;
                    add(s, a, d, b)?;
                }
            }
            std::mem::swap(&mut prev, &mut row);
        }
        Ok(tris)
    }

    /// The two rail segments and the end segment spanning a failed panel.
    /// Cutting them on the wire keeps both incident faces in agreement.
    pub(super) fn cuts(
        &self,
        s: &Points,
        triangle: usize,
        zone: f64,
    ) -> impl Iterator<Item = [u32; 2]> {
        let n = self.arc.len() - 1;
        let (i, j) = if triangle < n {
            (0, triangle)
        } else {
            let cell = (triangle - n) / 2;
            (1 + cell / n, cell % n)
        };
        [(&self.rails[0], i), (&self.rails[1], i), (&self.arc, j)]
            .into_iter()
            .filter_map(move |(line, k)| cuttable(s, *line.get(k)?, *line.get(k + 1)?, zone))
    }
}
