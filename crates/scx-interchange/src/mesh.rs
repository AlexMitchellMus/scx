// Written for solidcorex. Apache-2.0.
//! A triangle mesh in source units, and the weld of source facets (the pin's
//! `faceted_exchange::mesh`).
//!
//! Deviations: corners are [`Point3`]s and bounds an [`Extent3d`]; the weld, the turn and the
//! map of corners give a new mesh rather than change one in place; [`Mesh::tube`] and
//! [`Mesh::hollow_tube`] refuse a path, radius or side count they cannot mesh (the pin gives an
//! empty mesh, or `None`), and turn the round's corners by [`crate::decode`]'s even turns, each
//! within a few ulps of its exact angle (the pin takes a sine and a cosine per corner).

use crate::Map;
use crate::decode::even_turns;
use crate::error::MeshRefusal;
use crate::geometry::bounds_of;
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::{Point3, Vec3};

/// Source points and triangles over them.
pub type IndexedFacets = (Vec<Point3>, Vec<[u32; 3]>);

/// How near two corners [`Mesh::welded`] takes for one: a micrometre, for millimetres.
pub const WELD: f64 = 1e-3;

/// Weld to the first retained corner within `tolerance`, preserving source order. Unlike
/// transitive coincidence for boundary detection, a discarded point cannot draw a more
/// distant corner into the group. Triangles left with a repeated corner are dropped.
///
/// # Errors
///
/// [`MeshRefusal::Invalid`] for a tolerance that is not positive (or twice it not finite), a
/// corner that is not finite, or a triangle naming a missing corner; [`MeshRefusal::Limit`]
/// past `u32` corners or when the result cannot be allocated.
pub fn weld(
    positions: &[Point3],
    triangles: &[[u32; 3]],
    tolerance: f64,
) -> Result<IndexedFacets, MeshRefusal> {
    weld_mapped(positions, triangles, tolerance).map(|(welded, _)| welded)
}

/// [`weld`], with the corner each given point became (by index into the welded corners).
///
/// # Errors
///
/// As [`weld`].
pub(crate) fn weld_mapped(
    positions: &[Point3],
    triangles: &[[u32; 3]],
    tolerance: f64,
) -> Result<(IndexedFacets, Vec<u32>), MeshRefusal> {
    let width = 2. * tolerance;
    if tolerance <= 0. || !width.is_finite() {
        return Err(MeshRefusal::Invalid);
    }
    let mut cells: Map<[i64; 3], Vec<u32>> = Map::default();
    let mut kept: Vec<Point3> = Vec::new();
    let mut remap = Vec::new();
    remap
        .try_reserve_exact(positions.len())
        .map_err(|_| MeshRefusal::Limit)?;
    for &p in positions {
        if !p.is_finite() {
            return Err(MeshRefusal::Invalid);
        }
        let at = p.to_array().map(|x| x / width);
        let [x, y, z] = at.map(|x| x.floor() as i64);
        // The near half of each neighbouring cell: a point within `tolerance` lies in this
        // cell or the one on the side the point is nearer.
        let [a, b, c] = at.map(|x| if x - x.floor() < 0.5 { -1 } else { 1 });
        let mut found = None;
        'near: for dx in [0, a] {
            for dy in [0, b] {
                for dz in [0, c] {
                    let (Some(i), Some(j), Some(k)) =
                        (x.checked_add(dx), y.checked_add(dy), z.checked_add(dz))
                    else {
                        continue;
                    };
                    for &id in cells.get(&[i, j, k]).into_iter().flatten() {
                        let q = kept.get(id as usize).ok_or(MeshRefusal::Invalid)?;
                        if q.distance_squared(p) <= tolerance * tolerance {
                            found = Some(id);
                            break 'near;
                        }
                    }
                }
            }
        }
        remap.push(if let Some(id) = found {
            id
        } else {
            let id = u32::try_from(kept.len()).map_err(|_| MeshRefusal::Limit)?;
            kept.push(p);
            cells.entry([x, y, z]).or_default().push(id);
            id
        });
    }
    let mut faces = Vec::new();
    faces
        .try_reserve_exact(triangles.len())
        .map_err(|_| MeshRefusal::Limit)?;
    for &tri in triangles {
        let [Some(&a), Some(&b), Some(&c)] = tri.map(|id| remap.get(id as usize)) else {
            return Err(MeshRefusal::Invalid);
        };
        if a != b && b != c && c != a {
            faces.push([a, b, c]);
        }
    }
    Ok(((kept, faces), remap))
}

/// A triangle mesh in source units (millimetres for building models): corners, and triangles
/// that name them by index.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Mesh {
    positions: Vec<Point3>,
    triangles: Vec<[u32; 3]>,
}

impl Mesh {
    /// The mesh of these corners and triangles, taken as they are.
    #[must_use]
    pub fn new(positions: Vec<Point3>, triangles: Vec<[u32; 3]>) -> Self {
        Self {
            positions,
            triangles,
        }
    }

    /// Its corners.
    #[must_use]
    pub fn positions(&self) -> &[Point3] {
        &self.positions
    }

    /// Its triangles, by the indices of their corners.
    #[must_use]
    pub fn triangles(&self) -> &[[u32; 3]] {
        &self.triangles
    }

    /// Its corners and triangles, given up.
    #[must_use]
    pub fn into_parts(self) -> IndexedFacets {
        (self.positions, self.triangles)
    }

    /// Whether it has no triangles.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.triangles.is_empty()
    }

    pub(crate) fn corners(&self, t: [u32; 3]) -> Option<[Point3; 3]> {
        let [a, b, c] = t.map(|i| self.positions.get(i as usize).copied());
        Some([a?, b?, c?])
    }

    /// The volume the mesh encloses: meaningful for a closed mesh whose faces look outwards
    /// (negative when they look inwards). Triangles naming a missing corner are passed over.
    ///
    /// It is measured from the mesh's first corner, not from the origin of coordinates: for a
    /// closed mesh that is all the same, but a building stands hundreds of metres from its
    /// site's origin, and out there a volume is a small difference of huge numbers. Summed in
    /// triangle order.
    #[must_use]
    pub fn volume_mm3(&self) -> f64 {
        let Some(&from) = self.positions.first() else {
            return 0.0;
        };
        let mut six = 0.0;
        for [a, b, c] in self.triangles.iter().filter_map(|t| self.corners(*t)) {
            six += (a - from).dot((b - from).cross(c - from));
        }
        six / 6.
    }

    /// The area of all its triangles, summed in triangle order. Triangles naming a missing
    /// corner are passed over.
    #[must_use]
    pub fn area_mm2(&self) -> f64 {
        self.triangles
            .iter()
            .filter_map(|t| self.corners(*t))
            .map(|[a, b, c]| (b - a).cross(c - a).length() / 2.0)
            .sum()
    }

    /// The box around its finite corners; `None` for none.
    #[must_use]
    pub fn bounds(&self) -> Option<Extent3d> {
        bounds_of(self.positions.iter().copied())
    }

    /// The centre of mass of a closed mesh (the mean of its corners, for one that encloses
    /// less than `1e-9`). Like [`Mesh::volume_mm3`] it is measured from the first corner; the
    /// origin for no corner.
    #[must_use]
    pub fn middle(&self) -> Point3 {
        let Some(&from) = self.positions.first() else {
            return Point3::default();
        };
        let (mut volume, mut moment): (f64, Vec3) = (0.0, Vec3::default());
        for t in &self.triangles {
            let Some([a, b, c]) = self.corners(*t).map(|c| c.map(|p| p - from)) else {
                continue;
            };
            let part = (a.x * (b.y * c.z - b.z * c.y)
                + a.y * (b.z * c.x - b.x * c.z)
                + a.z * (b.x * c.y - b.y * c.x))
                / 6.0;
            volume += part;
            moment = Vec3::new(
                moment.x + part * (a.x + b.x + c.x) / 4.0,
                moment.y + part * (a.y + b.y + c.y) / 4.0,
                moment.z + part * (a.z + b.z + c.z) / 4.0,
            );
        }
        if volume.abs() < 1e-9 {
            let count = self.positions.len() as f64;
            return self.positions.iter().fold(Point3::default(), |sum, p| {
                Point3::new(
                    sum.x + p.x / count,
                    sum.y + p.y / count,
                    sum.z + p.z / count,
                )
            });
        }
        Point3::new(
            from.x + moment.x / volume,
            from.y + moment.y / volume,
            from.z + moment.z / volume,
        )
    }

    /// Whether the mesh bounds a solid: every edge of a triangle is met by exactly one edge of
    /// another, running the other way. Points that coincide (to a micrometre) count as one.
    #[must_use]
    pub fn is_closed(&self) -> bool {
        let mut ids: Map<[i64; 3], u32> = Map::default();
        let mut id_of = |p: Point3| {
            let next = ids.len() as u32;
            *ids.entry(p.to_array().map(|c| (c * 1000.0).round() as i64))
                .or_insert(next)
        };
        let mut edges: Map<(u32, u32), i32> = Map::default();
        for t in &self.triangles {
            let Some([a, b, c]) = self.corners(*t) else {
                return false;
            };
            let [a, b, c] = [id_of(a), id_of(b), id_of(c)];
            for (from, to) in [(a, b), (b, c), (c, a)] {
                if from == to {
                    continue;
                }
                // One way counts up, the other down: a closed mesh nets zero on every edge.
                let (key, way) = if from < to {
                    ((from, to), 1)
                } else {
                    ((to, from), -1)
                };
                *edges.entry(key).or_insert(0) += way;
            }
        }
        !edges.is_empty() && edges.values().all(|net| *net == 0)
    }

    /// Add a face's points and triangles (indices over those points), its points kept apart
    /// from these.
    ///
    /// # Errors
    ///
    /// [`MeshRefusal::Limit`] when the corners would pass `u32` indices (the pin wraps).
    pub fn push_face(
        &mut self,
        points: &[Point3],
        triangles: &[[u32; 3]],
    ) -> Result<(), MeshRefusal> {
        let base = u32::try_from(self.positions.len()).map_err(|_| MeshRefusal::Limit)?;
        let mut shifted = Vec::with_capacity(triangles.len());
        for t in triangles {
            let [Some(a), Some(b), Some(c)] = t.map(|i| i.checked_add(base)) else {
                return Err(MeshRefusal::Limit);
            };
            shifted.push([a, b, c]);
        }
        self.positions.extend_from_slice(points);
        self.triangles.extend(shifted);
        Ok(())
    }

    /// Add another mesh's corners and triangles, its corners kept apart from these.
    ///
    /// # Errors
    ///
    /// As [`Mesh::push_face`].
    pub fn append(&mut self, other: &Mesh) -> Result<(), MeshRefusal> {
        self.push_face(&other.positions, &other.triangles)
    }

    /// The mesh with every corner moved where `place` puts it.
    #[must_use]
    pub fn mapped(mut self, mut place: impl FnMut(Point3) -> Point3) -> Self {
        for p in &mut self.positions {
            *p = place(*p);
        }
        self
    }

    /// The mesh with every triangle turned round, so it looks the other way.
    #[must_use]
    pub fn inside_out(mut self) -> Self {
        for t in &mut self.triangles {
            let [a, b, c] = *t;
            *t = [a, c, b];
        }
        self
    }

    /// The mesh turned the right way when it encloses less than nothing.
    #[must_use]
    pub fn outwards(self) -> Self {
        if self.volume_mm3() < 0.0 {
            self.inside_out()
        } else {
            self
        }
    }

    /// The mesh with points that coincide to [`WELD`] merged, so faces that meet share their
    /// corners and a closed shape reads as closed (see [`weld`]).
    ///
    /// # Errors
    ///
    /// As [`weld`].
    pub fn welded(&self) -> Result<Self, MeshRefusal> {
        let (positions, triangles) = weld(&self.positions, &self.triangles, WELD)?;
        Ok(Self::new(positions, triangles))
    }

    /// A round bar of `radius` along `path`, closed at both ends: how a reinforcing bar or a
    /// pipe swept along its centre line is meshed. The round is a polygon of `sides` corners on
    /// the circle. Points that repeat (to `1e-9`) are passed over.
    ///
    /// # Errors
    ///
    /// [`MeshRefusal::NoPath`] for fewer than two distinct points, [`MeshRefusal::TooFewSides`]
    /// for fewer than three sides, [`MeshRefusal::Radius`] for a radius that is not positive
    /// and finite, [`MeshRefusal::Invalid`] for a point that is not finite and
    /// [`MeshRefusal::Limit`] for more sides than `u16` or corners than `u32` hold.
    pub fn tube(path: &[Point3], radius: f64, sides: u32) -> Result<Self, MeshRefusal> {
        let unit = |v: Vec3| {
            let len = v.dot(v).sqrt();
            (len > 1e-9).then(|| v / len)
        };
        if sides < 3 {
            return Err(MeshRefusal::TooFewSides);
        }
        let steps = u16::try_from(sides).map_err(|_| MeshRefusal::Limit)?;
        if !(radius.is_finite() && radius > 0.0) {
            return Err(MeshRefusal::Radius);
        }
        // Points that repeat give no direction.
        let mut points: Vec<Point3> = Vec::new();
        for &p in path {
            if !p.is_finite() {
                return Err(MeshRefusal::Invalid);
            }
            if points.last().is_none_or(|&last| unit(p - last).is_some()) {
                points.push(p);
            }
        }
        let (Some(&head), Some(&tail)) = (points.first(), points.last()) else {
            return Err(MeshRefusal::NoPath);
        };
        if points.len() < 2 {
            return Err(MeshRefusal::NoPath);
        }
        let count = points.len();
        let corners = count
            .checked_mul(sides as usize)
            .and_then(|n| n.checked_add(2))
            .filter(|&n| u32::try_from(n).is_ok())
            .ok_or(MeshRefusal::Limit)?;
        // The round's corners are carried from point to point as offsets from the centre line,
        // square to the leg they are on. At a bend they slide along the leg onto the plane that
        // halves the bend (a mitre), so both legs keep their radius up to the corner.
        let along = |i: usize| {
            match (points.get(i), points.get(i + 1)) {
                (Some(&from), Some(&to)) => unit(to - from),
                _ => None,
            }
            .unwrap_or(Vec3::new(0.0, 0.0, 1.0))
        };
        let first = along(0);
        let seed = if first.z.abs() < 0.9 {
            Vec3::new(0.0, 0.0, 1.0)
        } else {
            Vec3::new(1.0, 0.0, 0.0)
        };
        let normal = unit(seed - first * seed.dot(first)).unwrap_or(Vec3::new(1.0, 0.0, 0.0));
        let side = first.cross(normal);
        let mut offsets: Vec<Vec3> = even_turns(0.0, core::f64::consts::TAU, steps, false)
            .map(|(s, c)| normal * (radius * c) + side * (radius * s))
            .collect();
        let mut mesh = Self::default();
        mesh.positions.reserve(corners);
        for (i, &centre) in points.iter().enumerate() {
            if i > 0 && i + 1 < count {
                let (before, after) = (along(i - 1), along(i));
                let halving = unit(before + after).unwrap_or(before);
                let lean = before.dot(halving);
                for offset in &mut offsets {
                    // A bend sharper than a hairpin's gets no mitre: its point would reach far
                    // out.
                    let slide = if lean > 0.3 {
                        offset.dot(halving) / lean
                    } else {
                        0.0
                    };
                    let corner = *offset - before * slide;
                    mesh.positions.push(centre + corner);
                    *offset = corner - after * corner.dot(after);
                }
            } else {
                mesh.positions
                    .extend(offsets.iter().map(|&offset| centre + offset));
            }
        }
        // Every index below is under `corners`, which fits `u32`.
        let ring = |i: usize, k: u32| (i as u32) * sides + k % sides;
        for i in 0..count - 1 {
            for k in 0..sides {
                let (a, b, c, d) = (
                    ring(i, k),
                    ring(i, k + 1),
                    ring(i + 1, k + 1),
                    ring(i + 1, k),
                );
                mesh.triangles.push([a, b, c]);
                mesh.triangles.push([a, c, d]);
            }
        }
        let last = count - 1;
        let start = mesh.positions.len() as u32;
        let end = start + 1;
        mesh.positions.push(head);
        mesh.positions.push(tail);
        for k in 0..sides {
            mesh.triangles.push([start, ring(0, k + 1), ring(0, k)]);
            mesh.triangles.push([end, ring(last, k), ring(last, k + 1)]);
        }
        Ok(mesh)
    }

    /// A round bar of `radius` with a bore of `inner_radius` along `path`, its ends rings:
    /// the walls of [`Mesh::tube`] at both radii, the inner turned to look into the bore.
    ///
    /// # Errors
    ///
    /// As [`Mesh::tube`], and [`MeshRefusal::Radius`] for a bore that is not positive and
    /// finite, or not inside the radius.
    pub fn hollow_tube(
        path: &[Point3],
        radius: f64,
        inner_radius: f64,
        sides: u32,
    ) -> Result<Self, MeshRefusal> {
        if !(inner_radius.is_finite() && inner_radius > 0.0 && inner_radius < radius) {
            return Err(MeshRefusal::Radius);
        }
        let mut outer = Self::tube(path, radius, sides)?;
        let inner = Self::tube(path, inner_radius, sides)?;
        // Both rounds are the same shape at the same points, so their corners and walls line
        // up one for one; the last two corners and `2 sides` triangles are the caps.
        let walls = outer.triangles.len() - 2 * sides as usize;
        let points = outer.positions.len() - 2;
        let offset = u32::try_from(points).map_err(|_| MeshRefusal::Limit)?;
        // Both rounds' corners together, indexed from the outer's.
        offset.checked_mul(2).ok_or(MeshRefusal::Limit)?;
        outer.triangles.truncate(walls);
        outer.positions.truncate(points);
        outer
            .positions
            .extend(inner.positions.iter().take(points).copied());
        outer.triangles.extend(
            inner
                .triangles
                .iter()
                .take(walls)
                .map(|&[a, b, c]| [a + offset, c + offset, b + offset]),
        );
        let last = offset - sides;
        for k in 0..sides {
            let next = (k + 1) % sides;
            outer.triangles.extend([
                [k, offset + next, next],
                [k, offset + k, offset + next],
                [last + k, last + next, offset + last + next],
                [last + k, offset + last + next, offset + last + k],
            ]);
        }
        Ok(outer)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::fmath;

    fn p(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    #[test]
    fn a_discarded_vertex_does_not_extend_the_weld_radius() {
        // 0.8 is within 1 of 0 and is welded to it; 1.6 is within 1 of 0.8 but not of 0, so it
        // is kept. The first triangle keeps three corners, the second loses one.
        let pts = [p(0., 0., 0.), p(0.8, 0., 0.), p(1.6, 0., 0.), p(0., 3., 0.)];
        let (points, faces) = weld(&pts, &[[1, 2, 3], [0, 1, 3]], 1.).unwrap();
        assert_eq!(points, [pts[0], pts[2], pts[3]]);
        assert_eq!(faces, [[0, 1, 2]]);
        assert_eq!(weld(&pts, &[[0, 1, 4]], 1.), Err(MeshRefusal::Invalid));
        assert_eq!(weld(&pts, &[], 0.), Err(MeshRefusal::Invalid));
        assert_eq!(
            weld(&[p(f64::NAN, 0., 0.)], &[], 1.),
            Err(MeshRefusal::Invalid)
        );
    }

    #[test]
    fn a_tube_is_closed_and_follows_its_path_round_a_bend() {
        // A regular polygon of n sides on radius r has area n r^2 sin(2 pi / n) / 2.
        let area = |sides: u32, radius: f64| {
            0.5 * f64::from(sides)
                * radius
                * radius
                * fmath::sin_cos(core::f64::consts::TAU / f64::from(sides)).0
        };
        // Straight: the polygon's area times the length, whichever way it runs.
        for end in [
            p(0.0, 0.0, 1000.0),
            p(1000.0, 0.0, 0.0),
            p(300.0, -400.0, 1200.0),
        ] {
            let length = (end - Point3::default()).length();
            let straight = Mesh::tube(&[Point3::default(), end], 4.0, 8).unwrap();
            assert!(straight.is_closed());
            assert!(
                (straight.volume_mm3() - area(8, 4.0) * length).abs() < 1e-6,
                "closed and outward towards {end:?}"
            );
        }
        // Bent at a right angle: both legs keep their radius, and the bar reaches both ends.
        let bent = Mesh::tube(
            &[Point3::default(), p(0.0, 0.0, 500.0), p(300.0, 0.0, 500.0)],
            4.0,
            8,
        )
        .unwrap();
        let bounds = bent.bounds().unwrap();
        assert!(bounds.min().z.abs() < 1e-9 && (bounds.max().x - 300.0).abs() < 1e-9);
        let across = bounds.max().y - bounds.min().y;
        assert!((across - 8.0).abs() < 1.0, "a bar 8 mm across: {across}");
        // Mitred, the legs lose nothing at the corner: 500 + 300 of the same section.
        assert!(
            (bent.volume_mm3() - area(8, 4.0) * 800.0).abs() < 1e-6,
            "{}",
            bent.volume_mm3()
        );
        // Hollow, the bore is taken out and the ends become rings.
        let path = [Point3::default(), p(0.0, 0.0, 1000.0)];
        let hollow = Mesh::hollow_tube(&path, 4.0, 3.0, 8).unwrap();
        assert!(hollow.is_closed());
        assert!((hollow.volume_mm3() - (area(8, 4.0) - area(8, 3.0)) * 1000.0).abs() < 1e-6);
        assert_eq!(
            Mesh::hollow_tube(&path, 4.0, 4.0, 8),
            Err(MeshRefusal::Radius)
        );
        // Not upstream: what the pin meshes as nothing is refused.
        assert_eq!(
            Mesh::tube(&[Point3::default(), Point3::default()], 4.0, 8),
            Err(MeshRefusal::NoPath)
        );
        assert_eq!(Mesh::tube(&path, 4.0, 2), Err(MeshRefusal::TooFewSides));
        assert_eq!(Mesh::tube(&path, 0.0, 8), Err(MeshRefusal::Radius));
    }

    #[test]
    fn measures_skip_triangles_that_name_missing_corners() {
        // Only the first triangle, half the unit square, counts.
        let mesh = Mesh::new(
            vec![p(0., 0., 0.), p(1., 0., 0.), p(0., 1., 0.)],
            vec![[0, 1, 2], [0, 1, 9]],
        );
        assert!((mesh.area_mm2() - 0.5).abs() < 1e-12);
        assert!(!mesh.is_closed());
        let mesh = mesh.inside_out();
        assert_eq!(mesh.triangles(), [[0, 2, 1], [0, 9, 1]]);
    }

    #[test]
    fn the_middle_of_a_closed_tube_is_halfway_along_it() {
        // Not upstream: a straight bar's centre of mass is the middle of its centre line.
        let tube = Mesh::tube(&[p(10.0, 20.0, 30.0), p(10.0, 20.0, 130.0)], 4.0, 8).unwrap();
        let middle = tube.middle();
        assert!(middle.distance(p(10.0, 20.0, 80.0)) < 1e-9, "{middle:?}");
        let welded = tube.welded().unwrap();
        assert_eq!(welded.triangles().len(), tube.triangles().len());
    }
}
