// Written for solidcorex. Apache-2.0.
//! A solid's voids that bound no material, decided from the file before anything of the body
//! is made: a flat sheet written on both sides is left out (the pin's
//! `Assembly::drop_flat_voids`), and doubled triangles that reach outside the outer shell keep
//! their triangles as a sheet (the pin's `assembly::exterior_voids`).
//!
//! What is read here is the file's own data: each face's `PLANE`, its bounds' points, and its
//! edges' curves. A face or bound this cannot read is not flat and not a triangle, so the build
//! reads it as before (and refuses it where it refused it).

use std::collections::{BTreeMap, BTreeSet};

use scx_curve::Curve;
use scx_num::domain::ParamDomain;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_p21::Exchange;
use scx_p21::part42::geom as file;
use scx_p21::part42::read::Reader;

use crate::geom;
use crate::skeleton::{boolean, reference, refs};
use crate::{FacePlan, ImportedBody, ShellRole};

/// A face's plane: a point of it and its unit normal.
type Plane = (Point3, UnitVec3);

/// A triangle's three corners, each as its coordinates' bits (`-0` as `0`), sorted: one key
/// whichever way round and from whichever corner a file writes the triangle.
type TriangleKey = [[u64; 3]; 3];

/// One side of a triangle: its two corners' keys, sorted.
type SideKey = [[u64; 3]; 2];

/// A bound of a face as written: a point (a `VERTEX_LOOP`) or a loop of sides.
enum Bound {
    Point(Point3),
    Sides(Vec<Side>),
}

/// A side of a loop: its first and second points as written, and its curve where the file
/// names one (an `EDGE_CURVE`'s; a `POLY_LOOP`'s sides are the lines between its points).
struct Side {
    ends: [Point3; 2],
    curve: Option<Curve>,
}

/// The file's side of the decision: the exchange and a reader of its geometry in the body's
/// units.
pub(super) struct Voids<'a> {
    ex: &'a Exchange,
    reader: Reader<'a>,
    /// The body's allowance: how far a point may be off a plane, or past the outer shell's
    /// box, and still be within it (the pin's tolerance of the file).
    tol: f64,
}

impl<'a> Voids<'a> {
    pub(super) fn new(ex: &'a Exchange, body: &ImportedBody, tol: f64) -> Self {
        Self {
            ex,
            reader: Reader::new(ex, body.context.units),
            tol,
        }
    }

    /// The indices in `body.shells` of the voids that enclose no volume: a void whose faces
    /// all lie on planes, its every bound within the allowance of the first face's plane (the
    /// pin's `drop_flat_voids` and `is_flat_shell`, #15018: a flat cavity a mesh converter
    /// writes as a sheet on both sides). A planar face whose bounds lie in that plane lies in
    /// it, so the shell bounds no material.
    ///
    /// The pin tests each edge at nine points; here every point of a side is held by its
    /// curve's hull ([`Curve::hull_points`], over the whole curve for a circle, an ellipse or
    /// a B-spline, and the ends for a line), so a side that bulges off the plane between
    /// samples is never read as flat. A curve with no bounded hull is not flat.
    pub(super) fn flat(&mut self, body: &ImportedBody) -> Vec<usize> {
        body.shells
            .iter()
            .enumerate()
            .filter(|(k, s)| *k > 0 && s.role == ShellRole::Void && self.is_flat(&s.faces))
            .map(|(k, _)| k)
            .collect()
    }

    fn is_flat(&mut self, faces: &[FacePlan]) -> bool {
        let Some(first) = faces.first() else {
            return false;
        };
        let Some((origin, normal)) = self.plane(first.surface) else {
            return false;
        };
        let tol = self.tol;
        let on = |p: Point3, rounding: f64| {
            (p - origin).dot(normal.as_vec()).abs() + rounding * 3f64.sqrt() <= tol
        };
        for f in faces {
            if !f.reads || self.plane(f.surface).is_none() {
                return false;
            }
            let Some(bounds) = self.bounds(f.entity) else {
                return false;
            };
            for b in bounds {
                match b {
                    Bound::Point(p) => {
                        if !on(p, 0.0) {
                            return false;
                        }
                    }
                    Bound::Sides(sides) => {
                        for s in sides {
                            if !s.ends.iter().all(|&p| on(p, 0.0)) {
                                return false;
                            }
                            let Some(curve) = s.curve.filter(|c| !matches!(c, Curve::Line(_)))
                            else {
                                // A line lies between its two ends.
                                continue;
                            };
                            let Some((points, rounding)) = whole_hull(&curve) else {
                                return false;
                            };
                            if !points.into_iter().all(|p| on(p, rounding)) {
                                return false;
                            }
                        }
                    }
                }
            }
        }
        true
    }

    /// The faces to keep of a solid with voids whose voids are doubled triangles some of which
    /// reach outside its outer shell (the pin's `exterior_void_facets`): a triangulated file
    /// can label faces below its outer shell as a doubled void, which cannot bound a cavity.
    ///
    /// Every face of the outer shell must be a triangle on a plane, and every void a set of
    /// triangles each written exactly twice. A void with a corner past the outer shell's box
    /// (by more than the allowance on each side) is outside it, and so is a void that shares
    /// a whole side with one outside (the outer shell is not in that graph, so it never joins
    /// two voids). The faces kept are the outer shell's triangles and one copy of each of the
    /// outside voids' triangles, each triangle once, in the file's order; `None` where the
    /// body is not of that kind or no void is outside.
    pub(super) fn exterior_facets(&mut self, body: &ImportedBody) -> Option<BTreeSet<u64>> {
        let (outer, voids) = body.shells.split_first()?;
        if outer.role != ShellRole::Outer
            || outer.faces.is_empty()
            || voids.is_empty()
            || voids.iter().any(|v| v.role != ShellRole::Void)
        {
            return None;
        }
        let mut lower = [f64::INFINITY; 3];
        let mut upper = [f64::NEG_INFINITY; 3];
        let mut seen = BTreeSet::new();
        let mut keep = BTreeSet::new();
        for f in &outer.faces {
            let corners = self.triangle(f)?;
            for p in corners {
                for ((lo, hi), x) in lower.iter_mut().zip(&mut upper).zip(p.to_array()) {
                    *lo = lo.min(x);
                    *hi = hi.max(x);
                }
            }
            if seen.insert(triangle_key(corners)) {
                keep.insert(f.entity);
            }
        }
        let tol = self.tol;
        let mut doubled: Vec<Vec<(TriangleKey, u64)>> = Vec::with_capacity(voids.len());
        let mut seeds = Vec::new();
        for v in voids {
            let mut copies = BTreeMap::<TriangleKey, usize>::new();
            let mut distinct = Vec::new();
            let mut outside = false;
            for f in &v.faces {
                let corners = self.triangle(f)?;
                outside |= corners.iter().any(|p| {
                    p.to_array()
                        .into_iter()
                        .zip(lower.into_iter().zip(upper))
                        .any(|(x, (lo, hi))| x + tol < lo - tol || x - tol > hi + tol)
                });
                let key = triangle_key(corners);
                let n = copies.entry(key).or_default();
                *n += 1;
                if *n == 1 {
                    distinct.push((key, f.entity));
                }
            }
            if copies.values().any(|&n| n != 2) {
                return None;
            }
            if outside {
                seeds.push(doubled.len());
            }
            doubled.push(distinct);
        }
        if seeds.is_empty() {
            return None;
        }
        let outside = connected(&doubled, seeds);
        for (k, distinct) in doubled.into_iter().enumerate() {
            if outside.contains(&k) {
                for (key, face) in distinct {
                    if seen.insert(key) {
                        keep.insert(face);
                    }
                }
            }
        }
        Some(keep)
    }

    /// The plane of the surface `id` where it is a `PLANE` (or a trimmed one): a point of it
    /// and its normal. The face's sense does not matter here.
    fn plane(&mut self, id: u64) -> Option<Plane> {
        let read = self.reader.surface(id).ok()?;
        let (basis, _) = geom::untrimmed(&read);
        let file::Surface::Plane { position } = basis else {
            return None;
        };
        let f = geom::frame(position)?;
        Some((f.origin(), f.z()))
    }

    /// The corners of the face `plan` where it is a triangle the pin's `facet_points` takes:
    /// on a plane, one bound, a loop of three straight sides through three different points.
    fn triangle(&mut self, plan: &FacePlan) -> Option<[Point3; 3]> {
        self.plane(plan.surface)?;
        let mut bounds = self.bounds(plan.entity)?;
        let (Some(Bound::Sides(sides)), None) = (bounds.pop(), bounds.pop()) else {
            return None;
        };
        let [a, b, c] = sides.as_slice() else {
            return None;
        };
        if [a, b, c].iter().any(|s| {
            s.curve
                .as_ref()
                .is_some_and(|c| !matches!(c, Curve::Line(_)))
        }) {
            return None;
        }
        let [p, q, r] = [a.ends[0], b.ends[0], c.ends[0]];
        (p != q && q != r && r != p).then_some([p, q, r])
    }

    /// The bounds of the face `id` as written; `None` where one cannot be read here.
    fn bounds(&mut self, id: u64) -> Option<Vec<Bound>> {
        let e = self.ex.get(id)?;
        let p = e
            .record("ADVANCED_FACE")
            .or_else(|| e.record("FACE_SURFACE"))?;
        let mut out = Vec::new();
        for bid in refs(id, p, 1).ok()? {
            let be = self.ex.get(bid)?;
            let bp = be
                .record("FACE_OUTER_BOUND")
                .or_else(|| be.record("FACE_BOUND"))?;
            let lid = reference(bid, bp, 1).ok()?;
            let le = self.ex.get(lid)?;
            if let Some(vp) = le.record("VERTEX_LOOP") {
                out.push(Bound::Point(self.vertex(reference(lid, vp, 1).ok()?)?));
            } else if let Some(pp) = le.record("POLY_LOOP") {
                let mut pts = refs(lid, pp, 1).ok()?;
                pts.dedup();
                if pts.len() > 1 && pts.first() == pts.last() {
                    pts.pop();
                }
                let points = pts
                    .iter()
                    .map(|&q| self.point(q))
                    .collect::<Option<Vec<_>>>()?;
                let sides = points
                    .iter()
                    .zip(points.iter().cycle().skip(1))
                    .map(|(&s, &t)| Side {
                        ends: [s, t],
                        curve: None,
                    })
                    .collect();
                out.push(Bound::Sides(sides));
            } else {
                let lp = le.record("EDGE_LOOP")?;
                let mut sides = Vec::new();
                for oid in refs(lid, lp, 1).ok()? {
                    let oe = self.ex.get(oid)?;
                    let op = oe
                        .record("ORIENTED_EDGE")
                        .or_else(|| oe.record("SEAM_EDGE"))?;
                    let ec = reference(oid, op, 3).ok()?;
                    let forward = boolean(oid, op, 4).ok()?;
                    let cp = self.ex.get(ec)?.record("EDGE_CURVE")?;
                    let (v1, v2, g) = (
                        reference(ec, cp, 1).ok()?,
                        reference(ec, cp, 2).ok()?,
                        reference(ec, cp, 3).ok()?,
                    );
                    let (a, b) = (self.vertex(v1)?, self.vertex(v2)?);
                    let read = self.reader.curve(g).ok()?;
                    let (curve, _) = geom::edge_curve(&read).ok()?;
                    sides.push(Side {
                        ends: if forward { [a, b] } else { [b, a] },
                        curve: Some(curve),
                    });
                }
                out.push(Bound::Sides(sides));
            }
        }
        Some(out)
    }

    /// Where `VERTEX_POINT` `v` is written.
    fn vertex(&self, v: u64) -> Option<Point3> {
        let at = self
            .ex
            .get(v)?
            .record("VERTEX_POINT")?
            .get(1)?
            .as_ref_id()?;
        self.point(at)
    }

    /// Where `CARTESIAN_POINT` `id` is.
    fn point(&self, id: u64) -> Option<Point3> {
        let q = self.reader.point(id).ok()?;
        Some(Point3::new(q[0], q[1], q[2]))
    }
}

/// Points whose hull holds the whole of `curve` (one period of a closed one), with their
/// rounding; `None` for a curve with no bounded domain.
fn whole_hull(curve: &Curve) -> Option<(Vec<Point3>, f64)> {
    let (a, b) = match curve.domain() {
        ParamDomain::Bounded(e) => (e.min(), e.max()),
        ParamDomain::Periodic { period, base, .. } => (base, base + period),
        _ => return None,
    };
    curve.hull_points(a, b)
}

/// The key of a triangle with corners `p` ([`TriangleKey`]).
fn triangle_key(p: [Point3; 3]) -> TriangleKey {
    let mut key = p.map(|q| q.to_array().map(|x| if x == 0.0 { 0 } else { x.to_bits() }));
    key.sort_unstable();
    key
}

/// The voids of `shells` outside the outer shell: those of `seeds`, and every void that
/// shares a whole side with one of them (the pin's `connected_exterior_shells`).
fn connected(shells: &[Vec<(TriangleKey, u64)>], mut seeds: Vec<usize>) -> BTreeSet<usize> {
    let sides = |[a, b, c]: TriangleKey| -> [SideKey; 3] { [[a, b], [a, c], [b, c]] };
    let mut on: BTreeMap<SideKey, Vec<usize>> = BTreeMap::new();
    for (k, faces) in shells.iter().enumerate() {
        for &(t, _) in faces {
            for s in sides(t) {
                on.entry(s).or_default().push(k);
            }
        }
    }
    let mut chosen = BTreeSet::new();
    while let Some(k) = seeds.pop() {
        if !chosen.insert(k) {
            continue;
        }
        for &(t, _) in shells.get(k).into_iter().flatten() {
            for s in sides(t) {
                if let Some(next) = on.remove(&s) {
                    seeds.extend(next);
                }
            }
        }
    }
    chosen
}
