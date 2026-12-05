// Written for solidcorex. Apache-2.0.
//! The tangent planes across an edge between a patch and its neighbour: sampled, then
//! proved by interval enclosures of both faces' normals over the edge's pcurves, as MK11
//! proves its inner joins.

use core::cmp::Ordering;

use scx_brep::{Brep, EdgeId, FaceId, UseGeom};
use scx_curve::Curve2;
use scx_make::{G1_ANGLE, Tangency};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_nurbs_surface::{About, NurbsSurface};
use scx_surface::Surface;

use crate::error::{RepairDefect, RepairError};

/// Stations sampled along the edge.
const STATIONS: usize = 9;
/// Pieces the edge is first cut into.
const PIECES: usize = 4;
/// How many times a piece is halved before its enclosure is given up.
const MAX_DEPTH: u32 = 10;

/// One face's side of the edge.
struct Side<'a> {
    surface: &'a Surface,
    pcurve: &'a Curve2,
    /// `+1` or `-1`: the surface's normal turned to agree with the other face's across
    /// the edge (the faces use it in opposite senses when their normals agree).
    sign: f64,
    /// The exact NURBS image over the pcurve's box, `None` where it could not be made.
    net: Option<NurbsSurface<3>>,
}

/// The tangency across `edge` between `faces` (the patch's first); `None` for a collapsed
/// edge. Each sampled station is free; each enclosed piece is one unit of `budget` and
/// polls `stop`.
pub(super) fn across(
    body: &Brep,
    edge: EdgeId,
    faces: [FaceId; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Tangency>, RepairError> {
    let defect = || RepairError::Defect(RepairDefect::Draft);
    let mut found: Vec<(&Surface, &Curve2, Extent1d, Sense)> = Vec::with_capacity(2);
    for f in faces {
        let face = body.face(f).ok_or_else(defect)?;
        let rec = face.record();
        let Some(u) = rec
            .loops
            .iter()
            .flat_map(|l| &l.uses)
            .find(|u| u.edge == edge)
        else {
            return Err(defect());
        };
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            return Ok(None);
        };
        found.push((&rec.surface, curve, *interval, u.sense));
    }
    let [(s0, c0, interval, e0), (s1, c1, _, e1)] = found.as_slice() else {
        return Err(defect());
    };
    let (t0, t1) = (interval.min(), interval.max());
    let sides = [
        Side::new(s0, c0, 1.0, t0, t1),
        Side::new(s1, c1, if e0 == e1 { -1.0 } else { 1.0 }, t0, t1),
    ];
    let mut sampled = 0.0_f64;
    for k in 0..STATIONS {
        #[allow(clippy::cast_precision_loss)]
        let t = t0 + (t1 - t0) * (k as f64 / (STATIONS - 1) as f64);
        let (Some(p), Some(q)) = (sides[0].normal(t), sides[1].normal(t)) else {
            return Ok(Some(Tangency::Unproven { sampled }));
        };
        sampled = sampled.max(scx_num::fmath::atan2(p.cross(q).length(), p.dot(q)));
    }
    if sampled > G1_ANGLE {
        return Ok(Some(Tangency::Unproven { sampled }));
    }
    #[allow(clippy::cast_precision_loss)]
    let step = (t1 - t0) / PIECES as f64;
    let mut pieces: Vec<(f64, f64, u32)> = (0..PIECES)
        .rev()
        .map(|k| {
            #[allow(clippy::cast_precision_loss)]
            let a = t0 + step * k as f64;
            let b = if k + 1 == PIECES { t1 } else { a + step };
            (a, b, 0)
        })
        .collect();
    let (mut proved, mut open) = (0.0_f64, false);
    while let Some((a, b, depth)) = pieces.pop() {
        budget
            .charge(1)
            .map_err(|_| RepairError::Exhausted { item: 0, work: 0 })?;
        if stop.is_set() {
            return Err(RepairError::Cancelled);
        }
        let m = 0.5 * (a + b);
        match enclosed(&sides, a, b) {
            Some(angle) if angle <= G1_ANGLE => proved = proved.max(angle),
            _ if depth < MAX_DEPTH && a < m && m < b => {
                pieces.push((m, b, depth + 1));
                pieces.push((a, m, depth + 1));
            }
            _ => open = true,
        }
    }
    Ok(Some(if open {
        Tangency::Unproven { sampled }
    } else {
        Tangency::Within { angle: proved }
    }))
}

impl<'a> Side<'a> {
    fn new(surface: &'a Surface, pcurve: &'a Curve2, sign: f64, t0: f64, t1: f64) -> Self {
        let net = match surface {
            Surface::Nurbs(n) => Some((**n).clone()),
            s => uv_box(pcurve, t0, t1)
                .and_then(|b| b.expanded(1e-9 * (1.0 + b.max_dimension())))
                .and_then(|b| s.to_nurbs(&b).ok()),
        };
        Self {
            surface,
            pcurve,
            sign,
            net,
        }
    }

    /// The oriented unit normal at the edge's parameter `t`.
    fn normal(&self, t: f64) -> Option<Vec3> {
        let uv = self.pcurve.point(t);
        // One side, from above: where its partials are degenerate the station has no normal
        // and the tangency is unproven (PF1227: the side below was tried after it).
        let n = self.surface.normal(uv, [Approach::Above; 2])?;
        Some(Vec3::from(n) * self.sign)
    }

    /// The oriented normal `S_u x S_v` enclosed over the edge's `[a, b]`; `None` where it
    /// cannot be, or where its sign against the sampled normal is not one.
    fn normal_over(&self, a: f64, b: f64) -> Option<Vec3<Ivl>> {
        let net = self.net.as_ref()?;
        let uv = self.pcurve.point_over(Ivl::new(a, b));
        let d = net.domain();
        let clamp = |x: Ivl, lo: f64, hi: f64| {
            let (l, h) = (x.lo.max(lo), x.hi.min(hi));
            (l <= h).then(|| Ivl::new(l, h))
        };
        let u = clamp(uv.x, d.min().x, d.max().x)?;
        let v = clamp(uv.y, d.min().y, d.max().y)?;
        let j = net.partials_over::<1>([u, v], 0, About::Middle).ok()?;
        let (su, sv) = (j.get(1, 0)?, j.get(0, 1)?);
        let n = Vec3::from_array(su).cross(Vec3::from_array(sv));
        let s = self.normal(0.5 * (a + b))?;
        let along = n.dot(Vec3::new(Ivl::from(s.x), Ivl::from(s.y), Ivl::from(s.z)));
        let sign = if along.lo > 0.0 {
            1.0
        } else if along.hi < 0.0 {
            -1.0
        } else {
            return None;
        };
        Some(n.map(|c| c * Ivl::from(sign)))
    }
}

/// The box of a pcurve over `[t0, t1]`, the union of its enclosures over [`PIECES`]
/// pieces: a rational pcurve's weight enclosed over its whole span can hold zero (a
/// line's `(1 - t) + t` over `[0, 1]` is enclosed as `[0, 2]`).
fn uv_box(pcurve: &Curve2, t0: f64, t1: f64) -> Option<Extent2d> {
    #[allow(clippy::cast_precision_loss)]
    let step = (t1 - t0) / PIECES as f64;
    let mut out: Option<(Ivl, Ivl)> = None;
    for k in 0..PIECES {
        #[allow(clippy::cast_precision_loss)]
        let a = t0 + step * k as f64;
        let b = if k + 1 == PIECES { t1 } else { a + step };
        let p = pcurve.point_over(Ivl::new(a, b));
        if !(p.x.is_finite() && p.y.is_finite()) {
            return None;
        }
        out = Some(out.map_or((p.x, p.y), |(x, y)| (x.hull(p.x), y.hull(p.y))));
    }
    let (x, y) = out?;
    Extent2d::from_corners(Point2::new(x.lo, y.lo), Point2::new(x.hi, y.hi))
}

/// A bound of the angle between any two oriented normals of the faces over the edge's
/// `[a, b]`; `None` where the enclosures do not prove it below a right angle.
fn enclosed(sides: &[Side<'_>; 2], a: f64, b: f64) -> Option<f64> {
    let p = sides[0].normal_over(a, b)?;
    let q = sides[1].normal_over(a, b)?;
    if p.dot(q).lo.partial_cmp(&0.0) != Some(Ordering::Greater) {
        return None;
    }
    let (cross, np, nq) = (p.cross(q).norm(), p.norm(), q.norm());
    let den = np * nq;
    if !(den.lo > 0.0 && cross.is_finite()) {
        return None;
    }
    let sine = (Ivl::new(cross.hi, cross.hi) / den).hi;
    if sine.partial_cmp(&1.0) != Some(Ordering::Less) {
        return None;
    }
    Some(scx_num::fmath::asin(sine) * (1.0 + 1e-12) + f64::MIN_POSITIVE)
}
