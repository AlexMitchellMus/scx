// Written for solidcorex. Apache-2.0.
//! Moving a cylindrical wall across a conical bevel can expose a new
//! arc on the end plane. Keep the cone on its own axis. Its intersection
//! with the moved cylinder bounds only the part of the bevel still present.
use super::rim::{apart, dot, exact, xyz};
use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Origin, Request, Surface, Vec3};
use crate::thin::outward_plane;
use scx_brep::{Face, FaceSide, op::Report};
use scx_num::{frame::Frame, interval::Ivl, units::Length, vector3d::Point3};
use scx_surface::Cone;
use std::collections::BTreeMap;

const EPS: f64 = 64. * f64::EPSILON;

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Support {
    Wall,
    Cap(bool),
    Bevel(bool),
}

// The sign identifies the high end even on a reversed chart. Only
// outward radial normals bound the intersection of convex supports.
fn support(f: Face<'_>, z: Vec3) -> Option<Support> {
    let exterior = |sign: f64| {
        f.shell(FaceSide::Back).region().is_solid() == (sign > 0.)
            && f.shell(FaceSide::Front).region().is_solid() == (sign < 0.)
    };
    match f.surface() {
        Surface::Cylinder(c) if exterior(c.sense().sign()) => Some(Support::Wall),
        Surface::Plane(_) => {
            let (_, n) = outward_plane(f)?;
            (n.cross(z).length() <= EPS).then_some(Support::Cap(n.dot(z) > 0.))
        }
        Surface::Cone(c) if exterior(c.sense().sign()) => {
            let axis = c.frame().z().as_vec() * c.sense().sign();
            (axis.cross(z).length() <= EPS).then_some(Support::Bevel(axis.dot(z) * c.slope() < 0.))
        }
        _ => None,
    }
}

/// How much of a bevel is left at its narrowest, measured along its generator from the flat's
/// rim to the wall, with every step rounded outward. The wall and the bevel are round about
/// parallel axes, so the narrowest place lies where the wall comes nearest the bevel's axis.
/// Negative where the wall has cut into the flat.
#[derive(Debug)]
struct Left {
    width: Ivl,
    apart: Ivl,
}

impl Left {
    /// `c` against the flat through `flat` pushed `lift` along the bevel's axis, and the wall of
    /// radius `radius` about `z` through `centre` moved by `shift`, over the length `reach`.
    fn read(
        c: &Cone,
        (flat, lift): (Point3, Ivl),
        (centre, shift, z): (Point3, Vec3, Vec3),
        radius: Ivl,
        reach: f64,
    ) -> Self {
        let axis = c.frame().z().as_vec() * c.sense().sign();
        let (o, a) = (xyz(c.frame().origin()), exact(axis));
        let cross = |[x, y, z]: [Ivl; 3], [u, v, w]: [Ivl; 3]| {
            [y * w - z * v, z * u - x * w, x * v - y * u]
        };
        let norm = |v: [Ivl; 3]| dot(v, v).sqrt();
        let off = apart(xyz(centre), o);
        let by = exact(shift);
        let off = [off[0] + by[0], off[1] + by[1], off[2] + by[2]];
        // The two axes may lean apart by a rounding, over the part's length and the step from
        // one origin to the other.
        let lean = (norm(cross(exact(z), a)) * (norm(off) + Ivl::from(reach))).hi;
        let apart_by = norm(cross(off, a)) / norm(a) + Ivl::new(-lean, lean);
        let slope = Ivl::from(c.slope());
        let v = dot(apart(xyz(flat), o), a) / norm(a) + lift;
        let rim = Ivl::from(c.radius().mm()) + v * slope;
        let along = (Ivl::from(1.) + slope.square()).sqrt() / Ivl::from(slope.mig());
        Self {
            width: (radius - apart_by - rim) * along,
            apart: apart_by,
        }
    }

    /// The bevel is gone at one side, by the resolution, and not all round. A width not told from
    /// the resolution is not gone.
    fn pinched(&self, zone: f64) -> bool {
        self.apart.lo > zone && self.width.hi <= zone
    }
}

struct Frustum {
    frame: Frame,
    radii: [Length; 2],
}

struct Plan {
    sources: BTreeMap<Support, FaceId>,
    wall: Frame,
    radius: Length,
    height: Length,
    bands: Vec<Frustum>,
    span: Length,
}

fn plan(b: &Brep, ids: &[FaceId], motion: Motion) -> Option<Plan> {
    if b.shells().len() != 2 || b.regions().len() != 2 {
        return None;
    }
    let (wall, cylinder) = b.faces().find_map(|f| match f.surface() {
        Surface::Cylinder(c) => Some((f.id(), c)),
        _ => None,
    })?;
    let z = cylinder.frame().z().as_vec();
    let zone = b.resolution().zone().mm();
    let mut sources = BTreeMap::new();
    for f in b.faces() {
        let kind = support(f, z)?;
        if sources.insert(kind, f.id()).is_some()
            || (matches!(kind, Support::Bevel(_)) && ids.contains(&f.id()))
        {
            return None;
        }
    }
    let (shift, by) = match motion {
        Motion::Translate(v) => (v, 0.),
        Motion::Offset(d) => (Vec3::ZERO, d.mm()),
        _ => return None,
    };
    let old = cylinder.frame().origin();
    let mut centre = old;
    let mut radius = cylinder.radius().mm();
    if ids.contains(&wall) {
        centre += shift;
        radius += by;
    }
    let cap = |high| {
        let id = *sources.get(&Support::Cap(high))?;
        let (p, n) = outward_plane(b.face(id)?)?;
        let at = if ids.contains(&id) {
            p + shift + n * by
        } else {
            p
        };
        Some((at - centre).dot(z))
    };
    let low = cap(false)?;
    let high = cap(true)?;
    let height = high - low;
    if height <= zone || radius <= zone {
        return None;
    }
    let mut change = false;
    let mut bands = Vec::new();
    let mut seams = Vec::new();
    let mut start = low;
    let mut end = high;
    for (upper, station) in [(false, low), (true, high)] {
        let Some(&id) = sources.get(&Support::Bevel(upper)) else {
            continue;
        };
        let Surface::Cone(c) = b.face(id)?.surface() else {
            return None;
        };
        let axis = c.frame().z().as_vec() * c.sense().sign();
        let origin = c.frame().origin();
        let distance = (centre - origin).cross(z).length();
        let plane = centre + z * station;
        let v = (plane - origin).dot(axis);
        let small = c.radius().mm() + v * c.slope();
        let slope = c.slope().abs();
        let point = origin + axis * v;
        // Certify a full circular section halfway along the bar. At
        // the cap both disks must have interior in common, and the
        // cone must still contribute a nonempty patch.
        if small <= zone
            || distance + zone >= small + radius
            || small + zone >= distance + radius
            || small + slope * height * 0.5 <= radius + distance + zone
            || (point - plane).dot(z).abs() + axis.cross(z).length() * height * 2. > zone
        {
            return None;
        }
        // A bevel no wider than the resolution at its narrowest is cut open there: the
        // moved loops do not hold. One still wider keeps the ordinary route. A bevel
        // opened before can close into a full ring again.
        let cap_id = *sources.get(&Support::Cap(upper))?;
        let (flat, n) = outward_plane(b.face(cap_id)?)?;
        let lift = if ids.contains(&cap_id) {
            dot(exact(shift), exact(axis))
                + Ivl::from(by) * Ivl::from(if n.dot(axis) > 0. { 1. } else { -1. })
        } else {
            Ivl::from(0.)
        };
        let moved = ids.contains(&wall);
        let (step, grown) = if moved { (shift, by) } else { (Vec3::ZERO, 0.) };
        let was = Ivl::from(cylinder.radius().mm());
        let still = Ivl::from(0.);
        let now = Left::read(
            c,
            (flat, lift),
            (old, step, z),
            was + Ivl::from(grown),
            height,
        );
        let before = Left::read(c, (flat, still), (old, Vec3::ZERO, z), was, height);
        change |= now.pinched(zone) || before.pinched(zone);
        let inward = if upper { -z } else { z };
        seams.push(c.frame().x().as_vec());
        bands.push(Frustum {
            frame: Frame::new(point, inward, c.frame().x().as_vec())?,
            radii: [small, small + 2. * height * slope].map(Length::from_mm),
        });
        // Only the cone's narrow end trims this cap. Keep every
        // auxiliary closing plane strictly beyond the requested part.
        if upper {
            end += height * 0.5;
        } else {
            start -= height * 0.5;
        }
    }
    // The bevels stand and keep their seams. The wall takes theirs, by the
    // rule of the ordinary replacement: the rings they share then close at
    // one vertex, also on the way back from a cut that had turned the
    // wall's seam. Bevels that disagree leave it its own.
    let tol = b.resolution().xsect().mm();
    let x = match seams[..] {
        [x] => Some(x),
        [x, y] => scx_local::common_ray((x, radius), (y, radius), tol).map(|r| r.0),
        _ => None,
    };
    let x = x.unwrap_or_else(|| cylinder.frame().x().as_vec());
    change.then_some(Plan {
        sources,
        wall: Frame::new(centre + z * start, z, x)?,
        radius: Length::from_mm(radius),
        height: Length::from_mm(end - start),
        bands,
        span: Length::from_mm(2. * height),
    })
}

pub(super) fn trim(
    b: &Brep,
    ids: &[FaceId],
    request: Request<'_>,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Request::Motion(motion @ (Motion::Translate(_) | Motion::Offset(_))) = request else {
        return Ok(None);
    };
    if !(4..=5).contains(&b.faces().len()) || ids.len() > 3 {
        return Ok(None);
    }
    let Some(p) = plan(b, ids, motion) else {
        return Ok(None);
    };
    let mut budget = cx.budget();
    // One face on each support does not make the part what they bound
    // together. A foot flaring out under a neck and a spire on a ledge
    // have the same faces, and an edge that turns inwards.
    if super::end::scan(cx, &mut budget, |tick| super::end::flat::convex(b, tick))?.is_none() {
        return Ok(None);
    }
    let mut solid = cx
        .metered(&mut budget, |cx| {
            scx_make::cylinder(&p.wall, p.radius, p.height, cx)
        })
        .map_err(|e| super::feature::construction(&e))?
        .body;
    let mut report = Report::empty(0);
    for band in p.bands {
        let tool = cx
            .metered(&mut budget, |cx| {
                scx_make::cone(&band.frame, band.radii, p.span, cx)
            })
            .map_err(|e| super::feature::construction(&e))?;
        let step = super::stage(
            cx,
            &mut budget,
            |cx| {
                crate::shell::solid_boolean(
                    &solid,
                    &tool.body,
                    scx_boolean::BooleanOp::Intersect,
                    cx,
                )
                .map_err(OffsetError::Boolean)
            },
            |d| Some(&d.report),
        )?;
        solid = step.body;
        report = report.then(step.report.kind());
    }
    let invalid = || super::topology(ids);
    let mut left = p.sources;
    let mut origins = Vec::new();
    for f in solid.faces() {
        super::tick(cx, &mut budget)?;
        let kind = support(f, p.wall.z().as_vec()).ok_or_else(invalid)?;
        let from = left.remove(&kind).ok_or_else(invalid)?;
        origins.push((f.id(), vec![Origin::Face(from)]));
    }
    if !left.is_empty() {
        return Err(invalid());
    }
    let (mut body, changes) =
        crate::regions::transplant(b, &solid, &origins, cx).map_err(OffsetError::Defect)?;
    cx.metered(&mut budget, |cx| crate::join::gate_moved(&mut body, cx))?;
    report.work = budget.used();
    Ok(Some(Done::new(body, changes, report)))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The width read is the least, over the wall's rulings, of the bevel's generator between
    /// the flat and the wall: measured here at 3,600 rulings and at the one nearest the bevel's
    /// axis, for upright and leaning parts, near the origin and far out.
    #[test]
    fn the_width_read_is_the_least_over_the_walls_rulings() {
        let mm = Length::from_mm;
        let up = Vec3::new(0.3, -0.5, 0.7).normalized().unwrap().as_vec();
        for (o, z) in [
            (Point3::ORIGIN, Vec3::Z),
            (Point3::new(600., -700., 400.), up),
        ] {
            let f = Frame::new(o, z, Vec3::new(1., 0.2, 0.1)).unwrap();
            let (x, y) = (f.x().as_vec(), f.y().as_vec());
            for (rim, k, d, way) in [
                (9.8, 1., 0.05, 0.4),
                (8., 10., 1.9, 2.5),
                (9.8, 0.0625, 0.3, -1.),
            ] {
                let c = Cone::new(
                    f,
                    mm(rim),
                    scx_num::fmath::atan(k),
                    scx_num::frame::Sense::Forward,
                )
                .unwrap();
                let (s, t) = scx_num::fmath::sin_cos(way);
                let by = (x * t + y * s) * d;
                let still = Ivl::from(0.);
                let read = Left::read(&c, (o, still), (o, by, z), Ivl::from(10.), 17.);
                let at = |angle: f64| {
                    let (s, t) = scx_num::fmath::sin_cos(angle);
                    let p = by + (x * t + y * s) * 10.;
                    let out = (p - z * p.dot(z)).length() - rim;
                    out * (1. + 1. / (k * k)).sqrt()
                };
                let least = (0..3600)
                    .map(|i| at(f64::from(i) / 1800. * core::f64::consts::PI))
                    .fold(at(way + core::f64::consts::PI), f64::min);
                assert!((read.width.lo - least).abs() < 1e-9, "{read:?} {least}");
                assert!(read.width.lo <= read.width.hi && read.width.hi - read.width.lo < 1e-9);
            }
        }
    }
}
