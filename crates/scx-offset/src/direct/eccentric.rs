// Written for solidcorex. Apache-2.0.
//! Moving a cylindrical wall across a conical bevel can expose a new
//! arc on the end plane. Keep the cone on its own axis. Its intersection
//! with the moved cylinder bounds only the part of the bevel still present.
use super::rim::{dot, exact, height, xyz};
use super::{Brep, Cx, Done, FaceId, Motion, Moved, OffsetError, Origin, Request, Surface, Vec3};
use crate::thin::outward_plane;
use scx_brep::{
    Face, FaceSide,
    op::{Closure, Mm, Report, UsedUp},
};
use scx_num::{eft, frame::Frame, interval::Ivl, units::Length, vector3d::Point3};
use scx_surface::Cone;
use std::collections::BTreeMap;

mod disk;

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

fn cross([x, y, z]: [Ivl; 3], [u, v, w]: [Ivl; 3]) -> [Ivl; 3] {
    [y * w - z * v, z * u - x * w, x * v - y * u]
}

fn norm(v: [Ivl; 3]) -> Ivl {
    dot(v, v).sqrt()
}

/// The wall's axis, read near the part. Its stored origin, and a motion along it, may lie any
/// distance away: a station taken from there loses what the part is measured in.
struct Axis {
    /// The point to build from.
    at: Point3,
    /// A point of the asked axis, enclosed, a rounding from `at`.
    on: [Ivl; 3],
    z: Vec3,
}

impl Axis {
    /// The axis along the unit vector `z` through `o` moved by `shift`, read beside `near`. The
    /// part of `shift` along `z` moves no axis, so it is taken out before anything is rounded.
    fn beside(o: Point3, z: Vec3, shift: Vec3, near: Point3) -> Self {
        let along = (near - o).dot(z);
        let turn = shift.dot(z);
        let coordinate = |o: f64, z: f64, s: f64| {
            let (foot, step) = (eft::fma(z, along, o), eft::fma(-z, turn, s));
            let hair = |v: f64| Ivl::new(v.next_down(), v.next_up());
            let step = if turn == 0. { Ivl::from(s) } else { hair(step) };
            (step + hair(foot), foot, step.mid())
        };
        let [x, y, z_] = [
            (o.x, z.x, shift.x),
            (o.y, z.y, shift.y),
            (o.z, z.z, shift.z),
        ]
        .map(|(o, z, s)| coordinate(o, z, s));
        Self {
            at: Point3::new(x.1 + x.2, y.1 + y.2, z_.1 + z_.2),
            on: [x.0, y.0, z_.0],
            z,
        }
    }
}

/// The plane a flat end is asked to lie on: the one through `p` with outward normal `n`, pushed
/// `lift` along it. Read by its normal and never by where `p` happens to lie on it: a tilt within
/// rounding and a point far out make travel of nothing.
#[derive(Clone, Copy)]
struct Flat {
    p: Point3,
    n: Vec3,
    lift: Ivl,
}

impl Flat {
    /// How far the plane stands past `q`, along its outward normal.
    fn past(&self, q: Point3) -> Ivl {
        self.lift - height((self.p, self.n), q, Vec3::ZERO)
    }

    /// Where the line through `q` along `a` meets the plane, in steps of `a`.
    fn meets(&self, q: Point3, a: Vec3) -> Ivl {
        self.past(q) / dot(exact(a), exact(self.n))
    }

    /// At most how far a plane square to `z` through `q` stands off this one, over the points
    /// within `reach` of `q`.
    fn off(&self, q: Point3, z: Vec3, reach: f64) -> f64 {
        let tilt = norm(cross(exact(self.n), exact(z)));
        (Ivl::from(self.past(q).mag()) + tilt * Ivl::from(reach)).hi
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
    /// The radius of the flat's rim on the bevel.
    rim: Ivl,
}

impl Left {
    /// `c` against the flat `cap` and the wall of radius `radius` about `axis`, the part
    /// reaching at most `reach` from the point the axis is read at.
    fn read(c: &Cone, cap: &Flat, axis: &Axis, radius: Ivl, reach: f64) -> Self {
        let a = c.frame().z().as_vec() * c.sense().sign();
        let o = c.frame().origin();
        let [ox, oy, oz] = xyz(o).map(Ivl::from);
        let [x, y, w] = axis.on;
        let off = [x - ox, y - oy, w - oz];
        let a_ = exact(a);
        // The two axes may lean apart by a rounding, over the part.
        let lean = (norm(cross(exact(axis.z), a_)) * Ivl::from(reach)).hi;
        let apart = norm(cross(off, a_)) / norm(a_) + Ivl::new(-lean, lean);
        // So may the flat and the plane square to the bevel, over the wall's disk.
        let disk = (radius + apart).mag();
        let tilt = (norm(cross(exact(cap.n), a_)) * Ivl::from(disk)).hi;
        let v = cap.meets(o, a) * norm(a_) + Ivl::new(-tilt, tilt);
        let slope = Ivl::from(c.slope());
        let rim = Ivl::from(c.radius().mm()) + v * slope;
        let along = (Ivl::from(1.) + slope.square()).sqrt() / Ivl::from(slope.mig());
        Self {
            width: (radius - apart - rim) * along,
            apart,
            rim,
        }
    }

    /// The bevel is gone at one side, by the resolution, and not all round. Only what is thinner
    /// than the resolution is gone: a width of just that, or one not told from it, stays.
    fn pinched(&self, zone: f64) -> bool {
        self.apart.lo > zone && self.width.hi < zone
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
    caps: [Flat; 2],
    /// The most the built planes may stand off the asked ones.
    hair: f64,
    disk: Option<disk::Disk>,
    closed: Vec<(UsedUp, f64)>,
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
    let moved = ids.contains(&wall);
    let near = b.face(wall)?.uses().next()?.start().point();
    let old = cylinder.frame().origin();
    let axis = Axis::beside(old, z, if moved { shift } else { Vec3::ZERO }, near);
    let was = Ivl::from(cylinder.radius().mm());
    let grown = was + Ivl::from(if moved { by } else { 0. });
    let radius = grown.mid();
    let centre = axis.at;
    let flat = |high, asked: bool| {
        let id = *sources.get(&Support::Cap(high))?;
        let (p, n) = outward_plane(b.face(id)?)?;
        let lift = if asked && ids.contains(&id) {
            height((Point3::ORIGIN, n), Point3::ORIGIN, shift) + Ivl::from(by)
        } else {
            Ivl::from(0.)
        };
        Some(Flat { p, n, lift })
    };
    let caps = [flat(false, true)?, flat(true, true)?];
    let [low, high] = caps.map(|cap| cap.meets(centre, z).mid());
    let height = high - low;
    if height.is_nan() || height <= zone || radius <= zone {
        return None;
    }
    let extent = |[low, high]: [f64; 2]| low.abs().max(high.abs());
    let reach = extent([low, high]);
    // The part as it stood, read the same way: a picked end may have shortened it.
    let stood = Axis::beside(old, z, Vec3::ZERO, near);
    let ends = [flat(false, false)?, flat(true, false)?];
    let stood_reach = extent(ends.map(|cap| cap.meets(stood.at, z).mid()));
    // What is built are planes square to the wall and cones about its direction, through
    // rounded points. Where that is not the asked part to a hair, the ordinary route has it.
    let hair = zone * 1e-4;
    let spread = axis.on.iter().map(|x| x.hi - x.lo).fold(0., f64::max);
    if spread > hair {
        return None;
    }
    let mut change = false;
    let mut bands = Vec::new();
    let mut seams = Vec::new();
    let mut disk = None;
    let mut closed = Vec::new();
    let mut gone = Vec::new();
    let mut start = low;
    let mut end = high;
    for (upper, station) in [(false, low), (true, high)] {
        let [under, over] = &caps;
        let cap = if upper { over } else { under };
        let Some(&id) = sources.get(&Support::Bevel(upper)) else {
            if cap.off(centre + z * station, z, radius) > hair {
                return None;
            }
            continue;
        };
        let Surface::Cone(c) = b.face(id)?.surface() else {
            return None;
        };
        // A bevel thinner than the resolution at its narrowest is cut open there: the moved
        // loops do not hold. Any other keeps the ordinary route. A bevel opened before can
        // close into a full ring again.
        let now = Left::read(c, cap, &axis, grown, reach);
        let before = Left::read(c, &flat(upper, false)?, &stood, was, stood_reach);
        change |= now.pinched(zone) || before.pinched(zone);
        let a = c.frame().z().as_vec() * c.sense().sign();
        let origin = c.frame().origin();
        let distance = now.apart.mid();
        let v = cap.meets(origin, a).mid();
        let small = c.radius().mm() + v * c.slope();
        let slope = c.slope().abs();
        let point = Point3::new(
            eft::fma(a.x, v, origin.x),
            eft::fma(a.y, v, origin.y),
            eft::fma(a.z, v, origin.z),
        );
        // Certify a full circular section halfway along the bar. At
        // the cap both disks must have interior in common, and the
        // axes must stay parallel over the length of the bar.
        if small <= zone
            || distance + zone >= small + radius
            || small + slope * height * 0.5 <= radius + distance + zone
            || (now.rim - Ivl::from(small)).mag() > hair
            || (now.apart.hi - now.apart.lo) > hair
            || cap.off(point, z, radius + distance) > hair
            || a.cross(z).length() * height * 2. > hair
        {
            return None;
        }
        let cap_id = *sources.get(&Support::Cap(upper))?;
        let (p, n) = outward_plane(b.face(cap_id)?)?;
        let before = c.radius().mm() + (p - origin).dot(a) * c.slope();
        // The last point of an eccentric land is on the generator
        // farthest from the cone axis. Once the entire wall disk fits
        // at the cap, it fits at every wider section farther in.
        let reach = radius + distance;
        if small + zone >= reach {
            let x = z.cross((centre - origin).cross(z)) / distance;
            if distance <= zone || !ids.contains(&cap_id) || ids.contains(&wall) {
                return None;
            }
            let after = (reach - before) / slope;
            let travel = -shift.dot(n) - by;
            let at = old + z * ((p - old).dot(z) - n.dot(z) * after) + x * radius;
            // As for full rings, allow only coordinate rounding at the
            // contact. Bound the shortfall both axially and radially.
            let step = |v: f64| v.abs().next_up() - v.abs();
            let space = step(at.x) * (n.x.abs() + x.x.abs())
                + step(at.y) * (n.y.abs() + x.y.abs())
                + step(at.z) * (n.z.abs() + x.z.abs());
            let noise = (EPS * radius).max(space).min(zone * 1e-4);
            if after.is_finite() && after > 0. && (after - travel) * slope.max(1.) <= noise {
                let used = UsedUp {
                    face: id,
                    at: [at.x, at.y, at.z].map(Mm::new),
                    met: vec![cap_id, wall],
                    asked: None,
                };
                closed.push((used, after));
                if ids.len() == 1 {
                    disk = Some(disk::Disk {
                        wall,
                        cap: cap_id,
                        bevel: id,
                        centre: centre + z * station,
                    });
                }
                gone.push(Support::Bevel(upper));
                change = true;
                continue;
            }
            return None;
        }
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
    for bevel in gone {
        sources.remove(&bevel);
    }
    change.then_some(Plan {
        sources,
        wall: Frame::new(centre + z * start, z, x)?,
        radius: Length::from_mm(radius),
        height: Length::from_mm(end - start),
        bands,
        span: Length::from_mm(2. * height),
        caps,
        hair,
        disk,
        closed,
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
    if let Some(end) = p.disk
        && let Some(cut) = super::end::scan(cx, &mut budget, |tick| end.cut(b, tick))?
    {
        let draft = cut.apply(b, cx)?;
        let (mut body, changes) = draft
            .finish(cx.doc)
            .map_err(|u| OffsetError::Defect(crate::OffsetDefect::Finish(u.cause)))?;
        let pairs = scx_check::pairs_since(&body, b);
        cx.metered(&mut budget, |cx| {
            crate::join::gate_since(b, &mut body, &pairs, &std::collections::BTreeSet::new(), cx)
        })?;
        let mut report = Report::empty(budget.used());
        report.closed = Closure::events(b, p.closed, b.resolution().zone().mm());
        return Ok(Some(Done::new(body, changes, report)));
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
        // The end built is the end asked for, over the whole of it.
        if let Support::Cap(high) = kind {
            let (q, _) = outward_plane(f).ok_or_else(invalid)?;
            let [under, over] = &p.caps;
            let cap = if high { over } else { under };
            let off = cap.off(q, p.wall.z().as_vec(), 2. * p.radius.mm());
            if off.is_nan() || off > 2. * p.hair {
                return Err(invalid());
            }
        }
        origins.push((f.id(), vec![Origin::Face(from)]));
    }
    if !left.is_empty() {
        return Err(invalid());
    }
    let (mut body, changes) =
        crate::regions::transplant(b, &solid, &origins, cx).map_err(OffsetError::Defect)?;
    cx.metered(&mut budget, |cx| crate::join::gate_moved(&mut body, cx))?;
    report.closed = Closure::events(b, p.closed, b.resolution().zone().mm());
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
                let cap = Flat {
                    p: o,
                    n: -z,
                    lift: Ivl::from(0.),
                };
                let axis = Axis::beside(o, z, by, o + z * 17.);
                let read = Left::read(&c, &cap, &axis, Ivl::from(10.), 17.);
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

    /// One plane is one plane through whichever of its points it is stored, and a motion along
    /// the wall is none (t2 1349N): a tilt within rounding and a point far out made 0.00004 of
    /// travel, and opposite answers.
    #[test]
    fn the_width_does_not_hang_on_how_the_flat_or_the_motion_is_stored() {
        let mm = Length::from_mm;
        let tilt = 1. / 140_737_488_355_328.;
        for up in [1., -1.] {
            let f = Frame::new(Point3::ORIGIN, Vec3::Z * up, Vec3::X).unwrap();
            let c = Cone::new(
                f,
                mm(9.8),
                scx_num::fmath::atan(1.),
                scx_num::frame::Sense::Forward,
            )
            .unwrap();
            // The lower flat looks down and the upper one up.
            let n = Vec3::new(tilt * up, 0., -up);
            let far = 4_294_967_296.;
            let read = |p: Point3, along: f64| {
                let cap = Flat {
                    p,
                    n,
                    lift: Ivl::from(0.),
                };
                let by = Vec3::new(-0.19999, 0., along);
                let axis =
                    Axis::beside(Point3::ORIGIN, Vec3::Z, by, Point3::new(10., 0., 17. * up));
                Left::read(&c, &cap, &axis, Ivl::from(10.), 17.)
            };
            let here = read(Point3::ORIGIN, 0.);
            assert!(
                (here.width.mid() - 2f64.sqrt() * 1e-5).abs() < 1e-11,
                "{here:?}"
            );
            assert!(!here.pinched(1e-5));
            for (p, along) in [
                (Point3::new(far, 0., far * tilt), 0.),
                (Point3::ORIGIN, 1_099_511_627_776.),
                (Point3::new(far, 0., far * tilt), -1_099_511_627_776.),
            ] {
                let there = read(p, along);
                assert!(
                    (there.width.mid() - here.width.mid()).abs() < 1e-11,
                    "{there:?}"
                );
                assert!(!there.pinched(1e-5));
            }
        }
    }

    /// Only what is proved thinner than the resolution is gone; just the resolution stays.
    #[test]
    fn a_bevel_of_just_the_resolution_stays() {
        let left = |lo: f64, hi: f64| Left {
            width: Ivl::new(lo, hi),
            apart: Ivl::from(1.),
            rim: Ivl::from(9.),
        };
        let zone = 1e-5_f64;
        assert!(left(0., zone.next_down()).pinched(zone));
        for (lo, hi) in [(zone, zone), (0., zone), (0.9 * zone, 1.1 * zone)] {
            assert!(!left(lo, hi).pinched(zone), "{lo} {hi}");
        }
    }
}
