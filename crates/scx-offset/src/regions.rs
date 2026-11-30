// Written for solidcorex. Apache-2.0.
//! The shell where the faces' offsets change the body's topology (research 74 §94,
//! `CO13`): a body that is the intersection of its faces' sides, read in one plane.
//!
//! Each face's surface bounds a region of space on its material side, `R_f`; moved by the
//! wall `s` away from the material it is `R_f(s)`. Where the body is the intersection of
//! every `R_f(0)`, the sharp inward shell is the body less the cavity
//! `C = ∩ R_f(t)` over the closed faces only: an open face's side holds the whole body, so
//! dropping it changes nothing inside the body, and the cavity runs out through it. No
//! offset face is trimmed against another, so a cone past its apex, a sphere sealed below
//! its opening or a skin between a hole and a wall are no different from any other wall.
//!
//! Two kinds of body reduce to one plane, where `R_f(s)` is a half-plane, a disc or a
//! disc's complement:
//!
//! - **Revolved**: every face a plane across one axis, a cylinder, cone, sphere or torus
//!   about it, or a plane holding the axis (an open one only; the cavity turns past the
//!   body's ends, so it runs out through them). Read in the half-plane `(ρ, z)` of the
//!   meridian half way round the body's turn.
//! - **Prism**: every face a plane or cylinder along one direction, between two caps
//!   across it. Read in the section across the direction.
//!
//! **Certificate.** Every edge of such a body is a circle about the axis or a meridian
//! curve (a line along the direction for a prism), so one section `P` of the body (the
//! Boolean's plane section) is the body's every section. The route builds `Q = ∩ R_f(0)` in
//! the plane and takes the body only when `P - Q` and `Q - P` are both empty. The cavity
//! `∩ R_f(t)` over the closed faces is then revolved (or extruded between the caps) and
//! subtracted from the body by the Boolean, which keeps the lineage. An empty cavity leaves
//! the body.
//!
//! Inward only. A body the route cannot prove gives `None`, and the caller keeps the
//! offset's own refusal.

use scx_boolean::{BooleanOp, boolean, section};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes, Face, FaceId, FaceSide};
use scx_make::{Span, Turn, extrude, revolve};
use scx_num::fmath::{atan2, cos, hypot, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, RegionBooleanError, RegionOp, Segment};
use scx_surface::{Plane, Surface};

use crate::error::OffsetError;
use crate::join::plane_loops;
use crate::shell::Shelled;

/// How close two directions are to parallel (the sine of their angle).
const PARALLEL: f64 = 1.0e-9;

/// One face's side in the plane, at offset zero: material where `(q - p) . n <= 0` for a
/// line, inside or outside a circle for a circle.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Side {
    /// The line through `p` with unit normal `n` pointing away from the material.
    Line { p: [f64; 2], n: [f64; 2] },
    /// The circle; `inside` when the material is in the disc.
    Circle { c: [f64; 2], r: f64, inside: bool },
}

impl Side {
    /// Whether two sides are one within `tol`.
    fn same(&self, o: &Self, tol: f64) -> bool {
        let near = |a: [f64; 2], b: [f64; 2]| hypot(a[0] - b[0], a[1] - b[1]) <= tol;
        match (*self, *o) {
            (Self::Line { p, n }, Self::Line { p: q, n: m }) => {
                near(n, m) && ((q[0] - p[0]) * n[0] + (q[1] - p[1]) * n[1]).abs() <= tol
            }
            (
                Self::Circle { c, r, inside },
                Self::Circle {
                    c: d,
                    r: s,
                    inside: j,
                },
            ) => inside == j && near(c, d) && (r - s).abs() <= tol,
            _ => false,
        }
    }
}

/// The plane the body is read in.
struct Reading {
    /// Its frame: the plane's `x, y` are the reading's coordinates; for a revolve, `y` is
    /// the axis and `x` the meridian's outward direction.
    frame: Frame,
    /// Revolved (true) or a prism along the frame's `z` (false).
    revolved: bool,
    /// The angle a revolved body turns, between the planes holding its axis, the frame's
    /// `x` half way; `None` for a full turn.
    turn: Option<f64>,
    /// The sides of the faces in the plane, each with whether its face is open.
    sides: Vec<(Side, bool)>,
    /// A prism's caps along `z`: `(height, open)` for the bottom and the top.
    caps: Option<[(f64, bool); 2]>,
    /// The box every region is clipped to: `[x0, y0, x1, y1]`.
    bounds: [f64; 4],
}

/// The shell of `body` by the inward wall `t < 0` with `opened` faces open, when the body is
/// the intersection of its faces' sides read in one plane (module docs); `None` when the
/// route does not prove it.
pub(crate) fn by_regions(
    body: &Brep,
    opened: &std::collections::BTreeSet<FaceId>,
    t: f64,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Shelled>>, OffsetError> {
    if t >= 0.0 {
        return Ok(None);
    }
    let Some(reading) = revolved(body, opened, t).or_else(|| prism(body, opened, t)) else {
        return Ok(None);
    };
    let res = body.resolution();
    let tol = res.zone().mm();
    let mut budget = cx.budget();
    let planar = |e: RegionBooleanError| match e {
        RegionBooleanError::Stopped => Some(OffsetError::Stopped),
        RegionBooleanError::Exhausted(_) => Some(OffsetError::Exhausted),
        _ => None,
    };
    // The body's section, in the reading's plane.
    let fr = reading.frame;
    let (x, y, z) = (fr.x().as_vec(), fr.y().as_vec(), fr.z().as_vec());
    let at = if let Some([(lo, _), (hi, _)]) = reading.caps {
        fr.origin() + z * (0.5 * (lo + hi))
    } else {
        fr.origin()
    };
    let Some(cut_frame) = Frame::new(at, z, x) else {
        return Ok(None);
    };
    let Ok(cut) = section(body, &Surface::Plane(Plane::new(cut_frame)), cx) else {
        return Ok(None);
    };
    let mut work = cut.report.work;
    let mut regions = Vec::new();
    for face in cut.body.faces() {
        let Some(mut loops) = plane_loops(face, at, x, y) else {
            return Ok(None);
        };
        if loops.is_empty() {
            continue;
        }
        let outer = loops.remove(0);
        let Ok(r) = Region::new(outer, loops, res) else {
            return Ok(None);
        };
        regions.push(r);
    }
    let frame_box = rect(reading.bounds, res).ok_or(OffsetError::Exhausted);
    let Ok(frame_box) = frame_box else {
        return Ok(None);
    };
    let refs: Vec<&Region> = regions.iter().collect();
    let p = match scx_planar::boolean(
        &refs,
        &[&frame_box],
        RegionOp::Intersect,
        res,
        &mut budget,
        cx.stop,
    ) {
        Ok(p) => p.into_iter().map(|p| p.region).collect::<Vec<_>>(),
        Err(e) => return planar(e).map_or(Ok(None), Err),
    };
    // The intersection of every face's side, and the certificate that it is the section.
    let q = match intersect(&reading, None, res, &mut budget, cx) {
        Ok(q) => q,
        Err(e) => return planar(e).map_or(Ok(None), Err),
    };
    let pr: Vec<&Region> = p.iter().collect();
    let qr: Vec<&Region> = q.iter().collect();
    for (a, b) in [(&pr, &qr), (&qr, &pr)] {
        match scx_planar::boolean(a, b, RegionOp::Subtract, res, &mut budget, cx.stop) {
            Ok(left) if left.iter().all(|l| l.region.area().abs() <= tol * tol) => {}
            Ok(_) => return Ok(None),
            Err(e) => return planar(e).map_or(Ok(None), Err),
        }
    }
    // The cavity: the closed faces' sides moved by the wall.
    let cavity = match intersect(&reading, Some(t), res, &mut budget, cx) {
        Ok(c) => c,
        Err(e) => return planar(e).map_or(Ok(None), Err),
    };
    work = work.saturating_add(budget.used());
    let (lo, hi) = match reading.caps {
        Some([(lo, open_lo), (hi, open_hi)]) => {
            let m = reading.bounds[2] - reading.bounds[0] + (hi - lo);
            (
                if open_lo { lo - m } else { lo - t },
                if open_hi { hi + m } else { hi + t },
            )
        }
        None => (0.0, 0.0),
    };
    if cavity.is_empty() || (reading.caps.is_some() && lo >= hi - tol) {
        return Ok(Some(Done::new(
            body.clone(),
            Changes::default(),
            Report::empty(work),
        )));
    }
    let [piece] = cavity.as_slice() else {
        return Ok(None);
    };
    let solid = if reading.revolved {
        // A cavity past a body's ends turns a quarter of the rest further each way, so its
        // own ends stay clear of the body's.
        let turn = reading.turn.map_or(Turn::Full, |w| {
            let half = 0.5 * w + 0.25 * (core::f64::consts::TAU - w);
            Turn::Partial {
                from: -half,
                to: half,
            }
        });
        revolve(piece, &fr, turn, cx.doc).map(|m| m.body)
    } else {
        let span = Span::new(Length::from_mm(lo), Length::from_mm(hi));
        extrude(piece, &fr, span, cx.doc).map(|m| m.body)
    };
    let Ok(solid) = solid else {
        return Ok(None);
    };
    let done = boolean(body, &solid, BooleanOp::Subtract, cx).map_err(OffsetError::Boolean)?;
    Ok(Some(Done::new(
        done.body,
        done.changes,
        Report::empty(work.saturating_add(done.report.work)),
    )))
}

/// The intersection of the faces' sides in the box: every face's at offset zero
/// (`wall: None`), or the closed faces' moved by the wall (`Some(t)`).
fn intersect(
    reading: &Reading,
    wall: Option<f64>,
    res: scx_num::units::Resolution,
    budget: &mut scx_num::budget::Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Region>, RegionBooleanError> {
    let tol = res.zone().mm();
    let s = wall.unwrap_or(0.0);
    let kept = reading
        .sides
        .iter()
        .filter(|(_, open)| wall.is_none() || !open)
        .map(|(side, _)| *side);
    // The lines clip the box exactly; the circles go through the planar Boolean.
    let [x0, y0, x1, y1] = reading.bounds;
    let mut poly = vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
    let mut circles = Vec::new();
    for side in kept {
        match side {
            Side::Line { p, n } => {
                poly = clip(&poly, p, n, s, tol);
                if poly.len() < 3 {
                    return Ok(Vec::new());
                }
            }
            Side::Circle { c, r, inside } => {
                let r = if inside { r + s } else { r - s };
                if r <= tol {
                    if inside {
                        return Ok(Vec::new());
                    }
                    continue;
                }
                circles.push((c, r, inside));
            }
        }
    }
    let segs = ring;
    let Ok(start) = Region::new(segs(&poly), Vec::new(), res) else {
        return Err(RegionBooleanError::Undecided);
    };
    let mut acc = vec![start];
    for (c, r, inside) in circles {
        let circle = vec![Segment::circle(Point2::new(c[0], c[1]), r, Sense::Forward)];
        let region = if inside {
            Region::new(circle, Vec::new(), res)
        } else {
            Region::new(
                segs(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]]),
                vec![circle],
                res,
            )
        }
        .map_err(|_| RegionBooleanError::Undecided)?;
        let refs: Vec<&Region> = acc.iter().collect();
        acc = scx_planar::boolean(&refs, &[&region], RegionOp::Intersect, res, budget, cx.stop)?
            .into_iter()
            .map(|p| p.region)
            .collect();
        if acc.is_empty() {
            break;
        }
    }
    Ok(acc)
}

/// The convex polygon `poly` less the side of the line through `p` (unit normal `n`) past
/// `s`: the points with `(q - p) . n <= s` kept (Sutherland-Hodgman), points closer than
/// `tol` merged.
fn clip(poly: &[[f64; 2]], p: [f64; 2], n: [f64; 2], s: f64, tol: f64) -> Vec<[f64; 2]> {
    let d = |q: [f64; 2]| (q[0] - p[0]) * n[0] + (q[1] - p[1]) * n[1] - s;
    let mut out: Vec<[f64; 2]> = Vec::with_capacity(poly.len() + 1);
    let push = |q: [f64; 2], out: &mut Vec<[f64; 2]>| {
        if out
            .last()
            .is_none_or(|l| hypot(l[0] - q[0], l[1] - q[1]) > tol)
        {
            out.push(q);
        }
    };
    for (&a, &b) in poly.iter().zip(poly.iter().cycle().skip(1)) {
        let (da, db) = (d(a), d(b));
        if da <= 0.0 {
            push(a, &mut out);
        }
        if (da < 0.0 && db > 0.0) || (da > 0.0 && db < 0.0) {
            let k = da / (da - db);
            push(
                [a[0] + k * (b[0] - a[0]), a[1] + k * (b[1] - a[1])],
                &mut out,
            );
        }
    }
    while out.len() > 1
        && out
            .first()
            .zip(out.last())
            .is_some_and(|(f, l)| hypot(f[0] - l[0], f[1] - l[1]) <= tol)
    {
        out.pop();
    }
    out
}

/// The box `[x0, y0, x1, y1]` as a region.
fn rect(b: [f64; 4], res: scx_num::units::Resolution) -> Option<Region> {
    let [x0, y0, x1, y1] = b;
    let pts = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
    Region::new(ring(&pts), Vec::new(), res).ok()
}

/// The closed polygon through `pts` as line segments.
fn ring(pts: &[[f64; 2]]) -> Vec<Segment> {
    pts.iter()
        .zip(pts.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect()
}

/// A face's point and the unit normal pointing away from its material, at the middle of
/// its box in uv.
fn outward(face: Face<'_>) -> Option<(Point3, Vec3)> {
    let b = face.uv_box()?;
    let uv = Point2::new(0.5 * (b.min().x + b.max().x), 0.5 * (b.min().y + b.max().y));
    let s = face.surface();
    let n = s.normal(uv, [Approach::Above; 2])?.as_vec();
    let front = face.shell(FaceSide::Front).region().is_solid();
    Some((s.point(uv), if front { -n } else { n }))
}

/// Whether `v` is parallel to the unit `a`.
fn parallel(v: Vec3, a: Vec3) -> bool {
    v.cross(a).length() <= PARALLEL * v.length().max(1.0)
}

/// The reading of a body of revolution (module docs), or `None`.
fn revolved(body: &Brep, opened: &std::collections::BTreeSet<FaceId>, t: f64) -> Option<Reading> {
    let tol = body.resolution().zone().mm();
    // The axis: a cylinder's, cone's or torus's, else a sphere's centre across a plane.
    let mut axis: Option<(Point3, Vec3)> = None;
    for f in body.faces() {
        let fr = match f.surface() {
            Surface::Cylinder(c) => c.frame(),
            Surface::Cone(c) => c.frame(),
            Surface::Torus(c) => c.frame(),
            _ => continue,
        };
        axis = Some((fr.origin(), fr.z().as_vec()));
        break;
    }
    if axis.is_none() {
        let centre = body.faces().find_map(|f| match f.surface() {
            Surface::Sphere(s) => Some(s.frame().origin()),
            _ => None,
        })?;
        let dir = body.faces().find_map(|f| match f.surface() {
            Surface::Plane(p) => Some(p.frame().z().as_vec()),
            _ => None,
        })?;
        axis = Some((centre, dir));
    }
    let (o, a) = axis?;
    let off = |p: Point3| {
        let v = p - o;
        (v - a * v.dot(a)).length()
    };
    // Each face on the axis; planes holding it are open and give the body's turn.
    let mut ends: Vec<(Vec3, bool)> = Vec::new();
    for f in body.faces() {
        let ok = match f.surface() {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                if parallel(n, a) {
                    true
                } else if n.dot(a).abs() <= PARALLEL && off(p.frame().origin()) <= tol {
                    if !opened.contains(&f.id()) {
                        return None;
                    }
                    let (q, out) = outward(f)?;
                    let v = q - o;
                    let u = (v - a * v.dot(a)).normalized()?.as_vec();
                    // Material at increasing angle about the axis, or decreasing.
                    ends.push((u, (-out).dot(a.cross(u)) > 0.0));
                    continue;
                } else {
                    false
                }
            }
            Surface::Cylinder(c) => {
                parallel(c.frame().z().as_vec(), a) && off(c.frame().origin()) <= tol
            }
            Surface::Cone(c) => {
                parallel(c.frame().z().as_vec(), a) && off(c.frame().origin()) <= tol
            }
            Surface::Torus(c) => {
                parallel(c.frame().z().as_vec(), a) && off(c.frame().origin()) <= tol
            }
            Surface::Sphere(s) => off(s.frame().origin()) <= tol,
            _ => false,
        };
        if !ok {
            return None;
        }
    }
    // The meridian: half way round the body's turn, or any.
    let (hint, turn) = if let Some(&(u0, _)) = ends.first() {
        let w0 = a.cross(u0);
        let angle = |u: Vec3| atan2(u.dot(w0), u.dot(u0)).rem_euclid(core::f64::consts::TAU);
        let mut starts: Vec<f64> = ends.iter().filter(|e| e.1).map(|e| angle(e.0)).collect();
        let mut stops: Vec<f64> = ends.iter().filter(|e| !e.1).map(|e| angle(e.0)).collect();
        let dedup = |v: &mut Vec<f64>| {
            v.sort_by(f64::total_cmp);
            v.dedup_by(|x, y| (*x - *y).abs() <= 1.0e-9);
        };
        dedup(&mut starts);
        dedup(&mut stops);
        let ([from], [to]) = (starts.as_slice(), stops.as_slice()) else {
            return None;
        };
        let wedge = (to - from).rem_euclid(core::f64::consts::TAU);
        let mid = from + 0.5 * wedge;
        (u0 * cos(mid) + w0 * sin(mid), Some(wedge))
    } else {
        let any = if a.x.abs() < 0.9 {
            Vec3::new(1.0, 0.0, 0.0)
        } else {
            Vec3::new(0.0, 1.0, 0.0)
        };
        ((any - a * any.dot(a)).normalized()?.as_vec(), None)
    };
    // The frame: x the meridian, y the axis.
    let frame = Frame::new(o, hint.cross(a), hint)?;
    let (x, y) = (frame.x().as_vec(), frame.y().as_vec());
    let mer = |p: Point3| {
        let v = p - o;
        let h = v.dot(y);
        let r = v - y * h;
        (r.length(), h, r)
    };
    let mut sides: Vec<(Side, bool)> = Vec::new();
    let mut reach = 0.0_f64;
    for f in body.faces() {
        let side = match f.surface() {
            Surface::Plane(p) if !parallel(p.frame().z().as_vec(), y) => continue,
            Surface::Sphere(s) => {
                let (q, out) = outward(f)?;
                let c = [0.0, (s.frame().origin() - o).dot(y)];
                let (rho, h, r) = mer(q);
                let n = [out.dot(r.normalized()?.as_vec()), out.dot(y)];
                reach = reach.max(s.radius().mm());
                Side::Circle {
                    c,
                    r: s.radius().mm(),
                    inside: (rho - c[0]) * n[0] + (h - c[1]) * n[1] > 0.0,
                }
            }
            Surface::Torus(tr) => {
                let (q, out) = outward(f)?;
                let c = [tr.major().mm(), (tr.frame().origin() - o).dot(y)];
                let (rho, h, r) = mer(q);
                let n = [out.dot(r.normalized()?.as_vec()), out.dot(y)];
                reach = reach.max(tr.major().mm() + tr.minor().mm());
                Side::Circle {
                    c,
                    r: tr.minor().mm(),
                    inside: (rho - c[0]) * n[0] + (h - c[1]) * n[1] > 0.0,
                }
            }
            _ => {
                let (q, out) = outward(f)?;
                let (rho, h, r) = mer(q);
                let radial = r.normalized().map_or(x, UnitVec3::as_vec);
                let n = [out.dot(radial), out.dot(y)];
                let len = hypot(n[0], n[1]);
                if len <= 0.5 {
                    return None;
                }
                Side::Line {
                    p: [rho, h],
                    n: [n[0] / len, n[1] / len],
                }
            }
        };
        let open = opened.contains(&f.id());
        if let Some(seen) = sides.iter_mut().find(|(s, _)| s.same(&side, tol)) {
            // One side from an open and a closed face: the cavity's side is the closed one's.
            seen.1 &= open;
        } else {
            sides.push((side, open));
        }
    }
    let bb = body.bounding_box()?;
    let (mut r1, mut z0, mut z1) = (0.0_f64, f64::INFINITY, f64::NEG_INFINITY);
    for c in bb.corners() {
        let (rho, h, _) = mer(c);
        r1 = r1.max(rho);
        z0 = z0.min(h);
        z1 = z1.max(h);
    }
    let size = r1.max(z1 - z0).max(reach);
    let m = size + t.abs() + 1.0;
    let _ = x;
    Some(Reading {
        frame,
        revolved: true,
        turn,
        sides,
        caps: None,
        bounds: [0.0, z0 - m - reach, r1 + reach + m, z1 + m + reach],
    })
}

/// The reading of a prism (module docs), or `None`.
fn prism(body: &Brep, opened: &std::collections::BTreeSet<FaceId>, t: f64) -> Option<Reading> {
    let tol = body.resolution().zone().mm();
    let (o, d) = body.faces().find_map(|f| match f.surface() {
        Surface::Cylinder(c) => Some((c.frame().origin(), c.frame().z().as_vec())),
        _ => None,
    })?;
    let any = if d.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let frame = Frame::new(o, d, any)?;
    let (x, y, z) = (frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec());
    let at = |p: Point3| [(p - o).dot(x), (p - o).dot(y)];
    let mut sides: Vec<(Side, bool)> = Vec::new();
    let mut caps: [Option<(f64, bool)>; 2] = [None, None];
    let mut reach = 0.0_f64;
    for f in body.faces() {
        let open = opened.contains(&f.id());
        let side = match f.surface() {
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                let (q, out) = outward(f)?;
                if parallel(n, z) {
                    let h = (q - o).dot(z);
                    let slot = if out.dot(z) > 0.0 {
                        &mut caps[1]
                    } else {
                        &mut caps[0]
                    };
                    match *slot {
                        None => *slot = Some((h, open)),
                        Some((g, was)) if (g - h).abs() <= tol && was == open => {}
                        Some(_) => return None,
                    }
                    continue;
                }
                if n.dot(z).abs() > PARALLEL {
                    return None;
                }
                let m = [out.dot(x), out.dot(y)];
                let len = hypot(m[0], m[1]);
                Side::Line {
                    p: at(q),
                    n: [m[0] / len, m[1] / len],
                }
            }
            Surface::Cylinder(c) => {
                if !parallel(c.frame().z().as_vec(), z) {
                    return None;
                }
                let (q, out) = outward(f)?;
                let c0 = at(c.frame().origin());
                let p = at(q);
                let n = [out.dot(x), out.dot(y)];
                reach = reach.max(c0[0].abs().max(c0[1].abs()) + c.radius().mm());
                Side::Circle {
                    c: c0,
                    r: c.radius().mm(),
                    inside: (p[0] - c0[0]) * n[0] + (p[1] - c0[1]) * n[1] > 0.0,
                }
            }
            _ => return None,
        };
        if let Some(seen) = sides.iter_mut().find(|(s, _)| s.same(&side, tol)) {
            seen.1 &= open;
        } else {
            sides.push((side, open));
        }
    }
    let [Some(lo), Some(hi)] = caps else {
        return None;
    };
    if hi.0 <= lo.0 + tol {
        return None;
    }
    let bb = body.bounding_box()?;
    let mut b = [
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for c in bb.corners() {
        let p = at(c);
        b = [
            b[0].min(p[0]),
            b[1].min(p[1]),
            b[2].max(p[0]),
            b[3].max(p[1]),
        ];
    }
    let size = (b[2] - b[0]).max(b[3] - b[1]).max(reach);
    let m = size + reach + t.abs() + 1.0;
    Some(Reading {
        frame,
        revolved: false,
        turn: None,
        sides,
        caps: Some([lo, hi]),
        bounds: [b[0] - m, b[1] - m, b[2] + m, b[3] + m],
    })
}
