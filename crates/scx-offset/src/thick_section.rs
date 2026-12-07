// Written for solidcorex. Apache-2.0.
//! A sheet of revolution thickened where a face's offset collapses (brep-bench row `BB5`):
//! the solid read in one meridian half-plane.
//!
//! Every face of the sheet a plane across one axis, a cylinder, cone, sphere or torus about
//! it, the sheet turned a whole turn: its meridian is a chain of lines and arcs in the
//! half-plane `(ρ, z)`, and the thickened sheet, every point `p + s·n` for `p` on the
//! sheet, `n` its up normal and `s` in the thickness span `[lo, hi]`, is that half-plane's
//! region of every such point turned about the axis. The normal at a point of a face of
//! revolution lies in its meridian plane, so the region is the union of each meridian
//! piece's strip:
//!
//! - a line's strip is the quadrilateral between the line moved by `lo` and by `hi`;
//! - an arc's is the annular sector between radii `r + σ lo` and `r + σ hi` (`σ` is `+1`
//!   where up points away from the centre). Where the span passes the centre (a bend
//!   thickened toward its centre by its radius or more, `r + σ s < 0`) the moved points
//!   run through the centre to the opposite side: the sector of the larger radius and the
//!   opposite sector (the angles a half turn on) of the other.
//!
//! The union is the planar Boolean of the strips, so a face whose offset turns inside out
//! (the pin's dropped face) leaves only what its neighbours do not cover, and two offsets
//! that run into each other meet in the corner the union leaves. One region, on the
//! axis's side, is turned a whole turn ([`scx_make::revolve`]); anything else keeps the
//! layered thicken's refusal (`None`).
//!
//! **Lineage** by the plane: a face on a sheet face's own carrier is a piece of it
//! ([`Origin::Face`]), one on the carrier moved by `lo` or `hi` its offset
//! ([`Origin::Offset`]), a wall through a rim circle made along that rim edge
//! ([`Origin::Edge`]).
//!
//! **Cost.** Read only after the layered thicken refuses a collapsing face: one pass over
//! the faces turns a sheet not of revolution down; else a strip per face, one planar
//! union, one revolve and the copy of its records.

use std::collections::BTreeMap;

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeShape, Entity, FaceId, Origin};
use scx_curve::Curve;
use scx_make::{Turn, Wall, revolve};
use scx_num::fmath::{atan2, cos, hypot, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Resolution;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, RegionOp, Segment};
use scx_surface::Surface;

use crate::regions::transplant;
use crate::thicken::Thickened;

/// How close two directions are to parallel (the sine of their angle).
const PARALLEL: f64 = 1.0e-9;

/// One face's meridian piece.
#[derive(Debug, Clone, Copy)]
enum Piece {
    /// From `a` to `b`, up along `n` (unit, square to it).
    Line {
        a: [f64; 2],
        b: [f64; 2],
        n: [f64; 2],
    },
    /// The arc about `c` of radius `r` counter-clockwise from angle `from` to `to`
    /// (`to > from`), up away from `c` when `sigma` is `+1`.
    Arc {
        c: [f64; 2],
        r: f64,
        from: f64,
        to: f64,
        sigma: f64,
    },
}

/// The thickened sheet `body` over the span `[lo, hi]` along each face's up side (`sigma`
/// its natural normal's sign), when the sheet is of revolution (module docs); `None` when
/// the route does not read it.
pub(crate) fn revolved(
    body: &Brep,
    sigma: &BTreeMap<FaceId, f64>,
    [lo, hi]: [f64; 2],
    cx: &mut Cx<'_>,
) -> Option<Done<Thickened>> {
    let res = body.resolution();
    let tol = res.zone().mm();
    let (o, a) = axis(body)?;
    // The meridian half-plane: x outward, y along the axis.
    let any = if a.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let hint = (any - a * any.dot(a)).normalized()?.as_vec();
    let frame = Frame::new(o, hint.cross(a), hint)?;
    let y = frame.y().as_vec();
    let flat = |p: Point3| {
        let v = p - o;
        let h = v.dot(y);
        [(v - y * h).length(), h]
    };
    let mut pieces: Vec<(FaceId, Piece)> = Vec::new();
    for f in body.faces() {
        let s = sigma.get(&f.id()).copied()?;
        pieces.push((f.id(), piece(f, s, o, y, &flat, tol)?));
    }
    let mut strips: Vec<Region> = Vec::new();
    for (_, p) in &pieces {
        strips.extend(strip(*p, lo, hi, res)?);
    }
    let mut budget = cx.budget();
    let refs: Vec<&Region> = strips.iter().collect();
    let union = scx_planar::boolean(&refs, &[], RegionOp::Union, res, &mut budget, cx.stop).ok()?;
    let made: Vec<&Region> = union
        .iter()
        .map(|p| &p.region)
        .filter(|r| r.area().abs() > tol * tol)
        .collect();
    let [region] = made.as_slice() else {
        return None;
    };
    // On the axis's side only: a strip past the axis would turn through itself.
    let left = core::iter::once(region.outer())
        .chain(region.holes())
        .flat_map(scx_planar::Loop::segments)
        .any(|s| s.start().x < -tol || s.end().x < -tol);
    if left {
        return None;
    }
    let turned = revolve(region, &frame, Turn::Full, cx).ok()?;
    let mut origins: Vec<(FaceId, Vec<Origin>)> = Vec::new();
    let loops = core::iter::once(region.outer()).chain(region.holes());
    for (lp, walls) in loops.zip(&turned.faces.walls) {
        for (seg, wall) in lp.segments().iter().zip(walls) {
            let ids = match *wall {
                Wall::Face(f) => vec![f],
                Wall::Split { before, after } => vec![before, after],
                Wall::OnAxis | Wall::Buried => continue,
            };
            let from = lineage(body, &pieces, seg, [lo, hi], &flat, tol);
            for f in ids {
                origins.push((f, from.clone()));
            }
        }
    }
    // Unchanged by PF1947's typed transplant: a defect here still reads as `None`, as before
    // (this route's own `Option`, thicken's caller; not widened in this slice).
    let (brep, changes) = transplant(body, &turned.body, &origins, cx).ok()?;
    Some(Done::new(brep, changes, Report::empty(budget.used())))
}

/// The common axis of the faces: a cylinder's, cone's or torus's, else a sphere's centre
/// along a plane's normal; `None` unless every face is about it (no plane holding it).
fn axis(body: &Brep) -> Option<(Point3, Vec3)> {
    let found = body.faces().find_map(|f| match f.surface() {
        Surface::Cylinder(c) => Some((c.frame().origin(), c.frame().z().as_vec())),
        Surface::Cone(c) => Some((c.frame().origin(), c.frame().z().as_vec())),
        Surface::Torus(c) => Some((c.frame().origin(), c.frame().z().as_vec())),
        _ => None,
    });
    // No cylinder, cone or torus: a sphere's centre along a plane's normal, else along one
    // of its boundary circles' axes (a lone cap: its seam is a circle too, so each is tried).
    let Some(found) = found else {
        let centre = body.faces().find_map(|f| match f.surface() {
            Surface::Sphere(s) => Some(s.frame().origin()),
            _ => None,
        })?;
        let plane = body.faces().find_map(|f| match f.surface() {
            Surface::Plane(p) => Some(p.frame().z().as_vec()),
            _ => None,
        });
        if let Some(dir) = plane {
            return about(body, (centre, dir));
        }
        return body.edges().find_map(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => about(body, (centre, c.frame().z().as_vec())),
            _ => None,
        });
    };
    about(body, found)
}

/// `(o, a)` when every face and edge of `body` is one of revolution about the line through
/// `o` along `a`.
fn about(body: &Brep, (o, a): (Point3, Vec3)) -> Option<(Point3, Vec3)> {
    let tol = body.resolution().zone().mm();
    let off = |p: Point3| {
        let v = p - o;
        (v - a * v.dot(a)).length()
    };
    let parallel = |v: Vec3| v.cross(a).length() <= PARALLEL * v.length().max(1.0);
    for f in body.faces() {
        let ok = match f.surface() {
            Surface::Plane(p) => parallel(p.frame().z().as_vec()),
            Surface::Cylinder(c) => {
                parallel(c.frame().z().as_vec()) && off(c.frame().origin()) <= tol
            }
            Surface::Cone(c) => parallel(c.frame().z().as_vec()) && off(c.frame().origin()) <= tol,
            Surface::Torus(c) => parallel(c.frame().z().as_vec()) && off(c.frame().origin()) <= tol,
            Surface::Sphere(s) => off(s.frame().origin()) <= tol,
            _ => false,
        };
        if !ok {
            return None;
        }
    }
    // Every edge a circle about the axis or in a meridian plane, or a line in one: a sphere is about
    // any line through its centre, so its boundary decides.
    for e in body.edges() {
        let ok = match e.shape() {
            // A pole: on the axis (it tells a cap's axis from its seam's).
            EdgeShape::Collapsed => body
                .vertex(e.ends()[0])
                .is_some_and(|v| off(v.point()) <= tol),
            EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } => {
                let (n, v) = (c.frame().z().as_vec(), c.frame().origin() - o);
                // About the axis, or in a meridian plane (a sphere's or torus's seam).
                (parallel(n) && off(c.frame().origin()) <= tol)
                    || (n.dot(a).abs() <= PARALLEL && n.dot(v).abs() <= tol)
            }
            EdgeShape::Curve {
                curve: Curve::Line(l),
                ..
            } => l.direction().cross(a).dot(l.origin() - o).abs() <= tol,
            EdgeShape::Curve { .. } => false,
        };
        if !ok {
            return None;
        }
    }
    Some((o, a))
}

/// Face `f`'s meridian piece with its up side (`s` the natural normal's sign), from its
/// boundary circles' points in the half-plane and a point inside it.
fn piece(
    f: scx_brep::Face<'_>,
    s: f64,
    o: Point3,
    y: Vec3,
    flat: &dyn Fn(Point3) -> [f64; 2],
    tol: f64,
) -> Option<Piece> {
    let b = f.uv_box()?;
    let uv = Point2::new(0.5 * (b.min().x + b.max().x), 0.5 * (b.min().y + b.max().y));
    let surface = f.surface();
    let q = surface.point(uv);
    let up = surface.normal(uv, [Approach::Above; 2])?.as_vec() * s;
    let m = flat(q);
    let radial = {
        let v = q - o;
        (v - y * v.dot(y))
            .normalized()
            .map(scx_num::math::UnitVec3::as_vec)
    };
    // The up normal in the half-plane (a point on the axis: along it only).
    let n = [radial.map_or(0.0, |r| up.dot(r)), up.dot(y)];
    let mut ends: Vec<[f64; 2]> = Vec::new();
    for lp in f.loops() {
        for u in lp.uses() {
            let e = flat(u.start().point());
            if !ends.iter().any(|x| hypot(x[0] - e[0], x[1] - e[1]) <= tol) {
                ends.push(e);
            }
        }
    }
    let line = |a: [f64; 2], b: [f64; 2]| {
        let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
        let l = hypot(dx, dy);
        if l <= tol {
            return None;
        }
        let mut perp = [-dy / l, dx / l];
        if perp[0] * n[0] + perp[1] * n[1] < 0.0 {
            perp = [-perp[0], -perp[1]];
        }
        Some(Piece::Line { a, b, n: perp })
    };
    match surface {
        Surface::Plane(_) => {
            // A disc reaches the axis; an annulus runs between its circles.
            let h = m[1];
            let (mut r0, mut r1) = (f64::INFINITY, 0.0_f64);
            for e in &ends {
                r0 = r0.min(e[0]);
                r1 = r1.max(e[0]);
            }
            if ends.len() == 1 {
                r0 = 0.0;
            }
            line([r0, h], [r1, h])
        }
        Surface::Cylinder(_) | Surface::Cone(_) => {
            let [a, b] = ends.as_slice() else {
                return None;
            };
            line(*a, *b)
        }
        Surface::Sphere(sp) => {
            let c = [0.0, (sp.frame().origin() - o).dot(y)];
            let r = sp.radius().mm();
            if ends.len() == 1 {
                // A cap to the pole on its own side.
                let pole = [0.0, c[1] + r * (m[1] - c[1]).signum()];
                ends.push(pole);
            }
            arc(c, r, &ends, m, n)
        }
        Surface::Torus(t) => {
            let c = [t.major().mm(), (t.frame().origin() - o).dot(y)];
            arc(c, t.minor().mm(), &ends, m, n)
        }
        _ => None,
    }
}

/// The arc about `c` of radius `r` between the two `ends` through the inside point `m`,
/// up along `n` there.
fn arc(c: [f64; 2], r: f64, ends: &[[f64; 2]], m: [f64; 2], n: [f64; 2]) -> Option<Piece> {
    let [a, b] = ends else {
        return None;
    };
    let ang = |p: [f64; 2]| atan2(p[1] - c[1], p[0] - c[0]);
    let tau = core::f64::consts::TAU;
    let (aa, ab, am) = (ang(*a), ang(*b), ang(m));
    // Counter-clockwise from `aa`: through `am` before `ab`, else the other way.
    let to_b = (ab - aa).rem_euclid(tau);
    let to_m = (am - aa).rem_euclid(tau);
    let (from, sweep) = if to_m < to_b {
        (aa, to_b)
    } else {
        (ab, tau - to_b)
    };
    let away = [m[0] - c[0], m[1] - c[1]];
    let sigma = if away[0] * n[0] + away[1] * n[1] > 0.0 {
        1.0
    } else {
        -1.0
    };
    Some(Piece::Arc {
        c,
        r,
        from,
        to: from + sweep,
        sigma,
    })
}

/// The regions a piece's points cover moved along up by every `s` in `[lo, hi]`.
fn strip(p: Piece, lo: f64, hi: f64, res: Resolution) -> Option<Vec<Region>> {
    let tol = res.zone().mm();
    let pt = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let region = |segs: Vec<Segment>| Region::new(segs, Vec::new(), res).ok();
    match p {
        Piece::Line { a, b, n } => {
            let at = |q: [f64; 2], s: f64| pt([q[0] + n[0] * s, q[1] + n[1] * s]);
            let c = [at(a, lo), at(b, lo), at(b, hi), at(a, hi)];
            Some(vec![region(vec![
                Segment::line(c[0], c[1]),
                Segment::line(c[1], c[2]),
                Segment::line(c[2], c[3]),
                Segment::line(c[3], c[0]),
            ])?])
        }
        Piece::Arc {
            c,
            r,
            from,
            to,
            sigma,
        } => {
            let (r_lo, r_hi) = (r + sigma * lo, r + sigma * hi);
            let (rmin, rmax) = (r_lo.min(r_hi), r_lo.max(r_hi));
            let mut out = Vec::new();
            if rmin >= -tol {
                out.push(sector(c, rmin.max(0.0), rmax, from, to, res)?);
            } else {
                if rmax > tol {
                    out.push(sector(c, 0.0, rmax, from, to, res)?);
                }
                let pi = core::f64::consts::PI;
                out.push(sector(c, 0.0, -rmin, from + pi, to + pi, res)?);
            }
            Some(out)
        }
    }
}

/// The annular sector about `c` between radii `r0 < r1` (a sector when `r0` is 0),
/// counter-clockwise from angle `from` to `to`.
fn sector(c: [f64; 2], r0: f64, r1: f64, from: f64, to: f64, res: Resolution) -> Option<Region> {
    let tol = res.zone().mm();
    let at = |r: f64, t: f64| Point2::new(c[0] + r * cos(t), c[1] + r * sin(t));
    let centre = Point2::new(c[0], c[1]);
    let inner = if r0 <= tol { centre } else { at(r0, from) };
    let mut segs = vec![
        Segment::line(inner, at(r1, from)),
        Segment::arc(centre, at(r1, from), at(r1, to), Sense::Forward),
    ];
    if r0 <= tol {
        segs.push(Segment::line(at(r1, to), centre));
    } else {
        segs.push(Segment::line(at(r1, to), at(r0, to)));
        segs.push(Segment::arc(
            centre,
            at(r0, to),
            at(r0, from),
            Sense::Reversed,
        ));
    }
    Region::new(segs, Vec::new(), res).ok()
}

/// What a segment of the result's meridian is of the sheet: a piece of a face on its own
/// carrier, an offset of one on its carrier moved by `lo` or `hi`, made along a rim edge
/// through its circle's point.
fn lineage(
    body: &Brep,
    pieces: &[(FaceId, Piece)],
    seg: &Segment,
    [lo, hi]: [f64; 2],
    flat: &dyn Fn(Point3) -> [f64; 2],
    tol: f64,
) -> Vec<Origin> {
    let (s, e) = (seg.start(), seg.end());
    let mid = match *seg {
        Segment::Arc { centre, sense, .. } => {
            let r = hypot(s.x - centre.x, s.y - centre.y);
            let tau = core::f64::consts::TAU;
            let (ts, te) = (
                atan2(s.y - centre.y, s.x - centre.x),
                atan2(e.y - centre.y, e.x - centre.x),
            );
            let t = if sense == Sense::Forward {
                ts + 0.5 * (te - ts).rem_euclid(tau)
            } else {
                ts - 0.5 * (ts - te).rem_euclid(tau)
            };
            [centre.x + r * cos(t), centre.y + r * sin(t)]
        }
        _ => [0.5 * (s.x + e.x), 0.5 * (s.y + e.y)],
    };
    let on = |p: Piece, d: f64| match p {
        Piece::Line { a, b, n } => {
            let a = [a[0] + n[0] * d, a[1] + n[1] * d];
            let b = [b[0] + n[0] * d, b[1] + n[1] * d];
            let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
            let l = hypot(dx, dy);
            ((mid[0] - a[0]) * dy - (mid[1] - a[1]) * dx).abs() / l <= tol
        }
        Piece::Arc { c, r, sigma, .. } => {
            (hypot(mid[0] - c[0], mid[1] - c[1]) - (r + sigma * d).abs()).abs() <= tol
        }
    };
    let mut out: Vec<Origin> = Vec::new();
    for &(f, p) in pieces {
        if lo <= 0.0 && hi >= 0.0 && (lo == 0.0 || hi == 0.0) && on(p, 0.0) {
            out.push(Origin::Face(f));
        } else if (lo != 0.0 && on(p, lo)) || (hi != 0.0 && on(p, hi)) {
            out.push(Origin::Offset(Entity::Face(f)));
        }
    }
    if out.is_empty() {
        // A wall: the rim circle whose point the segment runs from or to.
        let at = |q: [f64; 2], p: Point2| hypot(q[0] - p.x, q[1] - p.y) <= tol;
        out.extend(
            body.edges()
                .filter(|ed| ed.fins().len() == 1)
                .filter(|ed| {
                    let q = flat(ed.start().point());
                    at(q, s) || at(q, e)
                })
                .map(|ed| Origin::Edge(ed.id())),
        );
    }
    out
}
