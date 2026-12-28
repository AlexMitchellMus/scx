// Written for solidcorex. Apache-2.0.
//! Tilt the end of a straight extrusion. Clip each base edge against the
//! plane, project its surviving intervals onto the moving end, then link
//! the free vertices in order along the intersection of the end planes.
use super::{
    Affine, BTreeSet, Brep, Cx, Done, FaceId, LocalError, LocalRefusal, MoveUnsupported, Moved,
    Point3, Report, Surface, Vec3, out_side,
};
use scx_brep::EdgeShape;
use scx_brep::op::{Closure, Mm, Removal, Removed, UsedUp, Warning, WarningKind};
use scx_brep::{Entity, Vertex};
use scx_curve::Curve;
use scx_num::fmath;

struct Plan {
    fixed: FaceId,
    axis: Vec3,
    normal: Vec3,
    point: Point3,
    /// The corners of the fixed end taken as on the plane; `None` where every one within the
    /// resolution is.
    on: Option<BTreeSet<VertexId>>,
    /// The farthest a corner taken onto the plane stood off it, past roundoff.
    snapped: f64,
}

/// What is done where the plane passes a corner of a straight-sided section closely.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Near {
    /// Its caller has another way of cutting there.
    Left,
    /// The corner is on the plane where what is left beside it is thinner than the resolution
    /// ([`corners_on`]).
    Taken,
}

/// The corners a plane is taken to pass through, and the farthest one stood off it.
type On = (BTreeSet<VertexId>, f64);

/// The corners of `base`, all of whose sides at them are straight, that `off` (the distance past
/// the plane) puts on the plane: those there to roundoff, those under it that keep less than
/// `zone` of their ruling, of a side cut there or of the width of the piece between, and those past it whose cut is shorter than
/// `zone`. `None` where one of them stands farther off than half of `zone`, so that no edge
/// through it lies on the plane, or where a corner beside an arc is near.
fn corners_on(
    base: scx_brep::Face<'_>,
    off: impl Fn(Point3) -> f64,
    cos: f64,
    zone: f64,
) -> Option<On> {
    let mut on = BTreeSet::new();
    let mut snapped = 0_f64;
    let straight = |u: scx_brep::Use<'_>| {
        matches!(
            u.edge().shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        )
    };
    for u in base.uses() {
        let before = u.prev();
        let at = u.start().point();
        let gap = off(at);
        // Far out the corner itself is rounded to its coordinates.
        let placed = 64. * f64::EPSILON * (1. + at.distance(Point3::ORIGIN));
        if gap.abs() <= placed {
            on.insert(u.start().id());
            continue;
        }
        if !straight(u) || !straight(before) {
            if gap.abs() <= zone {
                return None;
            }
            continue;
        }
        // Where the plane crosses the side to the corner beside this one.
        let crossing = |far: Point3| {
            let other = off(far);
            (gap * other < 0.).then(|| at + (far - at) * (gap / (gap - other)))
        };
        let cuts = [before.start().point(), u.end().point()].map(crossing);
        let near = if gap < 0. {
            let ruling = -gap / cos;
            ruling <= zone + placed
                || cuts.iter().flatten().any(|x| {
                    // The wall's piece left there is a right triangle, no wider than its height.
                    let along = x.distance(at);
                    along <= zone + placed
                        || -gap <= 0.5 * zone
                            && ruling * along <= zone * fmath::hypot(ruling, along)
                })
        } else {
            matches!(cuts, [Some(a), Some(b)] if a.distance(b) <= zone + placed)
        };
        if near {
            if gap.abs() > 0.5 * zone {
                return None;
            }
            snapped = snapped.max(gap.abs());
            on.insert(u.start().id());
        }
    }
    Some((on, snapped))
}

fn plan(
    body: &Brep,
    cap: FaceId,
    plane: &Surface,
    zone: f64,
    near: Near,
    mut tick: impl FnMut() -> Result<(), LocalError>,
) -> Result<Option<Plan>, LocalError> {
    let Some(top) = body.face(cap) else {
        return Ok(None);
    };
    let (Surface::Plane(p), Surface::Plane(q)) = (top.surface(), plane) else {
        return Ok(None);
    };
    let Some(sign) = out_side(body, cap)? else {
        return Ok(None);
    };
    // An end that slants already is no square section: the way of the rulings is the other end's.
    let axis = match near {
        Near::Left => p.frame().z().as_vec() * sign,
        Near::Taken => match other_end(body, top) {
            Some(end) => match (end.surface(), out_side(body, end.id())?) {
                (Surface::Plane(r), Some(s)) => r.frame().z().as_vec() * -s,
                _ => return Ok(None),
            },
            None => return Ok(None),
        },
    };
    let normal = q.frame().z().as_vec() * sign;
    let point = q.frame().origin();
    let cos = normal.dot(axis);
    let sine = normal.cross(axis).length();
    if cos <= 1e-8
        || sine <= 1e-12
        || body.shells().len() != 2
        || body.regions().filter(|r| r.is_solid()).count() != 1
    {
        return Ok(None);
    }
    let mut fixed = None;
    let mut walls = BTreeSet::new();
    for f in body.faces().filter(|f| f.id() != cap) {
        tick()?;
        match f.surface() {
            Surface::Plane(r) if r.frame().z().as_vec().dot(axis).abs() < 1e-12 => {
                walls.insert(f.id());
            }
            Surface::Cylinder(c) if c.frame().z().as_vec().cross(axis).length() < 1e-12 => {
                walls.insert(f.id());
            }
            Surface::Plane(r) if r.frame().z().as_vec().cross(axis).length() < 1e-12 => {
                if fixed.is_some()
                    || out_side(body, f.id())?
                        .is_none_or(|s| s * r.frame().z().as_vec().dot(axis) > 0.)
                {
                    return Ok(None);
                }
                fixed = Some((f, (p.frame().origin() - r.frame().origin()).dot(axis)));
            }
            _ => return Ok(None),
        }
    }
    let Some((base, height)) = fixed else {
        return Ok(None);
    };
    if near == Near::Left && height <= zone {
        return Ok(None);
    }
    let mut low = f64::INFINITY;
    let mut high = f64::NEG_INFINITY;
    let mut contact = false;
    let mut arcs = false;
    let mut lids = BTreeSet::new();
    for lid in [base, top] {
        let mut adj = BTreeSet::new();
        for u in lid.uses() {
            tick()?;
            let e = u.edge();
            lids.insert(e.id());
            let Some(wall) = wall_of(body, e.id(), lid.id()) else {
                return Ok(None);
            };
            tick()?;
            if !adj.insert(wall) {
                return Ok(None);
            }
            if lid.id() != base.id() {
                continue;
            }
            let (lo, hi) = match e.shape() {
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } => {
                    let a = (e.start().point() - point).dot(normal);
                    let b = (e.end().point() - point).dot(normal);
                    (a.min(b), a.max(b))
                }
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    interval,
                } => {
                    let f = c.frame();
                    let v = (f.origin() - point).dot(normal);
                    let x = normal.dot(f.x().as_vec());
                    let y = normal.dot(f.y().as_vec()) * c.sense().sign();
                    let r = c.radius().mm() * (x * x + y * y).sqrt();
                    let phi = fmath::atan2(y, x);
                    let within = |p: f64| {
                        interval.min() + (p - interval.min()).rem_euclid(core::f64::consts::TAU)
                            <= interval.max()
                    };
                    let a = (e.start().point() - point).dot(normal);
                    let b = (e.end().point() - point).dot(normal);
                    (
                        if within(phi + core::f64::consts::PI) {
                            v - r
                        } else {
                            a.min(b)
                        },
                        if within(phi) { v + r } else { a.max(b) },
                    )
                }
                _ => return Ok(None),
            };
            // The analytic apex requires an exact touch. Send a narrow
            // gap, a sliver or a possible pinch inside a cut to the general
            // plane split before drafting any edges.
            let roundoff = 64.
                * f64::EPSILON
                * (1. + (e.start().point() - point).length() + (e.end().point() - point).length());
            let straight = matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            );
            arcs |= !straight;
            for gap in [lo, hi] {
                if gap.abs() <= zone {
                    if straight && near == Near::Taken {
                        continue;
                    }
                    if gap.abs() > roundoff {
                        return Ok(None);
                    }
                    contact = true;
                }
            }
            low = low.min(lo);
            high = high.max(hi);
        }
        if adj != walls {
            return Ok(None);
        }
    }
    let (on, snapped) = match near {
        Near::Left => (None, 0.),
        Near::Taken => {
            let off = |p: Point3| (p - point).dot(normal);
            let Some((on, snapped)) = corners_on(base, off, cos, zone) else {
                return Ok(None);
            };
            if !arcs {
                let under = base
                    .uses()
                    .filter(|u| !on.contains(&u.start().id()) && off(u.start().point()) < 0.)
                    .count();
                if under == 0 {
                    return Err(super::MoveRefusal::NoSolid { faces: vec![cap] }.into());
                }
                if under == base.uses().count() {
                    return Ok(None);
                }
            } else if low >= 0. {
                return Err(super::MoveRefusal::NoSolid { faces: vec![cap] }.into());
            }
            (Some(on), snapped)
        }
    };
    if (on.is_none() || arcs) && (low >= -zone || high < -zone || (contact && high > zone)) {
        return Ok(None);
    }
    for e in body.edges().filter(|e| !lids.contains(&e.id())) {
        tick()?;
        if (e.end().point() - e.start().point()).cross(axis).length() > zone {
            return Ok(None);
        }
    }

    Ok(Some(Plan {
        fixed: base.id(),
        normal,
        point,
        axis,
        on,
        snapped,
    }))
}

use scx_brep::{Draft, EdgeGeom, EdgeId, Origin, VertexId, VertexRecord};
use scx_curve::Line;
use scx_num::{extent1d::Extent1d, frame::Sense};
use std::{cmp::Ordering, collections::BTreeMap};
type Path = Vec<(EdgeId, Sense)>;

fn vertex(d: &Draft, v: VertexId) -> Option<Point3> {
    Some(d.vertex(v)?.record().point)
}
fn link(d: &mut Draft, a: VertexId, b: VertexId) -> Option<EdgeId> {
    let shape = EdgeShape::Curve {
        curve: Curve::Line(Line::through(vertex(d, a)?, vertex(d, b)?).ok()?),
        interval: Extent1d::new(0., 1.)?,
    };
    let e = d.add_edge(EdgeGeom::new(shape, [a, b])).ok()?;
    d.derive(e, Origin::Free).ok()?;
    Some(e)
}
fn paths(d: &Draft, uses: Path) -> Option<Vec<Path>> {
    let mut start = BTreeMap::new();
    for (e, s) in uses {
        if start
            .insert(d.edge(e)?.geometry().start(s), (e, s))
            .is_some()
        {
            return None;
        }
    }
    let mut out = vec![];
    while let Some((first, mut u)) = start.pop_first() {
        let mut p = vec![];
        loop {
            p.push(u);
            let end = d.edge(u.0)?.geometry().end(u.1);
            if end == first {
                break;
            }
            u = start.remove(&end)?;
        }
        out.push(p);
    }
    Some(out)
}
fn put(
    d: &mut Draft,
    e: EdgeId,
    shape: EdgeShape,
    ends: [VertexId; 2],
    extra: bool,
) -> Option<EdgeId> {
    if extra {
        let new = d.add_edge(EdgeGeom::new(shape, ends)).ok()?;
        d.derive(new, Origin::Edge(e)).ok()?;
        Some(new)
    } else {
        let g = d.edge_mut(e)?;
        g.shape = shape;
        g.ends = ends;
        Some(e)
    }
}
fn wall_of(body: &Brep, e: EdgeId, lid: FaceId) -> Option<FaceId> {
    body.edge(e)?.fins().find(|f| f.face != lid).map(|f| f.face)
}
struct Cut<'a> {
    n: Vec3,
    o: Point3,
    zone: f64,
    on: Option<&'a BTreeSet<VertexId>>,
}
impl Cut<'_> {
    fn off(&self, p: Point3) -> f64 {
        (p - self.o).dot(self.n)
    }
    /// The side of the plane a corner of the fixed end is on: under it, on it or past it.
    fn side(&self, v: Vertex<'_>) -> Ordering {
        let off = self.off(v.point());
        let on = match self.on {
            Some(on) => on.contains(&v.id()),
            None => off.abs() <= self.zone,
        };
        if on {
            Ordering::Equal
        } else {
            off.total_cmp(&0.)
        }
    }
    fn interval(&self, c: &Curve, iv: Extent1d, sides: [Ordering; 2]) -> Option<Vec<Extent1d>> {
        let a = iv.min();
        let b = iv.max();
        let z = self.zone;
        let mut knots = vec![a, b];
        match c {
            Curve::Line(_) => {
                if !sides.contains(&Ordering::Less) {
                    return Some(vec![]);
                }
                if !sides.contains(&Ordering::Greater) {
                    return Some(vec![iv]);
                }
                let (x, y) = (self.off(c.point(a)), self.off(c.point(b)));
                knots.push(a + (b - a) * x / (x - y));
            }
            Curve::Circle(r) => {
                let f = r.frame();
                let x = self.n.dot(f.x().as_vec());
                let y = self.n.dot(f.y().as_vec()) * r.sense().sign();
                let span = r.radius().mm() * (x * x + y * y).sqrt();
                let v = self.off(f.origin());
                if (v.abs() - span).abs() <= z {
                    if v > 0. {
                        return Some(vec![]);
                    }
                    let angle = fmath::atan2(y, x);
                    let t = a + (angle - a).rem_euclid(core::f64::consts::TAU);
                    if t < b && (t - a).abs().min((b - t).abs()) * r.radius().mm() > z {
                        knots.push(t);
                    }
                } else if v.abs() < span {
                    let mid = fmath::atan2(y, x);
                    let delta = fmath::acos(-v / span);
                    for angle in [mid - delta, mid + delta] {
                        let t = a + (angle - a).rem_euclid(core::f64::consts::TAU);
                        if t < b && (t - a).abs().min((b - t).abs()) * r.radius().mm() > z {
                            knots.push(t);
                        }
                    }
                }
            }
            _ => return None,
        }
        knots.sort_by(f64::total_cmp);
        let mut out = vec![];
        for &[start, end] in knots.array_windows::<2>() {
            let v = Extent1d::new(start, end)?;
            if self.off(c.point(v.mid())) < 0. {
                out.push(v);
            }
        }
        Some(out)
    }
}
fn direct(
    body: &Brep,
    cap: FaceId,
    plane: &Surface,
    (pl, near): (&Plan, Near),
    pinched: &mut bool,
    cx: &Cx<'_>,
    tick: &mut impl FnMut() -> Option<()>,
) -> Option<(Brep, scx_brep::Changes, BTreeSet<FaceId>)> {
    let mut tips = BTreeSet::new();
    let base = body.face(pl.fixed)?;
    let top = body.face(cap)?;
    let Surface::Plane(old) = top.surface() else {
        return None;
    };
    let Surface::Plane(bot) = base.surface() else {
        return None;
    };
    let axis = pl.axis;
    let n = pl.normal;
    let dot = n.dot(axis);
    let cut = Cut {
        n,
        o: pl.point,
        zone: body.resolution().zone().mm(),
        on: pl.on.as_ref(),
    };
    let z = cut.zone;
    let project = |p: Point3| p - axis * (cut.off(p) / dot);
    let map = |v: Vec3| v - axis * (n.dot(v) / dot);
    let aff = Affine::from_axes(
        map(Vec3::X) + axis * axis.x,
        map(Vec3::Y) + axis * axis.y,
        map(Vec3::Z) + axis * axis.z,
        project(bot.frame().origin())
            - map(bot.frame().origin() - Point3::ORIGIN)
            - axis * ((bot.frame().origin() - Point3::ORIGIN).dot(axis)),
    );
    let parallel = old.frame().z().as_vec().dot(bot.frame().z().as_vec()) > 0.;
    let mut d = body.edit();
    let mut lids = BTreeSet::new();
    let mut wallmap = BTreeMap::new();
    let mut pillars = BTreeMap::new();
    let mut used = BTreeSet::new();
    let mut held = BTreeSet::new();
    let mut unchanged = true;
    let mut outer = BTreeSet::new();
    let mut partners = BTreeMap::new();
    let outside: BTreeSet<_> = base
        .record()
        .loops
        .first()?
        .uses
        .iter()
        .map(|u| u.edge)
        .collect();
    let mut low = Path::new();
    let mut ends = BTreeMap::<VertexId, i32>::new();
    for u in top.uses() {
        tick()?;
        let e = u.edge().id();
        lids.insert(e);
        let w = wall_of(body, e, cap)?;
        if wallmap.insert(w, e).is_some() {
            return None;
        }
    }
    for u in base.uses() {
        tick()?;
        lids.insert(u.edge().id());
    }
    for e in body.edges().filter(|e| !lids.contains(&e.id())) {
        tick()?;
        let (mut a, mut b) = (e.start(), e.end());
        if (b.point() - a.point()).dot(axis) < 0. {
            std::mem::swap(&mut a, &mut b);
        }
        if (b.point() - a.point()).cross(axis).length() > z {
            return None;
        }
        match cut.side(a) {
            Ordering::Greater => continue,
            Ordering::Equal => {
                d.merge_vertex(b.id(), a.id())?;
                pillars.insert(a.id(), (a.id(), None));
                continue;
            }
            Ordering::Less => {}
        }
        let dst = project(a.point());
        d.vertex_mut(b.id())?.point = dst;
        let [u, v] = e.ends();
        let geom = EdgeShape::Curve {
            curve: Curve::Line(Line::through(vertex(&d, u)?, vertex(&d, v)?).ok()?),
            interval: Extent1d::new(0., 1.)?,
        };
        d.edge_mut(e.id())?.shape = geom;
        pillars.insert(a.id(), (b.id(), Some(e.id())));
        used.insert(e.id());
        held.extend([a.id(), b.id()]);
    }
    for u in base.uses() {
        tick()?;
        let e = u.edge();
        let w = wall_of(body, e.id(), pl.fixed)?;
        let other = wallmap.remove(&w)?;
        let wall = body.face(w)?;
        let bs = u.record().sense;
        let ws = wall
            .uses()
            .find(|v| v.edge().id() == e.id())?
            .record()
            .sense;
        let EdgeShape::Curve {
            curve: c,
            interval: iv,
        } = e.shape()
        else {
            return None;
        };
        let mut ranges = cut.interval(c, *iv, [cut.side(e.start()), cut.side(e.end())])?;
        let seam = if let (Curve::Circle(r), Surface::Cylinder(_)) = (c, wall.surface()) {
            let f = r.frame();
            let x = cut.n.dot(f.x().as_vec());
            let y = cut.n.dot(f.y().as_vec()) * r.sense().sign();
            let eps = 64. * f64::EPSILON * (1. + r.radius().mm() + (f.origin() - cut.o).length());
            let t = iv.min() + (fmath::atan2(y, x) - iv.min()).rem_euclid(core::f64::consts::TAU);
            e.ends()[0] == e.ends()[1]
                && iv.length() == core::f64::consts::TAU
                && ranges.as_slice() == [*iv]
                && eps < z
                && cut.off(c.point(iv.min())).abs() <= eps
                && cut.off(c.point(iv.max())).abs() <= eps
                && (t - iv.min()).abs().min((t - iv.max()).abs()) * r.radius().mm() <= eps
        } else {
            false
        };
        if seam {
            ranges = vec![
                Extent1d::new(iv.min(), iv.mid())?,
                Extent1d::new(iv.mid(), iv.max())?,
            ];
        }
        unchanged &= ranges.as_slice() == [*iv];
        if ranges.is_empty() {
            d.remove_face(w)?;
            continue;
        }
        let (q, shift) = c.transformed(&aff).ok()?;
        // A circular corner just touched in its interior. In the cylinder chart
        // the two rails are graphs of height over angle, joined at their
        // unique tangency. On either side of the maximum the separation
        // is proportional to 1 - cos(t - tip), strictly positive to the ruling.
        let apex = if let (Curve::Circle(r), Surface::Cylinder(cy), [left, right]) =
            (c, wall.surface(), ranges.as_slice())
        {
            let f = r.frame();
            let x = cut.n.dot(f.x().as_vec());
            let y = cut.n.dot(f.y().as_vec()) * r.sense().sign();
            let rr = r.radius().mm();
            let span = rr * (x * x + y * y).sqrt();
            let v = cut.off(f.origin());
            let t = iv.min() + (fmath::atan2(y, x) - iv.min()).rem_euclid(core::f64::consts::TAU);
            let eps = 64. * f64::EPSILON * (1. + rr + (f.origin() - cut.o).length());
            let wr = cy.frame().z().as_vec();
            let ca = f.origin() - cy.frame().origin();
            left.min() == iv.min()
                && right.max() == iv.max()
                && left.max() == right.min()
                && (if seam {
                    left.max() == iv.mid() && cut.off(c.point(iv.mid())) < -z
                } else {
                    left.max() == t
                        && cut.off(c.point(iv.min())) < -z
                        && cut.off(c.point(iv.max())) < -z
                })
                && iv.length() <= core::f64::consts::TAU
                && left.length() > 0.
                && right.length() > 0.
                && x.is_finite()
                && y.is_finite()
                && span > z
                && eps < z
                && (v + span).abs() <= eps
                && cut.off(c.point(t)).abs() <= eps
                && wr.cross(axis).length() < 1e-13
                && f.z().as_vec().cross(axis).length() < 1e-13
                && ca.cross(wr).length() < z
                && (cy.radius().mm() - rr).abs() < z
        } else {
            false
        };
        let opposite = if seam {
            if !apex {
                return None;
            }
            let p = c.point(iv.mid());
            let a = d.add_vertex(VertexRecord::new(p)).ok()?;
            let b = d.add_vertex(VertexRecord::new(project(p))).ok()?;
            d.derive(a, Origin::Edge(e.id())).ok()?;
            d.derive(b, Origin::Edge(other)).ok()?;
            let ruling = link(&mut d, a, b)?;
            used.insert(ruling);
            Some((a, b, Some(ruling)))
        } else {
            None
        };
        let mut loops = vec![];
        let mut prev = None;
        for (j, ivl) in ranges.into_iter().enumerate() {
            tick()?;
            let mut pair = |t: f64| -> Option<(VertexId, VertexId, Option<EdgeId>)> {
                if seam && t == iv.mid() {
                    return opposite;
                }
                let from = if t == iv.min() {
                    Some(e.ends()[0])
                } else if t == iv.max() {
                    Some(e.ends()[1])
                } else {
                    None
                };
                if let Some(id) = from {
                    let &(v, edge) = pillars.get(&id)?;
                    return Some((id, v, edge));
                }
                if let Some((t0, v)) = prev
                    && t == t0
                {
                    return Some((v, v, None));
                }
                let p = c.point(t);
                if cut.off(p).abs() > z {
                    return None;
                }
                let id = d.add_vertex(VertexRecord::new(p)).ok()?;
                d.derive(id, Origin::Edge(e.id())).ok()?;
                prev = Some((t, id));
                Some((id, id, None))
            };
            let a = pair(ivl.min())?;
            let b = pair(ivl.max())?;
            let be = if ivl == *iv && [a.0, b.0] == e.ends() {
                e.id()
            } else {
                put(
                    &mut d,
                    e.id(),
                    EdgeShape::Curve {
                        curve: c.clone(),
                        interval: ivl,
                    },
                    [a.0, b.0],
                    j > 0,
                )?
            };
            // A corner taken onto the plane is not where the moved side ends.
            let upper = if pl.snapped > 0. && matches!(q, Curve::Line(_)) {
                EdgeShape::Curve {
                    curve: Curve::Line(Line::through(vertex(&d, a.1)?, vertex(&d, b.1)?).ok()?),
                    interval: Extent1d::new(0., 1.)?,
                }
            } else {
                EdgeShape::Curve {
                    curve: q.clone(),
                    interval: ivl.translated(shift.by())?,
                }
            };
            let te = put(&mut d, other, upper, [a.1, b.1], j > 0)?;
            if outside.contains(&e.id()) {
                outer.insert(be);
            }
            partners.insert(be, te);
            used.extend([be, te]);
            held.extend([a.0, a.1, b.0, b.1]);
            low.push((be, bs));
            *ends.entry(d.edge(be)?.geometry().start(bs)).or_default() += 1;
            *ends.entry(d.edge(be)?.geometry().end(bs)).or_default() -= 1;
            let (s, t) = if ws == Sense::Forward { (a, b) } else { (b, a) };
            let mut path = vec![(be, ws)];
            if let Some(v) = t.2 {
                path.push((
                    v,
                    if d.edge(v)?.ends()[0] == t.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                ));
            }
            path.push((te, ws.reversed()));
            if let Some(v) = s.2 {
                path.push((
                    v,
                    if d.edge(v)?.ends()[0] == s.1 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    },
                ));
            }
            let lp = d.exact_loops(wall.surface(), &[path], cx.doc).ok()?.pop()?;
            if apex && ((a.0 == a.1) == (b.0 == b.1) || (a.2.is_some() == b.2.is_some())) {
                return None;
            }
            loops.push(lp);
        }
        if apex {
            tips.insert(w);
        }
        let mut lps = loops.into_iter();
        let first = lps.next()?;
        d.edit_face(w, |r| r.loops = vec![first])?;
        for lp in lps {
            tick()?;
            let rec =
                scx_brep::FaceRecord::new(wall.surface().clone(), wall.record().sides, vec![lp]);
            let new = d.add_face(rec).ok()?;
            d.derive(new, Origin::Face(w)).ok()?;
            if apex {
                tips.insert(new);
            }
        }
    }
    if !wallmap.is_empty() {
        return None;
    }
    let tangent = axis.cross(n).normalized()?.as_vec();
    let mut loose = vec![];
    let mut contact = vec![];
    for (v, k) in ends {
        tick()?;
        let touches = match cut.on {
            Some(on) => on.contains(&v),
            None => cut.off(vertex(&d, v)?).abs() <= z,
        };
        if k == 0 && touches {
            contact.push((vertex(&d, v)? - pl.point).dot(tangent));
        }
        if k != 0 {
            loose.push(((vertex(&d, v)? - pl.point).dot(tangent), v, k));
        }
    }
    loose.sort_by(|x, y| x.0.total_cmp(&y.0));
    if loose.len() % 2 != 0 {
        return None;
    }
    // A cut touching a surviving loop at an isolated vertex would
    // pinch the solid. Refuse any such residual contact.
    contact.sort_by(f64::total_cmp);
    for &[left, right] in loose.as_chunks::<2>().0 {
        tick()?;
        let i = contact.partition_point(|&x| x < left.0 - z);
        if contact.get(i).is_some_and(|&x| x <= right.0 + z) {
            *pinched = true;
            return None;
        }
        let (_, a, sa) = left;
        let (_, b, sb) = right;
        if sa + sb != 0 || sa.abs() != 1 {
            return None;
        }
        // The tip of a sharp corner, cut off narrower than the resolution.
        if near == Near::Taken && right.0 - left.0 <= z {
            return None;
        }
        let id = if sa < 0 {
            link(&mut d, a, b)?
        } else {
            link(&mut d, b, a)?
        };
        outer.insert(id);
        partners.insert(id, id);
        low.push((id, Sense::Forward));
    }
    let mut lower = paths(&d, low)?;
    let main = lower
        .iter()
        .position(|path| path.iter().any(|(e, _)| outer.contains(e)))?;
    lower.swap(0, main);
    // The projected loops are the same cycles. Each surviving
    // bottom edge has exactly one top edge, including the cut itself.
    let mut ordered = Vec::with_capacity(lower.len());
    for path in &lower {
        tick()?;
        let mut upper = Path::with_capacity(path.len());
        for &(e, s) in path {
            tick()?;
            upper.push((*partners.get(&e)?, if parallel { s } else { s.reversed() }));
        }
        if !parallel {
            upper.reverse();
        }
        ordered.push(upper);
    }
    let bottoms = d.exact_loops(base.surface(), &lower, cx.doc).ok()?;
    let tops = d.exact_loops(plane, &ordered, cx.doc).ok()?;
    let mut groups = Vec::new();
    let mut inner = Vec::new();
    for (i, p) in lower.iter().enumerate() {
        tick()?;
        if p.iter().any(|(e, _)| outer.contains(e)) {
            groups.push(vec![i]);
        } else {
            inner.push(i);
        }
    }
    if groups.len() == 1 {
        groups.first_mut()?.extend(inner);
    } else if !inner.is_empty() {
        use scx_algo::box_tree::BoxTree;
        use scx_num::extent2d::Extent2d;
        use scx_planar::{Place, Region};
        d.edit_face(pl.fixed, |r| r.loops.clone_from(&bottoms))?;
        let segs = crate::loops::draft_plane_loops(d.face(pl.fixed)?)?;
        let regions = groups
            .iter()
            .map(|g| {
                Region::new(
                    segs.get(*g.first()?)?.clone(),
                    Vec::new(),
                    body.resolution(),
                )
                .ok()
            })
            .collect::<Option<Vec<_>>>()?;
        let bounds = groups
            .iter()
            .map(|g| {
                let mut pieces = segs.get(*g.first()?)?.iter();
                let first = pieces.next()?.bounds()?;
                pieces.try_fold(first, |bounds, segment| {
                    Some(bounds.union(segment.bounds()?))
                })
            })
            .collect::<Option<Vec<_>>>()?;
        let tree = BoxTree::new(&bounds);
        for i in inner {
            tick()?;
            let at = segs.get(i)?.first()?.start();
            let mut found = None;
            for j in tree.overlapping(&Extent2d::spanning(at, at)?, z) {
                tick()?;
                let region = regions.get(j)?;
                match region.classify(at).ok()? {
                    Place::Inside => {
                        if found.replace(j).is_some() {
                            return None;
                        }
                    }
                    Place::Outside => {}
                    Place::Boundary => return None,
                }
            }
            groups.get_mut(found?)?.push(i);
        }
    }
    for (id, s, all) in [(pl.fixed, base.surface(), bottoms), (cap, plane, tops)] {
        tick()?;
        if id == pl.fixed && unchanged {
            continue;
        }
        let sides = body.face(id)?.record().sides;
        let mut all: Vec<_> = all.into_iter().map(Some).collect();
        for (j, g) in groups.iter().enumerate() {
            tick()?;
            let loops = g
                .iter()
                .map(|&i| all.get_mut(i)?.take())
                .collect::<Option<Vec<_>>>()?;
            if j == 0 {
                d.edit_face(id, |r| {
                    r.surface = s.clone();
                    r.loops = loops;
                })?;
            } else {
                let new = d
                    .add_face(scx_brep::FaceRecord::new(s.clone(), sides, loops))
                    .ok()?;
                d.derive(new, Origin::Face(id)).ok()?;
            }
        }
    }
    for e in body.edges() {
        tick()?;
        if !used.contains(&e.id()) {
            d.remove_edge(e.id())?;
        }
    }
    for v in body.vertices() {
        tick()?;
        if !held.contains(&v.id()) && d.vertex(v.id()).is_some() {
            d.remove_vertex(v.id())?;
        }
    }
    if let Some(removed) = sliver(body, base, pl) {
        d.note_removed(removed);
    }
    if groups.len() > 1 && d.split_lumps().ok()? != groups.len() - 1 {
        return None;
    }
    let (result, changes) = d.finish_sides_carried(cx.doc, &[body]).ok()?;
    Some((result, changes, tips))
}

/// Intersect the parallel rulings between two end planes with a
/// tilted replacement of one end. The other end stays fixed. The
/// supported section has straight and circular boundaries, including
/// holes. A successful edit can leave several disconnected lumps.
///
/// Returns `None` only when the input plan excludes this construction. The caller
/// retains the remaining work allowance for further operations.
///
/// # Errors
///
/// A different document, cancellation, an exhausted budget, or a
/// failed loop check.
pub fn clip_end(
    body: &Brep,
    cap: FaceId,
    plane: &Surface,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Option<Done<Moved>>, LocalError> {
    clipped(body, cap, plane, Near::Left, cx, budget)
}

fn clipped(
    body: &Brep,
    cap: FaceId,
    plane: &Surface,
    near: Near,
    cx: &mut Cx<'_>,
    budget: &mut scx_num::budget::Budget,
) -> Result<Option<Done<Moved>>, LocalError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(LocalRefusal::OtherDocument.into());
    }
    let start = budget.used();
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mut tick = || {
        cx.stop.check().map_err(|_| LocalError::Stopped)?;
        budget
            .charge(1)
            .map_err(|_| LocalError::from(MoveUnsupported::ClipBudget { face: cap }))
    };
    let zone = cx.doc.resolution().zone().mm();
    let Some(pl) = plan(body, cap, plane, zone, near, &mut tick)? else {
        return Ok(None);
    };
    let mut halt = Ok(());
    let mut pinched = false;
    let built = direct(body, cap, plane, (&pl, near), &mut pinched, cx, &mut || {
        halt = tick();
        halt.as_ref().ok().copied()
    });
    halt?;
    if pinched {
        return Err(super::MoveRefusal::Touches { faces: vec![cap] }.into());
    }
    let (made, changes, tips) = built.ok_or(MoveUnsupported::ClipSection { face: cap })?;
    let ids = made.faces().map(scx_brep::Face::id).collect();
    let read = tips
        .iter()
        .map(|&f| (f, crate::replace::Verdict::Holds))
        .collect();

    crate::replace::loops_hold_read(body, &made, &ids, &read, cx.stop)?;
    cx.stop.check().map_err(|_| LocalError::Stopped)?;
    let mut done = Done::new(made, changes, Report::empty(budget.used() - start));
    done.report.closed = used_up(body, cap, pl.fixed, &done.changes.faces.removed);
    Ok(Some(done))
}

/// The walls `gone` from between the end `cap` and the fixed end `base`, as closures: one for
/// each run of them. A turn has no travel distance in mm.
fn used_up(body: &Brep, cap: FaceId, base: FaceId, gone: &[FaceId]) -> Vec<Closure> {
    let used = gone.iter().filter_map(|&face| {
        // The warning reads the place on the finished body, the nearest to the wall's own foot.
        let foot = body
            .face(face)?
            .uses()
            .find(|u| u.edge().fins().any(|x| x.face == base))?
            .edge()
            .middle()?;
        let used = UsedUp {
            face,
            at: [foot.x, foot.y, foot.z].map(Mm::new),
            met: vec![cap, base],
            asked: None,
        };
        Some((used, 0.))
    });
    let mut closed = Closure::events(body, used.collect(), body.resolution().zone().mm());
    for c in &mut closed {
        c.after = None;
    }
    closed
}

/// The one face with no edge on `top`, where there is one.
fn other_end<'a>(body: &'a Brep, top: scx_brep::Face<'a>) -> Option<scx_brep::Face<'a>> {
    let beside: BTreeSet<FaceId> = top
        .uses()
        .flat_map(|u| u.edge().fins().map(|x| x.face).collect::<Vec<_>>())
        .collect();
    let mut apart = body
        .faces()
        .filter(|f| f.id() != top.id() && !beside.contains(&f.id()));
    let end = apart.next()?;
    apart.next().is_none().then_some(end)
}

/// What taking corners onto the plane may have moved of the volume: over the whole end, whose
/// area is no more than a circle's of the same length round, by the farthest a corner stood off.
fn sliver(body: &Brep, base: scx_brep::Face<'_>, pl: &Plan) -> Option<Removed> {
    if pl.snapped == 0. {
        return None;
    }
    let mut round = 0.;
    for u in &base.record().loops.first()?.uses {
        let e = body.edge(u.edge)?;
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        round += match curve {
            Curve::Circle(c) => c.radius().mm() * interval.length(),
            _ => e.start().point().distance(e.end().point()),
        };
    }
    let area = round * round / (4. * core::f64::consts::PI) / pl.normal.dot(pl.axis);
    Some(Removed {
        how: Removal::Collapsed,
        area,
        bound: area * pl.snapped,
        owed: None,
    })
}

/// The one end of a right prism turned or drafted until it reaches the other end, or past it:
/// the prism clipped by the plane asked for (#741). Said from the plane and the corners before
/// anything is built: an end under which every ruling keeps more than the resolution is the
/// replacement's; one that reaches a corner of the other end or passes it is made here, whether it
/// takes off whole walls or only a corner. `None` for a body that is no such prism, and where
/// [`corners_on`] says that no record holds what is left.
///
/// A corner beside which less than the resolution is left is on the plane ([`corners_on`]), with
/// a [`WarningKind::FeatureRemoved`] warning and a record. Walls with nothing left are in the
/// report as closures, one for each run of them.
///
/// perf: any other move or draft of one plane face pays a count of the faces, and a
/// prism's the distance of each corner from the plane.
pub(crate) fn closing_end(
    body: &Brep,
    with: &[(FaceId, Surface)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Moved>>, LocalError> {
    let [(cap, target @ Surface::Plane(q))] = with else {
        return Ok(None);
    };
    let Some(top) = body.face(*cap) else {
        return Ok(None);
    };
    if body.shells().len() != 2 || top.uses().count() + 2 != body.faces().len() {
        return Ok(None);
    }
    let Some(base) = other_end(body, top) else {
        return Ok(None);
    };
    let (Surface::Plane(p), Surface::Plane(end)) = (top.surface(), base.surface()) else {
        return Ok(None);
    };
    let n = q.frame().z().as_vec();
    // As for parallel ends, leave a nearly square turn to replacement:
    // projecting along the rulings cannot settle the face's orientation.
    if p.frame().z().as_vec().dot(n) <= crate::replace::SQUARE
        || end.frame().z().as_vec().dot(n).abs() <= crate::replace::SQUARE
        || end.frame().z().as_vec().cross(n).length() <= 1e-12
    {
        return Ok(None);
    }
    let Some(sign) = out_side(body, *cap)? else {
        return Ok(None);
    };
    let own: BTreeSet<VertexId> = top.uses().map(|u| u.start().id()).collect();
    let zone = body.resolution().zone().mm();
    let reached = |x: Point3| (x - q.frame().origin()).dot(n) * sign >= -zone;
    let round = top.uses().any(|u| {
        let shape = u.edge().shape();
        matches!(shape, EdgeShape::Curve { curve, .. } if !matches!(curve, Curve::Line(_)))
    });
    // An arc can reach past its ends: the clipper reads how far.
    if !round
        && !body
            .vertices()
            .any(|v| !own.contains(&v.id()) && reached(v.point()))
    {
        return Ok(None);
    }
    let mut budget = cx.budget();
    let made = clipped(body, *cap, target, Near::Taken, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    let Ok(Some(mut done)) = made else {
        cx.scratch.note_unreported(budget.used());
        return made;
    };
    if done.body.lumps().count() > 1 {
        cx.scratch.note_unreported(budget.used());
        return Err(super::MoveRefusal::Separates { faces: vec![*cap] }.into());
    }
    if done.body.removed().len() > body.removed().len() {
        done.report.warnings.push(Warning {
            entity: Entity::Face(*cap),
            kind: WarningKind::FeatureRemoved {
                how: Removal::Collapsed,
            },
        });
    }
    Ok(Some(done))
}
