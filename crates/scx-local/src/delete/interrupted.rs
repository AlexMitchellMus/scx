// Written for solidcorex. Apache-2.0.
//! Part of a circular rim is missing. The cap meets one support, which
//! may have been stored as several patches. Keep the standing rim and
//! intersect the dividers with the cap. A standing arc lies on *all*
//! of the wall patches' supports and has no isolated hit with them.

use super::mouths::lines_apart;
use super::{
    BTreeMap, BTreeSet, Curve, EdgeId, EdgeShape, FaceId, Held, Ins, Ivl, LocalError, Plan, Point3,
    Reach, Run, Sense, Surface, Vec3, VertexId, Work, absent, bound_use, extend, nth, one_surface,
    parallel, put_run, shared_ok, span_of,
};
use core::f64::consts::{PI, TAU};
use scx_num::fmath;

/// The closure, or `None` where the gap is not such a rim. A refusal met on the way is `None`
/// too: `plan` is written only once the rim is complete, and another closure may still take the
/// gap. A stop, a spent budget and a defect go out as they are.
pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    match closed(work, faces, runs, plan) {
        Err(LocalError::Refused(_) | LocalError::Unsupported(_)) => Ok(None),
        done => done,
    }
}

fn closed(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    let body = work.body;
    if runs.len() < 3 {
        return Ok(None);
    }

    let Some(i) = runs.iter().position(|r| {
        matches!(
            body.face(r.face).map(scx_brep::Face::surface),
            Some(Surface::Plane(_))
        )
    }) else {
        return Ok(None);
    };
    let cap = nth(runs, i)?;
    let Surface::Plane(p) = work.surface_of(cap.face)?.clone() else {
        return Ok(None);
    };
    let mut walls = Vec::new();
    let mut spokes = Vec::new();
    let mut moved = BTreeMap::new();
    let mut tip = cap.junction;
    let mut rim = None;
    let mut last = None;
    let mut side = None;
    let mut current = Vec::new();
    let mut corners = None;
    let gone: BTreeSet<_> = faces.iter().copied().collect();
    for r in runs.iter().cycle().skip(i + 1).take(runs.len() - 1) {
        let s = work.surface_of(r.face)?;
        let axis = match s {
            Surface::Cylinder(c) => c.frame(),
            Surface::Cone(c) => c.frame(),
            _ => return Ok(None),
        };
        if !parallel(axis, p.frame()) {
            return Ok(None);
        }
        if let Some(f) = side {
            if !one_surface(work, f, r.face)? {
                return Ok(None);
            }
        } else {
            side = Some(r.face);
        }
        for b in &r.bounds {
            pay(work)?;
            if b.from != tip {
                return Ok(None);
            }
            let v = body.vertex(tip).ok_or_else(|| absent(tip.into()))?;
            let [one, more] = standing_at(work, &gone, tip)?;
            if let Some(id) = one {
                let e = body.edge(id).ok_or_else(|| absent(id.into()))?;
                if more.is_some() || e.fins().len() != 2 || !shared_ok(body, plan, id, tip)? {
                    return Ok(None);
                }
                let EdgeShape::Curve { curve, .. } = e.shape() else {
                    return Ok(None);
                };
                let prev = last.unwrap_or(cap.face);
                let fins = work.fins(e.id())?;
                if fins != [prev, r.face] && fins != [r.face, prev] {
                    return Ok(None);
                }
                if let Some(ref circle) = rim {
                    if !matches!(curve, Curve::Line(_)) {
                        return Ok(None);
                    }
                    let hits = work.hits(
                        curve,
                        &Surface::Plane(p),
                        v.point(),
                        corners.as_ref().ok_or(super::LocalDefect::NoBox)?,
                    )?;
                    let [q] = hits[..] else { return Ok(None) };
                    if work.foot_on(circle, q)?.foot().distance > work.tol {
                        return Ok(None);
                    }
                    moved.insert(tip, q);
                    spokes.push((e.id(), curve.clone()));
                    walls.push(Run {
                        face: prev,
                        bounds: std::mem::take(&mut current),
                        junction: tip,
                    });
                } else {
                    let Curve::Circle(c) = curve else {
                        return Ok(None);
                    };
                    // Use the section of the supports for the missing part.
                    // Even an exact circular trim can have its own frame.
                    let bounds = work.work_box(&BTreeSet::new())?;
                    let super::NewCurve::Pieces(pieces, _) =
                        work.section(e.id(), cap.face, r.face, &bounds)?
                    else {
                        return Ok(None);
                    };
                    let [piece] = pieces.as_slice() else {
                        return Ok(None);
                    };
                    let Curve::Circle(section) = &piece.curve else {
                        return Ok(None);
                    };
                    let same = direction(c).dot(direction(section)) > 0.;
                    corners = Some(bounds);
                    let arc = if (e.end().id() == tip) == same {
                        piece.curve.clone()
                    } else {
                        piece.curve.reversed()
                    };
                    rim = Some(arc);
                }
            } else if last != Some(r.face) {
                return Ok(None);
            }
            current.push(*b);
            tip = b.to;
            last = Some(r.face);
        }
    }
    let Some(circle) = rim else { return Ok(None) };
    let Some(f) = last else { return Ok(None) };
    let end = body.vertex(tip).ok_or_else(|| absent(tip.into()))?;
    if !matches!(standing_at(work, &gone, tip)?, [Some(_), None]) {
        return Ok(None);
    }
    let Curve::Circle(c) = &circle else {
        return Ok(None);
    };
    let radius = c.radius().mm();
    let Some((len, along)) = standing(work, cap, f, &circle, plan)? else {
        return Ok(None);
    };
    walls.push(Run {
        face: f,
        bounds: current,
        junction: tip,
    });
    for b in cap.bounds.iter().skip(1) {
        pay(work)?;
        if standing_at(work, &gone, b.from)?[0].is_some() {
            return Ok(None);
        }
    }
    // Where the closures before this one put the dividers' other ends: those alone, not every
    // place of the plan, which a body with many such cuts would copy for each.
    let mut before = BTreeMap::new();
    for (id, _) in &spokes {
        let e = body.edge(*id).ok_or_else(|| absent((*id).into()))?;
        for v in e.geometry().ends {
            let of = plan.merges.get(&v).filter(|s| plan.points.contains_key(s));
            if let Some(p) = plan.points.get(of.unwrap_or(&v)) {
                before.insert(v, *p);
            }
        }
    }
    let Some(trimmed) = extend(work, &spokes, &moved, &before)? else {
        return Ok(None);
    };
    let mut edges: Vec<Option<(Curve, super::Extent1d, [VertexId; 2])>> = Vec::new();
    let mut a = cap.junction;
    let mut q = body.vertex(a).ok_or_else(|| absent(a.into()))?.point();
    let mut turn = len;
    let short = work.res.zone().mm();
    let mut merges = BTreeMap::new();
    for (i, wall) in walls.iter().enumerate() {
        let b = wall.junction;
        let to = moved.get(&b).copied().unwrap_or_else(|| end.point());
        // A divider can already line up with the end of the rim.
        // Move only its lower vertex and leave no arc shorter than an
        // edge may be, read as the body reads it: along the curve.
        let ivl = span_of(work, &circle, q, to)?;
        let arc = ivl.map_or(f64::INFINITY, |i| i.length() * radius);
        if q.distance(to) < short || arc < short {
            if i == 0 && walls.len() > 1 {
                merges.insert(b, a);
            } else if i + 1 == walls.len() && walls.len() > 1 {
                merges.insert(a, b);
                let Some(Some((_, _, ends))) = edges.last_mut() else {
                    return Ok(None);
                };
                ends[1] = b;
            } else {
                return Ok(None);
            }
            edges.push(None);
            continue;
        }
        let Some(ivl) = ivl else {
            return Ok(None);
        };
        turn += ivl.length();
        edges.push(Some((circle.clone(), ivl, [a, b])));
        q = to;
        a = b;
    }
    let Some(period) = circle.domain().period() else {
        return Ok(None);
    };
    if !once_round(turn, period, radius, work.tol) {
        return Ok(None);
    }
    let start = body
        .vertex(cap.junction)
        .ok_or_else(|| absent(cap.junction.into()))?
        .point();
    let beside = match Missing::new(c, [start, end.point()], turn - len, work.tol) {
        Some(m) => m.clear(work, &walls, along)?,
        None => BTreeSet::new(),
    };
    // The new arcs alone, not the whole circle: every ruling of the
    // new wall runs from one of them to an edge of the deleted faces,
    // and the new part of the cap lies between them and such edges.
    let mut patch = super::gap_box(body, work.held, *nth(faces, 0)?)?;
    for (curve, ivl, _) in edges.iter().flatten() {
        patch = patch.union(work.held.curve(curve, ivl.min(), ivl.max())?);
    }
    for (id, (curve, ivl)) in &trimmed {
        let prior = super::taken_before(plan, *id, curve);
        if let Some(part) = super::spoke_growth(body, work.held, *id, curve, *ivl, prior)? {
            patch = patch.union(part);
        }
    }
    for &f in faces.iter().skip(1) {
        patch = patch.union(super::gap_box(body, work.held, f)?);
    }
    let mut top = Vec::new();
    for (r, edge) in walls.iter().zip(edges) {
        let Some(edge) = edge else {
            put_run(plan, r, Vec::new())?;
            continue;
        };
        let ins = Ins::New(plan.edges.len());
        plan.edges.push(edge);
        put_run(plan, r, vec![(ins, Sense::Forward)])?;
        top.push((ins, Sense::Reversed));
    }
    top.reverse();
    put_run(plan, cap, top)?;
    plan.points
        .extend(moved.into_iter().filter(|(v, _)| !merges.contains_key(v)));
    plan.merges.extend(merges);

    plan.spokes.extend(trimmed);
    plan.beside = beside;
    Ok(Some(Reach::fine(vec![patch])))
}

// The boundary of the change consists of the deleted faces, the new
// wall and the patch on the cap. A line parallel to the axis missing
// the former two cannot enter and leave through the cap alone.
// On a transverse floor not containing the axis the minimum radius
// occurs at an edge, hence on a wall. Do not infer this from vertices.
fn core(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    side: FaceId,
) -> Result<Option<super::mouths::Core>, LocalError> {
    let Surface::Cylinder(c) = work.surface_of(side)? else {
        return Ok(None);
    };
    let axis = *c.frame();
    let mut lo = c.radius().mm();
    let zone = work.res.zone().mm();
    let apart = |b: &super::Extent3d, o: Point3| {
        let x = (b.x_min() - o.x).max(o.x - b.x_max()).max(0.);
        let y = (b.y_min() - o.y).max(o.y - b.y_max()).max(0.);
        fmath::hypot(x, y)
    };
    let axis_point = work
        .held
        .hull([axis.origin()])
        .ok_or(super::LocalDefect::NoBox)?;
    let radial = Held::along([axis.x().as_vec(), axis.y().as_vec(), axis.z().as_vec()]);
    let o = radial.point(axis.origin());
    // What the turn into a frame of its own can hide of a distance read in a box there.
    let drift = |own: &Held, b: &super::Extent3d| {
        let size = |p: Point3| p.x.abs() + p.y.abs() + p.z.abs();
        own.drift(4.0 * (size(b.min()) + size(b.max()) + size(axis.origin())))
    };
    for &id in faces {
        let face = work.body.face(id).ok_or_else(|| absent(id.into()))?;
        for _ in face.uses() {
            pay(work)?;
        }
        let r = match face.surface() {
            // The least it can be for any distance of the axes that the numbers allow.
            Surface::Cylinder(c) if parallel(c.frame(), &axis) => {
                let far = lines_apart(c.frame().origin(), axis.origin(), axis.z().as_vec());
                (far - Ivl::from(c.radius().mm())).mig()
            }
            Surface::Plane(p) if parallel(p.frame(), &axis) => {
                if !super::outside_trim(work, id, work.held, &axis_point)?
                    || face.uses().any(|u| {
                        let e = u.edge();
                        let Some(f) = e
                            .fins()
                            .find(|f| f.face != id)
                            .filter(|_| e.fins().len() == 2)
                        else {
                            return true;
                        };
                        work.body.face(f.face).is_none_or(
                        |f| matches!(f.surface(), Surface::Plane(p) if parallel(p.frame(), &axis)),
                    )
                    })
                {
                    return Ok(None);
                }
                continue;
            }
            // On the axis its radius is least at one end of its heights.
            Surface::Cone(c) if super::on_axis(&axis, c.frame()).is_some() => {
                let own = Held::along([
                    c.frame().x().as_vec(),
                    c.frame().y().as_vec(),
                    c.frame().z().as_vec(),
                ]);
                let Some(b) = own.face(face, zone) else {
                    return Ok(None);
                };
                let foot = own.point(c.frame().origin()).z;
                let at = |z: f64| c.radius().mm() + c.slope_along_z() * (z - foot);
                at(b.z_min()).min(at(b.z_max())) - (1.0 + c.slope_along_z().abs()) * drift(&own, &b)
            }
            Surface::Torus(t) if super::on_axis(&axis, t.frame()).is_some() => {
                t.major().mm() - t.minor().mm()
            }
            // An end of the cut is a plane along the axis: its box is tight along the plane, not
            // along the axis's own x and y.
            Surface::Plane(p) => {
                let n = p.frame().z().as_vec();
                let z = axis.z().as_vec();
                let Some(x) = n.cross(z).normalized().map(scx_num::math::UnitVec3::as_vec) else {
                    return Ok(None);
                };
                let own = Held::along([x, z.cross(x), z]);
                let Some(b) = own.face(face, zone) else {
                    return Ok(None);
                };
                apart(&b, own.point(axis.origin())) - drift(&own, &b)
            }
            _ => {
                let Some(b) = radial.face(face, zone) else {
                    return Ok(None);
                };
                apart(&b, o) - drift(&radial, &b)
            }
        };
        lo = lo.min(r - face.rim_accuracy().map_or(0., |a| a.length().mm()));
        // (`!(..)`: no number is no radius)
        if !(r > work.tol && lo > work.tol) {
            return Ok(None);
        }
    }
    Ok(Some(super::mouths::Core::cylinder(&axis, lo)))
}

/// Pays a unit for the next edge or use of a walk and asks whether to stop, before it is read: a
/// spent budget is passed by no more than the unit that ran out.
fn pay(work: &mut Work<'_, '_>) -> Result<(), LocalError> {
    #[cfg(test)]
    {
        use super::slide::tests::{Step, enter};
        if enter(work.stop, Step::Paid(work.budget.used())).is_some() {
            work.stop.set();
        }
    }
    work.stop.check().map_err(|_| LocalError::Stopped)?;
    work.budget
        .charge(1)
        .map_err(super::CurveError::Exhausted)?;
    Ok(())
}

/// The edges at `v` that stand when `gone` goes, the first two of them. An edge of the star is a
/// unit, and so is each of its fins after the second.
fn standing_at(
    work: &mut Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    v: VertexId,
) -> Result<[Option<EdgeId>; 2], LocalError> {
    let body = work.body;
    let mut found = [None; 2];
    for e in body.vertex(v).ok_or_else(|| absent(v.into()))?.edges() {
        pay(work)?;
        let mut goes = false;
        for (i, f) in e.fins().enumerate() {
            if i > 1 {
                pay(work)?;
            }
            goes |= gone.contains(&f.face);
            if goes {
                break;
            }
        }
        if goes {
            continue;
        }
        if found[0].is_some() {
            found[1] = Some(e.id());
            break;
        }
        found[0] = Some(e.id());
    }
    Ok(found)
}

/// The part of a rim that is missing, seen from its axis: the angles from `x` round to `sweep`.
///
/// **Why a patch clear of it is not in the fill's way.** The patch lies on the wall's surface and
/// ends on the part of the rim that stands. Where none of its edges enters these angles by more
/// than `give`, the middle of them holds no edge of it: the patch has all of that strip of the
/// wall, however far out, or nothing, and a face has bounds. The new part of the wall lies
/// within the same angles where the edges of the gap do, which is asked too, and the new part of
/// the cap touches the wall's surface along the new arcs alone. So what the two can share is
/// `give` wide at the ends. That it ends on a standing arc says nothing by itself: a sheet's
/// patch can go on over the cap and come down through the missing arc.
struct Missing {
    centre: Point3,
    axes: [Vec3; 3],
    radius: f64,
    sweep: f64,
    give: f64,
}

/// What an edge or a face takes of the angles about the axis: the middle, half of the width, and
/// how far out its farthest point is.
type Span = (f64, f64, f64);

/// `t` less the whole turns nearest to it.
fn wrapped(t: f64) -> f64 {
    t - TAU * (t / TAU).round()
}

impl Missing {
    /// The angles of the circle `c` from the first of `ends` on over `sweep` to the second.
    fn new(c: &scx_curve::Circle, ends: [Point3; 2], sweep: f64, tol: f64) -> Option<Self> {
        let (centre, z) = (c.frame().origin(), direction(c));
        let d = ends[0] - centre;
        let x = (d - z * d.dot(z)).normalized()?.as_vec();
        let radius = c.radius().mm();
        let out = Self {
            centre,
            axes: [x, z.cross(x), z],
            radius,
            sweep,
            give: tol.min(0.25 * sweep * radius),
        };
        let (at, half, far) = out.point(ends[1])?;
        (sweep > 0.0 && sweep < TAU && (wrapped(at - sweep).abs() - half) * far <= out.give)
            .then_some(out)
    }

    /// The angle of `p`, with what its numbers and those of the axis can hide of it.
    fn point(&self, p: Point3) -> Option<Span> {
        let d = p - self.centre;
        let (x, y) = (d.dot(self.axes[0]), d.dot(self.axes[1]));
        let far = fmath::hypot(x, y);
        let size = |p: Point3| p.x.abs() + p.y.abs() + p.z.abs();
        let off = 32.0 * f64::EPSILON * (size(p) + size(self.centre));
        (off < 0.25 * far).then(|| (fmath::atan2(y, x), 2.0 * off / far, far))
    }

    /// The least span over `parts`, which lie less than half a turn from the first.
    fn over(parts: impl IntoIterator<Item = Option<Span>>) -> Option<Span> {
        let (mut lo, mut hi, mut far) = (0.0_f64, 0.0_f64, 0.0_f64);
        let mut from = None;
        for p in parts {
            let (at, half, out) = p?;
            let from = *from.get_or_insert(at);
            let t = wrapped(at - from);
            lo = lo.min(t - half);
            hi = hi.max(t + half);
            far = far.max(out);
        }
        Some((from? + 0.5 * (lo + hi), 0.5 * (hi - lo), far))
    }

    /// What an edge that lies within `loose` of its curve takes of the angles, or `None` where
    /// that is not read: a line and an arc about the axis by their ends, another curve by its box.
    fn edge(&self, shape: &EdgeShape, loose: f64) -> Option<Span> {
        let EdgeShape::Curve { curve, interval } = shape else {
            return None;
        };
        let ends = || [interval.min(), interval.max()].map(|t| self.point(curve.point(t)));
        let (at, half, far, near) = match curve {
            Curve::Line(_) => {
                let [a, b] = ends();
                let near = a?.2.min(b?.2);
                let (at, half, far) = Self::over([a, b])?;
                (at, half, far, near)
            }
            // An arc off the axis, or tilted, by a little: each point within `off` of the arc on
            // the axis that has its parameters.
            Curve::Circle(c) if self.off(c) <= 0.25 * c.radius().mm() => {
                let r = c.radius().mm();
                let (at, half, _) = self.point(curve.point(interval.mid()))?;
                let off = 4.0 * self.off(c) / r;
                (at, 0.5 * interval.length() + half + off, r, r)
            }
            _ => {
                let own = Held::along(self.axes);
                let b = own.curve(curve, interval.min(), interval.max()).ok()?;
                let o = own.point(self.centre);
                let out = |lo: f64, hi: f64, o: f64| (lo - o).max(o - hi).max(0.0);
                let near = fmath::hypot(
                    out(b.x_min(), b.x_max(), o.x),
                    out(b.y_min(), b.y_max(), o.y),
                );
                let corner = |x: f64, y: f64| {
                    let (x, y) = (x - o.x, y - o.y);
                    Some((fmath::atan2(y, x), 0.0, fmath::hypot(x, y)))
                };
                let reach = 4.0 * (o.x.abs() + o.y.abs() + b.size().length() + near);
                let (at, half, far) = Self::over([
                    corner(b.x_min(), b.y_min()),
                    corner(b.x_max(), b.y_min()),
                    corner(b.x_max(), b.y_max()),
                    corner(b.x_min(), b.y_max()),
                ])?;
                let half = half + 2.0 * own.drift(reach + self.size()) / near;
                (at, half, far, near)
            }
        };
        let half = half + 2.0 * loose / near;
        (loose < 0.25 * near && half < PI).then_some((at, half, far))
    }

    fn size(&self) -> f64 {
        self.centre.x.abs() + self.centre.y.abs() + self.centre.z.abs()
    }

    /// How far a point of `c` can lie from the arc about the axis that has its parameters.
    fn off(&self, c: &scx_curve::Circle) -> f64 {
        let (own, z) = (direction(c), self.axes[2]);
        let lean = if own.dot(z) > 0.0 { own - z } else { own + z };
        lines_apart(c.frame().origin(), self.centre, z).hi + lean.length() * c.radius().mm()
    }

    /// How far `s` stands from the middle of the missing angles, less half of their width.
    fn past(&self, s: Span) -> f64 {
        wrapped(s.0 - 0.5 * self.sweep).abs() - 0.5 * self.sweep
    }

    /// Whether `s` keeps out of the missing angles, but for their ends.
    fn misses(&self, s: Span) -> bool {
        (self.past(s) - s.1) * s.2.max(self.radius) >= -self.give
    }

    /// Whether `s` lies within them.
    fn holds(&self, s: Span) -> bool {
        (self.past(s) + s.1) * s.2.max(self.radius) <= self.give
    }

    /// Those of the patches `along` the standing rim that keep out of the missing angles whole,
    /// every edge of theirs; none where the gap in the `walls` is not within the angles.
    fn clear(
        &self,
        work: &mut Work<'_, '_>,
        walls: &[Run],
        mut along: BTreeSet<FaceId>,
    ) -> Result<BTreeSet<FaceId>, LocalError> {
        let body = work.body;
        // The gap's own neighbours are not asked for in any case.
        for r in walls {
            along.remove(&r.face);
        }
        let loose = |f: FaceId| {
            body.face(f)
                .and_then(scx_brep::Face::rim_accuracy)
                .map_or(0.0, |a| a.length().mm())
        };
        let mut out = BTreeSet::new();
        if along.is_empty() {
            return Ok(out);
        }
        for r in walls {
            let loose = loose(r.face);
            for b in &r.bounds {
                pay(work)?;
                let id = bound_use(body, b)?.edge;
                let e = body.edge(id).ok_or_else(|| absent(id.into()))?;
                if !self.edge(e.shape(), loose).is_some_and(|s| self.holds(s)) {
                    return Ok(out);
                }
            }
        }
        'patches: for id in along {
            let face = body.face(id).ok_or_else(|| absent(id.into()))?;
            let loose = loose(id);
            for u in face.uses() {
                pay(work)?;
                let s = self.edge(u.edge().shape(), loose);
                if !s.is_some_and(|s| self.misses(s)) {
                    continue 'patches;
                }
            }
            out.insert(id);
        }
        Ok(out)
    }
}

// The remaining arc can itself cross several wall partitions.
// Walk the complement of the cap run in its loop. It must follow
// one circle in the opposite direction to the replacement edges.
// Also the wall patches on that chain: [`Missing::clear`] tells which
// of them the fill cannot reach.
fn standing(
    work: &mut Work<'_, '_>,
    cap: &Run,
    side: FaceId,
    circle: &Curve,
    plan: &Plan,
) -> Result<Option<(f64, BTreeSet<FaceId>)>, LocalError> {
    let body = work.body;
    let Curve::Circle(section) = circle else {
        return Ok(None);
    };
    let b = nth(&cap.bounds, 0)?;
    let top = body.face(cap.face).ok_or_else(|| absent(cap.face.into()))?;
    let lp = nth(&top.record().loops, b.lp)?;
    if cap.bounds.iter().any(|x| x.lp != b.lp) {
        return Ok(None);
    }
    let skip: BTreeSet<_> = cap.bounds.iter().map(|x| x.pos).collect();
    let flip = super::out_reversed(body, cap.face)? || plan.sheet_turn.contains(&cap.face);
    let z = direction(section);
    let mut length = 0.;
    let mut beside = BTreeSet::new();
    for (pos, u) in lp.uses.iter().enumerate() {
        pay(work)?;
        if skip.contains(&pos) {
            continue;
        }
        let e = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval,
        } = e.shape()
        else {
            return Ok(None);
        };
        let axis = direction(c);
        let same = axis.dot(z) > 0.;
        if ((u.sense == Sense::Forward) ^ flip) == same {
            return Ok(None);
        }
        // Align the planes by the shortest rotation. Its displacement
        // anywhere on the circle is at most r times the chord between
        // the normals. Check the entire carrier in the existing tolerance.
        let normal = if same { axis - z } else { axis + z };
        let error = c.frame().origin().distance(section.frame().origin())
            + (c.radius().mm() - section.radius().mm()).abs()
            + normal.length() * c.radius().mm();
        if !error.is_finite() || error > work.tol {
            return Ok(None);
        }
        length += interval.length();
        if e.fins().len() == 2 {
            let [a, b] = work.fins(u.edge)?;
            let wall = if a == cap.face { b } else { a };
            if !beside.contains(&wall) && one_surface(work, side, wall)? {
                beside.insert(wall);
            }
        }
    }
    Ok(Some((length, beside)))
}

/// Whether arcs of `turn` in all go once round a circle of `radius`, to `tol` along it: neither
/// a gap nor an overlap. A chain that runs round twice is no rim, though none of the first turn
/// is left over.
fn once_round(turn: f64, period: f64, radius: f64, tol: f64) -> bool {
    (turn - period).abs() * radius <= tol
}

fn direction(c: &scx_curve::Circle) -> Vec3 {
    let z = c.frame().z().as_vec();
    if c.sense() == Sense::Forward { z } else { -z }
}
// An open sheet has void on both sides. A hole cut with a Boolean
// can have its wall facing the same way as the tool. Orient the
// neighbours relative to the cap, walking across the removed faces.
// Only the reading and writing of the trims changes.
pub(super) fn orient(
    work: &mut Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    bounds: &mut [super::Bound],
) -> Result<Option<BTreeSet<FaceId>>, LocalError> {
    let body = work.body;
    let mut cap = None;
    let mut sides = BTreeSet::new();
    for b in bounds.iter() {
        pay(work)?;
        let f = body.face(b.face).ok_or_else(|| absent(b.face.into()))?;
        let [a, z] = f.record().sides;
        if a != z {
            return Ok(None);
        }
        match f.surface() {
            Surface::Plane(_) if cap.is_none() || cap == Some(b.face) => cap = Some(b.face),
            Surface::Cylinder(_) | Surface::Cone(_) => {
                sides.insert(b.face);
            }
            _ => return Ok(None),
        }
    }
    let Some(top) = cap.filter(|_| !sides.is_empty()) else {
        return Ok(None);
    };
    let mut flips = BTreeMap::from([(top, false)]);
    let mut pending = vec![top];
    while let Some(id) = pending.pop() {
        let flip = flips.get(&id) == Some(&true);
        for u in body.face(id).ok_or_else(|| absent(id.into()))?.uses() {
            pay(work)?;
            let e = u.edge();
            if e.fins().len() != 2 {
                continue;
            }
            let Some(other) = e.fins().find(|f| f.face != id) else {
                continue;
            };
            if !gone.contains(&other.face) && !sides.contains(&other.face) && other.face != top {
                continue;
            }
            let required = flip ^ (other.sense == u.record().sense);
            match flips.insert(other.face, required) {
                Some(s) if s != required => return Ok(None),
                Some(_) => (),
                None => pending.push(other.face),
            }
        }
    }
    if !sides.iter().all(|f| flips.contains_key(f)) || !gone.iter().all(|f| flips.contains_key(f)) {
        return Ok(None);
    }
    let reversed: BTreeSet<_> = sides
        .into_iter()
        .filter(|f| flips.get(f) == Some(&true))
        .collect();
    for b in bounds {
        if reversed.contains(&b.face) {
            b.sense = b.sense.reversed();
            std::mem::swap(&mut b.from, &mut b.to);
        }
    }
    Ok(Some(reversed))
}

// Full and interrupted rims have the same neighbours. Protect a
// partition only if the two faces on it are continuing the same
// wall up to the cap. A deliberate fuse is a different closure.
pub(super) fn rim(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    cycles: &[Vec<super::Bound>],
    plan: &mut Plan,
    added: &mut Reach,
) -> Result<(), LocalError> {
    let mut cap = None;
    let mut side = None;
    let mut walls = BTreeSet::new();
    for b in cycles.iter().flatten() {
        pay(work)?;
        match work.surface_of(b.face)? {
            Surface::Plane(_) if cap.is_none() || cap == Some(b.face) => cap = Some(b.face),
            Surface::Cylinder(_) | Surface::Cone(_) => {
                if let Some(id) = side {
                    if walls.insert(b.face) && !one_surface(work, id, b.face)? {
                        return Ok(());
                    }
                } else {
                    side = Some(b.face);
                    walls.insert(b.face);
                }
            }
            _ => return Ok(()),
        }
    }
    let (Some(id), Some(f)) = (side, cap) else {
        return Ok(());
    };
    let Surface::Plane(p) = work.surface_of(f)? else {
        return Ok(());
    };
    let axis = match work.surface_of(id)? {
        Surface::Cylinder(c) => c.frame(),
        Surface::Cone(c) => c.frame(),
        _ => return Ok(()),
    };
    if !parallel(axis, p.frame()) {
        return Ok(());
    }
    if walls.len() > 1 {
        // This piece's own spokes, not the whole plan's: a body can have many such cuts.
        for v in cycles.iter().flatten().map(|b| b.from) {
            let v = work.body.vertex(v).ok_or_else(|| absent(v.into()))?;
            for e in v.edges() {
                pay(work)?;
                if !plan.spokes.contains_key(&e.id()) || e.fins().len() != 2 {
                    continue;
                }
                let [a, b] = work.fins(e.id())?;
                if a != b && walls.contains(&a) && walls.contains(&b) {
                    plan.dividers.insert(e.id());
                }
            }
        }
    }
    if added.core.is_none() {
        added.core = core(work, faces, id)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::super::mouths::Core;
    use super::super::slide::tests::{Step, with_errors};
    use super::super::{Bound, Distances, planning};
    use super::*;
    use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
    use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
    use scx_brep::{Brep, Document};
    use scx_curve::Circle;
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_surface::{Cylinder, Plane};

    /// The spans of a rim and what stands of it, added up: once round, short of it, past it, and
    /// twice round, which a divider just behind the cut's end gives.
    #[test]
    fn a_chain_goes_round_once() {
        let (r, tol) = (20.0, 1e-5);
        let is = |turn: f64| once_round(turn, TAU, r, tol);
        assert!(is(TAU));
        assert!(is(TAU - 0.5 * tol / r) && is(TAU + 0.5 * tol / r));
        assert!(!is(TAU - 2.0 * tol / r) && !is(TAU + 2.0 * tol / r));
        assert!(!is(0.0) && !is(2.0 * TAU) && !is(2.0 * TAU - tol / r));
    }

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    fn upright(z: f64) -> Frame {
        Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
    }

    /// Edges about an axis, `at` the height, over the angles `from` to `to`.
    fn arc(r: f64, at: f64, from: f64, to: f64) -> EdgeShape {
        EdgeShape::Curve {
            curve: Curve::Circle(Circle::new(upright(at), mm(r), Sense::Forward).unwrap()),
            interval: Extent1d::new(from, to).unwrap(),
        }
    }

    fn line(a: Point3, b: Point3) -> EdgeShape {
        let line = scx_curve::Line::new(a, (b - a).normalized().unwrap().as_vec()).unwrap();
        EdgeShape::Curve {
            curve: Curve::Line(line),
            interval: Extent1d::new(0.0, a.distance(b)).unwrap(),
        }
    }

    /// What an edge takes of the angles about the rim, against the missing ones: narrow, past half
    /// a turn and all but a little; the ends may be shared, and the angle zero lies anywhere.
    #[test]
    fn an_edge_keeps_out_of_the_missing_angles_or_does_not() {
        let r = 20.0;
        let at = |t: f64, z: f64| Point3::new(r * fmath::cos(t), r * fmath::sin(t), z);
        for (from, sweep) in [(0.4, 0.3), (5.9, 1.2), (1.0, 3.5), (2.0, 6.2)] {
            let c = Circle::new(upright(10.0), mm(r), Sense::Forward).unwrap();
            let to = from + sweep;
            let gap = Missing::new(&c, [at(from, 10.0), at(to, 10.0)], sweep, 1e-5).unwrap();
            let left = TAU - sweep;
            let misses = |e: &EdgeShape| gap.edge(e, 0.0).is_some_and(|s| gap.misses(s));
            let holds = |e: &EdgeShape| gap.edge(e, 0.0).is_some_and(|s| gap.holds(s));
            for z in [10.0, 12.0] {
                assert!(misses(&arc(r, z, to, from + TAU)));
                assert!(misses(&arc(r, z, to + 0.2 * left, to + 0.5 * left)));
                assert!(!misses(&arc(r, z, to - 1e-3, to + 0.5 * left)));
                assert!(!misses(&arc(r, z, to + 0.5 * left, from + TAU + 1e-3)));
                assert!(!misses(&arc(r, z, to + 0.5 * left, to + 0.5 * left + TAU)));
                assert!(holds(&arc(r, z, from, to)) && !misses(&arc(r, z, from, to)));
                assert!(!holds(&arc(r, z, from - 1e-3, to)));
            }
            for (t, out) in [
                (from, true),
                (to, true),
                (from - 0.01, true),
                (from + 0.01, false),
                (from + 0.5 * sweep, false),
            ] {
                assert_eq!(misses(&line(at(t, 9.0), at(t, 11.0))), out, "{from} {t}");
            }
            // an edge far off its curve is not read as clear
            let near = arc(r, 10.0, to, to + 0.5 * left);
            assert!(!gap.edge(&near, 1e-3).is_some_and(|s| gap.misses(s)));
        }
    }

    /// Two parallel axes 5e12 along from each other: the products as rounded put them 3 mm apart,
    /// and they are 3.0002. A bore of 14 mm there ends past a core of 17.0001, one of 13.9 within.
    #[test]
    fn a_bore_whose_axis_is_placed_far_along_is_not_read_as_nearer() {
        let along = Vec3::new(0.6, 0.8, 0.0);
        let far = Point3::new(5_277_655_813_327.2, 7_036_874_417_764.601, 0.0);
        let own = Frame::new(Point3::ORIGIN, along, Vec3::Z).unwrap();
        assert_eq!(own.z().as_vec(), along);
        assert!((far - Point3::ORIGIN).cross(along).length() <= 3.0);
        let apart = lines_apart(far, Point3::ORIGIN, along);
        assert!(apart.lo <= 3.000_195 && apart.hi >= 3.000_196, "{apart:?}");
        assert!(apart.hi - apart.lo < 0.05);
        // the distance to a round of that radius about it has nothing left over
        assert!((apart - Ivl::from(3.0)).mig() < 1e-9);
        let core = Core::cylinder(&own, 17.0001);
        let bore = |r: f64| {
            let c = Cylinder::new(
                Frame::new(far, along, Vec3::Z).unwrap(),
                mm(r),
                Sense::Forward,
            )
            .unwrap();
            core.clears(&Surface::Cylinder(c), &[Point3::new(0.0, 0.0, 50.0)], 2e-5)
        };
        assert!(!bore(14.0) && bore(13.9));
        let corner = |p: Point3| {
            let round =
                Surface::Sphere(scx_surface::Sphere::new(own, mm(1.0), Sense::Forward).unwrap());
            Core::cylinder(&own, 3.0001).clears(&round, &[p], 2e-5)
        };
        assert!(!corner(far) && corner(Point3::new(6.0, 8.0, 3.0)));
    }

    /// A shaft with a recess round part of its rim, the wall in four patches, and the recess.
    fn recess(doc: Document) -> (Brep, BTreeSet<FaceId>) {
        let make = |at: f64, r: f64, h: f64| {
            scx_make::cylinder(&upright(at), mm(r), mm(h), &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let cut = |a: &Brep, b: &Brep| {
            boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let block = Frame::new(Point3::new(0.0, 5.0, 8.0), Vec3::Z, Vec3::X).unwrap();
        let block = scx_make::block(&block, [mm(30.0); 3], &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let body = cut(&make(0.0, 20.0, 10.0), &cut(&block, &make(7.0, 17.0, 6.0)));
        let planes = [Vec3::X, Vec3::Y]
            .map(|n| Surface::Plane(Plane::new(Frame::new(Point3::ORIGIN, n, Vec3::Z).unwrap())));
        let tools: Vec<_> = planes.iter().map(Tool::Surface).collect();
        let is = |s: &Surface, r: f64| matches!(s, Surface::Cylinder(c) if c.radius().mm() == r);
        let wall = body.faces().filter(|f| is(f.surface(), 20.0));
        let wall: Vec<_> = wall.map(scx_brep::Face::id).collect();
        let body = split_faces(&body, &wall, &tools, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let gone = body
            .faces()
            .filter(|f| match f.surface() {
                Surface::Plane(p) => {
                    let o = p.frame().origin().z;
                    p.frame().z().z.abs() < 0.5 || (o - 8.0).abs() < 1e-9
                }
                s => is(s, 17.0),
            })
            .map(scx_brep::Face::id)
            .collect();
        (body, gone)
    }

    /// A deletion that is told to stop at any one step of these walks stops there, with no unit
    /// more: the bounds, the stars, the chain that stands, the patches on it and the core.
    #[test]
    fn a_stop_in_the_middle_of_a_walk_is_heard_at_the_next_step() {
        let doc = Document::default();
        let (body, gone) = recess(doc);
        assert_eq!(gone.len(), 4);
        let gone: Vec<_> = gone.into_iter().collect();
        let run = |at: Option<u64>| {
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut budget = Budget::unlimited();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let steps = at.map(|k| (Step::Paid(k), LocalError::Stopped));
            let out = with_errors(&stop, steps.into_iter().collect(), || {
                cx.metered(&mut budget, |cx| crate::delete_faces(&body, &gone, cx))
            });
            (out.map(|_| ()), budget.used())
        };
        let (out, total) = run(None);
        out.unwrap();
        let mut heard = 0;
        // what the deletion charged before it came to plan, on a budget of its own
        let mut before = None;
        for k in 0..total {
            match run(Some(k)) {
                (Ok(()), _) => (),
                (Err(LocalError::Stopped), used) => {
                    assert_eq!(used - k, *before.get_or_insert(used - k), "{k}");
                    heard += 1;
                }
                (e, _) => assert!(e.is_ok(), "{k}: {e:?}"),
            }
        }
        assert!(heard > 60, "{heard} of {total}");
    }

    /// A gap that turns out at its last bound to be no such rim has paid for every bound read, and
    /// a grant or a stop short of it ends the walk where it runs out.
    #[test]
    fn a_miss_late_in_the_walk_is_paid_for_step_by_step() {
        let doc = Document::default();
        let (body, gone) = recess(doc);
        let res = doc.resolution();
        let run = |limit: u64, at: Option<u64>| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let steps = at.map(|k| (Step::Paid(k), LocalError::Stopped));
            let out = with_errors(&stop, steps.into_iter().collect(), || {
                let of = (res, res.xsect().mm());
                let mut work = planning(&body, of, &mut budget, &stop, Distances::Automatic);
                let (bounds, round) = super::super::bounds(&work, &gone).unwrap();
                assert!(round);
                let on = |wall: bool| {
                    let is = |b: &&Bound| {
                        let s = body.face(b.face).unwrap().surface();
                        matches!(s, Surface::Cylinder(_)) == wall
                    };
                    *bounds.iter().find(is).unwrap()
                };
                // the wall a thousand times, the cap, and the block's other flat
                let mut cycle = vec![on(true); 1000];
                cycle.push(on(false));
                let foot = body.faces().find(
                    |f| matches!(f.surface(), Surface::Plane(p) if p.frame().origin().z == 0.0),
                );
                cycle.push(Bound {
                    face: foot.unwrap().id(),
                    ..on(false)
                });
                let faces: Vec<_> = gone.iter().copied().collect();
                let (mut plan, mut added) = (Plan::default(), Reach::fine(Vec::new()));
                let out = rim(&mut work, &faces, &[cycle], &mut plan, &mut added);
                assert!(added.core.is_none() && plan.dividers.is_empty());
                out
            });
            (out, budget.used())
        };
        assert!(matches!(run(1002, None), (Ok(()), 1002)));
        for limit in [0, 1, 500, 1001] {
            let (out, used) = run(limit, None);
            assert!(format!("{out:?}").contains("Exhausted"), "{out:?}");
            assert_eq!(used, limit + 1);
        }
        for at in [0, 700, 1001] {
            assert!(matches!(run(2000, Some(at)), (Err(LocalError::Stopped), u) if u == at));
        }
    }

    /// The star of a corner is read edge by edge, each paid for, and no farther than the second
    /// edge that stands.
    #[test]
    fn a_star_is_paid_for_as_it_is_read() {
        let doc = Document::default();
        let (body, gone) = recess(doc);
        let res = doc.resolution();
        let (v, star) = body
            .vertices()
            .map(|v| (v.id(), v.edges().count()))
            .max_by_key(|x| x.1)
            .unwrap();
        assert!(star >= 3);
        let run = |limit: u64, gone: &BTreeSet<FaceId>| {
            let (mut budget, stop) = (Budget::new(limit), Stop::new());
            let of = (res, res.xsect().mm());
            let mut work = planning(&body, of, &mut budget, &stop, Distances::Automatic);
            let out = standing_at(&mut work, gone, v);
            (out, budget.used())
        };
        assert!(matches!(
            run(9, &BTreeSet::new()),
            (Ok([Some(_), Some(_)]), 2)
        ));
        assert_eq!(run(1, &BTreeSet::new()).1, 2);
        assert!(run(1, &BTreeSet::new()).0.is_err());
        let all: BTreeSet<_> = body.faces().map(scx_brep::Face::id).collect();
        let whole = star as u64;
        assert!(matches!(run(whole, &all), (Ok([None, None]), u) if u == whole));
        assert!(run(whole - 1, &all).0.is_err() && !gone.is_empty());
    }
}
