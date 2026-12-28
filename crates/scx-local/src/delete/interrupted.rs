// Written for solidcorex. Apache-2.0.
//! Part of a circular rim is missing. The cap meets one support, which
//! may have been stored as several patches. Keep the standing rim and
//! intersect the dividers with the cap. A standing arc lies on *all*
//! of the wall patches' supports and has no isolated hit with them.

use super::{
    BTreeMap, BTreeSet, Curve, EdgeShape, FaceId, Ins, LocalError, Plan, Reach, Run, Sense,
    Surface, Work, absent, extend, nth, one_surface, parallel, placed, put_run, shared_ok, span_of,
};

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
        charge(work, r.bounds.len())?;
        for b in &r.bounds {
            if b.from != tip {
                return Ok(None);
            }
            let v = body.vertex(tip).ok_or_else(|| absent(tip.into()))?;
            let mut off = v
                .edges()
                .filter(|e| !e.fins().any(|f| gone.contains(&f.face)));
            if let Some(e) = off.next() {
                if off.next().is_some() || !shared_ok(body, plan, e.id(), tip)? {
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
    if end
        .edges()
        .filter(|e| !e.fins().any(|f| gone.contains(&f.face)))
        .count()
        != 1
    {
        return Ok(None);
    }
    let Curve::Circle(c) = &circle else {
        return Ok(None);
    };
    let radius = c.radius().mm();
    let Some((len, beside)) = standing(work, cap, f, &circle, plan)? else {
        return Ok(None);
    };
    walls.push(Run {
        face: f,
        bounds: current,
        junction: tip,
    });
    if cap.bounds.iter().skip(1).any(|b| {
        body.vertex(b.from)
            .is_none_or(|v| v.edges().any(|e| !e.fins().any(|f| gone.contains(&f.face))))
    }) {
        return Ok(None);
    }
    let Some(trimmed) = extend(work, &spokes, &moved, &placed(plan))? else {
        return Ok(None);
    };
    let mut edges: Vec<Option<(Curve, super::Extent1d, [super::VertexId; 2])>> = Vec::new();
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
    let apart = |b: &super::Extent3d, o: super::Point3| {
        let x = (b.x_min() - o.x).max(o.x - b.x_max()).max(0.);
        let y = (b.y_min() - o.y).max(o.y - b.y_max()).max(0.);
        scx_num::fmath::hypot(x, y)
    };
    let axis_point = work
        .held
        .hull([axis.origin()])
        .ok_or(super::LocalDefect::NoBox)?;
    let radial = super::Held::along([axis.x().as_vec(), axis.y().as_vec(), axis.z().as_vec()]);
    let o = radial.point(axis.origin());
    for &id in faces {
        let face = work.body.face(id).ok_or_else(|| absent(id.into()))?;
        charge(work, face.uses().count())?;
        let r = match face.surface() {
            Surface::Cylinder(c) if parallel(c.frame(), &axis) => ((c.frame().origin()
                - axis.origin())
            .cross(axis.z().as_vec())
            .length()
                - c.radius().mm())
            .abs(),
            Surface::Plane(p) if parallel(p.frame(), &axis) => {
                if !super::outside_trim(work,id,work.held,&axis_point)? || face.uses().any(|u| {
                    let mut other=u.edge().fins().filter(|f| f.face!=id);
                    let Some(f)=other.next() else{return true};
                    other.next().is_some() || work.body.face(f.face).is_none_or(|f|matches!(f.surface(),Surface::Plane(p) if parallel(p.frame(),&axis)))
                }) {return Ok(None)}
                continue;
            }
            // On the axis its radius is least at one end of its heights.
            Surface::Cone(c) if super::on_axis(&axis, c.frame()).is_some() => {
                let own = super::Held::along([
                    c.frame().x().as_vec(),
                    c.frame().y().as_vec(),
                    c.frame().z().as_vec(),
                ]);
                let Some(b) = own.face(face, zone) else {
                    return Ok(None);
                };
                let foot = own.point(c.frame().origin()).z;
                let at = |z: f64| c.radius().mm() + c.slope_along_z() * (z - foot);
                at(b.z_min()).min(at(b.z_max()))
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
                let own = super::Held::along([x, z.cross(x), z]);
                let Some(b) = own.face(face, zone) else {
                    return Ok(None);
                };
                apart(&b, own.point(axis.origin()))
            }
            _ => {
                let Some(b) = radial.face(face, zone) else {
                    return Ok(None);
                };
                apart(&b, o)
            }
        };
        lo = lo.min(r - face.rim_accuracy().map_or(0., |a| a.length().mm()));
        if lo <= work.tol {
            return Ok(None);
        }
    }
    Ok(Some(super::mouths::Core::cylinder(&axis, lo)))
}

/// One unit for each of `n` edges or uses walked, one at a time: a spent budget is passed by no more
/// than the unit that ran out.
pub(super) fn charge(work: &mut Work<'_, '_>, n: usize) -> Result<(), LocalError> {
    work.stop.check().map_err(|_| LocalError::Stopped)?;
    for _ in 0..n {
        work.budget
            .charge(1)
            .map_err(super::CurveError::Exhausted)?;
    }
    Ok(())
}

// The remaining arc can itself cross several wall partitions.
// Walk the complement of the cap run in its loop. It must follow
// one circle in the opposite direction to the replacement edges.
// Also the wall patches on that chain, which the fill cannot enter
// though its box takes them in. On the wall's support the new part is
// bounded by the gap's edges and the new arcs. A face is connected and
// crosses no edge, and one that ends on a standing arc has a part
// outside. It could come in only from above the cap, and the arcs it
// would have to pass there are the cap's own edges.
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
    charge(work, lp.uses.len())?;
    let skip: BTreeSet<_> = cap.bounds.iter().map(|x| x.pos).collect();
    let flip = super::out_reversed(body, cap.face)? || plan.sheet_turn.contains(&cap.face);
    let z = direction(section);
    let mut length = 0.;
    let mut beside = BTreeSet::new();
    for (pos, u) in lp.uses.iter().enumerate() {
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
        let on: Vec<_> = e.fins().map(|f| f.face).collect();
        if let [a, b] = on[..] {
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

/// Whether face `f` lies on a cylinder or a cone, which the wall of such a rim does.
pub(super) fn on_wall(body: &super::Brep, f: FaceId) -> bool {
    matches!(
        body.face(f).map(scx_brep::Face::surface),
        Some(Surface::Cylinder(_) | Surface::Cone(_))
    )
}

fn direction(c: &scx_curve::Circle) -> super::Vec3 {
    let z = c.frame().z().as_vec();
    if c.sense() == Sense::Forward { z } else { -z }
}
// An open sheet has void on both sides. A hole cut with a Boolean
// can have its wall facing the same way as the tool. Orient the
// neighbours relative to the cap, walking across the removed faces.
// Only the reading and writing of the trims changes.
pub(super) fn orient(
    body: &super::Brep,
    gone: &BTreeSet<FaceId>,
    bounds: &mut [super::Bound],
) -> Option<BTreeSet<FaceId>> {
    let mut cap = None;
    let mut sides = BTreeSet::new();
    for b in bounds.iter() {
        let f = body.face(b.face)?;
        let [a, z] = f.record().sides;
        if a != z {
            return None;
        }
        match f.surface() {
            Surface::Plane(_) if cap.is_none() || cap == Some(b.face) => cap = Some(b.face),
            Surface::Cylinder(_) | Surface::Cone(_) => {
                sides.insert(b.face);
            }
            _ => return None,
        }
    }
    let top = cap?;
    if sides.is_empty() {
        return None;
    }
    let mut flips = BTreeMap::from([(top, false)]);
    let mut pending = vec![top];
    while let Some(id) = pending.pop() {
        let flip = *flips.get(&id)?;
        for u in body.face(id)?.uses() {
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
                Some(s) if s != required => return None,
                Some(_) => (),
                None => pending.push(other.face),
            }
        }
    }
    if !sides.iter().all(|f| flips.contains_key(f)) || !gone.iter().all(|f| flips.contains_key(f)) {
        return None;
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
    Some(reversed)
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
    // A gap between flat faces alone has no such rim, and pays nothing for it.
    if !cycles.iter().flatten().any(|b| on_wall(work.body, b.face)) {
        return Ok(());
    }
    charge(work, cycles.iter().map(Vec::len).sum())?;
    for b in cycles.iter().flatten() {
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
            charge(work, v.edges().count())?;
            for e in v.edges().filter(|e| plan.spokes.contains_key(&e.id())) {
                let on: Vec<_> = e.fins().map(|f| f.face).collect();
                if let [a, b] = on[..]
                    && a != b
                    && walls.contains(&a)
                    && walls.contains(&b)
                {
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
    use super::once_round;
    use core::f64::consts::TAU;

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
}
