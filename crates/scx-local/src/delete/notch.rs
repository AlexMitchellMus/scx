// Written for solidcorex. Apache-2.0.
//! A groove or a spherical recess cuts through one rail of a straight
//! round. Going round the gap visits P, the recess, P again, an end,
//! the other side and the other end. The rim left in P runs from one
//! part of the rail to the other.
//!
//! Close the four outside runs as usual. Put the rim back as an inner
//! loop of P. Only the part added between the two old ends of the rim
//! is new. It lies in the same patch as the heal, provided the recess
//! stays inside the other three planes.
//!
//! The recess's meridian seam is no feature of the solid. It meets the
//! rim once, or on a ball also twice or not at all, and each time it
//! can end anywhere on it ([`Joint`]). In the gap it is run on up to P;
//! on the part of the rim that is left, or at an end of that part, it
//! stays. The rim is then one closed curve in pieces between those
//! places.

use scx_brep::{EdgeId, VertexId};
use scx_num::fmath;

use super::{
    Approach, Arc, BTreeMap, BTreeSet, Brep, Contact, Curve, EdgeShape, EdgeUse, Extent1d, FaceId,
    FaceSide, Ins, Ivl, Length, LocalDefect, LocalError, NewCurve, NewLoop, Plan, Point3, Reach,
    Run, Sense, Surface, Vec3, Work, absent, bound_use, circle_along, collapse_runs, exact, extend,
    from_on, mouths, nth, out_reversed, outer_loop, placed, run_parameters,
};

/// Whether the whole tool misses the other three supports, including
/// where a support leans towards the tool, and each rim is one closed
/// curve in the top.
///
/// A ball has one rim, a circle. A ring has two, apart, where its
/// generating circle is wholly below the top and every meridian reaches
/// above it: each meridian then crosses the top once on either side of
/// its highest point, so each rim goes once round the axis. The face's
/// rim can stand `off` its surface, so that is added.
fn inside(
    body: &Brep,
    surface: &Surface,
    top: (Point3, Vec3),
    supports: [&Run; 3],
    (off, tol): (f64, f64),
) -> bool {
    let (frame, major, minor) = match surface {
        Surface::Torus(t) if t.major().mm() > t.minor().mm() => {
            (t.frame(), t.major().mm(), t.minor().mm())
        }
        Surface::Sphere(s) => (s.frame(), 0., s.radius().mm()),
        _ => return false,
    };
    let from = exact(frame.origin().to_vec());
    let offset = |o: Point3, n| (from - exact(o.to_vec())).dot(n);
    let z = exact(top.1);
    let h = offset(top.0, z);
    let width = circle_along(frame, major, z);
    let rise = Ivl::from(minor) * Ivl::from(exact(frame.z().as_vec()).dot(z).mig());
    let ring = matches!(surface, Surface::Torus(_));
    if ring && !((h + width).hi < -tol && (h - width + rise).lo > tol) {
        return false;
    }
    supports.iter().all(|side| {
        let Some((o, n)) = body.face(side.face).and_then(scx_brep::Face::outward_flat) else {
            return false;
        };
        let norm = exact(n);
        let [x, y, z] = [frame.x(), frame.y(), frame.z()].map(|ax| exact(ax.as_vec()).dot(norm));
        let reach = offset(o, norm)
            + circle_along(frame, major, norm)
            + Ivl::from(minor) * Vec3::new(x, y, z).norm()
            + Ivl::from(off);
        reach.is_finite() && reach.hi < -tol
    })
}

/// A place on the rim where it is cut in two: where the recess's seam
/// ends on it, or its start where no seam does.
struct Joint {
    vertex: VertexId,
    /// The seam that ends here.
    seam: Option<EdgeId>,
    /// It ends in the gap, below the top: `at` is its new end ([`run_up`]).
    /// Else the vertex is on the top already and stays.
    in_gap: bool,
    at: Point3,
}

/// The joint at `v`, `through` the edges there other than a seam; `None`
/// where something else stands on the rim there.
fn joint(
    work: &Work<'_, '_>,
    cut: FaceId,
    v: VertexId,
    through: usize,
) -> Result<Option<Joint>, LocalError> {
    let vertex = work.body.vertex(v).ok_or_else(|| absent(v.into()))?;
    let mut seams = Vec::new();
    for e in vertex.edges() {
        if work.fins(e.id())? == [cut; 2] {
            seams.push(e.id());
        }
    }
    let alone = seams.len() < 2 && vertex.edges().count() == through + seams.len();
    Ok(alone.then(|| Joint {
        vertex: v,
        seam: seams.first().copied(),
        in_gap: false,
        at: vertex.point(),
    }))
}

/// Where the seam circle, run on past its end `end`, comes up through
/// the top. The round's face is below the top, and so is the part of the
/// circle the seam keeps; what is below is one arc, so the first
/// crossing past the end is the rim's.
fn run_up(
    body: &Brep,
    seam: EdgeId,
    end: VertexId,
    top: (Point3, Vec3),
    tol: f64,
) -> Result<Option<Point3>, LocalError> {
    let edge = body.edge(seam).ok_or_else(|| absent(seam.into()))?;
    let EdgeShape::Curve {
        curve: curve @ Curve::Circle(c),
        interval,
    } = edge.shape()
    else {
        return Ok(None);
    };
    let (f, r) = (c.frame(), c.radius().mm());
    let [a, b] = [f.x(), f.y()].map(|v| v.as_vec().dot(top.1) * r);
    let below = (top.0 - f.origin()).dot(top.1) / fmath::hypot(a, b);
    if below.is_nan() || below.abs() >= 1. {
        return Ok(None);
    }
    // the height is that amplitude times cos(t - highest)
    let (highest, half) = (fmath::atan2(b, a), fmath::acos(below));
    let [start, stop] = edge.ends();
    let (t, from, way) = if stop == end && start != end {
        (highest - half, interval.max(), 1.)
    } else if start == end && stop != end {
        (highest + half, interval.min(), -1.)
    } else {
        return Ok(None);
    };
    let at = curve.point(t);
    // Beside the rail the old end is hardly below the top, and can read
    // as above it: past the crossing by less than the tolerance.
    let run = from_on(way * (t - from), 0., std::f64::consts::TAU);
    let below = run <= std::f64::consts::TAU - 2. * half;
    Ok((below || curve.point(from).distance(at) <= tol).then_some(at))
}

/// Whether each pole of a ball under the top is on the recess's face
/// still. One the round took would have to be put back with its edge.
fn poles_stand(body: &Brep, ring: scx_brep::Face<'_>, top: (Point3, Vec3), tol: f64) -> bool {
    let Surface::Sphere(s) = ring.surface() else {
        return true;
    };
    let ends: Vec<Point3> = ring
        .uses()
        .filter_map(|u| body.edge(u.record().edge))
        .flat_map(|e| [e.start().point(), e.end().point()])
        .collect();
    [1., -1.].into_iter().all(|way| {
        let pole = s.frame().origin() + s.frame().z().as_vec() * (way * s.radius().mm());
        let height = (pole - top.0).dot(top.1);
        height > tol || (height < -tol && ends.iter().any(|p| p.distance(pole) <= tol))
    })
}

/// The whole rim the top and the recess meet in, a closed curve from `p`
/// round to `p`. It is read from the two surfaces, since the old curves
/// may be cut off at the gap, and has to pass through every part of the
/// `old` rim: a ring's two rims are further apart than the tolerance
/// ([`inside`]), so that tells which.
fn rim(
    work: &mut Work<'_, '_>,
    old: &[EdgeId],
    [top, cut]: [FaceId; 2],
    p: Point3,
) -> Result<Option<Curve>, LocalError> {
    let body = work.body;
    let recess = body.face(cut).ok_or_else(|| absent(cut.into()))?;
    let Some(bx) = work.held.face(recess, work.res.zone().mm()) else {
        return Ok(None);
    };
    let Ok(corners) = <[Point3; 8]>::try_from(work.held.corners(&bx)) else {
        return Ok(None);
    };
    let NewCurve::Pieces(pc, _) = work.section(*nth(old, 0)?, top, cut, &corners)? else {
        return Ok(None);
    };
    if pc.iter().any(|q| q.contact == Contact::Tangent) {
        return Ok(None);
    }
    let fresh = if let Some(q) = super::closed_near(&pc, p)? {
        q.curve.clone()
    } else if let Some(closed) = mouths::closed_from(work, &pc, p)? {
        closed
    } else {
        return Ok(None);
    };
    if work.foot_on(&fresh, p)?.foot().distance > work.tol {
        return Ok(None);
    }
    for &e in old {
        let edge = body.edge(e).ok_or_else(|| absent(e.into()))?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        for t in [interval.min(), interval.mid(), interval.max()] {
            if work.foot_on(&fresh, curve.point(t))?.foot().distance > work.tol {
                return Ok(None);
            }
        }
    }
    Ok(Some(fresh))
}

/// The closed `c` run the other way.
fn turned(c: &Curve) -> Option<Curve> {
    match c {
        Curve::Circle(c) => Some(Curve::Circle(c.reversed())),
        Curve::Nurbs(n) => Some(Curve::Nurbs(Arc::new(n.reversed()))),
        _ => None,
    }
}

/// The piece of the closed `c` from `from` on to `to`, the whole of it
/// where they are one place. A traced `c` starts at `p`.
fn piece(
    work: &mut Work<'_, '_>,
    c: &Curve,
    [from, to]: [Point3; 2],
    p: Point3,
) -> Result<Option<(Curve, Extent1d)>, LocalError> {
    let (lo, hi) = if let Curve::Nurbs(n) = c {
        let all = [n.domain().min(), n.domain().max()];
        let mut at = |q: Point3, end: f64| -> Result<f64, LocalError> {
            Ok(if q == p {
                end
            } else {
                work.foot_on(c, q)?.foot().at
            })
        };
        (at(from, all[0])?, at(to, all[1])?)
    } else {
        run_parameters(work, c, from, to)?
    };
    let Some(span) = Extent1d::new(lo, hi).filter(|s| s.length() > 0.) else {
        return Ok(None);
    };
    let meets = c.point(lo).distance(from) <= work.tol && c.point(hi).distance(to) <= work.tol;
    Ok(meets.then(|| (c.clone(), span)))
}

/// A part of the rim that is left: its place in the top's loop, its
/// edge, and its ends in the order the walk from the gap's start to its
/// end takes them.
#[derive(Clone, Copy)]
struct Part {
    pos: usize,
    edge: EdgeId,
    ends: [VertexId; 2],
}

/// The rim's parts that are left in the top's loop `uses`, walked from
/// the gap's start `from` to its end `to`.
fn left(
    work: &Work<'_, '_>,
    uses: &[EdgeUse],
    cut: FaceId,
    [from, to]: [VertexId; 2],
) -> Result<Option<Vec<Part>>, LocalError> {
    let body = work.body;
    let mut on = Vec::new();
    for (pos, u) in uses.iter().enumerate() {
        if work.fins(u.edge)?.contains(&cut) {
            let edge = body.edge(u.edge).ok_or_else(|| absent(u.edge.into()))?;
            on.push(Part {
                pos,
                edge: u.edge,
                ends: edge.ends(),
            });
        }
    }
    let mut parts = Vec::with_capacity(on.len());
    let mut at = from;
    while !on.is_empty() {
        let Some(i) = on.iter().position(|x| x.ends.contains(&at)) else {
            return Ok(None);
        };
        let mut part = on.swap_remove(i);
        if part.ends[0] != at {
            part.ends.reverse();
        }
        at = part.ends[1];
        parts.push(part);
    }
    Ok((at == to && from != to && !parts.is_empty()).then_some(parts))
}

/// Whether the closed `c` runs along `part` the way the walk does.
fn along(work: &mut Work<'_, '_>, part: &Part, c: &Curve) -> Result<Option<bool>, LocalError> {
    let edge = work
        .body
        .edge(part.edge)
        .ok_or_else(|| absent(part.edge.into()))?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(None);
    };
    let mid = interval.mid();
    let foot = work.foot_on(c, curve.point(mid))?.foot().at;
    let [a, b] = [(curve, mid), (c, foot)].map(|(c, t)| c.jet::<1>(t, Approach::Above).d[0]);
    Ok(Some((a.dot(b) > 0.) == (edge.ends()[0] == part.ends[0])))
}

pub(super) fn close(
    work: &mut Work<'_, '_>,
    faces: &[FaceId],
    runs: &[Run],
    given: (&BTreeMap<FaceId, Length>, bool),
    plan: &mut Plan,
) -> Result<Option<Reach>, LocalError> {
    let body = work.body;
    let [gone] = faces else { return Ok(None) };
    let Some(round) = body.face(*gone) else {
        return Ok(None);
    };
    let Surface::Cylinder(cylinder) = round.surface() else {
        return Ok(None);
    };
    let convex = |face: scx_brep::Face<'_>, sense: Sense| {
        let front = face.shell(FaceSide::Front).region().is_solid();
        let back = face.shell(FaceSide::Back).region().is_solid();
        (front != back).then_some(front == (sense == Sense::Reversed))
    };
    if convex(round, cylinder.sense()) != Some(true) || round.loops().len() != 1 {
        return Ok(None);
    }
    let Some(i) = runs.iter().enumerate().position(|(i, r)| {
        runs.get((i + 2) % runs.len())
            .is_some_and(|s| s.face == r.face)
    }) else {
        return Ok(None);
    };
    let mut rr = runs.to_vec();
    rr.rotate_left(i);
    let [first, cut, second, cap, side, other] = rr.as_slice() else {
        return Ok(None);
    };
    if rr.iter().map(|r| r.face).collect::<BTreeSet<_>>().len() != 5 {
        return Ok(None);
    }
    let ([a], [b, ..], [d], [line], [_], [_]) = (
        first.bounds.as_slice(),
        cut.bounds.as_slice(),
        second.bounds.as_slice(),
        side.bounds.as_slice(),
        cap.bounds.as_slice(),
        other.bounds.as_slice(),
    ) else {
        return Ok(None);
    };
    if a.lp != d.lp || cut.bounds.iter().any(|c| c.lp != b.lp) {
        return Ok(None);
    }
    for rail in [a, d, line] {
        let id = bound_use(body, rail)?.edge;
        if !body.edge(id).is_some_and(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        }) {
            return Ok(None);
        }
    }
    let wall = body
        .face(first.face)
        .ok_or_else(|| absent(first.face.into()))?;
    let ring = body.face(cut.face).ok_or_else(|| absent(cut.face.into()))?;
    let sense = match ring.surface() {
        Surface::Torus(t) => t.sense(),
        Surface::Sphere(s) => s.sense(),
        _ => return Ok(None),
    };
    if convex(ring, sense) != Some(false) {
        return Ok(None);
    }
    let Some(top) = wall.outward_flat() else {
        return Ok(None);
    };
    if [first, side, cap, other].iter().any(|r| {
        !body
            .face(r.face)
            .is_some_and(|f| matches!(f.surface(), Surface::Plane(_)))
    }) {
        return Ok(None);
    }
    if !inside(
        body,
        ring.surface(),
        top,
        [side, cap, other],
        (
            ring.rim_accuracy().map_or(0., |x| x.length().mm()),
            work.res.zone().mm(),
        ),
    ) || !poles_stand(body, ring, top, work.tol)
        || !outer_loop(body, *a)?
    {
        return Ok(None);
    }
    let lp = nth(&wall.record().loops, a.lp)?;
    let ends = [a.to, d.from];
    let Some(parts) = left(work, &lp.uses, cut.face, ends)? else {
        return Ok(None);
    };
    // The joints round the rim: across the gap, then back over the parts
    // that are left. A closed edge's own start in the gap goes.
    let mut joints = Vec::new();
    let [Some(start), Some(stop)] = [
        joint(work, cut.face, a.to, 3)?,
        joint(work, cut.face, d.from, 3)?,
    ] else {
        return Ok(None);
    };
    let mut plain = None;
    if start.seam.is_some() {
        joints.push(start);
    } else {
        plain = Some(start);
    }
    let inner = cut.bounds.len().saturating_sub(1);
    for x in cut.bounds.iter().take(inner) {
        let Some(mut j) = joint(work, cut.face, x.to, 2)? else {
            return Ok(None);
        };
        let Some(seam) = j.seam else { continue };
        let Some(up) = run_up(body, seam, x.to, top, work.tol)? else {
            return Ok(None);
        };
        (j.at, j.in_gap) = (up, true);
        joints.push(j);
    }
    if stop.seam.is_some() {
        joints.push(stop);
    }
    // the first `across` of them close the gap between them
    let across = joints.len();
    for x in parts.iter().rev().take(parts.len() - 1) {
        let Some(j) = joint(work, cut.face, x.ends[0], 2)? else {
            return Ok(None);
        };
        joints.push(j);
    }
    // no seam on the rim and no start: it starts at the gap's own
    let alone = joints.is_empty();
    if let Some(start) = plain.filter(|_| alone) {
        joints.push(start);
    }
    let across = if alone { 1 } else { across };
    // The gap's ends go to the joint next to each: over the gap where one
    // is there, else over the part beyond, and the two outer parts of
    // the rim become one.
    let one = across == 0;
    let (near, far) = if one {
        let beyond = nth(&joints, joints.len() - 1)?;
        (beyond, beyond)
    } else {
        (nth(&joints, 0)?, nth(&joints, across - 1)?)
    };
    let (near, far) = (near.vertex, far.vertex);
    let kept = parts.get(usize::from(one)..).unwrap_or_default();
    let spent = if one { parts.first().copied() } else { None };
    let place = |v: VertexId| {
        let v = if v == a.to {
            near
        } else if v == d.from {
            far
        } else {
            v
        };
        joints.iter().find(|j| j.vertex == v)
    };

    let old: Vec<EdgeId> = parts.iter().map(|x| x.edge).collect();
    let p = nth(&joints, 0)?.at;
    let Some(fresh) = rim(work, &old, [first.face, cut.face], p)? else {
        return Ok(None);
    };
    let Some(back) = turned(&fresh) else {
        return Ok(None);
    };
    let Some(on) = along(work, nth(kept, 0)?, &fresh)? else {
        return Ok(None);
    };
    // as the walk runs, and against it
    let (walk, against) = if on { (fresh, back) } else { (back, fresh) };
    let mut changed = BTreeMap::new();
    for part in kept {
        let edge = body
            .edge(part.edge)
            .ok_or_else(|| absent(part.edge.into()))?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let [Some(from), Some(to)] = edge.ends().map(&place) else {
            return Ok(None);
        };
        let c = if edge.ends()[0] == part.ends[0] {
            &walk
        } else {
            &against
        };
        let Some((c, span)) = piece(work, c, [from.at, to.at], p)? else {
            return Ok(None);
        };
        // the part itself is in its piece, so the joints are in order
        let t = work.foot_on(&c, curve.point(interval.mid()))?.foot().at;
        let t = c
            .domain()
            .period()
            .map_or(t, |per| from_on(t, span.min(), per));
        if !(t > span.min() && t < span.max()) {
            return Ok(None);
        }
        changed.insert(part.edge, (c, span));
    }
    let mut added = Vec::new();
    for w in joints.get(..across).unwrap_or_default().windows(2) {
        let [from, to] = w else { continue };
        let Some((c, span)) = piece(work, &against, [from.at, to.at], p)? else {
            return Ok(None);
        };
        added.push((c, span, [from.vertex, to.vertex]));
    }
    let raised = || joints.iter().filter(|j| j.in_gap);
    let moved: BTreeMap<_, _> = raised().map(|j| (j.vertex, j.at)).collect();
    let mut seams = Vec::new();
    for id in raised().filter_map(|j| j.seam).collect::<BTreeSet<_>>() {
        let edge = body.edge(id).ok_or_else(|| absent(id.into()))?;
        let EdgeShape::Curve { curve, .. } = edge.shape() else {
            return Ok(None);
        };
        seams.push((id, curve.clone()));
    }
    let Some(run) = extend(work, &seams, &moved, &placed(plan))? else {
        return Ok(None);
    };
    changed.extend(run);

    let outside = rr.iter().skip(2).cloned().collect();
    let result = collapse_runs(
        work,
        faces,
        (outside, false, None),
        given,
        &BTreeSet::new(),
        plan,
    )?;
    plan.spokes.extend(changed);
    plan.points.extend(moved);
    for (v, to) in [(a.to, near), (d.from, far)] {
        if v != to {
            plan.merges.insert(v, to);
        }
    }
    // The new loop in the top: the parts as the walk runs, then back
    // over the gap.
    let flip = out_reversed(body, first.face)?;
    let mut uses = Vec::with_capacity(kept.len() + added.len());
    for part in kept {
        let sense = nth(&lp.uses, part.pos)?.sense;
        let sense = if flip { sense.reversed() } else { sense };
        uses.push((Ins::Old(part.edge), sense));
    }
    let base = plan.edges.len();
    uses.extend(
        (0..added.len())
            .rev()
            .map(|i| (Ins::New(base + i), Sense::Reversed)),
    );
    plan.edges.extend(added);
    let top_edit = plan.edits.entry((first.face, a.lp)).or_default();
    top_edit.out.extend(parts.iter().map(|x| x.pos));
    top_edit.out.insert(a.pos);
    let cut_edit = plan.edits.entry((cut.face, b.lp)).or_default();
    cut_edit.out.extend(cut.bounds.iter().map(|x| x.pos));
    for (i, w) in joints
        .get(..across)
        .unwrap_or_default()
        .windows(2)
        .enumerate()
    {
        let from = w.first().map(|j| j.vertex);
        let bound = cut.bounds.iter().find(|x| Some(x.from) == from);
        let pos = bound.ok_or(LocalDefect::Boundary)?.pos;
        cut_edit
            .new
            .entry(pos)
            .or_default()
            .push((Ins::New(base + i), Sense::Forward));
    }
    // one of the rim's outer parts goes from the recess's loop too
    if let Some(gone) = spent {
        plan.unused.insert(gone.edge);
        let uses = &nth(&ring.record().loops, b.lp)?.uses;
        cut_edit
            .out
            .extend((0..uses.len()).filter(|&i| uses.get(i).is_some_and(|x| x.edge == gone.edge)));
    }
    plan.loops.push(NewLoop {
        face: first.face,
        first: false,
        uses,
    });
    plan.touched.insert(cut.face);
    plan.apart.insert(first.face, None);
    Ok(Some(result))
}
