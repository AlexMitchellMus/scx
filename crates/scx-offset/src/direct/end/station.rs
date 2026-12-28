// Written for solidcorex. Apache-2.0.
//! Restoring a lifted end near a tip of a side chord.
use super::{Brep, Cx, Done, FaceId, Moved, OffsetError, Surface, flat, scan, section};
use crate::direct::{Request, stage, support_chart, topology};
use scx_brep::op::Report;

/// A split produces the discarded side as well. Close to a chord tip
/// its intersection bands can overlap there even though the retained
/// edges are distinct. Choose an interior station in the same interval
/// of parallel sections. The exact requested plane is installed last.
fn interior(
    b: &Brep,
    target: &Surface,
    behind: bool,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<Surface> {
    use scx_num::{math::Affine, tol::rounding_of_copies, vector3d::Point3};
    let Surface::Plane(plane) = target else {
        return None;
    };
    let p = plane.frame().origin();
    let n = plane.frame().z().as_vec();
    let span = |q: Point3| q.x.abs().max(q.y.abs()).max(q.z.abs());
    let band = b.resolution().xsect().mm();
    let mut below = f64::INFINITY;
    let mut above = f64::INFINITY;
    for v in b.vertices() {
        tick()?;
        let q = v.point();
        let h = flat::travel(q, p, n);
        let acc = v.accuracy().map_or(0., |a| a.acc.length().mm())
            + rounding_of_copies(span(q).max(span(p))).mm();
        if !h.is_finite() || h.abs() <= acc {
            return None;
        }
        // A chord or an arc that ends within the contact distance is the
        // splitter's. Only handle a resolved chord between two planes on
        // a curved wall.
        if h.abs() <= 2. * band {
            let contact = b.resolution().contact().mm();
            let mut chords = Vec::new();
            let mut ruling = None;
            let mut arc = false;
            for e in v.edges() {
                tick()?;
                let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let mut planes = e.fins().filter_map(|u| match b.face(u.face)?.surface() {
                    Surface::Plane(p) => Some(p.frame().z().as_vec()),
                    _ => None,
                });
                let sides = planes.next().zip(planes.next());
                match curve {
                    scx_curve::Curve::Line(l) => {
                        let away = if e.start().id() == v.id() { 1. } else { -1. };
                        let l = l.direction() * away;
                        match sides {
                            Some((f, g)) => chords.push((l, [f, g])),
                            None => ruling = Some(l),
                        }
                    }
                    _ => {
                        if near_end(curve, *interval, q, (p, n), contact, acc)? {
                            return None;
                        }
                        arc = true;
                    }
                }
            }
            for (l, sides) in &chords {
                let rate = l.dot(n);
                if rate == 0. {
                    return None;
                }
                // Running from the target, the chord does not meet it here.
                if rate * h > 0. {
                    continue;
                }
                if h.abs() <= contact * rate.abs() + acc {
                    return None;
                }
                let a = ruling?;
                let along = a.dot(n);
                if along == 0. {
                    return None;
                }
                let (least, far) = if (h < 0.) == behind {
                    // The corner stays, and the short chord with it. Where
                    // the two planes meet runs from its other end, and has
                    // to pass the corner, and the arc there, out of contact.
                    let end = sides.iter().find(|m| m.dot(a).abs() > 0.5)?;
                    (1. / n.cross(*end).length(), contact)
                } else {
                    // The cut takes the corner away and leaves the short
                    // chord on the target itself, up to the ruling. Both
                    // its ends move as the target is put back, and that
                    // joins them within the intersection tolerance, but
                    // for a face of three edges, which keeps them all.
                    let few = crossed(b, p, n, tick)? <= 3;
                    let far = if few { contact } else { band };
                    ((*l / rate - a / along).length(), far)
                };
                if (h.abs() - acc) * least <= far {
                    return None;
                }
            }
            let chord = !chords.is_empty();
            if !(arc && chord) {
                return None;
            }
        }
        if h < 0. {
            below = below.min(-h - acc);
        } else {
            above = above.min(h - acc);
        }
    }
    if below.min(above) > 2. * band || !above.is_finite() || !below.is_finite() {
        return None;
    }
    // A plane cannot touch the interior of a wall across whose
    // rulings it runs. The other critical heights, besides vertices,
    // are the turns of edge conics.
    for f in b.faces() {
        tick()?;
        match f.surface() {
            Surface::Cylinder(c) if c.frame().z().as_vec().dot(n).abs() > 0.5 => {}
            Surface::Plane(_) => {}
            _ => return None,
        }
    }
    let dir = if above < below { -n } else { n };
    let mut room = above.max(below);
    for e in b.edges() {
        tick()?;
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        if matches!(curve, scx_curve::Curve::Line(_)) {
            continue;
        }
        let range = scx_curve::circle_gap::conic_range(curve, *interval, p, dir)?;
        let acc = e.accuracy().map_or(0., |a| a.acc.length().mm());
        // Each extreme is bracketed by an outer bound and a value
        // reached on this trim. Never step across an undecided one.
        for (lo, hi) in [
            (range.holds.lo, range.reached[0].hi),
            (range.reached[1].lo, range.holds.hi),
        ] {
            if hi < -acc {
                continue;
            }
            if lo <= acc {
                return None;
            }
            room = room.min(lo - acc);
        }
    }
    let step = room * 0.5;
    if step <= 2. * band {
        return None;
    }
    Some(target.transformed(&Affine::translation(dir * step)).ok()?.0)
}

/// How often the edges cross the plane through `p`: the corners of the section there. No vertex
/// lies on the plane.
fn crossed(
    b: &Brep,
    p: scx_num::vector3d::Point3,
    n: scx_num::vector3d::Vec3,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<usize> {
    let mut count = 0;
    for e in b.edges() {
        tick()?;
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        let above = |v: scx_brep::Vertex<'_>| flat::travel(v.point(), p, n) > 0.;
        if above(e.start()) != above(e.end()) {
            count += 1;
        } else if !matches!(curve, scx_curve::Curve::Line(_)) {
            let held = scx_curve::circle_gap::conic_range(curve, *interval, p, n)?.holds;
            count += 2 * usize::from(held.lo < 0. && held.hi > 0.);
        }
    }
    Some(count)
}

/// Whether `curve` may meet the plane within `band` of its end at `q`: the heights of
/// that much of it are enclosed, and one of them may be nought.
fn near_end(
    curve: &scx_curve::Curve,
    t: scx_num::extent1d::Extent1d,
    q: scx_num::vector3d::Point3,
    (p, n): (scx_num::vector3d::Point3, scx_num::vector3d::Vec3),
    band: f64,
    acc: f64,
) -> Option<bool> {
    let least = match curve {
        scx_curve::Curve::Circle(c) => c.radius().mm(),
        scx_curve::Curve::Ellipse(e) => e.semi_x().mm().min(e.semi_y().mm()),
        _ => return None,
    };
    // At least `band` of length, or all of the edge.
    let step = (band / least).min(t.max() - t.min());
    let [a, z] = [t.min(), t.max()].map(|s| curve.point(s).distance(q));
    let piece = if a <= z {
        scx_num::extent1d::Extent1d::new(t.min(), t.min() + step)?
    } else {
        scx_num::extent1d::Extent1d::new(t.max() - step, t.max())?
    };
    let held = scx_curve::circle_gap::conic_range(curve, piece, p, n)?.holds;
    Some(held.lo <= acc && held.hi >= -acc)
}

pub(super) fn recut(
    stock: Done<Moved>,
    id: FaceId,
    target: &Surface,
    behind: bool,
    request: Option<Request<'_>>,
    cx: &mut Cx<'_>,
    mut budget: scx_brep::op::StepBudget,
) -> Result<Option<Done<Moved>>, OffsetError> {
    let Some(inside) = scan(cx, &mut budget, |tick| {
        interior(&stock.body, target, behind, tick)
    })?
    else {
        return section(
            stock,
            id,
            target,
            behind,
            request.map(|r| (r, None)),
            cx,
            budget,
        );
    };
    let Some(cut) = cx.metered(&mut budget, |cx| {
        section(stock, id, &inside, behind, None, cx, cx.budget())
    })?
    else {
        return Ok(None);
    };
    let kept = cut.changes.faces.kept(id);
    let [piece] = kept.as_slice() else {
        return Err(topology(&[id]));
    };
    let restored = stage(
        cx,
        &mut budget,
        |cx| {
            scx_local::replace_faces(&cut.body, &[(*piece, target.clone())], cx)
                .map(Done::kind)
                .map_err(|e| match e {
                    scx_local::LocalError::Stopped => OffsetError::Stopped,
                    other => OffsetError::Local(other),
                })
        },
        |v| Some(&v.report),
    )?;
    let mut made = cut.then(restored);
    if let Some(request) = request {
        made = support_chart(made, id, request, cx, &mut budget)?;
    }
    cx.metered(&mut budget, |cx| {
        crate::join::gate_moved(&mut made.body, cx)
    })?;
    made.report = Report {
        work: budget.used(),
        ..made.report
    };
    Ok(Some(made))
}
