// Written for solidcorex. Apache-2.0.

//! The round of a ball's rim circle after the round of another rim of the same ball has run
//! over it (issue 2585): the same body as both rounds asked together.
//!
//! Two plane faces cut a ball and their rim circles touch, or pass close by each other. The
//! round of the one takes a piece of the other's circle away: what is left of that circle ends
//! at both sides on the first round, a torus. The ball rolling along what is left would have to
//! roll on over that torus, whose edge with the plane nobody asked for.
//!
//! **What is built.** The body less what the round takes off the whole circle. That is what
//! both rounds asked together are ([`crate::crease::rings`], row `PF6404`, decision D97): the
//! part less the one circle's region, less the other's. Taking the regions away in turn, in
//! either order, is the same difference, so the rounds meet in the same sharp line. The region
//! is the ball cut by the rim's plane, less itself with that rim rounded ([`taken_off`], as for
//! a cone's rim in [`crate::cone_flat`]).
//!
//! **When** ([`plan`]). Decided up front from the surfaces: every pick is an arc between a plane
//! face and one ball, the part inside the ball, at one radius and convex; each loop of a plane
//! face that holds a pick is made of picked arcs of its one circle and, at one place or more, of
//! edges to a round of the same ball ([`rounds_a_rim`]): a torus about an axis through the
//! ball's centre, that holds the part and touches the ball from inside and a plane face square to
//! that axis. Where two picked arcs join, nothing else ends but the ball's own seam or another rim
//! of the ball that touches there ([`rims_touch`]). The region is made on the circle the ball and
//! the plane have in common, so every picked arc is shown to lie on that circle within the zone,
//! all differences of the two taken together ([`off_circle`]); where that is not sure, nothing is
//! built here.
//!
//! **Work.** All of it is on the caller's one balance: each edge, use and face looked at, found
//! or not, and each step on what the ones before it left, a route given up included.
//!
//! **Not taken here**, and blended or refused as before: a chamfer, a circle of which an arc is
//! not picked or that still has a straight edge to another face, a round that does not fit the
//! ball, and one whose region would change a face that is neither beside the picks nor beside
//! the rounds they end on.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::error::ErrorKind;
use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Changes, EdgeId, EdgeShape, Entity, FaceId, FaceSide, Origin};
use scx_curve::{Circle, Curve};
use scx_make::sphere;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Sphere, Surface, Torus};

use crate::balance::{Share, noted, on_balance};
use crate::cone_flat::{Region, runs_beside, taken_off};
use crate::corner::BlendOptions;
use crate::crease::{CreaseError, Nets, half_of, rims_touch, unit};
use crate::insert::{reported, retold};
use crate::keep_features::operand_origins;
use crate::plan::convex;
use crate::touching_faces::outward;
use crate::{BlendAsk, Blended, InsertError, MadeFace, PlanError, Size};

/// A rim circle of a ball, asked whole as far as it is left.
struct Rim {
    /// The ball's frame, radius and centre.
    ball: Sphere,
    /// The plane face, its unit normal out of the part and a point of it.
    top: FaceId,
    out: Vec3,
    at: Point3,
    edges: BTreeSet<EdgeId>,
    round: f64,
    ask: usize,
    /// The faces the region may change: those beside the picks and beside the rounds they end on.
    may: BTreeSet<FaceId>,
}

fn surface(body: &Brep, f: FaceId) -> Option<&Surface> {
    body.face(f).map(scx_brep::Face::surface)
}

/// `n` things looked at: charged, and the stop polled.
fn pay(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), PlanError> {
    stop.check()?;
    Ok(budget.charge(u64::try_from(n).unwrap_or(u64::MAX))?)
}

/// The faces of `e`'s fins, each paid for.
fn beside(
    body: &Brep,
    e: EdgeId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, PlanError> {
    let mut faces = Vec::new();
    for fin in body.edge(e).iter().flat_map(|e| e.fins()) {
        pay(1, budget, stop)?;
        faces.push(fin.face);
    }
    Ok(faces)
}

/// Whether two balls are one within `zone`: no point of the one is farther from the other than their
/// centres are apart and their radii differ, together.
fn one(a: &Sphere, b: &Sphere, zone: f64) -> bool {
    let apart = a.frame().origin().distance(b.frame().origin());
    apart + (a.radius().mm() - b.radius().mm()).abs() <= zone
}

/// How far a point of `c` can be from the circle about `foot` square to the unit `axis` of radius
/// `radius`, at the most: the centres' distance, the radii's difference and what the tilt between their
/// planes moves a point at that radius.
fn off_circle(c: &Circle, foot: Point3, axis: Vec3, radius: f64) -> f64 {
    let n = Vec3::from(c.frame().z());
    let tilt = (n - axis).length().min((n + axis).length());
    let r = c.radius().mm();
    c.frame().origin().distance(foot) + (r - radius).abs() + r * tilt
}

/// Whether the plane through `at` with the unit normal `out` out of the part ends the part on the tube
/// of `t`: square to its axis, its tube's radius out from the tube's middle, within `zone` together.
fn ends_tube(t: &Torus, (at, out): (Point3, Vec3), zone: f64) -> bool {
    let z = Vec3::from(t.frame().z());
    let tilt = (z - out).length().min((z + out).length());
    let rise = (at - t.frame().origin()).dot(out);
    t.major().mm() * tilt + (rise - t.minor().mm()).abs() <= zone
}

/// The faces round the face `f` where it is the round of a rim of `ball`: a torus about an axis through
/// the ball's centre whose tube holds the part and touches the ball from inside, beside that ball and a
/// plane face its tube ends on, each within `zone`. `None` for any other face, a torus that touches the
/// ball and rounds no rim of it among them.
fn rounds_a_rim(
    body: &Brep,
    f: FaceId,
    ball: &Sphere,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<BTreeSet<FaceId>>, PlanError> {
    pay(1, budget, stop)?;
    let Some(face) = body.face(f) else {
        return Ok(None);
    };
    let Surface::Torus(t) = face.surface() else {
        return Ok(None);
    };
    // the part is inside the tube where the side its normal points to is not solid
    if face.shell(FaceSide::Front).region().is_solid() != (t.sense() == Sense::Reversed) {
        return Ok(None);
    }
    let w = t.frame().origin() - ball.frame().origin();
    let z = Vec3::from(t.frame().z());
    let up = w.dot(z);
    let deep = fmath::hypot(up, t.major().mm());
    let touch = (deep + t.minor().mm() - ball.radius().mm()).abs();
    if (w - z * up).length() + touch > zone {
        return Ok(None);
    }
    let mut round = BTreeSet::new();
    for u in face.uses() {
        pay(1, budget, stop)?;
        round.extend(beside(body, u.record().edge, budget, stop)?);
    }
    let (mut on_ball, mut on_flat) = (false, false);
    for g in &round {
        pay(1, budget, stop)?;
        match surface(body, *g) {
            Some(Surface::Sphere(s)) => on_ball |= one(s, ball, zone),
            Some(Surface::Plane(_)) => {
                let flat = body.face(*g).and_then(scx_brep::Face::outward_flat);
                on_flat |= flat.is_some_and(|flat| ends_tube(t, flat, zone));
            }
            _ => {}
        }
    }
    Ok((on_ball && on_flat).then_some(round))
}

/// The picks of `asks` by their plane face; `None` where one is not a circular round of an arc
/// between a plane and a ball that holds the part.
fn picks(
    body: &Brep,
    asks: &[BlendAsk],
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Rim>>, PlanError> {
    let mut rims: Vec<Rim> = Vec::new();
    let mut by_top: BTreeMap<FaceId, usize> = BTreeMap::new();
    for (ask, a) in asks.iter().enumerate() {
        pay(1, budget, stop)?;
        let (Size::Radius(r), Section::Circle) = (&a.size, a.section) else {
            return Ok(None);
        };
        let round = r.mm();
        if !(round > 0.0 && round.is_finite()) {
            return Ok(None);
        }
        for &e in &a.edges {
            pay(1, budget, stop)?;
            let Some(EdgeShape::Curve {
                curve: Curve::Circle(_),
                ..
            }) = body.edge(e).map(scx_brep::Edge::shape)
            else {
                return Ok(None);
            };
            let [f, g] = beside(body, e, budget, stop)?[..] else {
                return Ok(None);
            };
            let (top, wall, ball) = match (surface(body, f), surface(body, g)) {
                (Some(Surface::Plane(_)), Some(Surface::Sphere(s))) => (f, g, *s),
                (Some(Surface::Sphere(s)), Some(Surface::Plane(_))) => (g, f, *s),
                _ => return Ok(None),
            };
            // the part is inside the ball where the side its normal points to is not solid
            let front = body
                .face(wall)
                .map(|w| w.shell(FaceSide::Front).region().is_solid());
            if front != Some(ball.sense() == Sense::Reversed) {
                return Ok(None);
            }
            let known = by_top.get(&top).and_then(|k| rims.get_mut(*k));
            if let Some(x) = known {
                if x.ask != ask || !one(&x.ball, &ball, zone) || !x.edges.insert(e) {
                    return Ok(None);
                }
                x.may.insert(wall);
            } else {
                by_top.insert(top, rims.len());
                rims.push(Rim {
                    ball,
                    top,
                    out: Vec3::ZERO,
                    at: Point3::new(0.0, 0.0, 0.0),
                    edges: BTreeSet::from([e]),
                    round,
                    ask,
                    may: BTreeSet::from([top, wall]),
                });
            }
        }
    }
    Ok(Some(rims))
}

/// The edges other than `rim`'s picks of the one loop of its plane face that holds them all; `None`
/// where no one loop does.
fn unpicked(
    body: &Brep,
    rim: &Rim,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<BTreeSet<EdgeId>>, PlanError> {
    let mut held = None;
    for l in body.face(rim.top).iter().flat_map(|f| f.loops()) {
        let (mut rest, mut found) = (BTreeSet::new(), BTreeSet::new());
        for u in l.uses() {
            pay(1, budget, stop)?;
            let e = u.record().edge;
            if rim.edges.contains(&e) {
                found.insert(e);
            } else {
                rest.insert(e);
            }
        }
        if found.is_empty() {
            continue;
        }
        if held.is_some() || found.len() != rim.edges.len() {
            return Ok(None);
        }
        held = Some(rest);
    }
    Ok(held)
}

/// Whether the loop of `rim`'s plane face that holds its picks is made of them and of edges to
/// rounds of the same ball, each noted in `rim.may` with the faces beside it; with it whether
/// there is such an edge. `None` where it is made of anything else.
fn left_of(
    body: &Brep,
    rim: &mut Rim,
    nets: &Nets,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<bool>, PlanError> {
    let Some(rest) = unpicked(body, rim, budget, stop)? else {
        return Ok(None);
    };
    // each round once, however many edges it has on the plane
    let mut rounds = BTreeSet::new();
    for &e in &rest {
        let mut faces = beside(body, e, budget, stop)?.into_iter();
        let Some(round) = faces.find(|f| *f != rim.top) else {
            return Ok(None);
        };
        if !rounds.insert(round) {
            continue;
        }
        match rounds_a_rim(body, round, &rim.ball, zone, budget, stop)? {
            Some(around) => rim.may.extend(around),
            None => return Ok(None),
        }
    }
    // where two arcs join, nothing ends but the ball's own seam or a rim that touches there
    let mut seen = BTreeSet::new();
    for &e in &rim.edges {
        for v in body.edge(e).iter().flat_map(|e| e.ends()) {
            pay(1, budget, stop)?;
            if !seen.insert(v) {
                continue;
            }
            let (mut met, mut ends, mut others) = (false, 0, 0);
            for x in body.vertex(v).iter().flat_map(|v| v.edges()) {
                pay(1, budget, stop)?;
                ends += 1;
                if rest.contains(&x.id()) {
                    met = true;
                    break;
                }
                if rim.edges.contains(&x.id()) {
                    continue;
                }
                let seam = beside(body, x.id(), budget, stop)?.into_iter().all(|f| {
                    matches!(surface(body, f), Some(Surface::Sphere(s)) if one(s, &rim.ball, zone))
                });
                others += usize::from(!seam);
            }
            if met || others == 0 {
                continue;
            }
            // the rim that touches here ends twice at the most, as one closed edge or as two arcs
            if others > 2 {
                return Ok(None);
            }
            // its reading of the same edges and their faces
            pay(3 * ends, budget, stop)?;
            let Some(two) = rims_touch(body, nets, v, zone) else {
                return Ok(None);
            };
            rim.may.extend(two);
        }
    }
    Ok(Some(!rest.is_empty()))
}

/// Whether every pick of `rim` lies on the circle its ball and its plane have in common, within `zone`
/// all along.
fn on_circle(
    body: &Brep,
    rim: &Rim,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, PlanError> {
    let centre = rim.ball.frame().origin();
    let (r, h) = (rim.ball.radius().mm(), (rim.at - centre).dot(rim.out));
    let radius = ((r - h) * (r + h)).sqrt();
    let foot = centre + rim.out * h;
    for &e in &rim.edges {
        pay(1, budget, stop)?;
        let Some(EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        }) = body.edge(e).map(scx_brep::Edge::shape)
        else {
            return Ok(false);
        };
        // (a plane that misses the ball has no such circle, and no number is within the zone)
        let near = off_circle(c, foot, rim.out, radius) <= zone;
        if !near {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The rims `asks` picks, where the rounds of other rims have run over at least one of them
/// (module docs); `None` anywhere else.
///
/// # Errors
///
/// A spent budget or a stop.
fn plan(
    body: &Brep,
    asks: &[BlendAsk],
    acc: Accuracy,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Rim>>, PlanError> {
    let zone = body.resolution().zone().mm();
    let Some(mut rims) = picks(body, asks, zone, budget, stop)? else {
        return Ok(None);
    };
    let nets = Nets::new(false);
    let mut any = false;
    for rim in &mut rims {
        match left_of(body, rim, &nets, zone, budget, stop)? {
            Some(met) => any |= met,
            None => return Ok(None),
        }
    }
    if !any {
        return Ok(None);
    }
    for rim in &mut rims {
        let Some((plane, out)) = outward(body, rim.top, acc, budget, stop)? else {
            return Ok(None);
        };
        (rim.out, rim.at) = (out, plane.frame().origin());
        if !on_circle(body, rim, zone, budget, stop)? {
            return Ok(None);
        }
        for &e in &rim.edges {
            if !convex(body, e, rim.round, budget, stop)? {
                return Ok(None);
            }
        }
    }
    Ok(Some(rims))
}

/// The ball cut by `rim`'s plane, its poles on the rim's axis, and the rim's edges on it.
fn cap(
    rim: &Rim,
    chain: usize,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<(Brep, Vec<EdgeId>), InsertError> {
    let crease = |cause| InsertError::Crease { chain, cause };
    let centre = rim.ball.frame().origin();
    // the ball's own seam direction, or its pole where the rim's axis is along that
    let [x, z] = [rim.ball.frame().x(), rim.ball.frame().z()].map(Vec3::from);
    let along = [x, z]
        .map(|d| d - rim.out * d.dot(rim.out))
        .into_iter()
        .max_by(|a, b| a.length().total_cmp(&b.length()))
        .and_then(unit)
        .ok_or_else(|| crease(CreaseError::NoRound))?;
    let frame = Frame::new(centre, rim.out, along).ok_or_else(|| crease(CreaseError::NoRound))?;
    let ball = on_balance(
        budget,
        cx,
        |cx| sphere(&frame, rim.ball.radius(), cx),
        |_| 0,
    )?
    .map_err(|e| crease(CreaseError::Make(e)))?
    .body;
    let foot = centre + rim.out * (rim.at - centre).dot(rim.out);
    let big = 4.0 * rim.ball.radius().mm();
    // the half space notes its work in the scratch, the cut states its own in the report alone
    let (cut, _) = on_balance(
        budget,
        cx,
        |cx| {
            let before = cx.scratch.charged();
            let cut = half_of(&ball, foot, -rim.out, along, big, cx);
            (cut, cx.scratch.charged().saturating_sub(before))
        },
        |(cut, inside)| inside + cut.as_ref().map_or(0, |c| c.report.work),
    )?;
    let cut = cut.map_err(crease)?.body;
    let mut edges = Vec::new();
    for e in cut.edges() {
        spend(1, budget, cx)?;
        if e.fins()
            .any(|f| matches!(surface(&cut, f.face), Some(Surface::Plane(_))))
        {
            edges.push(e.id());
        }
    }
    Ok((cut, edges))
}

/// Whether an error is no answer about the shape: a spent budget, a stop or a defect.
const fn ends(kind: ErrorKind) -> bool {
    matches!(
        kind,
        ErrorKind::Exhausted | ErrorKind::Cancelled | ErrorKind::Defect
    )
}

/// What `rim`'s round takes off the ball; `None` where it does not fit it.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
fn region(
    rim: &Rim,
    chain: usize,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Region>, InsertError> {
    let made = cap(rim, chain, budget, cx).and_then(|(whole, edges)| {
        let on = (Share::One, &mut *budget);
        taken_off(&whole, edges, rim.round, chain, on, cx)
    });
    match made {
        Ok(r) => Ok(Some(r)),
        Err(e) if ends(e.kind()) => Err(e),
        Err(_) => Ok(None),
    }
}

/// Whether `changes` changed a face of `body` outside `may`, or left a face of a region that is
/// not its round.
fn strayed(body: &Brep, may: &BTreeSet<FaceId>, changes: &Changes) -> bool {
    let faces = &changes.faces;
    faces
        .created
        .iter()
        .any(|(_, os)| os.as_slice().iter().all(|o| *o == Origin::Free))
        || (faces.replaced.iter().map(|(f, _)| *f))
            .chain(faces.removed.iter().copied())
            .any(|f| body.face(f).is_some() && !may.contains(&f))
}

/// How many faces `changes` tells of.
const fn told(changes: &Changes) -> usize {
    let faces = &changes.faces;
    faces.created.len() + faces.replaced.len() + faces.removed.len()
}

/// `asks` blended where they round rims of a ball that the rounds of other rims have run over
/// (module docs); `None`, nothing built, anywhere else and where a setback or a swept turn is
/// asked. All it does is charged to `budget`, which the report states, built or not, and noted in
/// the scratch.
///
/// # Errors
///
/// A spent budget, a stop or a defect.
// perf: issue 2585: one round on a plain ball and three Booleans a rim, on picks that end on
// another rim's round only; elsewhere one look at the picks' surfaces and their loops. Where a
// region does not fit or would change another face, that work is spent and the caller's own route
// says why it refuses
pub(crate) fn first(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Blended>, InsertError> {
    if !opts.setbacks.is_empty() || opts.any_swept() {
        return Ok(None);
    }
    let Some(acc) = Accuracy::new(cx.doc.resolution().approx()) else {
        return Ok(None);
    };
    let planned = noted(budget, cx, |budget, cx| {
        plan(body, asks, acc, budget, cx.stop)
    });
    let Some(rims) = planned.map_err(InsertError::Plan)? else {
        return Ok(None);
    };
    // the body so far with its changes from `body` and what the cuts said; none before the first
    let mut at: Option<(Brep, Changes)> = None;
    let mut said = Report::empty(0);
    let mut may = BTreeSet::new();
    let mut blends = Vec::with_capacity(rims.len());
    for rim in &rims {
        may.extend(rim.may.iter().copied());
    }
    for (chain, rim) in rims.iter().enumerate() {
        let Some(region) = region(rim, chain, budget, cx)? else {
            return Ok(None);
        };
        let on = at.as_ref().map_or(body, |(at, _)| at);
        let cut = on_balance(
            budget,
            cx,
            |cx| boolean(on, &region.body, BooleanOp::Subtract, cx),
            |cut| cut.as_ref().map_or(0, |cut| cut.report.work),
        )?;
        let cut = match cut {
            Ok(cut) => cut,
            Err(e) if ends(BooleanError::kind(&e)) => {
                return Err(InsertError::Crease {
                    chain,
                    cause: CreaseError::Boolean(e),
                });
            }
            Err(_) => return Ok(None),
        };
        #[cfg(test)]
        tests::cut_made(cx.stop);
        spend(told(&cut.changes) + rim.edges.len(), budget, cx)?;
        let mapped = operand_origins(cut.changes, |e| match e {
            Entity::Face(f) if f == region.round => {
                rim.edges.iter().map(|e| Origin::Edge(*e)).collect()
            }
            _ => vec![Origin::Free],
        });
        // what the cuts before said, on what this one made of it
        said = retold(said, on, &mapped, &cut.body);
        said.extend(cut.report.kind());
        let changes = match at.take() {
            None => mapped,
            Some((_, before)) => before.then(mapped, &cut.body, |o| o),
        };
        spend(told(&changes), budget, cx)?;
        if strayed(body, &may, &changes) {
            return Ok(None);
        }
        at = Some((cut.body, changes));
        blends.push(region.blend);
    }
    let Some((at, changes)) = at else {
        return Ok(None);
    };
    // the faces made of each pick
    let mut of: BTreeMap<EdgeId, Vec<FaceId>> = BTreeMap::new();
    for (f, os) in &changes.faces.created {
        spend(1 + os.as_slice().len(), budget, cx)?;
        let mut picked = false;
        for o in os.as_slice() {
            if let Origin::Edge(e) = o {
                of.entry(*e).or_default().push(*f);
                picked = true;
            }
        }
        // its box below may be read from its edges the first time
        if picked {
            for _ in at.face(*f).iter().flat_map(|f| f.uses()) {
                spend(1, budget, cx)?;
            }
        }
    }
    let mut made = Vec::new();
    for (chain, (rim, blend)) in rims.iter().zip(&blends).enumerate() {
        for &edge in &rim.edges {
            let mut any = false;
            for &face in of.get(&edge).into_iter().flatten() {
                spend(1, budget, cx)?;
                if runs_beside(body, &at, edge, face) {
                    any = true;
                    made.push(MadeFace {
                        face,
                        edge,
                        chain,
                        ask: rim.ask,
                        blend: blend.clone(),
                    });
                }
            }
            // a pick that leaves no face of its own is not this case
            if !any {
                return Ok(None);
            }
        }
    }
    noted(budget, cx, |budget, cx| {
        crate::room::room(&at, &changes, &made, &[], budget, cx)
    })?;
    // the last body's own records say what is sampled on it; a raise is told once, on that body
    said.work = 0;
    let said = retold(said, &at, &Changes::default(), &at);
    let report = reported(&at, budget.used()).then(said);
    Ok(Some(Blended::new(
        Done::new(at, changes, report),
        made,
        Vec::new(),
    )))
}

/// [`pay`] past the plan, noted in the scratch.
fn spend(n: usize, budget: &mut Budget, cx: &mut Cx<'_>) -> Result<(), InsertError> {
    noted(budget, cx, |budget, cx| pay(n, budget, cx.stop)).map_err(InsertError::Plan)
}

#[cfg(test)]
mod tests;
