// Written for solidcorex. Apache-2.0.
//! Two shells that stood clear and come to touch as faces move (row `PF9487`): a hollow whose corner
//! reaches a pocket's corner, edge or side, at a point.
//!
//! The topology does not change, so the move leaves two shells within the resolution of each other
//! with nothing that joins them, which is no solid ([`Finding::ShellsTouch`]). Corner on corner the two
//! are made one vertex: the body touches itself at a point, as asked, and says so (`Pinched`). On an edge
//! or inside a face there is no vertex to share: refused by name, with what of the input meets, as the
//! line two hollows meet along is (row `PF9302`). What touches is the full check's own question
//! ([`scx_check::faces_touch_pairs`]), whatever the surfaces.

use std::collections::BTreeMap;

use scx_bodyq::BodyqError;
use scx_brep::need::reach;
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Edge, EdgeShape, Entity, Face, FaceId, FaceSide, Origin, Use, VertexId};
use scx_check::{CheckError, Finding};
use scx_curve::{Curve, CurveError};
use scx_local::{FanRefusal, LocalError, LocalRefusal};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::tol::zone_reach_3d;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::{OffsetError, OffsetUnsupported, TopologyCause};

mod covered;
#[cfg(test)]
mod tests;

use covered::Now;

/// Whether `a` and `b` bound no shell in common.
fn of_two_shells(a: Face<'_>, b: Face<'_>) -> bool {
    let of = |f: Face<'_>| [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s).id());
    let other = of(b);
    of(a).iter().all(|s| !other.contains(s))
}

/// A stored vector as the intervals of its own numbers.
fn exact(v: Vec3) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
}

/// From `o` to `p`, which is known to `rounding` in each coordinate.
fn way(o: Point3, p: Point3, rounding: f64) -> Vec3<Ivl> {
    let by = |p: f64, o: f64| Ivl::difference(p, o) + Ivl::new(-rounding, rounding);
    Vec3::new(by(p.x, o.x), by(p.y, o.y), by(p.z, o.z))
}

fn length(v: Vec3<Ivl>) -> Ivl {
    (v.x.square() + v.y.square() + v.z.square()).sqrt()
}

/// The normal of the plane that `f`'s stored x and `y = z × x` span: off its stored z by the rounding of the two, which
/// an origin far away makes a length of.
fn normal(f: &Frame) -> Vec3<Ivl> {
    let [x, z] = [f.x(), f.z()].map(|u| exact(u.as_vec()));
    x.cross(z.cross(x))
}

/// More than any rounding of a unit frame makes of a length, as a part of it.
const FRAME: f64 = 64. * f64::EPSILON;

/// How far a point, given to a rounding in each coordinate, is past a flat, a cylinder or a ball, outward from its axis
/// or centre, or along the flat's normal, enclosed from the stored numbers: a function whose value at no point of a segment is more
/// than at both its ends, and that grows no faster than the way gone.
fn past(surface: &Surface) -> Option<impl Fn(Point3, f64) -> Ivl> {
    let (o, axis, r) = match surface {
        Surface::Plane(s) => (s.frame().origin(), normal(s.frame()), None),
        Surface::Cylinder(s) => {
            let f = s.frame();
            let axis = exact(f.z().as_vec());
            (f.origin(), axis, Some(s.radius().mm()))
        }
        Surface::Sphere(s) => {
            let none = exact(Vec3::ZERO);
            (s.frame().origin(), none, Some(s.radius().mm()))
        }
        _ => return None,
    };
    let ball = matches!(surface, Surface::Sphere(_));
    Some(move |p: Point3, rounding: f64| {
        let v = way(o, p, rounding);
        let Some(r) = r else {
            return v.dot(axis);
        };
        let off = if ball {
            length(v)
        } else {
            length(v.cross(axis)) / length(axis)
        };
        off - Ivl::new(r * (1. - FRAME), r * (1. + FRAME))
    })
}

/// [`largest_on`] for a caller that has paid for the rim.
fn largest(g: Face<'_>, flat: bool, past: impl Fn(Point3, f64) -> Ivl) -> Option<f64> {
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    largest_on(g, flat, past, budget, stop).ok().flatten()
}

/// No less than the largest `past` of the face `g`, or none for a face that need not lie in the hull of its edges.
/// Each use of its rim costs a unit, and an edge of many pieces what each piece does ([`Curve::walk_hull`]), before it is read.
fn largest_on(
    g: Face<'_>,
    flat: bool,
    past: impl Fn(Point3, f64) -> Ivl,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, OffsetError> {
    let ruled = matches!(
        g.surface(),
        Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
    );
    let mut far = f64::NEG_INFINITY;
    if !flat && !ruled {
        return Ok(None);
    }
    for u in g.uses() {
        step(budget, stop, 1)?;
        far = far.max(past(u.start().point(), 0.).hi);
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            continue;
        };
        let mut reaches = |hull: &[Point3], rounding: f64| {
            let of = |p: &Point3| past(*p, rounding).hi;
            far = hull.iter().map(of).fold(far, f64::max);
            true
        };
        let (a, b) = (interval.min(), interval.max());
        let held = match curve {
            Curve::Circle(c) => {
                let r = Ivl::from(c.radius().mm() * (1. + FRAME));
                far = far.max((past(c.frame().origin(), 0.) + r).hi);
                true
            }
            // (its two ends: the use's unit has paid)
            Curve::Line(_) => (curve.hull_points(a, b)).is_some_and(|(p, r)| reaches(&p, r)),
            _ => {
                let walked = curve.walk_hull(a, b, budget, stop, reaches);
                walked.map_err(|e| match e {
                    CurveError::Stopped => OffsetError::Stopped,
                    _ => OffsetError::Exhausted,
                })? == Some(true)
            }
        };
        if !held {
            return Ok(None);
        }
    }
    Ok(far.is_finite().then_some(far))
}

/// How far the records of `f`'s rim and its own may stand off, a unit for each use before it is read.
fn rim_reach(
    f: Face<'_>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, OffsetError> {
    let mut far = f.accuracy().map_or(0., |a| a.length().mm());
    for u in f.uses() {
        step(budget, stop, 1)?;
        let e = u.edge();
        for a in [e.start().accuracy(), e.end().accuracy(), e.accuracy()] {
            far = far.max(reach(a, res));
        }
    }
    Ok(far)
}

/// How far the farthest corner of `body`'s box is from the origin, by its largest coordinate.
fn size(body: &Brep) -> f64 {
    body.bounding_box().map_or(f64::INFINITY, |b| {
        let of = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
        [b.min(), b.max()].map(of).into_iter().fold(0., f64::max)
    })
}

/// Whether the edges of one of the two faces show it to stand clear of the other's whole surface: to one side of its
/// plane, or inside its cylinder or ball, by four times what the check allows the two at most. `rim` is the farther
/// [`rim_reach`] of the two.
fn plainly_clear(
    size: f64,
    rim: f64,
    [f, g]: [Face<'_>; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let allowed = zone_reach_3d(Length::from_mm(rim), size).mm();
    for (f, g) in [(f, g), (g, f)] {
        let Some(past) = past(f.surface()) else {
            continue;
        };
        let both = [1., -1.];
        let signs = if matches!(f.surface(), Surface::Plane(_)) {
            &both[..]
        } else {
            &both[..1]
        };
        for &sign in signs {
            let off = |p, r| Ivl::from(sign) * past(p, r);
            let far = largest_on(g, false, off, budget, stop)?;
            if far.is_some_and(|far| far < -4. * allowed) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// `n` units more of `budget`, and a look at `stop`. A limit within the `n` is passed by one unit, however
/// many are asked for at once.
fn step(budget: &mut Budget, stop: &Stop, n: usize) -> Result<(), OffsetError> {
    stop.check().map_err(|_| OffsetError::Stopped)?;
    let n = u64::try_from(n).map_err(|_| OffsetError::Exhausted)?;
    let past = budget.remaining().saturating_add(1);
    budget
        .charge(n.min(past))
        .map_err(|_| OffsetError::Exhausted)
}

/// The number of uses of `face`.
fn count(body: &Brep, face: FaceId) -> usize {
    body.face(face).map_or(0, |f| f.uses().count())
}

/// The touches among `pairs` of faces of `body`, and whether one was left undecided.
fn touches(
    body: &Brep,
    pairs: &[(FaceId, FaceId)],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Finding>, bool), OffsetError> {
    let found = scx_check::faces_touch_pairs(body, pairs, budget, stop);
    let (list, open) = found.map_err(|e| match e {
        CheckError::Cancelled => OffsetError::Stopped,
        _ => OffsetError::Exhausted,
    })?;
    // nothing is decided or owed on what the caller's budget cut short
    if open.iter().any(scx_check::Undecided::ran_short) {
        return Err(OffsetError::Exhausted);
    }
    // whatever left it: a meet that could not be read, or a crossing, leaves the touch open too
    Ok((list, !open.is_empty()))
}

/// How far `p` is from the edge `e`; nothing for one that is a point.
fn from_edge(e: Edge<'_>, p: Point3) -> Option<f64> {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return None;
    };
    let on = curve.invert(p, Some(interval)).ok()?;
    Some(curve.foot_within(interval, p, on).distance)
}

/// What of `face` holds all of `places`, within `reach`: a corner, else an edge, else the face.
fn at(body: &Brep, face: FaceId, places: &[Point3], reach: f64) -> Entity {
    let Some(f) = body.face(face) else {
        return Entity::Face(face);
    };
    let corner = |u: Use<'_>| {
        let v = u.start();
        let held = places.iter().all(|p| v.point().distance(*p) <= reach);
        held.then(|| Entity::Vertex(v.id()))
    };
    let edge = |u: Use<'_>| {
        let near = |p: &Point3| from_edge(u.edge(), *p).is_some_and(|d| d <= reach);
        places.iter().all(near).then(|| Entity::Edge(u.edge().id()))
    };
    (f.uses().find_map(corner))
        .or_else(|| f.uses().find_map(edge))
        .unwrap_or(Entity::Face(face))
}

/// A touch of faces `faces` of two shells.
struct Touch {
    faces: [FaceId; 2],
    /// The check's witness, then the places the touch ends at ([`ends`]).
    places: Vec<Point3>,
    /// How far round a place is there.
    reach: f64,
}

impl Touch {
    /// The largest distance from the witness to another place of the touch: none for a point.
    fn wide(&self) -> f64 {
        let from = |w: Point3| self.places.iter().map(move |p| p.distance(w));
        let far = (self.places.first()).map_or(0., |&w| from(w).fold(0., f64::max));
        if far > self.reach { far } else { 0. }
    }
}

/// The ends of the line edge `e`.
fn line(e: Edge<'_>) -> Option<[Point3; 2]> {
    match e.shape() {
        EdgeShape::Curve {
            curve: curve @ Curve::Line(_),
            interval,
        } => Some([interval.min(), interval.max()].map(|t| curve.point(t))),
        _ => None,
    }
}

/// Where the segments `s` and `r` come nearest, as a part of `s`, if that is within `reach` and they are not parallel.
fn crossing([a, b]: [Point3; 2], [p, q]: [Point3; 2], reach: f64) -> Option<f64> {
    let (u, v, w) = (b - a, q - p, p - a);
    let n = u.cross(v);
    let nn = n.dot(n);
    if nn <= 1e-20 * u.dot(u) * v.dot(v) {
        return None;
    }
    let (t, k) = (w.cross(v).dot(n) / nn, w.cross(u).dot(n) / nn);
    let (t, k) = (t.clamp(0., 1.), k.clamp(0., 1.));
    ((a + u * t).distance(p + v * k) <= reach).then_some(t)
}

/// The places where the touch of `faces` ends: the corners of each on the other within `reach`, and where their
/// straight edges cross. Two flat faces with straight edges touch nowhere outside the hull of these.
fn ends(
    body: &Brep,
    faces: [FaceId; 2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Point3>, OffsetError> {
    let mut all = Vec::new();
    for [f, g] in [faces, [faces[1], faces[0]]] {
        let corners = body.face(f).into_iter().flat_map(Face::uses);
        for p in corners.map(|u| u.start().point()) {
            step(budget, stop, 1)?;
            if let Held::On(_) = on_face(body, g, p, reach, budget, stop)? {
                all.push(p);
            }
        }
    }
    let lines = |f: FaceId| -> Vec<[Point3; 2]> {
        let uses = body.face(f).into_iter().flat_map(Face::uses);
        uses.filter_map(|u| line(u.edge())).collect()
    };
    let [one, other] = faces.map(lines);
    for &s in &one {
        for &r in &other {
            step(budget, stop, 1)?;
            all.extend(crossing(s, r, reach).map(|t| s[0].lerp(s[1], t)));
        }
    }
    Ok(all)
}

/// What is known of a point and a face.
#[derive(Clone, Copy)]
enum Held {
    /// The face holds it, its foot there.
    On(Point3),
    Off,
    /// Its foot is not found.
    Open,
}

/// Whether the face `f` of `body` holds `p` within `reach`.
fn on_face(
    body: &Brep,
    f: FaceId,
    p: Point3,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Held, OffsetError> {
    match scx_bodyq::on_face_within(body, f, p, reach, budget, stop) {
        Ok(foot) => Ok(foot.map_or(Held::Off, Held::On)),
        Err(BodyqError::Cancelled) => Err(OffsetError::Stopped),
        Err(BodyqError::Exhausted { .. }) => Err(OffsetError::Exhausted),
        Err(_) => Ok(Held::Open),
    }
}

/// The face of `body` that the face `f` of `done` was.
fn face_was<K>(body: &Brep, done: &Done<K>, f: FaceId) -> Option<FaceId> {
    let from = done.changes.faces.origins(f).into_iter().flatten();
    let from = from.filter_map(|o| match o {
        Origin::Face(f) => Some(*f),
        _ => None,
    });
    let mut all = [f].into_iter().chain(from);
    all.find(|&f| body.face(f).is_some())
}

/// What of `body` the vertex, edge or face `e` of `done` was.
fn was<K>(body: &Brep, done: &Done<K>, e: Entity) -> Option<Entity> {
    match e {
        Entity::Vertex(v) => {
            let from = done.changes.vertices.origins(v).into_iter().flatten();
            let from = from.filter_map(|o| match o {
                Origin::Vertex(v) => Some(*v),
                _ => None,
            });
            let mut all = [v].into_iter().chain(from);
            all.find(|&v| body.vertex(v).is_some()).map(Entity::Vertex)
        }
        Entity::Edge(e) => {
            let from = done.changes.edges.origins(e).into_iter().flatten();
            let from = from.filter_map(|o| match o {
                Origin::Edge(e) => Some(*e),
                _ => None,
            });
            let mut all = [e].into_iter().chain(from);
            all.find(|&e| body.edge(e).is_some()).map(Entity::Edge)
        }
        Entity::Face(f) => face_was(body, done, f).map(Entity::Face),
        _ => None,
    }
}

/// Whether `touch`, of `done`, is one that `body` had, no longer than it was: each of its faces lies on the surface that the
/// face it was, of `from`, lies on, and that face holds all of it that the touch can reach
/// ([`Now::covered`]). Where a face that moved touches at a spot alone ([`Now::is_spot`]), a corner of it that runs along an edge it
/// touched the other shell with before, the two shells have to have touched at that spot, by whatever faces. The rule for edges (row `PF9302`), asked of faces: a touch that a move makes longer is new,
/// and so is one that is not shown to be no longer.
fn was_there(
    body: &Brep,
    made: &Brep,
    touch: &Touch,
    from: [FaceId; 2],
    allowed: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let ([f, g], [a, b]) = (touch.faces, from);
    let Some(&at) = touch.places.first() else {
        return Ok(false);
    };
    if a == b {
        return Ok(false);
    }
    let mut spot = false;
    for (face, other, was) in [(f, g, a), (g, f, b)] {
        let (Some(face), Some(other), Some(was)) =
            (made.face(face), made.face(other), body.face(was))
        else {
            return Ok(false);
        };
        let now = Now {
            made,
            face,
            other,
            at,
            allowed,
        };
        if !now.covered(body, was, budget, stop)? {
            if !now.is_spot() {
                return Ok(false);
            }
            spot = true;
        }
    }
    if !spot {
        return Ok(true);
    }
    let mut foot = |f: FaceId| -> Result<Option<Point3>, OffsetError> {
        let shells = body
            .face(f)
            .map(|f| [FaceSide::Front, FaceSide::Back].map(|s| f.shell(s)));
        for (f, _) in shells
            .into_iter()
            .flatten()
            .flat_map(scx_brep::Shell::faces)
        {
            step(budget, stop, 1)?;
            let near = f.bounding_box().is_none_or(|b| {
                let off = |lo: f64, hi: f64, p: f64| p < lo - allowed || p > hi + allowed;
                let (lo, hi) = (b.min(), b.max());
                !(off(lo.x, hi.x, at.x) || off(lo.y, hi.y, at.y) || off(lo.z, hi.z, at.z))
            });
            if near && let Held::On(p) = on_face(body, f.id(), at, allowed, budget, stop)? {
                return Ok(Some(p));
            }
        }
        Ok(None)
    };
    let feet = foot(a)?.zip(foot(b)?);
    Ok(feet.is_some_and(|(p, q)| p.distance(q) <= allowed))
}

/// The pairs of near faces of `made`, a move of faces of `body`, that bound no shell in common and that
/// their edges do not show clear.
///
/// Every look is paid for before it is taken, and polls the stop: the slots and the numbers of the two bodies' records,
/// the first building of the boxes, each face the move could have changed, each box its search comes to, whether or
/// not the pair is one of two shells ([`scx_check::pairs_since_by`]), and each rim, once for its reach and at every
/// scan of it.
fn near_pairs(
    body: &Brep,
    made: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<(FaceId, FaceId)>, OffsetError> {
    let near = scx_check::pairs_since_by(made, body, |n| step(budget, stop, n), of_two_shells)?;
    let (res, size) = (made.resolution(), size(made));
    let mut rims: BTreeMap<FaceId, f64> = BTreeMap::new();
    let mut pairs = Vec::new();
    for (a, b) in near {
        step(budget, stop, 1)?;
        let Some((f, g)) = made.face(a).zip(made.face(b)) else {
            continue;
        };
        let mut rim = 0_f64;
        for f in [f, g] {
            let read = if let Some(&known) = rims.get(&f.id()) {
                known
            } else {
                rim_reach(f, res, budget, stop)?
            };
            rims.insert(f.id(), read);
            rim = rim.max(read);
        }
        if !plainly_clear(size, rim, [f, g], budget, stop)? {
            pairs.push((a, b));
        }
    }
    Ok(pairs)
}

/// The most work a pair of walls may take of [`stand_clear`]. Measured on a block with a slot, a cone and
/// crossing bores, walls from 1e-5 to 1 mm: half of it leaves a pair open that it settles (bores of radius
/// 5 and 4, 0.1 out), and four times it settles no more, only takes longer to say so.
const CLEAR_WORK: u64 = 1 << 16;

/// `done`, walls grown from the faces of `body` on both sides of it, where no wall of one shell meets
/// one of another. They were grown away from each other, so a pair that takes more than [`CLEAR_WORK`] or
/// that could not be told is no refusal: it is owed ([`Owed::EditPairs`]).
///
/// # Errors
///
/// [`OffsetUnsupported::TopologyChanges`] with the faces of `body` whose walls meet;
/// [`OffsetError::Exhausted`] and [`OffsetError::Stopped`].
pub(crate) fn stand_clear<K>(
    body: &Brep,
    mut done: Done<K>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<K>, OffsetError> {
    let before = budget.used();
    let pairs = near_pairs(body, &done.body, budget, cx.stop)?;
    let found =
        scx_check::faces_touch_pairs_within(&done.body, &pairs, CLEAR_WORK, budget, cx.stop);
    let (list, open) = found.map_err(|e| match e {
        CheckError::Cancelled => OffsetError::Stopped,
        _ => OffsetError::Exhausted,
    })?;
    if open.iter().any(scx_check::Undecided::ran_short) {
        return Err(OffsetError::Exhausted);
    }
    if let Some(&(Finding::FacesCross { a, b, .. } | Finding::ShellsTouch { a, b, .. })) =
        list.first()
    {
        return Err(OffsetError::Unsupported(
            OffsetUnsupported::TopologyChanges {
                faces: [a, b]
                    .into_iter()
                    .filter_map(|f| face_was(body, &done, f))
                    .collect(),
                cause: None,
            },
        ));
    }
    if !open.is_empty() {
        let mark = cx.scratch.owed_mark();
        cx.scratch.owe(Owed::EditPairs, None);
        done.settle(cx.scratch, mark);
    }
    done.report = done.report.plus_work(budget.used() - before);
    Ok(done)
}

/// The touches of `done`, a move of faces of `body`, between two shells, and whether a pair was left
/// undecided. One that `body` had ([`was_there`]) is not listed.
fn new_touches<K>(
    body: &Brep,
    done: &Done<K>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Touch>, bool), OffsetError> {
    let made = &done.body;
    let pairs = near_pairs(body, made, budget, stop)?;
    if pairs.is_empty() {
        return Ok((Vec::new(), false));
    }
    let (found, open) = touches(made, &pairs, budget, stop)?;
    let mut new = Vec::new();
    for f in &found {
        let Finding::ShellsTouch {
            a,
            b,
            witness,
            allowed,
        } = f
        else {
            continue;
        };
        let (faces, allowed) = ([*a, *b], allowed.mm());
        let ends = ends(made, faces, allowed, budget, stop)?;
        let touch = Touch {
            faces,
            places: [*witness].into_iter().chain(ends).collect(),
            reach: 4. * allowed,
        };
        if let [Some(p), Some(q)] = faces.map(|f| face_was(body, done, f))
            && was_there(body, made, &touch, [p, q], allowed, budget, stop)?
        {
            continue;
        }
        new.push(touch);
    }
    // what is refused is named by the longest, and the first of those equal
    new.sort_by(|a, b| b.wide().total_cmp(&a.wide()));
    Ok((new, open))
}

/// The refusal of `touch`, by what of `body` meets there.
fn refusal<K>(
    body: &Brep,
    done: &Done<K>,
    touch: &Touch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<OffsetError, OffsetError> {
    for f in touch.faces {
        step(budget, stop, count(&done.body, f) * touch.places.len())?;
    }
    let from = |f: FaceId| face_was(body, done, f);
    let on = touch.faces.map(|f| {
        let here = at(&done.body, f, &touch.places, touch.reach);
        was(body, done, here).or_else(|| from(f).map(Entity::Face))
    });
    Ok(OffsetError::Unsupported(
        OffsetUnsupported::TopologyChanges {
            faces: touch.faces.into_iter().filter_map(from).collect(),
            cause: Some(TopologyCause::ShellsMeet { on }),
        },
    ))
}

/// `done`, a move of faces of `body`, where no two of its shells come to touch. Two corners that come
/// within their own accuracies of each other are made one vertex, a pinch, which is said (the pin does the
/// same). Any other touch is refused, and so are two places at once. A pair that could not be told is owed ([`Owed::EditPairs`]).
///
/// # Errors
///
/// [`TopologyCause::ShellsMeet`]; [`OffsetError::Exhausted`] and [`OffsetError::Stopped`].
// perf: PF9487: the distance of each two near faces of two shells, one of them moved. A body of one shell asks none, and a
// pair that its edges show clear is not asked ([`plainly_clear`]): the wall of a tube against its own bore costs twice the move.
pub(crate) fn apart<K>(
    body: &Brep,
    done: Done<K>,
    cx: &mut Cx<'_>,
) -> Result<Done<K>, OffsetError> {
    let first = done.body.faces().next();
    if !first.is_some_and(|f| done.body.faces().any(|g| of_two_shells(f, g))) {
        return Ok(done);
    }
    // one balance for all of it
    let mut budget = cx.budget();
    let mut nested = 0;
    let made = parted(body, done, &mut budget, &mut nested, cx);
    let own = budget.used().saturating_sub(nested);
    cx.scratch.note_charged(own);
    made.map(|mut done| {
        done.report = done.report.plus_work(own);
        done
    })
}

/// [`apart`] of a body of more shells than one, its work taken from `budget`.
fn parted<K>(
    body: &Brep,
    mut done: Done<K>,
    budget: &mut Budget,
    nested: &mut u64,
    cx: &mut Cx<'_>,
) -> Result<Done<K>, OffsetError> {
    let stop = cx.stop;
    let (found, mut open) = new_touches(body, &done, budget, stop)?;
    // the two corners that meet, where that is all that does
    let mut corners: Option<[VertexId; 2]> = None;
    for touch in &found {
        for f in touch.faces {
            step(budget, stop, count(&done.body, f) * touch.places.len())?;
        }
        let on = touch.faces;
        let on = on.map(|f| at(&done.body, f, &touch.places, touch.reach));
        let [Entity::Vertex(v), Entity::Vertex(w)] = on else {
            return Err(refusal(body, &done, touch, budget, stop)?);
        };
        let pair = [v.min(w), v.max(w)];
        if corners.is_some_and(|c| c != pair) {
            return Err(refusal(body, &done, touch, budget, stop)?);
        }
        corners = Some(pair);
    }
    if let (Some([v, w]), Some(touch)) = (corners, found.first()) {
        // the join on what is left of the balance; its work is noted and reported by itself
        let before = budget.used();
        let one = cx.metered(budget, |cx| {
            scx_local::join_vertex_fans(&done.body, v, w, cx)
        });
        *nested += budget.used().saturating_sub(before);
        let one = match one {
            Ok(one) => one.kind(),
            // further apart than their own accuracies, or the ends of one edge
            Err(LocalError::Refused(LocalRefusal::Fans(
                FanRefusal::Apart | FanRefusal::ShareEdge,
            ))) => return Err(refusal(body, &done, touch, budget, stop)?),
            Err(LocalError::Stopped) => return Err(OffsetError::Stopped),
            // the join's own fault, by its cause
            Err(e) => return Err(OffsetError::Local(e)),
        };
        done = done.then(one);
        // what still touches is more than the corner: an edge along an edge
        let (left, undecided) = new_touches(body, &done, budget, stop)?;
        if let Some(touch) = left.first() {
            return Err(refusal(body, &done, touch, budget, stop)?);
        }
        open = undecided;
        done = done.say_pinched(&[body]);
    }
    if open {
        let mark = cx.scratch.owed_mark();
        cx.scratch.owe(Owed::EditPairs, None);
        done.settle(cx.scratch, mark);
    }
    Ok(done)
}
