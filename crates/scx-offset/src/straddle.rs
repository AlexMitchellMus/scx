// Written for solidcorex. Apache-2.0.
//! A boss that stands over an edge (issue 2651, row `PF12020`): an inward shell of a body with a pin,
//! a bar or a block joined to it across one of its edges, the part past the edge standing clear.
//!
//! The boss `P` meets two faces of the body: the top `T` it stands on, and the wall `W` of a pocket, or
//! the body's own side, that `T` ends at. Its foot is concave. Where the wall is more than half of
//! what the boss reaches over the edge, the moved side of `P` no longer comes to the moved `W`, the edge
//! they share has no offset, and the faces' offset is refused ([`OffsetError`]'s change of topology).
//!
//! **The parts.** Let `A` be the body with the faces of `P` deleted, and `B` what that took away, by
//! the Boolean, with the faces that lie on `A` deleted from it, so that its own faces run on and
//! close it. The body is `A` and `B` together, which the Boolean shows: `A` was made less than the body,
//! and `B` has nothing outside it.
//!
//! **The terms.** Near the foot the body is what lies inside, for each concave edge of the foot, one of
//! the two faces that meet there, and inside every other face. Written out, it is a union of terms:
//! each keeps, of the faces along the foot, at least one at every edge, and no more than it needs.
//! `A` is the term that keeps only its own, `B` the one that keeps only `P`'s. The others are mixed: a
//! pin's side and the pocket's wall, without the pin's underside and without the top. Every term moved
//! in by the wall, face by face, gives what the moved faces bound: the union of the moved terms, in
//! which moved faces run into each other at the foot as an offset's do at a concave edge. A mixed term
//! is made as `A` and `B` each with the faces that the term does not keep moved out of the way, both
//! moved in, and what they have in common.
//!
//! **What it may not do.** Every term lies in the body, so what is moved in from it leaves the wall
//! everywhere: a cavity made so is never too large. It is too small only where a term is left out, and
//! none is: one that cannot be made declines the split, and one is passed over only where it is shown
//! empty. A term that keeps the plane face `a` of `A` is empty, moved, where no point of the term's `B`
//! lies further than twice the wall inside `a`'s plane: a ball of the wall's radius round a point of
//! the moved `B` lies in `B`, so the point is at least the wall further out than that, and is not inside
//! the moved `a`. Where the boss stands over a pocket's corner, two walls of one hollow, what is outside
//! the one may be inside the other, and both have to leave nothing. In the same way a part no wider than
//! twice the wall along some direction holds nothing. The extents are those of the edges, every face
//! being ruled, and the directions those of the part's own faces.
//!
//! **A round face over the edge.** A pin's one side meets both `T` and `W`. Where it reaches no more than
//! twice the wall past `W`, its moved side does not come to the moved `W`. If the piece of `W` that the pin
//! covers is wider than twice the wall both ways, a hollow would still run through it from the pin into the
//! body, and the moved faces say nothing of how it would end beside the pin. Such a shell is declined.
//!
//! **Where.** Only where the faces' offset was refused and every other route declined. A boss is a set
//! of faces that only concave edges join to the rest, two faces of which it meets. A boss that stands
//! on the floor of the pocket as well, or on nothing but a face it cannot be closed without, is not
//! read here.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, Edge, EdgeShape, Entity, Face, FaceId, Origin, Use};
use scx_local::Deleted;
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use crate::bosses::{concave_all_along, joined, on_face, within};
use crate::error::OffsetError;
use crate::features::{came_of, kept};
use crate::join::{Join, Offset, counted, offset_faces_opened};
use crate::shell::{collapses, offset_origins, operands_as};
use crate::terms::pay;
use crate::thin::{outward_plane, thin_pins};

/// The most faces of a boss along its foot of which every choice is read (`2^6` terms at most).
const MAX_SIDES: usize = 6;

/// The cavity of `body` moved in by `wall`, open through `opened`, where a boss of it stands over an
/// edge (module docs). `None` where there is none, or a step refuses.
///
/// All of it is on `budget`. Where nothing is made its work is noted in the scratch, as no report
/// carries it.
///
/// # Errors
///
/// [`OffsetError::Stopped`], an exhausted budget and a defect from any step.
// perf: only on a shell already refused: every edge is asked once whether it is concave, and each boss
// found costs two deletions, up to six Booleans and an offset for each term.
pub(crate) fn cavity(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    wall: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let before = budget.used();
    let made = split_off(body, opened, wall, budget, cx);
    let work = budget.used().saturating_sub(before);
    match made {
        Ok(Some(mut made)) => {
            made.report = Report {
                work,
                ..made.report
            };
            Ok(Some(made))
        }
        declined => {
            cx.scratch.note_unreported(work);
            declined
        }
    }
}

/// [`cavity`], its work left on `budget` alone.
fn split_off(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    wall: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    for boss in bosses(body, budget, cx.stop)? {
        let made = match apart(body, opened, &boss, wall, budget, cx) {
            Err(e) => kept(e)?,
            Ok(made) => made,
        };
        if made.is_some() {
            return Ok(made);
        }
    }
    Ok(None)
}

/// A boss over an edge: its faces, and each edge of its foot as its own face there and the body's.
struct Boss {
    faces: BTreeSet<FaceId>,
    foot: BTreeSet<(FaceId, FaceId)>,
}

/// The bosses of `body` over an edge, those of fewest faces first. Every use of an edge takes a unit, and
/// every look at an edge what it spends.
fn bosses(body: &Brep, budget: &mut Budget, stop: &Stop) -> Result<Vec<Boss>, OffsetError> {
    // The faces that an edge other than a concave one joins, and the concave edges between the rest.
    let mut beside: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    let mut concave: Vec<[FaceId; 2]> = Vec::new();
    for f in body.faces() {
        pay(budget, stop, 1)?;
        beside.insert(f.id(), Vec::new());
    }
    for e in body.edges() {
        pay(budget, stop, 1)?;
        let mut fins = e.fins().map(|x| x.face);
        let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
            return Ok(Vec::new());
        };
        if a == b {
            continue;
        }
        if concave_all_along(body, &BTreeSet::from([e.id()]), budget, stop)? {
            concave.push([a, b]);
        } else {
            beside.entry(a).or_default().push(b);
            beside.entry(b).or_default().push(a);
        }
    }
    if concave.is_empty() {
        return Ok(Vec::new());
    }
    let (set_of, sets) = flooded(&beside, budget, stop)?;
    let mut feet: Vec<BTreeSet<(FaceId, FaceId)>> = vec![BTreeSet::new(); sets.len()];
    for [a, b] in concave {
        pay(budget, stop, 1)?;
        let (Some(&i), Some(&j)) = (set_of.get(&a), set_of.get(&b)) else {
            continue;
        };
        if i != j {
            for (at, own, other) in [(i, a, b), (j, b, a)] {
                if let Some(foot) = feet.get_mut(at) {
                    foot.insert((own, other));
                }
            }
        }
    }
    let largest = sets.iter().map(BTreeSet::len).max().unwrap_or(0);
    let mut found = Vec::new();
    for (faces, foot) in sets.into_iter().zip(feet) {
        pay(budget, stop, 1 + foot.len())?;
        // Two faces of one set of the rest: the edge the boss stands over is theirs. A set of one
        // plane face bounds nothing with what is left (a pocket's floor), and the largest set is the body.
        let mut met: BTreeMap<usize, BTreeSet<FaceId>> = BTreeMap::new();
        for (_, other) in &foot {
            if let Some(&of) = set_of.get(other) {
                met.entry(of).or_default().insert(*other);
            }
        }
        if faces.len() > 1 && faces.len() < largest && met.values().any(|on| on.len() > 1) {
            found.push(Boss { faces, foot });
        }
    }
    found.sort_by_key(|b| b.faces.len());
    Ok(found)
}

/// Which set of faces each face is in, and the sets.
type Flooded = (BTreeMap<FaceId, usize>, Vec<BTreeSet<FaceId>>);

/// The sets of the faces that `beside` joins, and which of them each face is in. Every link takes a unit.
fn flooded(
    beside: &BTreeMap<FaceId, Vec<FaceId>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Flooded, OffsetError> {
    let mut set_of: BTreeMap<FaceId, usize> = BTreeMap::new();
    let mut sets: Vec<BTreeSet<FaceId>> = Vec::new();
    for &f in beside.keys() {
        pay(budget, stop, 1)?;
        if set_of.contains_key(&f) {
            continue;
        }
        let of = sets.len();
        let mut set = BTreeSet::from([f]);
        set_of.insert(f, of);
        let mut stack = vec![f];
        while let Some(g) = stack.pop() {
            for &n in beside.get(&g).into_iter().flatten() {
                pay(budget, stop, 1)?;
                if set.insert(n) {
                    set_of.insert(n, of);
                    stack.push(n);
                }
            }
        }
        sets.push(set);
    }
    Ok((set_of, sets))
}

/// Which of the sets of faces that concave edges join each face of `rest` is in: the walls round a pocket
/// are one. What lies inside any of a set's faces may be material. Every edge takes a unit, and every look
/// at one what it spends.
fn hollows(
    rest: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeMap<FaceId, usize>, OffsetError> {
    let mut beside: BTreeMap<FaceId, Vec<FaceId>> = BTreeMap::new();
    for f in rest.faces() {
        pay(budget, stop, 1)?;
        beside.insert(f.id(), Vec::new());
    }
    for e in rest.edges() {
        pay(budget, stop, 1)?;
        let mut fins = e.fins().map(|x| x.face);
        if let (Some(a), Some(b)) = (fins.next(), fins.next())
            && a != b
            && concave_all_along(rest, &BTreeSet::from([e.id()]), budget, stop)?
        {
            beside.entry(a).or_default().push(b);
            beside.entry(b).or_default().push(a);
        }
    }
    Ok(flooded(&beside, budget, stop)?.0)
}

/// The faces that a term keeps of those along the foot: the boss's and the rest's.
type Term = (BTreeSet<FaceId>, BTreeSet<FaceId>);

/// The mixed terms of `foot` (module docs): each keeps one face at every edge, some of the boss's and
/// some of the rest's, and none it can do without. `None` where there are too many to read.
/// Each choice takes a unit for every edge of the foot and face of the boss there, before it is read.
fn mixed(
    foot: &BTreeSet<(FaceId, FaceId)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<BTreeSet<Term>>, OffsetError> {
    pay(budget, stop, foot.len())?;
    let own: BTreeSet<FaceId> = foot.iter().map(|x| x.0).collect();
    if own.len() > MAX_SIDES {
        return Ok(None);
    }
    let mut terms = BTreeSet::new();
    for mask in 0..1_u32 << own.len() {
        pay(budget, stop, foot.len().saturating_mul(1 + own.len()))?;
        let mine: BTreeSet<FaceId> = (own.iter().enumerate())
            .filter(|(i, _)| mask >> i & 1 == 1)
            .map(|(_, &f)| f)
            .collect();
        let rest: BTreeSet<FaceId> = (foot.iter())
            .filter(|(p, _)| !mine.contains(p))
            .map(|x| x.1)
            .collect();
        let needed = |p: &FaceId| foot.iter().any(|(q, a)| p == q && !rest.contains(a));
        if !mine.is_empty() && !rest.is_empty() && mine.iter().all(needed) {
            terms.insert((mine, rest));
        }
    }
    Ok(Some(terms))
}

/// The cavity of `body` with `boss` made apart (module docs). `None` where the two parts are not the body,
/// a term cannot be told or made, or some of a face that was moved out of the way is left.
///
/// # Errors
///
/// Those of the steps.
fn apart(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    boss: &Boss,
    wall: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let Some(terms) = mixed(&boss.foot, budget, cx.stop)? else {
        return Ok(None);
    };
    let rest = without(body, &boss.faces, budget, cx)?;
    let mut read = Report::empty(0);
    if !within(&rest.body, body, &mut read, budget, cx)? {
        return Ok(None);
    }
    let took = joined(body, &rest.body, BooleanOp::Subtract, budget, cx)?;
    pay(budget, cx.stop, took.body.faces().len())?;
    // What came of the rest's faces, with those: the boss itself keeps the body's.
    let mut caps: BTreeSet<FaceId> = BTreeSet::new();
    let mut windows: Vec<(FaceId, FaceId)> = Vec::new();
    for f in took.body.faces().map(Face::id) {
        let of = came_of(&took.changes, f).filter_map(|o| match o {
            Origin::Operand(_, Entity::Face(a)) => Some(a),
            _ => None,
        });
        let before = windows.len();
        windows.extend(of.map(|a| (a, f)));
        if windows.len() > before {
            caps.insert(f);
        }
    }
    if caps.is_empty() {
        return Ok(None);
    }
    read.extend(took.report.kind());
    let alone = without(&took.body, &caps, budget, cx)?;
    if !within(&alone.body, body, &mut read, budget, cx)? {
        return Ok(None);
    }
    read.extend(alone.report.kind());
    let (rest_body, rest_report) = (rest.body.clone(), rest.kind());
    let hollow_of = hollows(&rest_body, budget, cx.stop)?;
    let part = Part {
        opened,
        wall,
        body,
        hollow_of,
    };
    for &(a, window) in &windows {
        if part.runs_through(
            &took.body,
            window,
            &alone.body,
            &rest_body,
            a,
            boss,
            budget,
            cx.stop,
        )? {
            return Ok(None);
        }
    }
    let none = BTreeSet::new();
    let whole = part.moved_in(&rest_body, &none, 0.0, budget, cx)?;
    let mut made = rest_report.then(whole);
    // A narrow boss holds nothing of its own. A mixed term still may: each is asked below.
    if !narrow(&alone.body, opened, wall, budget, cx.stop)? {
        let own = part.moved_in(&alone.body, &none, 0.0, budget, cx)?;
        let Some(both) = part.united(&made.body, own, &none, budget, cx)? else {
            return Ok(None);
        };
        made = made.then(both);
    }
    pay(budget, cx.stop, alone.body.faces().len())?;
    let far = 2.0 * wall + size(&alone.body);
    for (mine, others) in &terms {
        pay(budget, cx.stop, boss.foot.len())?;
        let (mut out, mut lifted) = (BTreeSet::new(), BTreeSet::new());
        for &(p, a) in &boss.foot {
            if !mine.contains(&p) {
                out.insert(p);
            }
            if !others.contains(&a) {
                lifted.insert(a);
            }
        }
        let reaching = Part::reaching(&alone.body, &out, far, budget, cx)?;
        read.extend(reaching.report.kind());
        let reaching = &reaching.body;
        if narrow(reaching, opened, wall, budget, cx.stop)?
            || part.shut_off(reaching, &rest_body, others, budget, cx.stop)?
        {
            continue;
        }
        let mut up = 0.0_f64;
        for &a in &lifted {
            let Some(reach) = past(reaching, &rest_body, a, budget, cx.stop)? else {
                return Ok(None);
            };
            up = up.max(reach);
        }
        let up = up + 2.0 * wall;
        // What else stands on the faces moved out of the way is no part of this term, and in their way.
        let mut others_on: BTreeSet<FaceId> = BTreeSet::new();
        for &a in &lifted {
            others_on.extend(on_face(&rest_body, a, budget, cx.stop)?);
        }
        for other in bosses(&rest_body, budget, cx.stop)? {
            others_on.extend(other.faces);
        }
        let bare;
        let below = if others_on.is_empty() {
            &rest_body
        } else {
            bare = without(&rest_body, &others_on, budget, cx)?;
            read.extend(bare.report.clone().kind());
            &bare.body
        };
        let open_way = Part::reaching(below, &lifted, up, budget, cx)?;
        let term = joined(&open_way.body, reaching, BooleanOp::Intersect, budget, cx)?;
        if !within(&term.body, body, &mut read, budget, cx)? {
            return Ok(None);
        }
        read.extend(open_way.report.kind());
        read.extend(term.report.kind());
        let a = part.moved_in(below, &lifted, up, budget, cx)?;
        let b = part.moved_in(&alone.body, &out, far, budget, cx)?;
        let both = joined(&a.body, &b.body, BooleanOp::Intersect, budget, cx)?;
        if both.body.lumps().next().is_none() {
            read.extend(a.report);
            read.extend(b.report);
            read.extend(both.report.kind());
            continue;
        }
        let of = |x: Entity| offset_origins(&b.changes, x);
        let mut both = both;
        both.changes = operands_as(both.changes, of);
        let mut both = a.then(both.kind());
        both.report.extend(b.report);
        let gone: BTreeSet<FaceId> = out.union(&lifted).copied().collect();
        let Some(both) = part.united(&made.body, both, &gone, budget, cx)? else {
            return Ok(None);
        };
        made = made.then(both);
    }
    made.report.extend(read);
    Ok(Some(made))
}

/// What the parts are made for.
struct Part<'a> {
    opened: &'a BTreeSet<FaceId>,
    /// The wall, above zero.
    wall: f64,
    /// The body the parts are of.
    body: &'a Brep,
    /// The [`hollows`] of the body without the boss.
    hollow_of: BTreeMap<FaceId, usize>,
}

impl Part<'_> {
    /// `part` with its faces moved in by the wall, those of `out` out by `far` instead, open through the
    /// open faces that are not among them. Where that is refused, its thin pins are taken off, which hold
    /// nothing ([`crate::thin`]), and a boss of its own that stands over an edge is made apart in turn.
    fn moved_in(
        &self,
        part: &Brep,
        out: &BTreeSet<FaceId>,
        far: f64,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Done<Offset>, OffsetError> {
        pay(budget, cx.stop, part.faces().len())?;
        let mut open = BTreeSet::new();
        let mut asks = Vec::new();
        for f in part.faces().map(Face::id) {
            if out.contains(&f) {
                asks.push((f, Length::from_mm(far)));
            } else if self.opened.contains(&f) {
                open.insert(f);
            } else {
                asks.push((f, Length::from_mm(-self.wall)));
            }
        }
        let made = |cx: &mut Cx<'_>| {
            let made = offset_faces_opened(part, &asks, &open, Join::Extend, cx)?;
            crate::apex::capped(part, &asks, Join::Extend, made.done, cx)
        };
        match counted(budget, cx, made, |d| Some(&d.report))? {
            Err(e) if out.is_empty() && (e.changes_topology() || collapses(&e)) => {
                let wall = Length::from_mm(-self.wall);
                let thin = |cx: &mut Cx<'_>| thin_pins(part, self.opened, wall, cx);
                let thin = counted(budget, cx, thin, |_| None::<&Report<Offset>>)??;
                if thin.is_empty() {
                    return split_off(part, self.opened, self.wall, budget, cx)?.ok_or(e);
                }
                let left = without(part, &thin.into_iter().collect(), budget, cx)?;
                let (left, before) = (left.body.clone(), left.kind());
                Ok(before.then(self.moved_in(&left, out, far, budget, cx)?))
            }
            made => made,
        }
    }

    /// `part` with the faces `out` moved out by `far` and the others where they are.
    fn reaching(
        part: &Brep,
        out: &BTreeSet<FaceId>,
        far: f64,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Done<Offset>, OffsetError> {
        pay(budget, cx.stop, out.len())?;
        let asks: Vec<_> = out.iter().map(|&f| (f, Length::from_mm(far))).collect();
        let made = |cx: &mut Cx<'_>| {
            offset_faces_opened(part, &asks, &BTreeSet::new(), Join::Extend, cx).map(|g| g.done)
        };
        counted(budget, cx, made, |d| Some(&d.report))?
    }

    /// Whether a hollow would run from `alone`, the boss by itself, into `rest` through the `window` that
    /// the boss covers of the face `a`, and the moved faces do not say how (module docs, **A round face over
    /// the edge**).
    fn runs_through(
        &self,
        took: &Brep,
        window: FaceId,
        alone: &Brep,
        rest: &Brep,
        a: FaceId,
        boss: &Boss,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        pay(budget, stop, boss.foot.len())?;
        let mut axes: Vec<Vec3> = Vec::new();
        for (p, _) in boss.foot.iter().filter(|x| x.1 == a) {
            match alone.face(*p).map(Face::surface) {
                Some(Surface::Plane(_)) => {}
                Some(Surface::Cylinder(c)) => axes.push(c.frame().z().as_vec()),
                Some(Surface::Cone(c)) => axes.push(c.frame().z().as_vec()),
                _ => return Ok(true),
            }
        }
        // Where the boss stands over a corner of a pocket the way in is all its windows together.
        let hollow = self.hollow_of.get(&a);
        let alone_there =
            !(boss.foot.iter()).any(|(_, b)| *b != a && self.hollow_of.get(b) == hollow);
        let flat = rest.face(a).and_then(outward_plane);
        for axis in axes {
            if let Some((o, n)) = flat {
                // A face that lies across the axis is met wherever it goes, and one along it as long as
                // the boss reaches further than both walls past it.
                if !n.is_perpendicular_to(axis, EFF_ZERO_RAD) {
                    continue;
                }
                if alone_there
                    && let Some([low, _]) = extent(alone, n, budget, stop)?
                    && n.dot(o.to_vec()) - low > 2.0 * self.wall
                {
                    continue;
                }
            }
            let across = flat.map(|x| x.1).filter(|_| alone_there);
            if !self.shut(took, window, axis, across, budget, stop)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether the face `window` of `took` is no wider than twice the wall along `axis`, or, where it is flat
    /// with the normal `n`, square to that.
    fn shut(
        &self,
        took: &Brep,
        window: FaceId,
        axis: Vec3,
        n: Option<Vec3>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let Some(face) = took.face(window) else {
            return Ok(false);
        };
        for way in [Some(axis), n.map(|n| n.cross(axis))].into_iter().flatten() {
            let edges = face.uses().map(Use::edge);
            if let Some([low, high]) = ends(edges, way, budget, stop)?
                && high - low <= 2.0 * self.wall
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Whether the plane faces of one hollow among `others` of `rest`, moved in, leave nothing of
    /// `reaching`, moved in (module docs). An open face does not move, and an open face of `reaching` may let the ball out.
    fn shut_off(
        &self,
        reaching: &Brep,
        rest: &Brep,
        others: &BTreeSet<FaceId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        if reaching.faces().any(|f| self.opened.contains(&f.id())) {
            return Ok(false);
        }
        // Material lies inside any face of a hollow, so each that the term keeps has to leave nothing.
        let mut left: BTreeMap<Option<usize>, bool> = BTreeMap::new();
        for a in others {
            pay(budget, stop, 1)?;
            let nothing = match rest.face(*a).and_then(outward_plane) {
                Some((o, n)) if !self.opened.contains(a) => extent(reaching, n, budget, stop)?
                    .is_some_and(|[low, _]| n.dot(o.to_vec()) - low <= 2.0 * self.wall),
                _ => false,
            };
            *left.entry(self.hollow_of.get(a).copied()).or_insert(true) &= nothing;
        }
        Ok(left.into_values().any(|nothing| nothing))
    }

    /// `made` with `term`, a part moved in, whose changes are the body's; `None` where some of the offset
    /// of a face of `gone` is left.
    fn united(
        &self,
        made: &Brep,
        term: Done<Offset>,
        gone: &BTreeSet<FaceId>,
        budget: &mut Budget,
        cx: &mut Cx<'_>,
    ) -> Result<Option<Done<Offset>>, OffsetError> {
        let mut both = joined(made, &term.body, BooleanOp::Union, budget, cx)?;
        let of = |x: Entity| offset_origins(&term.changes, x);
        for f in both.body.faces() {
            pay(budget, cx.stop, 1)?;
            for o in came_of(&both.changes, f.id()) {
                pay(budget, cx.stop, 1)?;
                let Origin::Operand(_, x) = o else { continue };
                let away =
                    |o: &Origin| matches!(o, Origin::Offset(Entity::Face(f)) if gone.contains(f));
                if of(x).iter().any(away) {
                    return Ok(None);
                }
            }
        }
        // An edge that only the cut between the two parts made is none of the body's.
        let known = |o: Origin| match o {
            Origin::Offset(Entity::Face(f)) if self.body.face(f).is_none() => Origin::Free,
            Origin::Offset(Entity::Edge(e)) if self.body.edge(e).is_none() => Origin::Free,
            Origin::Offset(Entity::Vertex(v)) if self.body.vertex(v).is_none() => Origin::Free,
            o => o,
        };
        both.changes = operands_as(both.changes, |x| of(x).into_iter().map(known).collect());
        let mut both = both.kind();
        both.report.extend(term.report);
        Ok(Some(both))
    }
}

/// `body` with `faces` deleted, on `budget`.
fn without(
    body: &Brep,
    faces: &BTreeSet<FaceId>,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Deleted>, OffsetError> {
    let faces: Vec<FaceId> = faces.iter().copied().collect();
    let made = |cx: &mut Cx<'_>| scx_local::delete_picks_alone(body, &faces, cx);
    counted(budget, cx, made, |d| Some(&d.report))?.map_err(OffsetError::Local)
}

/// The longest way across `body`'s box.
fn size(body: &Brep) -> f64 {
    (body.faces().filter_map(Face::bounding_box))
        .reduce(Extent3d::union)
        .map_or(0.0, |b| (b.max() - b.min()).length())
}

/// How far `part` reaches past the plane face `a` of `rest`; `None` where that is not told.
fn past(
    part: &Brep,
    rest: &Brep,
    a: FaceId,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, OffsetError> {
    let Some((o, n)) = rest.face(a).and_then(outward_plane) else {
        return Ok(None);
    };
    let reach = extent(part, n, budget, stop)?;
    Ok(reach.map(|[_, high]| (high - n.dot(o.to_vec())).max(0.0)))
}

/// The least and the greatest of `u . x` over `part`, whose faces are all ruled, so that its edges have
/// both; `None` for another face, or an edge not read. Every edge takes a unit.
fn extent(
    part: &Brep,
    u: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, OffsetError> {
    for f in part.faces() {
        pay(budget, stop, 1)?;
        if !matches!(
            f.surface(),
            Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
        ) {
            return Ok(None);
        }
    }
    ends(part.edges(), u, budget, stop)
}

/// The least and the greatest of `u . x` over `edges`; `None` where one is not read, or there is none.
/// Every edge takes a unit.
fn ends<'a>(
    edges: impl Iterator<Item = Edge<'a>>,
    u: Vec3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, OffsetError> {
    let [mut low, mut high] = [f64::INFINITY, f64::NEG_INFINITY];
    for e in edges {
        pay(budget, stop, 1)?;
        let ends = match e.shape() {
            EdgeShape::Collapsed => Some([e.start().point(); 2]),
            EdgeShape::Curve { curve, interval } => {
                match curve.ends_along_within(interval.min(), interval.max(), u, budget, stop) {
                    Ok(ends) => ends,
                    Err(e) => match OffsetError::of_spent(e.kind()) {
                        Some(spent) => return Err(spent),
                        None => None,
                    },
                }
            }
        };
        let Some(ends) = ends else { return Ok(None) };
        for p in ends {
            let at = u.dot(p.to_vec());
            (low, high) = (low.min(at), high.max(at));
        }
    }
    Ok((low <= high).then_some([low, high]))
}

/// Whether `part` is no wider than twice the wall along the normal of one of its flat faces or across the
/// axis of a round one, with no open face at which the way out along it could end (module docs).
fn narrow(
    part: &Brep,
    opened: &BTreeSet<FaceId>,
    wall: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, OffsetError> {
    let mut ways: Vec<Vec3> = Vec::new();
    for f in part.faces() {
        pay(budget, stop, 1)?;
        if opened.contains(&f.id()) {
            return Ok(false);
        }
        let way = match f.surface() {
            Surface::Plane(p) => p.frame().z().as_vec(),
            Surface::Cylinder(c) => c.frame().z().any_perp().as_vec(),
            Surface::Cone(c) => c.frame().z().any_perp().as_vec(),
            _ => return Ok(false),
        };
        if ways.len() < MAX_WAYS && !ways.iter().any(|w| w.is_parallel_to(way, EFF_ZERO_RAD)) {
            ways.push(way);
        }
    }
    for way in ways {
        if let Some([low, high]) = extent(part, way, budget, stop)?
            && high - low <= 2.0 * wall
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// The most directions [`narrow`] reads.
const MAX_WAYS: usize = 16;
