// Written for solidcorex. Apache-2.0.
//! What an answer given before an edit is built takes the walls to be, held to the body once it is
//! (row `PF9819`).
//!
//! An edit has more ways than one to continue a wall, and an answer read off a net past its ends is
//! only as good as the one taken. So each such answer leaves a [`Relied`], and every face the wall
//! became is proved to be so over all of its own parameters, or the edit is refused.
//!
//! Where blends come off before the edit and go back on after it ([`super::Aside`]), that is asked
//! twice: of the body edited, and of the finished one. The faces of the first are named in the body
//! without the blends, and the changes of the finished one start at the body with them. So the names
//! are taken back through the removal ([`Relied::hold_whole`]): a face the removal made or merged
//! stands for all the faces it came from.
use super::onward::{self, Allowance};
use super::turn::{Circle, charged, clear_of, step};
use super::{BlendWhy, Brep, Cx, Done, FaceId, OffsetError, unsupported};
use scx_brep::{EntityChanges, Origin};
use scx_curve::CurveError;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::vector3d::Vec3;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

/// What an answer given before the edit is built takes a net to be once it is.
#[derive(Debug, Clone)]
pub(crate) struct Relied {
    pub(super) round: FaceId,
    /// The face, or those it came from where a removal before the edit made it. None: it cannot be
    /// followed, and nothing holds of it. Answers about one wall share the list.
    pub(super) on: Arc<BTreeSet<FaceId>>,
    pub(super) claim: Claim,
}

/// What each face of a body stands for in another.
type Names = BTreeMap<FaceId, BTreeSet<FaceId>>;

/// See [`Relied`].
#[derive(Debug, Clone)]
pub(super) enum Claim {
    /// No farther than this from the plane through a point with a normal: a cut was found clear of a
    /// mitre with it.
    Flat([Vec3; 2], f64),
    /// It does not touch the ball of this section of the round within the resolution: it was ruled
    /// out as the round's hidden side.
    Apart(Circle, f64),
}

impl Relied {
    /// `claim` of the face `on`, for `round`.
    pub(super) fn new(round: FaceId, on: FaceId, claim: Claim) -> Self {
        let on = Arc::new(BTreeSet::from([on]));
        Self { round, on, claim }
    }

    /// `done`, where all that `relied` says is proved of the faces built, over all the parameters
    /// each has; else the refusal by the name of the round. A wall that is gone touches nothing, but
    /// a mitre read with it has lost what it was read on.
    ///
    /// perf: one walk over the changes, and one over the knot spans of each such net, after the edit.
    ///
    /// # Errors
    ///
    /// [`BlendWhy::Unread`] on the round, [`OffsetError::Exhausted`] and [`OffsetError::Stopped`].
    pub(crate) fn hold<K>(
        relied: &[Self],
        done: Done<K>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<K>, OffsetError> {
        let mut budget = cx.budget();
        let failed = charged(cx, &mut budget, |budget, stop| {
            unheld(relied, &done.body, &done.changes.faces, budget, stop)
        })?;
        match failed {
            Some(round) => Err(unsupported(round, BlendWhy::Unread)),
            None => Ok(done),
        }
    }

    /// [`Relied::hold`], and `relied` left in `noted`: whoever does more to the body afterwards, such
    /// as making blends again on it, holds the finished body to the same ([`Relied::hold_whole`]).
    ///
    /// # Errors
    ///
    /// As [`Relied::hold`].
    pub(crate) fn hold_noted<K>(
        relied: Vec<Self>,
        noted: &mut Vec<Self>,
        done: Done<K>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<K>, OffsetError> {
        let done = Self::hold(&relied, done, cx)?;
        noted.extend(relied);
        Ok(done)
    }

    /// [`Relied::hold_noted`] of `done`, an edit of a whole body, for what was relied on in the body
    /// that `removal` left of it.
    ///
    /// # Errors
    ///
    /// As [`Relied::hold`].
    pub(super) fn hold_whole<K>(
        relied: Vec<Self>,
        removal: &EntityChanges<FaceId>,
        noted: &mut Vec<Self>,
        done: Done<K>,
        cx: &mut Cx<'_>,
    ) -> Result<Done<K>, OffsetError> {
        let mut budget = cx.budget();
        let relied = charged(cx, &mut budget, |budget, stop| {
            before(relied, removal, budget, stop)
        })?;
        Self::hold_noted(relied, noted, done, cx)
    }
}

/// The faces each list of names stands for, made once for a list however many answers share it.
struct Spread<'a> {
    names: &'a Names,
    /// By the one face of a list, else by the list itself: every list asked for outlives this.
    made: BTreeMap<Result<FaceId, *const BTreeSet<FaceId>>, Arc<BTreeSet<FaceId>>>,
}

impl<'a> Spread<'a> {
    const fn new(names: &'a Names) -> Self {
        let made = BTreeMap::new();
        Self { names, made }
    }

    /// All that the faces of `on` stand for: a unit for the question and one for each name before it
    /// is taken in, one that is there already too, the stop polled at each.
    fn of(
        &mut self,
        on: &'a Arc<BTreeSet<FaceId>>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Arc<BTreeSet<FaceId>>, OffsetError> {
        step(budget, stop)?;
        let key = match on.first() {
            Some(&one) if on.len() == 1 => Ok(one),
            _ => Err(Arc::as_ptr(on)),
        };
        if let Some(made) = self.made.get(&key) {
            return Ok(Arc::clone(made));
        }
        let mut all = BTreeSet::new();
        for f in on.iter() {
            step(budget, stop)?;
            for &name in self.names.get(f).into_iter().flatten() {
                step(budget, stop)?;
                all.insert(name);
            }
        }
        let all = Arc::new(all);
        self.made.insert(key, Arc::clone(&all));
        Ok(all)
    }
}

/// The faces `relied` speaks of, each standing for itself: a unit an answer and a name, a list that
/// answers share read once.
fn themselves(relied: &[Relied], budget: &mut Budget, stop: &Stop) -> Result<Names, OffsetError> {
    let (mut names, mut read) = (Names::new(), BTreeSet::new());
    for r in relied {
        step(budget, stop)?;
        if read.insert(Arc::as_ptr(&r.on)) {
            for &f in r.on.iter() {
                step(budget, stop)?;
                names.insert(f, BTreeSet::from([f]));
            }
        }
    }
    Ok(names)
}

/// `relied` of the body that `removal` left, named in the body it was given.
fn before(
    mut relied: Vec<Relied>,
    removal: &EntityChanges<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Relied>, OffsetError> {
    if relied.is_empty() {
        return Ok(relied);
    }
    let mut from = themselves(&relied, budget, stop)?;
    for r in &relied {
        step(budget, stop)?;
        from.insert(r.round, BTreeSet::from([r.round]));
    }
    for (new, origins) in &removal.created {
        step(budget, stop)?;
        if let Some(from) = from.get_mut(new) {
            from.remove(new);
            for origin in origins {
                step(budget, stop)?;
                from.extend(part_of(*origin));
            }
        }
    }
    for m in &removal.merged {
        step(budget, stop)?;
        if let Some(from) = from.get_mut(&m.survivor) {
            let absorbed = m.absorbed.iter().map(|&f| Some(f));
            for f in absorbed.chain(m.taken.iter().map(|&o| part_of(o))) {
                step(budget, stop)?;
                from.extend(f);
            }
        }
    }
    for s in &removal.split {
        for piece in &s.pieces {
            step(budget, stop)?;
            if let Some(from) = from.get_mut(piece) {
                from.insert(s.from);
            }
        }
    }
    let mut on = Vec::new();
    let mut spread = Spread::new(&from);
    for r in &relied {
        on.push(spread.of(&r.on, budget, stop)?);
    }
    for (r, on) in relied.iter_mut().zip(on) {
        r.on = on;
        let round = from.get(&r.round).and_then(BTreeSet::first);
        r.round = round.copied().unwrap_or(r.round);
    }
    Ok(relied)
}

/// The face `origin` is a part of.
const fn part_of(origin: Origin) -> Option<FaceId> {
    match origin {
        Origin::Face(f) => Some(f),
        _ => None,
    }
}

/// What each face of `now`, each standing for itself, became, as [`EntityChanges::kept`] says, in one
/// walk of the changes: a unit an entry, the stop polled at each.
fn became(
    mut now: Names,
    changes: &EntityChanges<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Names, OffsetError> {
    let absorbed = changes.merged.iter().flat_map(|m| &m.absorbed);
    for f in changes.removed.iter().chain(absorbed) {
        step(budget, stop)?;
        if let Some(now) = now.get_mut(f) {
            now.remove(f);
        }
    }
    let mut to = |from: Option<FaceId>, into: FaceId| {
        step(budget, stop)?;
        if let Some(now) = from.and_then(|f| now.get_mut(&f)) {
            now.insert(into);
        }
        Ok::<_, OffsetError>(())
    };
    for m in &changes.merged {
        for &f in &m.absorbed {
            to(Some(f), m.survivor)?;
        }
        for &origin in &m.taken {
            to(part_of(origin), m.survivor)?;
        }
    }
    for s in &changes.split {
        for &piece in &s.pieces {
            to(Some(s.from), piece)?;
        }
    }
    for (new, origins) in &changes.created {
        to(None, *new)?;
        for &origin in origins {
            to(part_of(origin), *new)?;
        }
    }
    Ok(now)
}

/// The round of the first of `relied` that is not proved of `body`, which `changes` made.
fn unheld(
    relied: &[Relied],
    body: &Brep,
    changes: &EntityChanges<FaceId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<FaceId>, OffsetError> {
    if relied.is_empty() {
        return Ok(None);
    }
    let wanted = themselves(relied, budget, stop)?;
    let now = became(wanted, changes, budget, stop)?;
    let mut spread = Spread::new(&now);
    for r in relied {
        let faces = spread.of(&r.on, budget, stop)?;
        let lost = faces.is_empty() && matches!(r.claim, Claim::Flat(..));
        if r.on.is_empty() || lost {
            return Ok(Some(r.round));
        }
        for &id in faces.iter() {
            step(budget, stop)?;
            let holds = match body.face(id) {
                Some(face) => r.claim.holds(face, budget, stop)?,
                None => false,
            };
            if !holds {
                return Ok(Some(r.round));
            }
        }
    }
    Ok(None)
}

impl Claim {
    /// Whether it is proved of `face`, over all of it.
    fn holds(
        &self,
        face: scx_brep::Face<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, OffsetError> {
        let Some(uv) = whole(face, budget, stop)? else {
            return Ok(false);
        };
        let left = &mut Allowance::new();
        match self {
            Self::Flat(plane, off) => {
                onward::departs(face.surface(), uv, *plane, *off, left, budget, stop)
                    .map(|off| off.is_some())
            }
            Self::Apart(circle, zone) => {
                clear_of(face.surface(), uv, circle, *zone, left, budget, stop)
            }
        }
    }
}

/// A box of parameters that holds all of `face`. [`scx_brep::Face::uv_extent`] is none: it may stop
/// short of the true extreme, by more than the resolution where the parameters are large. A side the
/// uv box took back to a period or an open end is the loops' own unless they are proved to end there
/// ([`scx_brep::Face::uv_reach_by`]), and every other the extent and its tolerance.
pub(super) fn whole(
    face: scx_brep::Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent2d>, OffsetError> {
    // the boxes of the loops, read from each use
    for _ in face.uses() {
        step(budget, stop)?;
    }
    let steps = |n: u64, budget: &mut Budget| {
        stop.check().map_err(|_| OffsetError::Stopped)?;
        budget.charge(n).map_err(|_| OffsetError::Exhausted)
    };
    let Some(reach) = face.uv_reach_by(|n| steps(n, budget))? else {
        return Ok(None);
    };
    let near = face
        .uv_enclosure_within(budget, stop)
        .map_err(|e| match e {
            CurveError::Stopped => OffsetError::Stopped,
            _ => OffsetError::Exhausted,
        })?;
    let (Some(cut), Some(near)) = (face.uv_box(), near) else {
        return Ok(Some(reach));
    };
    let side = |reach: f64, cut: f64, near: f64| if reach == cut { near } else { reach };
    Ok(Extent2d::from_bounds(
        side(reach.x_min(), cut.x_min(), near.x_min()),
        side(reach.y_min(), cut.y_min(), near.y_min()),
        side(reach.x_max(), cut.x_max(), near.x_max()),
        side(reach.y_max(), cut.y_max(), near.y_max()),
    ))
}

#[cfg(test)]
#[path = "relied_tests.rs"]
mod relied_tests;
