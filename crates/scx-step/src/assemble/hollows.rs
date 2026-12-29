// Written for solidcorex. Apache-2.0.
//! The closed shells of a surface model that are hollows (the pin's
//! `assembly::hollows`, #42564). A `SHELL_BASED_SURFACE_MODEL` lists shells and says of none what
//! it bounds. Each closed one is read as a solid of its own, but a file can write a solid's hollow
//! as one as well: a shell inside another that faces into its own space, as a void of a
//! `BREP_WITH_VOIDS` does. That space holds no material.
//!
//! **The rule.** A shell that faces inward and lies inside an odd number of the model's other
//! closed shells is the hollow of the innermost of them, where that one faces outward and keeps
//! clear of it. A solid inside a hollow is loose in it: its outside is the hollow's space. A shell
//! inside others that is neither stays the solid it is read as, and [`Note::ClosedShellWithin`]
//! names it: two solids do not lie in each other, so the body then holds more than the file can
//! mean.
//!
//! **What is proved.** The way a shell faces is its volume's sign
//! ([`Assembler::finish_draft`]). One point of a shell tells on which side of another it lies
//! ([`scx_check::shell_side_of`], certified rays) where the two do not meet, so a hollow is one
//! only where its faces are proved clear of the faces of the shell around it and not to cross
//! those of any other ([`scx_check::faces_touch_pairs`], the Full check's own question). The pin
//! takes points of the shell, a multiple of the tolerances off the other, for the whole of it. A
//! question left open makes no hollow: the note says so.
//!
//! **Cost.** A body of one closed shell asks nothing. Shells whose boxes are apart, or where a
//! point of one is outside the other's box, are apart without a ray. The rest is charged, a unit
//! for each pair of boxes and for each face a question is asked of, to at most half of what is
//! left of the build's budget: shells not placed by then stay as they are read, each with its
//! note, so no body is lost to the asking.
//!
//! [`Assembler::finish_draft`]: super::Assembler

use std::collections::{BTreeMap, BTreeSet};

use scx_algo::box_tree::BoxTree;
use scx_bodyq::{ShellSide, shell_box};
use scx_brep::{Brep, Draft, FaceId, FaceSide, RegionId, ShellId};
use scx_check::{Finding, Undecided, faces_touch_pairs, shell_side_of};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent3d::Extent3d;

use super::ShellPair;
use crate::import::{BuildError, HollowDoubt};

type Result<T> = core::result::Result<T, BuildError>;

/// A closed shell of a surface model, in the body whose shells face as the file wrote them.
#[derive(Clone, Copy)]
pub(super) struct Closed {
    /// Its place among the plan's shells.
    pub plan: usize,
    pub pair: ShellPair,
    /// Whether its faces point into the space it encloses.
    pub inward: bool,
}

/// What a closed shell of a surface model is to the others, each by its place in the list asked of.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Place {
    /// A solid of its own, in no other shell.
    Apart,
    /// The hollow of this one.
    HollowOf(usize),
    /// A solid loose in this hollow.
    LooseIn(usize),
    /// Within another shell (the innermost, where that is known) and not told to be a hollow, nor
    /// loose in one: a solid as read.
    Untold(Option<usize>, HollowDoubt),
}

/// The shells a shell lies in.
enum Around {
    /// These, by certified points, ascending.
    In(Vec<usize>),
    /// The side of this one is open.
    Open(usize),
}

/// How the faces of two shells meet.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Meets {
    Clear,
    Touch,
    /// They cross, or that is open.
    Cross,
}

/// The place of each of `shells`, the closed shells of one surface model in `body`.
///
/// # Errors
///
/// [`BuildError::Cancelled`]. The budget ends the asking, never the build.
pub(super) fn places(
    body: &Brep,
    shells: &[Closed],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Place>> {
    if shells.len() < 2 {
        return Ok(vec![Place::Apart; shells.len()]);
    }
    let mut half = Budget::new(budget.remaining() / 2);
    let asked = Asking {
        body,
        shells,
        budget: &mut half,
        stop,
    }
    .places();
    budget.record(half.used());
    asked
}

struct Asking<'a> {
    body: &'a Brep,
    shells: &'a [Closed],
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Asking<'_> {
    fn places(&mut self) -> Result<Vec<Place>> {
        let n = self.shells.len();
        // perf: a surface model of two closed shells or more pays its faces' boxes once here.
        // A face that cannot be enclosed leaves its shell without a box: it is not placed.
        let boxes: Vec<Option<Extent3d>> = self
            .shells
            .iter()
            .map(|s| shell_box(self.body, s.pair.inside).ok().flatten())
            .collect();
        let near = self.near(&boxes)?;
        let mut around = Vec::with_capacity(n);
        for (i, near) in near.iter().enumerate() {
            around.push(self.around(i, near, &boxes)?);
        }
        let mut out: Vec<Place> = (0..n).map(|i| self.told(i, &around)).collect();
        // A hollow is one only where its faces keep clear.
        for i in 0..n {
            if let Some(&Place::HollowOf(outer)) = out.get(i) {
                let beside = near.get(i).into_iter().flatten().copied();
                let beside: Vec<usize> = beside.filter(|&j| !lies_in(&around, j, i)).collect();
                if let Some(met) = self.met(i, outer, &beside, &around)?
                    && let Some(o) = out.get_mut(i)
                {
                    *o = Place::Untold(Some(met.0), met.1);
                }
            }
        }
        // What lies in a hollow is loose there; in a shell that turned out none, it is not told.
        let hollows: Vec<bool> = out
            .iter()
            .map(|p| matches!(p, Place::HollowOf(_)))
            .collect();
        for (i, place) in out.iter_mut().enumerate() {
            if let Place::LooseIn(outer) = *place {
                if hollows.get(outer) != Some(&true) {
                    *place = Place::Untold(Some(outer), HollowDoubt::AroundNoHollow);
                } else if let Meets::Cross = self.meets(i, outer)? {
                    *place = Place::Untold(Some(outer), HollowDoubt::Meets);
                }
            }
        }
        Ok(out)
    }

    /// For each shell, the others whose boxes meet its own; every other where the budget ends the
    /// search or a shell has no box.
    fn near(&mut self, boxes: &[Option<Extent3d>]) -> Result<Vec<Vec<usize>>> {
        let mut near = vec![Vec::new(); boxes.len()];
        let (at, known): (Vec<usize>, Vec<Extent3d>) = boxes
            .iter()
            .enumerate()
            .filter_map(|(i, b)| b.map(|b| (i, b)))
            .unzip();
        let (budget, stop) = (&mut *self.budget, self.stop);
        let pairs = BoxTree::new(&known).self_pairs_until(0.0, || {
            if stop.is_set() {
                return Err(None);
            }
            budget.charge(1).map_err(Some)
        });
        match pairs {
            Ok(pairs) => {
                for (a, b) in pairs {
                    if let (Some(&i), Some(&j)) = (at.get(a), at.get(b)) {
                        near.get_mut(i).into_iter().for_each(|l| l.push(j));
                        near.get_mut(j).into_iter().for_each(|l| l.push(i));
                    }
                }
                Ok(near)
            }
            // The budget is spent, so every question after this one is open.
            Err(Some(Exhausted { .. })) => Ok(near),
            Err(None) => Err(BuildError::Cancelled),
        }
    }

    /// The shells of `near` that shell `i` lies in.
    fn around(&mut self, i: usize, near: &[usize], boxes: &[Option<Extent3d>]) -> Result<Around> {
        let (Some(own), Some(Some(_))) = (self.shells.get(i).copied(), boxes.get(i)) else {
            return Ok(Around::Open(i));
        };
        let corner = self.body.shell(own.pair.inside).and_then(|s| {
            let (face, _) = s.faces().next()?;
            let edge = face.uses().next()?.edge();
            Some(self.body.vertex(*edge.ends().first()?)?.point())
        });
        if self.budget.remaining() == 0 {
            return Ok(Around::Open(i));
        }
        let mut found = Vec::new();
        for &j in near {
            let (Some(other), Some(Some(b))) = (self.shells.get(j).copied(), boxes.get(j)) else {
                continue;
            };
            if corner.is_some_and(|p| !b.contains_point(p, 0.0)) {
                continue;
            }
            match self.inside(own, other)? {
                Some(true) => found.push(j),
                Some(false) => {}
                None => return Ok(Around::Open(j)),
            }
        }
        Ok(Around::In(found))
    }

    /// Whether `x` lies in the space `y` encloses; `None` where that is open.
    fn inside(&mut self, x: Closed, y: Closed) -> Result<Option<bool>> {
        if self.pay(&[x, y])?.is_none() {
            return Ok(None);
        }
        let (body, stop) = (self.body, self.stop);
        match shell_side_of(body, x.pair.inside, y.pair.inside, self.budget, stop) {
            Ok(side) => {
                // The label of the side a point in the shell's space sees: an inward shell's faces
                // have their outside there.
                let within = if y.inward { y.pair.out } else { y.pair.inside };
                let within = body.shell(within).map(|s| s.region().id());
                Ok(side.map(|s| match s {
                    ShellSide::Of(r) => Some(r) == within,
                    ShellSide::Unbounded => false,
                }))
            }
            Err(e) if e.kind() == ErrorKind::Cancelled => Err(BuildError::Cancelled),
            Err(_) => Ok(None),
        }
    }

    /// A unit for each face of `shells`; `None` where the budget does not hold them.
    fn pay(&mut self, shells: &[Closed]) -> Result<Option<()>> {
        self.stop.check().map_err(|_| BuildError::Cancelled)?;
        let faces = shells
            .iter()
            .filter_map(|s| self.body.shell(s.pair.inside))
            .map(|s| s.faces().count())
            .sum::<usize>();
        Ok(self.budget.charge(faces as u64).ok())
    }

    /// What shell `i` is by the shells it lies in and the ways they face.
    fn told(&self, i: usize, around: &[Around]) -> Place {
        let inside = match around.get(i) {
            Some(Around::In(inside)) => inside,
            Some(&Around::Open(j)) => {
                return Place::Untold((j != i).then_some(j), HollowDoubt::Open);
            }
            None => return Place::Untold(None, HollowDoubt::Open),
        };
        let Some(depth) = inside.len().checked_sub(1) else {
            return Place::Apart;
        };
        // The innermost lies in all the others.
        let mut deepest = inside.iter().copied().filter(|&j| {
            matches!(around.get(j), Some(Around::In(of)) if of.len() == depth
                && of.iter().all(|k| inside.binary_search(k).is_ok()))
        });
        let (Some(outer), None) = (deepest.next(), deepest.next()) else {
            return Place::Untold(None, HollowDoubt::Open);
        };
        let inward = |k: usize| self.shells.get(k).is_some_and(|s| s.inward);
        if inside.len().is_multiple_of(2) {
            // Whichever way round it is written.
            Place::LooseIn(outer)
        } else if !inward(i) {
            Place::Untold(Some(outer), HollowDoubt::FacesOutward)
        } else if inward(outer) {
            Place::Untold(Some(outer), HollowDoubt::AroundFacesInward)
        } else {
            Place::HollowOf(outer)
        }
    }

    /// The first shell that keeps `i` from being the hollow of `outer`, and why: `outer` where the
    /// two meet, or one of `beside`, no shell that `i` lies in, where the two cross.
    fn met(
        &mut self,
        i: usize,
        outer: usize,
        beside: &[usize],
        around: &[Around],
    ) -> Result<Option<(usize, HollowDoubt)>> {
        if self.meets(i, outer)? != Meets::Clear {
            return Ok(Some((outer, HollowDoubt::Meets)));
        }
        for &j in beside.iter().filter(|&&j| !lies_in(around, i, j)) {
            if self.meets(i, j)? == Meets::Cross {
                return Ok(Some((j, HollowDoubt::Meets)));
            }
        }
        Ok(None)
    }

    /// How the faces of shells `i` and `j` meet: the pairs whose boxes come within the zone, asked
    /// as the Full check asks them. Open is [`Meets::Cross`].
    fn meets(&mut self, i: usize, j: usize) -> Result<Meets> {
        let (Some(&x), Some(&y)) = (self.shells.get(i), self.shells.get(j)) else {
            return Ok(Meets::Cross);
        };
        if self.pay(&[x, y])?.is_none() {
            return Ok(Meets::Cross);
        }
        let boxes = |s: Closed| -> Option<(Vec<FaceId>, Vec<Extent3d>)> {
            let faces = self.body.shell(s.pair.inside)?.faces();
            faces
                .map(|(f, _)| Some((f.id(), f.bounding_box()?)))
                .collect::<Option<Vec<_>>>()
                .map(|l| l.into_iter().unzip())
        };
        let (Some((fx, bx)), Some((fy, by))) = (boxes(x), boxes(y)) else {
            return Ok(Meets::Cross);
        };
        let zone = self.body.resolution().zone().mm();
        let near = BoxTree::new(&bx).pairs(&BoxTree::new(&by), zone);
        let pairs: Vec<(FaceId, FaceId)> = near
            .into_iter()
            .filter_map(|(a, b)| Some((*fx.get(a)?, *fy.get(b)?)))
            .collect();
        if pairs.is_empty() {
            return Ok(Meets::Clear);
        }
        if self.budget.charge(pairs.len() as u64).is_err() {
            return Ok(Meets::Cross);
        }
        let (list, open) = match faces_touch_pairs(self.body, &pairs, self.budget, self.stop) {
            Ok(found) => found,
            Err(e) if e.kind() == ErrorKind::Cancelled => return Err(BuildError::Cancelled),
            Err(_) => return Ok(Meets::Cross),
        };
        let touch = |f: &Finding| matches!(f, Finding::ShellsTouch { .. });
        let may_touch = |u: &Undecided| matches!(u, Undecided::ShellsTouch { .. });
        Ok(if list.is_empty() && open.is_empty() {
            Meets::Clear
        } else if list.iter().all(touch) && open.iter().all(may_touch) {
            Meets::Touch
        } else {
            Meets::Cross
        })
    }
}

/// Whether shell `i` is known to lie in shell `j`.
fn lies_in(around: &[Around], i: usize, j: usize) -> bool {
    matches!(around.get(i), Some(Around::In(of)) if of.binary_search(&j).is_ok())
}

/// Gives each of `shells` the regions its place asks for: a hollow's space is no material and its
/// faces line the solid around it, and a solid loose in a hollow has the hollow outside it. The
/// hollows' shells and regions come after the solids', each in the file's order, among those the
/// draft has for `shells`; `faces` has each face with its plan shell, and keeps its number.
/// Nothing is written where no shell is a hollow.
pub(super) fn write(
    draft: &mut Draft,
    shells: &[Closed],
    places: &[Place],
    faces: impl Iterator<Item = (usize, FaceId)>,
) {
    let hollow = |k: usize| matches!(places.get(k), Some(Place::HollowOf(_)));
    if !(0..shells.len()).any(hollow) {
        return;
    }
    // Each shell's own region, as the draft has them, and the place in that order each shell takes.
    let own: Vec<Option<RegionId>> = shells
        .iter()
        .map(|s| draft.shell_mut(s.pair.inside).map(|r| r.region))
        .collect();
    let mut order: Vec<usize> = (0..shells.len()).collect();
    order.sort_by_key(|&k| hollow(k));
    let mut slot = vec![0; shells.len()];
    for (at, &k) in order.iter().enumerate() {
        if let Some(s) = slot.get_mut(k) {
            *s = at;
        }
    }
    let region = |k: usize| own.get(*slot.get(k)?).copied().flatten();
    let mut side: BTreeMap<ShellId, ShellId> = BTreeMap::new();
    let mut at_plan: BTreeSet<usize> = BTreeSet::new();
    for (k, s) in shells.iter().enumerate() {
        let Some(to) = slot.get(k).and_then(|&at| shells.get(at)).map(|t| t.pair) else {
            continue;
        };
        side.insert(s.pair.out, to.out);
        side.insert(s.pair.inside, to.inside);
        at_plan.insert(s.plan);
        let (Some(mine), place) = (region(k), places.get(k)) else {
            continue;
        };
        let (out, inside) = match place {
            Some(&Place::HollowOf(outer)) => (Some(mine), region(outer)),
            Some(&Place::LooseIn(outer)) => (region(outer), Some(mine)),
            _ => (Some(RegionId::OUTSIDE), Some(mine)),
        };
        for (shell, region) in [(to.out, out), (to.inside, inside)] {
            if let (Some(r), Some(region)) = (draft.shell_mut(shell), region) {
                r.region = region;
            }
        }
        if let Some(r) = draft.region_mut(mine) {
            r.solid = !hollow(k);
        }
    }
    if order.is_sorted() {
        return;
    }
    for (_, f) in faces.filter(|(plan, _)| at_plan.contains(plan)) {
        if let Some(r) = draft.face_mut(f) {
            r.sides = [FaceSide::Front, FaceSide::Back].map(|s| {
                let was = r.side(s);
                side.get(&was).copied().unwrap_or(was)
            });
        }
    }
}
