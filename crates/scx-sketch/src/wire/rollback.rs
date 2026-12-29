// Written for solidcorex. Apache-2.0.
//! What a wire solve gives up: the classes of points that go back to where they were, with
//! everything that was held against them, and the points placed with the curves that can't be
//! built through them put back.

use std::collections::{BTreeMap, BTreeSet};

use scx_num::budget::{Stop, Stopped};
use scx_num::vector3d::Point3;

use super::solve::{ACCEPT, MAX_COORD, dist};
use super::{CurveShape, WireCurve, WireSystem, arc_through};

/// Constraints that fail as one, with the classes of points that go back when they do: a
/// solved group, or one constraint between fixed points.
#[derive(Default)]
struct Unit {
    ids: Vec<usize>,
    moves: Vec<usize>,
}

/// The classes a solve gives up, and the constraints that failed.
///
/// A class goes back once, and each unit held against it fails then, whichever of them is found
/// first. One that never moved doesn't go back. The work is linear in the units' sizes.
#[derive(Default)]
pub(super) struct Rollback {
    units: Vec<Unit>,
    /// The units held against the place of a class that hasn't gone back.
    readers: BTreeMap<usize, Vec<usize>>,
    /// The classes left where their points were, in the order they went back.
    back: Vec<usize>,
    is_back: BTreeSet<usize>,
    /// The classes that are fixed where all their points stand: they have nowhere to go back
    /// to, so what is held against them still holds.
    still: BTreeSet<usize>,
    /// The constraints that failed, each once, in the order they did.
    failing: Vec<usize>,
    named: BTreeSet<usize>,
}

impl Rollback {
    /// Adds the constraints `ids`, which take the classes `moves` back when they fail and are
    /// held against the places of `reads`. They fail at once where one of those is back
    /// already.
    pub(super) fn add(&mut self, ids: Vec<usize>, moves: Vec<usize>, reads: &[usize]) -> usize {
        let unit = self.units.len();
        self.units.push(Unit { ids, moves });
        if reads.iter().any(|c| self.is_back(*c)) {
            self.reject(unit);
        } else {
            for c in reads {
                self.readers.entry(*c).or_default().push(unit);
            }
        }
        unit
    }

    /// Notes the classes of `class` that `fixed` holds where all their points stand in `at`,
    /// but for those given up already: which place two fixes hold such a one at is open.
    pub(super) fn note_still(
        &mut self,
        fixed: &BTreeMap<usize, Point3>,
        class: &[usize],
        at: &[Point3],
    ) {
        if fixed.is_empty() {
            return;
        }
        let moved: BTreeSet<usize> = (class.iter().zip(at))
            .filter(|(c, at)| fixed.get(c).is_some_and(|to| !same(*to, **at)))
            .map(|(c, _)| *c)
            .collect();
        self.still = (fixed.keys().copied())
            .filter(|c| !moved.contains(c) && !self.is_back(*c))
            .collect();
    }

    /// Whether class `c` stays where its points were.
    pub(super) fn is_back(&self, c: usize) -> bool {
        self.is_back.contains(&c)
    }

    /// Names the constraints that failed.
    pub(super) fn name(&mut self, ids: impl IntoIterator<Item = usize>) {
        for id in ids {
            if self.named.insert(id) {
                self.failing.push(id);
            }
        }
    }

    /// Fails `unit`: its constraints are named and its classes go back.
    pub(super) fn reject(&mut self, unit: usize) {
        if let Some(unit) = self.units.get_mut(unit).map(core::mem::take) {
            self.name(unit.ids);
            self.put_back(unit.moves);
        }
    }

    /// Leaves `classes` where their points were, and fails every unit held against one.
    pub(super) fn put_back(&mut self, classes: impl IntoIterator<Item = usize>) {
        let mut todo: Vec<usize> = classes.into_iter().collect();
        while let Some(c) = todo.pop() {
            if self.still.contains(&c) || !self.is_back.insert(c) {
                continue;
            }
            self.back.push(c);
            for unit in self.readers.remove(&c).unwrap_or_default() {
                if let Some(unit) = self.units.get_mut(unit).map(core::mem::take) {
                    self.name(unit.ids);
                    todo.extend(unit.moves);
                }
            }
        }
    }

    /// Whether every constraint holds, and those that failed.
    pub(super) fn report(self) -> (bool, Vec<usize>) {
        (
            self.failing.is_empty() && self.back.is_empty(),
            self.failing,
        )
    }
}

/// What the solve made of each class of points.
pub(super) struct Classes<'a> {
    /// The class of each point.
    pub(super) of: &'a [usize],
    /// Where each class goes.
    pub(super) places: &'a BTreeMap<usize, Point3>,
    /// The unit of the group that solved a class.
    pub(super) group_of: &'a BTreeMap<usize, usize>,
    /// The joins and fixes that its points didn't meet where they were, and how far they were
    /// off.
    pub(super) movers: &'a BTreeMap<usize, Vec<(usize, f64)>>,
}

/// How far two places are apart along the axis they are farthest along, as a join's residuals
/// have it: without end where one is no number.
pub(super) fn off(a: Point3, b: Point3) -> f64 {
    let d = a - b;
    [d.x, d.y, d.z].iter().fold(0.0, |far: f64, d| {
        if d.is_nan() {
            f64::INFINITY
        } else {
            far.max(d.abs())
        }
    })
}

/// Of what is each off by some distance, what is to blame for a curve that broke or for points
/// held apart: all that is off by more than a constraint may be ([`ACCEPT`]), and everything where
/// nothing is.
pub(super) fn to_blame(by: &[(usize, f64)]) -> impl Iterator<Item = usize> {
    let any = by.iter().any(|(_, off)| *off > ACCEPT);
    by.iter()
        .filter(move |(_, off)| !any || *off > ACCEPT)
        .map(|(what, _)| *what)
}

/// The points of each class and the curves through each point.
struct Uses {
    points: Vec<Vec<usize>>,
    curves: Vec<Vec<usize>>,
}

impl Uses {
    fn of(sys: &WireSystem, class: &[usize]) -> Self {
        let n = sys.points.len();
        let mut uses = Self {
            points: vec![Vec::new(); n],
            curves: vec![Vec::new(); n],
        };
        for (s, c) in class.iter().enumerate() {
            if let Some(points) = uses.points.get_mut(*c) {
                points.push(s);
            }
        }
        for (i, w) in sys.curves.iter().enumerate() {
            for at in uses.curves.get_mut(w.slots()).into_iter().flatten() {
                at.push(i);
            }
        }
        uses
    }
}

/// The classes to blame for a broken curve, each after its cause: the group that solved it, or
/// itself where none did.
type Blamed<'a> = BTreeSet<(Result<&'a usize, usize>, usize)>;

/// A curve that several causes broke.
struct Waiting<'a> {
    /// Those that have not gone back.
    by: Blamed<'a>,
    /// Whether a point of it has gone back since it was read.
    changed: bool,
}

/// Whether there is more than one cause.
fn several(by: &Blamed<'_>) -> bool {
    by.first().map(|(cause, _)| cause) != by.last().map(|(cause, _)| cause)
}

/// Every point where its class goes, but for the classes `rolled` leaves where they were.
///
/// A curve that can no longer be built through its moved points (an arc's points now in a
/// line) goes back to where it was, and so does a point placed out of the space. What moved it
/// fails: the group that solved the point, and the joins and fixes it didn't meet
/// ([`to_blame`]). The rest stay placed. The curves are judged in rounds, all of one round as
/// the points then stand, so their order changes nothing; from the second round on they are
/// those with a point that went back and those still broken.
///
/// Where a curve broke by one cause alone, a group or a class no group solved, that goes back
/// whatever else does. A round with such causes puts back only them: a curve broken by several
/// may stand without one of these. Only where there are none does all that is blamed go back.
///
/// The points read are added to `work`. A curve that stood is read again only beside a point
/// that went back, and one that several causes broke only once one of them is left, or none of
/// the curves has a single cause: so long curves are not read whole each round.
///
/// # Errors
///
/// [`Stopped`] when `stop` is set.
pub(super) fn place(
    sys: &WireSystem,
    classes: &Classes<'_>,
    rolled: &mut Rollback,
    work: &mut f64,
    stop: &Stop,
) -> Result<Vec<Point3>, Stopped> {
    let was = &sys.points;
    let mut placed: Vec<Point3> = was
        .iter()
        .zip(classes.of)
        .map(|(at, c)| match classes.places.get(c) {
            Some(to) if !rolled.is_back(*c) => *to,
            _ => *at,
        })
        .collect();
    // The classes that go back whatever else does: those that moved a point to a place out of
    // the space, and the one cause of a curve that can't be built.
    let mut at_fault: BTreeSet<usize> = (placed.iter().zip(was).zip(classes.of))
        .filter(|((to, at), _)| !in_range(**to) && !same(**to, **at))
        .map(|(_, c)| *c)
        .collect();
    let mut seen = rolled.back.len();
    // The curves to judge: whole, or one that stood beside the point of it that went back.
    let mut open: Vec<(usize, Option<usize>)> = (0..sys.curves.len()).map(|i| (i, None)).collect();
    // The classes of one group go back together.
    let cause = |c: usize| (classes.group_of.get(&c).ok_or(c), c);
    // The curves that several causes broke.
    let mut waiting: BTreeMap<usize, Waiting<'_>> = BTreeMap::new();
    let mut uses = None;
    loop {
        let mut broken = Vec::new();
        let mut judged = None;
        for (i, beside) in open.drain(..) {
            if judged == Some(i) {
                continue;
            }
            stop.check()?;
            let Some(w) = sys.curves.get(i) else {
                continue;
            };
            // One that names points that are not there is none.
            let (Some(fit), Some(from), Some(of)) = (
                placed.get(w.slots()),
                was.get(w.slots()),
                classes.of.get(w.slots()),
            ) else {
                continue;
            };
            let mut whole = beside.is_none();
            if let (Some(w), Some(s)) = (waiting.get_mut(&i), beside) {
                if let Some(c) = classes.of.get(s) {
                    w.by.remove(&cause(*c));
                }
                w.changed = true;
                if several(&w.by) {
                    continue;
                }
                waiting.remove(&i);
                whole = true;
            }
            let read = match beside {
                Some(s) if !whole && w.shape != CurveShape::Arc => {
                    let k = s.saturating_sub(w.first);
                    let end = k.saturating_add(2).min(fit.len());
                    fit.get(k.saturating_sub(1)..end).unwrap_or(fit)
                }
                _ => fit,
            };
            *work += read.len() as f64;
            if rebuilds(w, read) {
                if whole {
                    judged = Some(i);
                }
                continue;
            }
            judged = Some(i);
            *work += fit.len() as f64;
            let moved: Vec<(usize, f64)> = (fit.iter().zip(from).zip(of))
                .filter(|((to, at), c)| to != at && !rolled.is_back(**c))
                .map(|((to, at), c)| (*c, off(*to, *at)))
                .collect();
            let by: BTreeSet<_> = to_blame(&moved).map(cause).collect();
            if several(&by) {
                let changed = false;
                waiting.insert(i, Waiting { by, changed });
            } else if !by.is_empty() {
                at_fault.extend(by.into_iter().map(|(_, c)| c));
                broken.push(i);
            }
        }
        if at_fault.is_empty() {
            // Some may stand by now.
            open.extend(
                waiting
                    .iter()
                    .filter(|(_, w)| w.changed)
                    .map(|(i, _)| (*i, None)),
            );
            if !open.is_empty() {
                waiting.retain(|_, w| !w.changed);
                continue;
            }
            for (i, w) in core::mem::take(&mut waiting) {
                at_fault.extend(w.by.into_iter().map(|(_, c)| c));
                broken.push(i);
            }
        }
        if at_fault.is_empty() {
            return Ok(placed);
        }
        for c in core::mem::take(&mut at_fault) {
            rolled.name(to_blame(classes.movers.get(&c).map_or(&[], Vec::as_slice)));
            if let Some(group) = classes.group_of.get(&c) {
                rolled.reject(*group);
            }
            rolled.put_back([c]);
        }
        let uses = uses.get_or_insert_with(|| Uses::of(sys, classes.of));
        open.extend(broken.into_iter().map(|i| (i, None)));
        for c in rolled.back.iter().skip(seen) {
            for s in uses.points.get(*c).into_iter().flatten() {
                // A point that stayed changes no curve.
                if let (Some(to), Some(at)) = (placed.get_mut(*s), was.get(*s))
                    && !same(*to, *at)
                {
                    *to = *at;
                    let curves = uses.curves.get(*s).into_iter().flatten();
                    open.extend(curves.map(|i| (*i, Some(*s))));
                }
            }
        }
        seen = rolled.back.len();
        // Those to read whole first.
        open.sort_unstable();
    }
}

/// Whether two places are one, also where a coordinate is no number.
fn same(a: Point3, b: Point3) -> bool {
    [(a.x, b.x), (a.y, b.y), (a.z, b.z)]
        .iter()
        .all(|(a, b)| a == b || (a.is_nan() && b.is_nan()))
}

/// A position a sketch accepts: finite and within [`MAX_COORD`].
pub(super) fn in_range(p: Point3) -> bool {
    [p.x, p.y, p.z]
        .iter()
        .all(|c| c.is_finite() && c.abs() < MAX_COORD)
}

/// Whether a drawn curve can be built again through `fit`: every point in range, neighbouring
/// points apart, an arc's three points on a circle (the pin's rebuild of a moved curve).
fn rebuilds(curve: &WireCurve, fit: &[Point3]) -> bool {
    if fit.iter().any(|p| !in_range(*p)) {
        return false;
    }
    match curve.shape {
        CurveShape::Arc => match fit {
            [a, b, c] => arc_through(*a, *b, *c).is_some(),
            _ => false,
        },
        CurveShape::Through | CurveShape::Control => fit.windows(2).all(|w| match w {
            [a, b] => dist(*a, *b) >= 1e-9,
            _ => true,
        }),
    }
}
