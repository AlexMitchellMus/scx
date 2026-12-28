// Written for solidcorex. Apache-2.0.
//! Sheets that close on their own beside a solid (row PF11389): each closed set of sheet faces
//! joined to no solid is made one, as the same sheets are with no solid among the operands, and
//! whatever else is left open. The pin's `StitchFaces` does the same: it sets every region's void
//! flag by nesting, a solid among the bodies or not.
//!
//! A set is read by itself, not by its operand: a face that came in one body with a solid closes
//! with loose faces as if it came alone. Only a sheet that was closed as it came, in a body with
//! material, was given so and stays the sheet it is ([`rims`]).
//!
//! The units, their signs and how they nest in each other are [`Build::solid`]'s. What is new is
//! where they lie against everything else, for a solid that was given stays what it was:
//!
//! - a unit in a void of a solid is material in that void: its outer side is the void's;
//! - a unit in a solid's material is [`NestingPending::Buried`]: filled it would count that
//!   material twice, and a cavity would take from a solid that was given whole. The pin counts it
//!   twice;
//! - anything else in the material the units get (a solid, an open sheet, a lone vertex, a wire)
//!   is buried by it, refused by the same name. The pin refuses it too. In an odd number of
//!   units it is in material; in an even one it stands in a cavity, whose region it gets.
//!
//! In is decided by every vertex: one proved outside says the two are at most in each other's
//! way, which a stitch leaves to the check, as it does for two solids. A vertex on the other's
//! faces says nothing, so sheets that stand on a solid fill; where no vertex says anything the
//! answer is [`NestingPending::Touching`]. A solid is read by its own faces, not by the sheets
//! its body came with. A wire is clear of a unit's faces along all of it, or is not decided.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_brep::op::Cx;
use scx_brep::{Brep, Draft, EdgeShape, Entity, FaceId, RegionId, ShellId, ShellRecord, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::units::Resolution;

use super::fill::{connected, is_sheet};
use super::loose::{Loose, box_floor, place_of};
use super::{Plan, Unit, finish_defect, label, lost, unit_alone};
use crate::error::{NestingPending, StitchError, StitchUnsupported, too_large};
use crate::report::Left;
use crate::stitch::Build;

/// One step of a walk: the stop asked, a unit paid.
fn step(budget: &mut Budget, stop: &Stop) -> Result<(), StitchError> {
    stop.check()?;
    Ok(budget.charge(1)?)
}

/// `n` steps of a walk that is not cut short.
fn pay(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), StitchError> {
    stop.check()?;
    Ok(budget.charge(u64::try_from(n).unwrap_or(u64::MAX))?)
}

/// Where a set of faces is: read once, asked against everything.
struct Spread {
    /// Its vertices, ascending.
    corners: Vec<VertexId>,
    bx: Extent3d,
}

impl Spread {
    /// Whether a vertex lies past `outer`, the box of closed faces, by more than it may stand
    /// from its own: the set is then outside them, or crosses them ([`super::past`]).
    fn past(
        &self,
        body: &Brep,
        outer: &Extent3d,
        res: Resolution,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, StitchError> {
        for &v in &self.corners {
            step(budget, stop)?;
            let v = body.vertex(v).ok_or_else(lost)?;
            if box_floor(outer, v.point()) > scx_brep::need::reach(v.accuracy(), res) {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// What stands beside the units, each with the unit whose cavity it is in, if it is in one.
struct Homes {
    /// By set.
    sets: Vec<Option<usize>>,
    loose: Vec<(Loose, Option<usize>)>,
}

/// What of one shell goes to one region.
#[derive(Default)]
struct Moved {
    faces: Vec<FaceId>,
    loose: Vec<Loose>,
}

/// A connected set of faces, as [`closed_sheets`] reads it.
struct Set {
    faces: Vec<FaceId>,
    /// Sheet faces, every curve edge of two fins.
    closed: bool,
    /// Not all of them were given closed.
    made: bool,
}

/// The faces of the sets of sheet faces of `d` that close on their own, every curve edge of two
/// fins, ascending; and every other connected set. A set of faces that were all `given` closed
/// stays with the others.
fn closed_sheets(
    d: &Draft,
    given: impl Fn(FaceId) -> bool,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<FaceId>, Vec<Unit>), StitchError> {
    let mut set = connected(d, budget, stop)?;
    let mut sets: BTreeMap<usize, Set> = BTreeMap::new();
    for f in d.faces().map(scx_brep::Face::id) {
        step(budget, stop)?;
        let s = sets
            .entry(union_find::root(&mut set, f.index()))
            .or_insert_with(|| Set {
                faces: Vec::new(),
                closed: true,
                made: false,
            });
        s.faces.push(f);
        s.closed &= is_sheet(d, f)?;
        s.made |= !given(f);
    }
    for e in d.edges() {
        step(budget, stop)?;
        let mut fins = e.fins();
        let Some(first) = fins.next() else { continue };
        if matches!(e.shape(), Some(EdgeShape::Curve { .. })) && fins.count() != 1 {
            let root = union_find::root(&mut set, first.face.index());
            sets.get_mut(&root).ok_or_else(lost)?.closed = false;
        }
    }
    let (mut own, mut others) = (Vec::new(), Vec::new());
    for s in sets.into_values() {
        if s.closed && s.made {
            own.extend(s.faces);
        } else {
            others.push(Unit {
                // read by no caller: the set is boxed and its vertices read
                shell: ShellId::from_raw(0),
                faces: s.faces.into_iter().map(|f| (f, false)).collect(),
            });
        }
    }
    own.sort_unstable();
    Ok((own, others))
}

/// The faces of `sheet` with an open edge, where it has material: the others of its sheets were
/// closed as they came. `None` without material, where nothing is told apart.
pub(crate) fn rims(
    sheet: &Brep,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<BTreeSet<FaceId>>, StitchError> {
    if !has_solid(sheet) {
        return Ok(None);
    }
    let mut out = BTreeSet::new();
    for e in sheet.edges() {
        step(budget, stop)?;
        let mut fins = e.fins();
        if let (EdgeShape::Curve { .. }, Some(fin), None) = (e.shape(), fins.next(), fins.next()) {
            out.insert(fin.face);
        }
    }
    Ok(Some(out))
}

fn two_sided(f: &scx_brep::Face<'_, scx_brep::Finished>) -> bool {
    let [front, back] = f.record().sides;
    front != back
}

/// `solid` without the sheets that no material of it is joined to, its ids kept.
fn solid_part<'a>(
    solid: &'a Brep,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Cow<'a, Brep>, StitchError> {
    pay(solid.faces().len(), budget, cx.stop)?;
    if solid.faces().all(|f| two_sided(&f)) {
        return Ok(Cow::Borrowed(solid));
    }
    let mut set: Vec<usize> = (0..solid.face_slots()).collect();
    for e in solid.edges() {
        step(budget, cx.stop)?;
        let mut fins = e.fins();
        let Some(first) = fins.next() else { continue };
        for fin in fins {
            step(budget, cx.stop)?;
            union_find::join(&mut set, first.face.index(), fin.face.index());
        }
    }
    let of: BTreeSet<usize> = solid
        .faces()
        .filter(two_sided)
        .map(|f| union_find::root(&mut set, f.id().index()))
        .collect();
    let faces: Vec<FaceId> = solid
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| of.contains(&union_find::root(&mut set, f.index())))
        .collect();
    let (part, _) = crate::single::piece(solid, &faces, false, true, cx)?;
    Ok(Cow::Owned(part))
}

/// The box of the faces of `b` with a side in `region`, of all of them for `None`; `None` where
/// there is none or one has no box.
fn box_of(
    b: &Brep,
    region: Option<RegionId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Extent3d>, StitchError> {
    let mut bx: Option<Extent3d> = None;
    for f in b.faces() {
        step(budget, stop)?;
        let on = |s: ShellId| {
            b.shell(s)
                .is_some_and(|s| Some(s.record().region) == region)
        };
        if region.is_some() && !f.record().sides.into_iter().any(on) {
            continue;
        }
        let Some(own) = f.bounding_box() else {
            return Ok(None);
        };
        bx = Some(bx.map_or(own, |b| b.union(own)));
    }
    Ok(bx)
}

fn size(b: &Extent3d) -> f64 {
    b.min().distance(b.max())
}

impl Build<'_> {
    /// Makes every closed set of sheet faces that no solid is joined to a solid (see the
    /// [module](self)); `left` is the edge stage's report. Whether there was one.
    ///
    /// # Errors
    ///
    /// As [`Build::solid`] for the sets' signs and nesting, and [`StitchUnsupported::Nesting`]
    /// for one in a solid's material or with something in it.
    pub(crate) fn fill_beside(
        &mut self,
        left: &[Left],
        cx: &mut Cx<'_>,
        budget: &mut Budget,
    ) -> Result<bool, StitchError> {
        let stop = cx.stop;
        let given = |f: FaceId| {
            let (operand, f) = self.name_face(f);
            matches!(self.given_rims.get(operand.index()), Some(Some(rims)) if !rims.contains(&f))
        };
        let (own, others) = closed_sheets(&self.draft, given, budget, stop)?;
        if own.is_empty() {
            return Ok(false);
        }
        // A shell the units share with what stays a sheet, a wire or a lone vertex stays theirs.
        let mut kept: BTreeSet<ShellId> = BTreeSet::new();
        for &(f, _) in others.iter().flat_map(|u| &u.faces) {
            step(budget, stop)?;
            kept.extend(self.draft.face(f).ok_or_else(lost)?.record().sides);
        }
        for s in self.draft.shells() {
            step(budget, stop)?;
            if Loose::in_shell(s.record()).next().is_some() {
                kept.insert(s.id());
            }
        }
        pay(own.len(), budget, stop)?;
        let units = self.units(own.into_iter(), left)?;
        // perf: a trial body is finished to take the signs and the points on (row PF11389)
        let work = self.draft.faces().count() + self.draft.edges().count();
        pay(work, budget, stop)?;
        let mut plan = Plan::trivial(units.len());
        let mut trial = self.draft.clone();
        let made = label(&mut trial, &units, &plan, kept.clone())?;
        let (body, _) = trial.finish_unoriented(cx.doc).map_err(finish_defect)?;
        let spread = self.spread(&body, &units, budget, stop)?;
        plan.base = self.placed(&body, &units, &spread, budget, cx)?;
        let plan = self.plan(&body, &units, (&made, plan), cx, budget)?;
        let homes = self.buries_nothing(&body, (&units, &spread), &others, &plan, cx, budget)?;
        let made = label(&mut self.draft, &units, &plan, kept)?;
        self.rehouse(&others, &homes, &plan, &made, budget, stop)?;
        Ok(true)
    }

    /// Puts what stands in a cavity of the units in that cavity's region. A shell whose contents
    /// part ways is split.
    fn rehouse(
        &mut self,
        others: &[Unit],
        homes: &Homes,
        plan: &Plan,
        made: &[(RegionId, ShellId)],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), StitchError> {
        let d = &self.draft;
        // Where what is in `shell` goes from there, by the unit whose cavity has it: a solid's
        // own shells, inside it, stay.
        let to = |shell: ShellId, home: Option<usize>| -> Result<Option<RegionId>, StitchError> {
            let Some(k) = home else { return Ok(None) };
            let own = d.shell(shell).ok_or_else(lost)?.record().region;
            let base = *plan.base.get(k).ok_or_else(lost)?;
            let cavity = made.get(k).ok_or_else(lost)?.0;
            Ok((own == base || own == RegionId::OUTSIDE).then_some(cavity))
        };
        let mut moved: BTreeMap<ShellId, BTreeMap<Option<RegionId>, Moved>> = BTreeMap::new();
        for (o, &home) in others.iter().zip(&homes.sets) {
            for &(f, _) in &o.faces {
                step(budget, stop)?;
                let [front, back] = d.face(f).ok_or_else(lost)?.record().sides;
                for shell in core::iter::once(front).chain((back != front).then_some(back)) {
                    let to = to(shell, home)?;
                    let of = moved.entry(shell).or_default().entry(to).or_default();
                    of.faces.push(f);
                }
            }
        }
        let at: BTreeMap<Loose, Option<usize>> = homes.loose.iter().copied().collect();
        for s in d.shells() {
            step(budget, stop)?;
            for x in Loose::in_shell(s.record()) {
                step(budget, stop)?;
                let to = to(s.id(), at.get(&x).copied().flatten())?;
                let of = moved.entry(s.id()).or_default().entry(to).or_default();
                of.loose.push(x);
            }
        }
        for (shell, parts) in moved {
            let whole = parts.len() == 1;
            for (to, part) in parts {
                let Some(region) = to else { continue };
                let old = self.draft.shell_mut(shell).ok_or_else(lost)?;
                if whole {
                    old.region = region;
                    continue;
                }
                let mut rec = ShellRecord::new(region);
                for x in part.loose {
                    match x {
                        Loose::Vertex(v) => rec.lone_vertices.push(v),
                        Loose::Wire(e) => rec.wires.push(e),
                    }
                }
                let lone: BTreeSet<VertexId> = rec.lone_vertices.iter().copied().collect();
                old.lone_vertices.retain(|v| !lone.contains(v));
                let wires: BTreeSet<_> = rec.wires.iter().copied().collect();
                old.wires.retain(|e| !wires.contains(e));
                let new = self.draft.add_shell(rec).map_err(too_large)?;
                for f in part.faces {
                    for side in &mut self.draft.face_mut(f).ok_or_else(lost)?.sides {
                        if *side == shell {
                            *side = new;
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Each set's vertices and box, in `body`.
    fn spread(
        &self,
        body: &Brep,
        sets: &[Unit],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Spread>, StitchError> {
        let mut out = Vec::with_capacity(sets.len());
        for u in sets {
            let mut bx: Option<Extent3d> = None;
            let mut corners = Vec::new();
            for &(f, _) in &u.faces {
                step(budget, stop)?;
                let face = body.face(f).ok_or_else(lost)?;
                let own = face.bounding_box().ok_or_else(|| self.face_query(f))?;
                bx = Some(bx.map_or(own, |b| b.union(own)));
                for use_ in face.record().loops.iter().flat_map(|l| &l.uses) {
                    step(budget, stop)?;
                    corners.extend(body.edge(use_.edge).ok_or_else(lost)?.ends());
                }
            }
            corners.sort_unstable();
            corners.dedup();
            out.push(Spread {
                corners,
                bx: bx.ok_or_else(lost)?,
            });
        }
        Ok(out)
    }

    /// The draft's region each unit lies in, by the solids as they were given: the smallest void
    /// of a solid that has it, the outside where none has.
    fn placed(
        &self,
        body: &Brep,
        units: &[Unit],
        spread: &[Spread],
        budget: &mut Budget,
        cx: &Cx<'_>,
    ) -> Result<Vec<RegionId>, StitchError> {
        let (res, stop) = (body.resolution(), cx.stop);
        let mut base = vec![(f64::INFINITY, RegionId::OUTSIDE); units.len()];
        for (i, solid) in self.sheets.iter().enumerate() {
            step(budget, stop)?;
            if !has_solid(solid) {
                continue;
            }
            let all = box_of(solid, None, budget, stop)?.ok_or_else(lost)?;
            let mut part: Option<(Cow<'_, Brep>, Extent3d)> = None;
            let mut sizes: BTreeMap<RegionId, f64> = BTreeMap::new();
            for (k, (s, base)) in spread.iter().zip(&mut base).enumerate() {
                step(budget, stop)?;
                if all.are_disjoint(&s.bx, 0.0) {
                    continue;
                }
                if part.is_none() {
                    let p = solid_part(solid, budget, cx)?;
                    let bx = box_of(&p, None, budget, stop)?.ok_or_else(lost)?;
                    part = Some((p, bx));
                }
                let (part, outer) = part.as_ref().ok_or_else(lost)?;
                if s.past(body, outer, res, budget, stop)? {
                    continue;
                }
                let r = self.region_about(part, body, (units, k), s, budget, stop)?;
                if r == RegionId::OUTSIDE {
                    continue;
                }
                let own = if let Some(&own) = sizes.get(&r) {
                    own
                } else {
                    let bx = box_of(part, Some(r), budget, stop)?.ok_or_else(lost)?;
                    sizes.insert(r, size(&bx));
                    size(&bx)
                };
                if own < base.0 {
                    let r = if i == 0 {
                        r
                    } else {
                        *self.region_at.get(&(i, r)).ok_or_else(lost)?
                    };
                    *base = (own, r);
                }
            }
        }
        Ok(base.into_iter().map(|b| b.1).collect())
    }

    /// The region of `solid` that is no material and has a vertex of unit `k` in it.
    fn region_about(
        &self,
        solid: &Brep,
        body: &Brep,
        (units, k): (&[Unit], usize),
        spread: &Spread,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<RegionId, StitchError> {
        let (operand, face) = self.first_face(units, k)?;
        let at = (operand, Entity::Face(face));
        let mut why = NestingPending::Touching;
        for &v in &spread.corners {
            step(budget, stop)?;
            match place_of(solid, body, v, budget, stop)
                .map_err(|e| self.nesting_error(e, at, v))?
            {
                Some(r) if !solid.region(r).ok_or_else(lost)?.is_solid() => return Ok(r),
                Some(_) => why = NestingPending::Buried,
                None => {}
            }
        }
        Err(nesting(at, why))
    }

    /// The unit each set of `others`, each lone vertex and each wire is in the cavity of, the
    /// smallest that has it, if one has. Refuses where one is in the material `plan` gives the
    /// units.
    fn buries_nothing(
        &self,
        body: &Brep,
        (units, spread): (&[Unit], &[Spread]),
        others: &[Unit],
        plan: &Plan,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Homes, StitchError> {
        let (res, stop) = (body.resolution(), cx.stop);
        let inner = self.spread(body, others, budget, stop)?;
        let mut loose = Vec::new();
        for s in body.shells() {
            step(budget, stop)?;
            for x in Loose::in_shell(s.record()) {
                step(budget, stop)?;
                let bx = x
                    .bounding_box(body)
                    .ok_or_else(|| self.loose_pending(x, NestingPending::Unclear))?;
                loose.push((x, bx));
            }
        }
        // The units each lies in: in an odd number it is in material.
        let mut sets_in: Vec<Vec<usize>> = vec![Vec::new(); others.len()];
        let mut loose_in: Vec<Vec<usize>> = vec![Vec::new(); loose.len()];
        for (k, outer) in spread.iter().enumerate() {
            let read = |budget: &mut Budget| {
                pay(units.get(k).ok_or_else(lost)?.faces.len(), budget, stop)?;
                unit_alone(body, units, k, plan, *cx.doc)
            };
            let mut alone = None;
            for ((o, own), within) in others.iter().zip(&inner).zip(&mut sets_in) {
                step(budget, stop)?;
                if outer.bx.are_disjoint(&own.bx, 0.0)
                    || own.past(body, &outer.bx, res, budget, stop)?
                {
                    continue;
                }
                if alone.is_none() {
                    alone = Some(read(budget)?);
                }
                let (alone, region) = alone.as_ref().ok_or_else(lost)?;
                if self.all_within(alone, *region, body, (o, own), budget, stop)? {
                    within.push(k);
                }
            }
            for ((x, own), within) in loose.iter().zip(&mut loose_in) {
                step(budget, stop)?;
                if outer.bx.are_disjoint(own, 0.0) {
                    continue;
                }
                if alone.is_none() {
                    alone = Some(read(budget)?);
                }
                let (alone, region) = alone.as_ref().ok_or_else(lost)?;
                if self.stands_in(alone, *region, body, *x, budget, stop)? {
                    within.push(k);
                }
            }
        }
        // Of the units about one thing each lies in the next, so the least box is the inmost.
        let inmost = |within: &Vec<usize>| {
            within
                .iter()
                .filter_map(|&k| Some((size(&spread.get(k)?.bx), k)))
                .min_by(|a, b| a.0.total_cmp(&b.0))
                .map(|x| x.1)
        };
        if let Some(o) = sets_in.iter().position(|w| w.len() % 2 == 1) {
            let (operand, face) = self.first_face(others, o)?;
            return Err(nesting(
                (operand, Entity::Face(face)),
                NestingPending::Buried,
            ));
        }
        if let Some(((x, _), _)) = loose.iter().zip(&loose_in).find(|(_, w)| w.len() % 2 == 1) {
            return Err(self.loose_pending(*x, NestingPending::Buried));
        }
        Ok(Homes {
            sets: sets_in.iter().map(inmost).collect(),
            loose: loose
                .iter()
                .zip(&loose_in)
                .map(|((x, _), w)| (*x, inmost(w)))
                .collect(),
        })
    }

    /// Whether every vertex of the set that tells a side is in the solid `region` of `alone`.
    fn all_within(
        &self,
        alone: &Brep,
        region: RegionId,
        body: &Brep,
        (u, spread): (&Unit, &Spread),
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, StitchError> {
        let &(f, _) = u.faces.first().ok_or_else(lost)?;
        let (operand, face) = self.name_face(f);
        let at = (operand, Entity::Face(face));
        let mut told = false;
        for &v in &spread.corners {
            step(budget, stop)?;
            match place_of(alone, body, v, budget, stop)
                .map_err(|e| self.nesting_error(e, at, v))?
            {
                Some(r) if r != region => return Ok(false),
                Some(_) => told = true,
                None => {}
            }
        }
        if told {
            Ok(true)
        } else {
            Err(nesting(at, NestingPending::Touching))
        }
    }
}

fn has_solid(b: &Brep) -> bool {
    b.regions().any(scx_brep::Region::is_solid)
}

fn nesting((operand, at): (scx_brep::Operand, Entity), why: NestingPending) -> StitchError {
    StitchError::Unsupported(StitchUnsupported::Nesting { operand, at, why })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use super::*;

    /// Every walk here goes by [`step`] and [`pay`]: each asks the stop, then pays.
    #[test]
    fn a_walk_stops_and_runs_out_at_once() {
        let stop = Stop::new();
        let mut budget = Budget::new(3);
        assert!((0..3).all(|_| step(&mut budget, &stop).is_ok()));
        assert!(matches!(
            step(&mut budget, &stop),
            Err(StitchError::Exhausted { limit: 3 })
        ));
        stop.set();
        let mut budget = Budget::unlimited();
        assert!(matches!(
            step(&mut budget, &stop),
            Err(StitchError::Cancelled)
        ));
        assert!(matches!(
            pay(9, &mut budget, &stop),
            Err(StitchError::Cancelled)
        ));
        assert_eq!(budget.used(), 0);
    }
}
