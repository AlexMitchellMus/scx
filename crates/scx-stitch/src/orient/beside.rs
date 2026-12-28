// Written for solidcorex. Apache-2.0.
//! Sheets that close on their own beside a solid (row PF11389): each closed set of sheet faces
//! joined to no solid is made one, as the same sheets are with no solid among the operands, and
//! whatever else is left open. The pin's `StitchFaces` does the same: it sets every region's void
//! flag by nesting, a solid among the bodies or not.
//!
//! The units, their signs and how they nest in each other are [`Build::solid`]'s. What is new is
//! where they lie against everything else, for a solid that was given stays what it was:
//!
//! - a unit in a void of a solid is material in that void: its outer side is the void's;
//! - a unit in a solid's material is [`NestingPending::Buried`]: filled it would count that
//!   material twice, and a cavity would take from a solid that was given whole. The pin counts it
//!   twice;
//! - anything else in the material a unit gets (a solid, an open sheet, a lone vertex, a wire) is
//!   buried by it, refused by the same name. The pin refuses it too.
//!
//! In is decided by every vertex: one proved outside says the two are at most in each other's
//! way, which a stitch leaves to the check, as it does for two solids. A vertex on the other's
//! faces says nothing, so sheets that stand on a solid fill; where no vertex says anything the
//! answer is [`NestingPending::Touching`].

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, Entity, FaceId, RegionId, ShellId, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;

use super::fill::{connected, is_sheet};
use super::loose::{Loose, place_of};
use super::{Plan, Unit, finish_defect, label, lost, past, unit_alone};
use crate::error::{NestingPending, StitchError, StitchUnsupported};
use crate::report::Left;
use crate::stitch::Build;

/// The box of the unit `u` of `body`; the face that has none otherwise, or `None` for no face.
fn box_of(body: &Brep, u: &Unit) -> Result<Extent3d, Option<FaceId>> {
    let mut bx: Option<Extent3d> = None;
    for &(f, _) in &u.faces {
        let own = body
            .face(f)
            .and_then(scx_brep::Face::bounding_box)
            .ok_or(Some(f))?;
        bx = Some(bx.map_or(own, |b| b.union(own)));
    }
    bx.ok_or(None)
}

/// The vertices of the unit `u` of `body`, ascending.
fn vertices_of(body: &Brep, u: &Unit) -> Result<BTreeSet<VertexId>, StitchError> {
    let mut out = BTreeSet::new();
    for &(f, _) in &u.faces {
        let face = body.face(f).ok_or_else(lost)?;
        for use_ in face.record().loops.iter().flat_map(|l| &l.uses) {
            out.extend(body.edge(use_.edge).ok_or_else(lost)?.ends());
        }
    }
    Ok(out)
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
        let (own, others) = self.closed_sheets()?;
        if own.is_empty() {
            return Ok(false);
        }
        // A shell the units share with what stays a sheet, a wire or a lone vertex stays theirs.
        let mut kept: BTreeSet<ShellId> = BTreeSet::new();
        for &(f, _) in others.iter().flat_map(|u| &u.faces) {
            kept.extend(self.draft.face(f).ok_or_else(lost)?.record().sides);
        }
        kept.extend(self.draft.shells().filter_map(|s| {
            let rec = s.record();
            (!rec.wires.is_empty() || !rec.lone_vertices.is_empty()).then(|| s.id())
        }));
        let units = self.units(own.into_iter(), left)?;
        // perf: a trial body is finished to take the signs and the points on (row PF11389)
        let mut plan = Plan::trivial(units.len());
        let mut trial = self.draft.clone();
        let made = label(&mut trial, &units, &plan, kept.clone())?;
        let (body, _) = trial.finish_unoriented(cx.doc).map_err(finish_defect)?;
        plan.base = self.placed(&body, &units, budget, cx.stop)?;
        let plan = self.plan(&body, &units, (&made, plan), cx, budget)?;
        let about = self.buries_nothing(&body, &units, &others, &plan, cx, budget)?;
        let made = label(&mut self.draft, &units, &plan, kept)?;
        // What stands in a cavity of the units has that cavity about it.
        for (o, k) in others.iter().zip(about) {
            let Some(k) = k else { continue };
            let base = *plan.base.get(k).ok_or_else(lost)?;
            let (cavity, _) = *made.get(k).ok_or_else(lost)?;
            for &(f, _) in &o.faces {
                let sides = self.draft.face(f).ok_or_else(lost)?.record().sides;
                for shell in sides {
                    let rec = self.draft.shell_mut(shell).ok_or_else(lost)?;
                    if rec.region == base {
                        rec.region = cavity;
                    }
                }
            }
        }
        Ok(true)
    }

    /// The faces of the sets of sheet faces that close on their own, every curve edge of two
    /// fins, ascending; and every other connected set. A sheet that a solid came with stays.
    fn closed_sheets(&self) -> Result<(Vec<FaceId>, Vec<Unit>), StitchError> {
        let d = &self.draft;
        let mut set = connected(d);
        let mut sets: BTreeMap<usize, (Vec<FaceId>, bool)> = BTreeMap::new();
        for f in d.faces().map(scx_brep::Face::id) {
            let (faces, closed) = sets
                .entry(union_find::root(&mut set, f.index()))
                .or_insert_with(|| (Vec::new(), true));
            faces.push(f);
            let (operand, _) = self.name_face(f);
            *closed &= is_sheet(d, f)? && !has_solid(self.sheet(operand.index())?);
        }
        for e in d.edges() {
            let mut fins = e.fins();
            let Some(first) = fins.next() else { continue };
            if matches!(e.shape(), Some(EdgeShape::Curve { .. })) && fins.count() != 1 {
                let root = union_find::root(&mut set, first.face.index());
                sets.get_mut(&root).ok_or_else(lost)?.1 = false;
            }
        }
        let (mut own, mut others) = (Vec::new(), Vec::new());
        for (faces, closed) in sets.into_values() {
            if closed {
                own.extend(faces);
            } else {
                others.push(Unit {
                    // read by no caller: the set is boxed and its vertices read
                    shell: ShellId::from_raw(0),
                    faces: faces.into_iter().map(|f| (f, false)).collect(),
                });
            }
        }
        own.sort_unstable();
        Ok((own, others))
    }

    /// The draft's region each unit lies in, by the solids as they were given: the void of the
    /// smallest that has it in one, the outside where none has.
    fn placed(
        &self,
        body: &Brep,
        units: &[Unit],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<RegionId>, StitchError> {
        let res = body.resolution();
        let mut base = vec![(f64::INFINITY, RegionId::OUTSIDE); units.len()];
        for (i, solid) in self.sheets.iter().enumerate() {
            if !has_solid(solid) {
                continue;
            }
            let all = Unit {
                shell: ShellId::from_raw(0),
                faces: solid.faces().map(|f| (f.id(), false)).collect(),
            };
            let outer = box_of(solid, &all).map_err(|_| lost())?;
            let size = outer.min().distance(outer.max());
            for (k, (u, base)) in units.iter().zip(&mut base).enumerate() {
                budget.charge(1)?;
                stop.check()?;
                if past(body, u, &outer, res)? {
                    continue;
                }
                let r = self.region_about(solid, body, units, k, budget, stop)?;
                if r != RegionId::OUTSIDE && size < base.0 {
                    let r = if i == 0 {
                        r
                    } else {
                        *self.region_at.get(&(i, r)).ok_or_else(lost)?
                    };
                    *base = (size, r);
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
        units: &[Unit],
        k: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<RegionId, StitchError> {
        let (operand, face) = self.first_face(units, k)?;
        let at = (operand, Entity::Face(face));
        let mut why = NestingPending::Touching;
        for v in vertices_of(body, units.get(k).ok_or_else(lost)?)? {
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

    /// The unit each set of `others` is in the cavity of, the deepest that has it, if one has.
    /// Refuses where a set, a lone vertex or a wire is in the material `plan` gives the units.
    fn buries_nothing(
        &self,
        body: &Brep,
        units: &[Unit],
        others: &[Unit],
        plan: &Plan,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Vec<Option<usize>>, StitchError> {
        let (res, stop) = (body.resolution(), cx.stop);
        let query = |f: Option<FaceId>| f.map_or_else(lost, |f| self.face_query(f));
        let boxes = |of: &[Unit]| -> Result<Vec<Extent3d>, StitchError> {
            of.iter().map(|u| box_of(body, u).map_err(query)).collect()
        };
        let (outer, inner) = (boxes(units)?, boxes(others)?);
        let loose = Loose::of(body);
        // The units each other set lies in: in an odd number it is in material.
        let mut within: Vec<Vec<usize>> = vec![Vec::new(); others.len()];
        for (k, bx) in outer.iter().enumerate() {
            stop.check()?;
            let mut alone = None;
            for ((o, own), within) in others.iter().zip(&inner).zip(&mut within) {
                budget.charge(1)?;
                if bx.are_disjoint(own, 0.0) || past(body, o, bx, res)? {
                    continue;
                }
                if alone.is_none() {
                    alone = Some(unit_alone(body, units, k, plan, *cx.doc)?);
                }
                let (alone, region) = alone.as_ref().ok_or_else(lost)?;
                if self.all_within(alone, *region, body, o, budget, stop)? {
                    within.push(k);
                }
            }
            for &x in &loose {
                budget.charge(1)?;
                let own = x
                    .bounding_box(body)
                    .ok_or_else(|| self.loose_pending(x, NestingPending::Unclear))?;
                if bx.are_disjoint(&own, 0.0) {
                    continue;
                }
                if alone.is_none() {
                    alone = Some(unit_alone(body, units, k, plan, *cx.doc)?);
                }
                let (alone, region) = alone.as_ref().ok_or_else(lost)?;
                self.keeps_out(alone, *region, body, x, budget, stop)?;
            }
        }
        if let Some(o) = within.iter().position(|w| w.len() % 2 == 1) {
            let (operand, face) = self.first_face(others, o)?;
            return Err(nesting(
                (operand, Entity::Face(face)),
                NestingPending::Buried,
            ));
        }
        Ok(within
            .into_iter()
            .map(|w| w.into_iter().max_by_key(|&k| plan.depth.get(k).copied()))
            .collect())
    }

    /// Whether every vertex of `u` that tells a side is in the solid `region` of `alone`.
    fn all_within(
        &self,
        alone: &Brep,
        region: RegionId,
        body: &Brep,
        u: &Unit,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, StitchError> {
        let &(f, _) = u.faces.first().ok_or_else(lost)?;
        let (operand, face) = self.name_face(f);
        let at = (operand, Entity::Face(face));
        let mut told = false;
        for v in vertices_of(body, u)? {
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
