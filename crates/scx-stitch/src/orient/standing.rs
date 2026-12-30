// Written for solidcorex. Apache-2.0.
//! What only stands against a filled space (issue 1059). A space is filled where every other set
//! of faces is proved clear of it and no two faces brought together cross; but bodies are made to
//! stand against each other, and there the faces are not clear, and two that lie on each other
//! count as crossing. Both questions are asked again here of what the filling would leave:
//!
//! - **Of another solid** ([`Lumps::stand_apart`]): each connected set is taken as the solid it
//!   would be, the filled one with its spaces, and the two only touch where their insides are
//!   proved not to overlap ([`scx_bodyq::contact`]). What stands apart so is not in the space
//!   either, and none of its faces goes through one of the filled set's.
//! - **Of the solid's own face** ([`Lumps::ends_on`]): a sheet may end on a face the filling takes
//!   out, the floor of a hood's well flat on the cube under the hood. That face parts nothing any
//!   more, so a sheet that keeps to its open side is the skin of one solid there. It has to be a
//!   plane, with the sheet's face proved nowhere behind it.
//!
//! Two faces that both stay and lie on each other in one solid, one hood's roof on the lower side
//! of another's, are neither: that solid would have no room between two of its faces.

use std::collections::{BTreeMap, BTreeSet};

use scx_base::union_find;
use scx_bodyq::{Interiors, face_range_along, round_range_along};
use scx_brep::op::Cx;
use scx_brep::{Brep, Draft, EdgeShape, Face, FaceId, FaceSide, Finished, RegionId, ShellId};
use scx_curve::Curve;
use scx_num::budget::Budget;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use super::crossed::{How, Met, insides};
use super::fill::{is_sheet, is_solid, region_of};
use super::{Plan, Unit, lost, pay, unit_alone};
use crate::error::StitchError;
use crate::stitch::Build;

/// The connected sets of faces as the solids the filling would leave.
pub(super) struct Lumps<'a> {
    /// The trial body, its ids the draft's, with every face the filling removes.
    body: &'a Brep,
    /// The build, with the stitched draft.
    build: &'a Build<'a>,
    /// The draft with its spaces filled.
    made: &'a Draft,
    /// The faces the filling removes.
    gone: BTreeSet<FaceId>,
    /// Each face's connected set, by [`union_find`].
    set: Vec<usize>,
    /// The faces of each set that stay, ascending; empty until a set is asked for.
    staying: BTreeMap<usize, Vec<FaceId>>,
    /// Each set's solid once it is asked; `None` where it is none.
    solids: BTreeMap<usize, Option<Brep>>,
    /// Whether two sets, the lesser first, are proved to stand apart.
    apart: BTreeMap<(usize, usize), bool>,
}

impl<'a> Lumps<'a> {
    pub(super) fn new(
        body: &'a Brep,
        (build, made): (&'a Build<'a>, &'a Draft),
        gone: &[FaceId],
        set: Vec<usize>,
    ) -> Self {
        Self {
            body,
            build,
            made,
            gone: gone.iter().copied().collect(),
            set,
            staying: BTreeMap::new(),
            solids: BTreeMap::new(),
            apart: BTreeMap::new(),
        }
    }

    /// Whether the sets `a` and `b` are of are two, each a solid, whose insides are proved not to
    /// overlap.
    // perf: one contact search for each two sets that meet (issue 1059)
    pub(super) fn stand_apart(
        &mut self,
        a: FaceId,
        b: FaceId,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<bool, StitchError> {
        let [i, j] = [a, b].map(|f| union_find::root(&mut self.set, f.index()));
        let pair = (i.min(j), i.max(j));
        if i == j {
            return Ok(false);
        }
        if let Some(&told) = self.apart.get(&pair) {
            return Ok(told);
        }
        for k in [i, j] {
            if !self.solids.contains_key(&k) {
                let solid = self.solid(k, cx, budget)?;
                self.solids.insert(k, solid);
            }
        }
        let zone = cx.doc.resolution().zone();
        let told = match [i, j].map(|k| self.solids.get(&k).and_then(Option::as_ref)) {
            // Faces clear of each other are not enough: one solid may lie in the other.
            [Some(a), Some(b)] if known_near(a, b, zone, budget)? => {
                insides(a, b, zone, budget, cx.stop)?.told == Interiors::Disjoint
            }
            _ => false,
        };
        self.apart.insert(pair, told);
        Ok(told)
    }

    /// The set `k` as a solid of its own: a solid by its outer skin, and sheets that close as the
    /// solid they are made later. `None` where a sheet stays open, joined to a solid or not, or the
    /// skin is a void's: material about it would have no end.
    fn solid(
        &mut self,
        k: usize,
        cx: &Cx<'_>,
        budget: &mut Budget,
    ) -> Result<Option<Brep>, StitchError> {
        let (mut skin, mut sheets) = (Vec::new(), Vec::new());
        if self.staying.is_empty() {
            for f in self.body.faces().map(Face::id) {
                pay(1, budget, cx.stop)?;
                if !self.gone.contains(&f) {
                    let of = union_find::root(&mut self.set, f.index());
                    self.staying.entry(of).or_default().push(f);
                }
            }
        }
        for f in self.staying.remove(&k).unwrap_or_default() {
            pay(1, budget, cx.stop)?;
            let mut solid = [false; 2];
            for (solid, side) in solid.iter_mut().zip(FaceSide::BOTH) {
                let region = region_of(self.made, (f, side))?;
                *solid = is_solid(self.made, region)?;
                if !*solid && region != RegionId::OUTSIDE {
                    return Ok(None);
                }
            }
            match solid {
                [true, true] => {}
                [false, false] => sheets.push(f),
                [front, _] => skin.push((f, front)),
            }
        }
        // Parity does not say which side of a sheet is its inside.
        let sides: &[bool] = if sheets.is_empty() {
            &[false]
        } else {
            &[false, true]
        };
        let units = if sheets.is_empty() {
            vec![Unit {
                // read by no caller: the unit is copied by its faces
                shell: ShellId::from_raw(0),
                faces: skin,
            }]
        } else if skin.is_empty() {
            match self.build.units(sheets.into_iter(), &[]) {
                Ok(units) => units,
                // open, or it cannot be oriented
                Err(StitchError::Refused(_) | StitchError::Unsupported(_)) => return Ok(None),
                Err(e) => return Err(e),
            }
        } else {
            return Ok(None);
        };
        let mut plan = Plan::trivial(1);
        for &flipped in sides {
            plan.flipped = vec![flipped];
            match unit_alone(self.body, &units, 0, &plan, *cx.doc, budget, cx.stop) {
                Ok((solid, _)) => return Ok(Some(solid)),
                // inside out, or not one closed shell
                Err(StitchError::Defect(_)) => {}
                Err(e) => return Err(e),
            }
        }
        Ok(None)
    }

    /// Whether, of two faces that meet, one is a sheet's that only ends on the other, a plane
    /// face of the solid that the filling takes out.
    pub(super) fn ends_on(&self, m: &Met) -> Result<bool, StitchError> {
        let (sheet, taken) = match [m.a, m.b].map(|f| self.gone.contains(&f)) {
            [false, true] => (m.a, m.b),
            [true, false] => (m.b, m.a),
            _ => return Ok(false),
        };
        if !is_sheet(&self.build.draft, sheet)? {
            return Ok(false);
        }
        let face = |f| self.body.face(f).ok_or_else(lost);
        let Surface::Plane(plane) = face(taken)?.surface() else {
            return Ok(false);
        };
        let front = region_of(&self.build.draft, (taken, FaceSide::Front))?;
        let up: Vec3 = plane.frame().z().into();
        let out = if is_solid(&self.build.draft, front)? {
            -up
        } else {
            up
        };
        let level = out.dot(plane.frame().origin().to_vec());
        let zone = self.body.resolution().zone().mm();
        if lowest(face(sheet)?, out, zone).is_none_or(|z| z < level - m.allowed.mm()) {
            return Ok(false);
        }
        if !m.on_one_surface(self.body)? {
            // all of it on the open side, it goes through nothing
            return Ok(m.how != How::Cross);
        }
        // Flat on the face taken out, it is skin only with the material toward that face.
        let Surface::Plane(plane) = face(sheet)?.surface() else {
            return Ok(false);
        };
        let toward = if out.dot(plane.frame().z().into()) > 0.0 {
            FaceSide::Back
        } else {
            FaceSide::Front
        };
        is_solid(self.made, region_of(self.made, (sheet, toward))?)
    }
}

/// Whether what `a` and `b` have near each other is known to the zone. A face, an edge or a corner
/// known less well may reach into the other, whatever its curves and surfaces say.
fn known_near(a: &Brep, b: &Brep, zone: Length, budget: &mut Budget) -> Result<bool, StitchError> {
    for (x, y) in [(a, b), (b, a)] {
        let Some(bx) = y.bounding_box() else {
            return Ok(false);
        };
        for f in x.faces() {
            budget.charge(1)?;
            if f.rim_accuracy().is_some_and(|r| r.length() > zone)
                && f.bounding_box().is_none_or(|f| f.intersect(bx).is_some())
            {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// A bound below `d . p` over every point `p` of `face`, `d` a unit, by what its records allow past
/// the zone: of a flat face with straight edges by its corners, for it lies between them, else by
/// its surface. `None` where there is none.
fn lowest(face: Face<'_, Finished>, d: Vec3, zone: f64) -> Option<f64> {
    let flat = matches!(face.surface(), Surface::Plane(_));
    let mut corners: Option<f64> = None;
    for use_ in face.uses() {
        let edge = use_.edge();
        if !flat
            || !matches!(
                edge.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        {
            corners = None;
            break;
        }
        for v in [edge.start(), edge.end()] {
            let at = d.dot(v.point().to_vec());
            corners = Some(corners.map_or(at, |c| c.min(at)));
        }
    }
    let low = if let Some(z) = corners {
        z
    } else {
        let low = face_range_along(face, d).ok()?.lo;
        round_range_along(face, d).map_or(low, |r| low.max(r.lo))
    };
    let loose = face.rim_accuracy().map_or(0.0, |a| a.length().mm() - zone);
    Some(low - loose.max(0.0))
}
