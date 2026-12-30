// Written for solidcorex. Apache-2.0.
//! A patch on the outline of a flat sheet (#2759): it bounds the sheet itself and no hole in it. Laid
//! beside the sheet it would cover it a second time, so it takes the sheet's place, on the outline's
//! own edges and facing the way the sheet does. The pin's `patch_edges` makes the same face, alone.
//!
//! The sheet is every face reached from the rim across shared edges, all within less than the resolution of
//! one plane: one face or many, planes or nets. What else the body holds stays. A rim inside the sheet that
//! was not picked goes with the faces round it: the patch fills the whole outline.
//!
//! **Outline or hole.** The one rim of a flat sheet is its outline. Of several the loop's area tells, by
//! its proved sign: about the face it is a loop of, or else about the sheet's plane. Where neither can
//! be read (a sheet of several nets with several rims) the loop is taken as a hole, as before.

use std::collections::{BTreeSet, VecDeque};

use scx_brep::{
    Brep, Document, Draft, EdgeId, EdgeUse, Entity, Face, FaceId, FaceRecord, LoopRecord, ShellId,
    UseGeom, VertexId,
};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::tol::least_apart_along;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_surface::{Plane, Surface, plane_bound};

use super::{
    Fail, Fill, Placed, Run, STATIONS, defect, holed, pcurve_fail, plane_of, raise_to, sides_of,
};
use crate::error::{RepairDefect, RepairError};

/// A flat sheet whose outline is patched.
pub(super) struct Sheet {
    /// Its faces, all replaced by the patch.
    faces: BTreeSet<FaceId>,
    /// The edges and vertices only they use, off the outline.
    edges: BTreeSet<EdgeId>,
    vertices: BTreeSet<VertexId>,
    pub sides: [ShellId; 2],
    /// Its plane, facing as its faces do.
    frame: Frame,
    /// The outline as the sheet runs it, from its lowest edge.
    pub outline: Vec<Run>,
    /// How far its edges may stand off the plane: the resolution, or the widest accuracy recorded of
    /// one of them.
    within: Length,
}

/// What the reading is charged to.
struct Meter<'a> {
    budget: &'a mut Budget,
    stop: &'a Stop,
}

impl Meter<'_> {
    fn pay(&mut self, n: u64) -> Result<(), RepairError> {
        self.stop.check().map_err(|_| RepairError::Cancelled)?;
        let out = |_| RepairError::Exhausted { item: 0, work: 0 };
        self.budget.charge(n).map_err(out)
    }

    /// Pays for the face's box over its trims and for what it keeps.
    fn region(&mut self, face: Face<'_>) -> Result<(), RepairError> {
        for u in face.uses() {
            self.pay(1 + u.geom().stored_points())?;
        }
        face.uv_box_by(|n| self.pay(n)).map(drop)
    }

    /// Whether the loop is proved to bound its region on `surface` from outside.
    fn is_outer(&mut self, surface: &Surface, l: &LoopRecord) -> Result<bool, RepairError> {
        for u in &l.uses {
            self.pay(1 + u.geom.stored_points())?;
        }
        let outer = l.is_outer_paid(surface, |n| self.pay(n as u64))?;
        Ok(outer == Some(true))
    }
}

/// The faces reached from the rim, and their edges.
struct Reached {
    faces: BTreeSet<FaceId>,
    nets: Vec<FaceId>,
    /// The first plane met.
    plane: Option<Plane>,
    /// The edges with a face on one side only, and those between two.
    open: BTreeSet<EdgeId>,
    inner: BTreeSet<EdgeId>,
}

/// The flat sheet that the open loop `hole`, run as a hole of it, is the outline of; `None` where it is
/// a hole, or what it bounds is not proved flat.
// perf: the walk ends at the first face off the plane, so a missing wall of a solid is told from the
// face or two beside it. A large flat sheet is read whole.
pub(super) fn outlined(
    body: &Brep,
    hole: &[Run],
    doc: Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Sheet>, RepairError> {
    let bug = || RepairError::Defect(RepairDefect::Draft);
    let mut meter = Meter { budget, stop };
    let zone = body.resolution().zone().mm();
    meter.pay(1 + hole.len() as u64)?;
    let Some(first) = hole.first() else {
        return Ok(None);
    };
    let from = body.edge(first.edge).ok_or_else(bug)?;
    let from = from.fins().next().ok_or_else(bug)?.face;
    let sides = body.face(from).ok_or_else(bug)?.record().sides;
    let flat = flat_within(body, hole)?;
    let Some(reached) = reach(body, from, sides, flat, &mut meter)? else {
        return Ok(None);
    };
    let rim: BTreeSet<EdgeId> = hole.iter().map(|r| r.edge).collect();
    if !rim.is_subset(&reached.open) {
        return Ok(None);
    }
    // A hole runs against the faces round it. The patch takes their place, so it runs as they do.
    let mut outline = holed::reversed(hole);
    outline.rotate_right(1);
    let frame = match reached.plane {
        Some(p) => *p.frame(),
        None => match plane_round(body, &outline, zone, &mut meter)? {
            Some(frame) => frame,
            None => return Ok(None),
        },
    };
    for &id in &reached.nets {
        let net = body.face(id).ok_or_else(bug)?;
        meter.region(net)?;
        // With what the net goes on by past an open end that a trim reaches.
        let Some(over) = net.uv_reach_by(|n| meter.pay(n))? else {
            return Ok(None);
        };
        let over = [over.x_interval(), over.y_interval()].map(|i| Ivl::new(i.min(), i.max()));
        let plane = (frame.origin(), frame.z().as_vec());
        if !scx_surface::net_on_plane_by(net.surface(), over, plane, flat, |n| meter.pay(n))? {
            return Ok(None);
        }
    }
    let mut within = body.resolution().zone();
    for r in &outline {
        let edge = body.edge(r.edge).ok_or_else(bug)?;
        if let Some(own) = edge.accuracy() {
            within = Length::from_mm(within.mm().max(own.acc.length().mm()));
        }
    }
    let mut sheet = Sheet {
        faces: reached.faces,
        edges: &reached.inner | &(&reached.open - &rim),
        vertices: BTreeSet::new(),
        sides,
        frame,
        outline,
        within,
    };
    if reached.open.len() > rim.len() {
        // A plane read from the loop itself always faces so that the loop is an outline.
        let known = reached.plane.is_some();
        if !is_outline(body, &sheet, from, known, doc, &mut meter)? {
            return Ok(None);
        }
    }
    let on_rim: BTreeSet<VertexId> = hole.iter().flat_map(|r| [r.start, r.end]).collect();
    for &e in &sheet.edges {
        for v in body.edge(e).ok_or_else(bug)?.ends() {
            if on_rim.contains(&v) || sheet.vertices.contains(&v) {
                continue;
            }
            let mut alone = true;
            for at in body.vertex(v).ok_or_else(bug)?.edges() {
                meter.pay(1)?;
                alone &= sheet.edges.contains(&at.id());
            }
            if alone {
                sheet.vertices.insert(v);
            }
        }
    }
    Ok(Some(sheet))
}

/// How far a face of a flat sheet may stand off its plane: less than the resolution. One that stands off by
/// exactly that is a shape of its own and stays (D190), also where it is drawn a rounding under it
/// ([`least_apart_along`], the way that rounds most from the places the loop reaches).
fn flat_within(body: &Brep, hole: &[Run]) -> Result<f64, RepairError> {
    let mut at = [0.0_f64; 3];
    for r in hole {
        let v = body.vertex(r.start);
        let p = v.ok_or(RepairError::Defect(RepairDefect::Draft))?.point();
        for (a, c) in at.iter_mut().zip([p.x, p.y, p.z]) {
            *a = a.max(c.abs());
        }
    }
    let [x, y, z] = at;
    let res = body.resolution();
    let least = least_apart_along(res, Vec3::new(x, y, z), at);
    // Where the rounding is more than that rule allows for, by its own limit.
    Ok(least
        .map_or_else(|| res.zone().mm() * (15.0 / 16.0), Length::mm)
        .next_down())
}

/// The faces joined to `from` across shared edges; `None` as soon as one is neither a plane within
/// `zone` of the first, facing its way, nor a net, or where the faces are not one sheet with `sides` on
/// both.
fn reach(
    body: &Brep,
    from: FaceId,
    sides: [ShellId; 2],
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Reached>, RepairError> {
    let bug = || RepairError::Defect(RepairDefect::Draft);
    let mut of = Reached {
        faces: BTreeSet::from([from]),
        nets: Vec::new(),
        plane: None,
        open: BTreeSet::new(),
        inner: BTreeSet::new(),
    };
    let mut next = VecDeque::from([from]);
    while let Some(id) = next.pop_front() {
        meter.pay(1)?;
        let face = body.face(id).ok_or_else(bug)?;
        if face.record().sides != sides || sides[0] != sides[1] {
            return Ok(None);
        }
        match face.surface() {
            Surface::Plane(p) => match &of.plane {
                None => of.plane = Some(*p),
                Some(q) => {
                    // At one corner first, which tells a wall without reading its trims.
                    let at = |b: Option<Extent3d>| {
                        b.is_some_and(|b| plane_bound(p, q, &b).is_ok_and(|gap| gap <= zone))
                    };
                    let corner = face.uses().next().map(|u| u.start().point());
                    if !at(corner.and_then(|c| Extent3d::from_corners(c, c))) {
                        return Ok(None);
                    }
                    meter.region(face)?;
                    if !at(face.surface_box()) {
                        return Ok(None);
                    }
                }
            },
            Surface::Nurbs(_) => of.nets.push(id),
            _ => return Ok(None),
        }
        for u in face.uses() {
            meter.pay(1)?;
            let edge = u.edge();
            let mut fins = edge.fins();
            match (fins.next(), fins.next(), fins.next()) {
                (Some(_), None, _) => {
                    of.open.insert(edge.id());
                }
                // Two uses that run against each other: both faces face one way.
                (Some(a), Some(b), None) if a.sense != b.sense => {
                    of.inner.insert(edge.id());
                    for f in [a.face, b.face] {
                        if of.faces.insert(f) {
                            next.push_back(f);
                        }
                    }
                }
                _ => return Ok(None),
            }
        }
    }
    Ok(Some(of))
}

/// The plane the loop `runs` lies on within `zone`, facing so that it runs counter-clockwise.
fn plane_round(
    body: &Brep,
    runs: &[Run],
    zone: f64,
    meter: &mut Meter<'_>,
) -> Result<Option<Frame>, RepairError> {
    let sides = sides_of(body, runs).map_err(|_| RepairError::Defect(RepairDefect::Draft))?;
    for (curve, _, _) in &sides {
        let poles = match curve {
            Curve::Nurbs(net) => net.points().len() as u64,
            _ => 0,
        };
        meter.pay(STATIONS as u64 + poles)?;
    }
    Ok(plane_of(&sides, zone))
}

/// Whether the loop is the outline of a `sheet` with other rims, by the proved sign of its area: of the
/// face `from` it is a loop of, or on the plane, where that is `known` to face as the sheet does.
fn is_outline(
    body: &Brep,
    sheet: &Sheet,
    from: FaceId,
    known: bool,
    doc: Document,
    meter: &mut Meter<'_>,
) -> Result<bool, RepairError> {
    let bug = || RepairError::Defect(RepairDefect::Draft);
    let rim: BTreeSet<EdgeId> = sheet.outline.iter().map(|r| r.edge).collect();
    let face = body.face(from).ok_or_else(bug)?;
    let whole =
        |l: &&LoopRecord| l.uses.len() == rim.len() && l.uses.iter().all(|u| rim.contains(&u.edge));
    if let Some(l) = face.record().loops.iter().find(whole) {
        return meter.is_outer(face.surface(), l);
    }
    if !known {
        return Ok(false);
    }
    // Several faces share the loop: it is drawn on the plane, on a draft of its own.
    meter.pay(sheet.outline.len() as u64)?;
    let mut draft = body.edit();
    let id = match sheet.face_in(&mut draft, doc, meter.budget, meter.stop) {
        Ok((id, _)) => id,
        Err(Fail::Error(e)) => return Err(e),
        Err(Fail::Item(_)) => return Ok(false),
    };
    let made = draft.face(id).ok_or_else(bug)?.record();
    let lone = made.loops.first().ok_or_else(bug)?;
    meter.is_outer(&made.surface, lone)
}

impl Sheet {
    /// The body without the sheet, its outline left with no face.
    pub fn taken_off(&self, body: &Brep) -> Result<Draft, RepairError> {
        let bug = || RepairError::Defect(RepairDefect::Draft);
        let mut draft = body.edit();
        for &f in &self.faces {
            draft.remove_face(f).ok_or_else(bug)?;
        }
        for &e in &self.edges {
            draft.remove_edge(e).ok_or_else(bug)?;
        }
        for &v in &self.vertices {
            draft.remove_vertex(v).ok_or_else(bug)?;
        }
        Ok(draft)
    }

    /// The patch in `draft`: the sheet's plane inside its outline.
    fn face_in(
        &self,
        draft: &mut Draft,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(FaceId, Vec<scx_brep::Projected>), Fail> {
        let uses = self.outline.iter();
        // A placeholder the writer replaces.
        let uses =
            uses.map(|r| EdgeUse::new(r.edge, r.sense, UseGeom::Point(Point2::new(0.0, 0.0))));
        let face = FaceRecord::new(
            Surface::Plane(Plane::new(self.frame)),
            self.sides,
            vec![LoopRecord::new(uses.collect())],
        );
        let face = draft.add_face(face).map_err(|_| defect())?;
        let edges: Vec<EdgeId> = self.outline.iter().map(|r| r.edge).collect();
        let projected = draft
            .write_pcurves_projecting(face, &doc, self.within, budget, stop)
            .map_err(|cause| pcurve_fail(stop, &edges, cause))?;
        Ok((face, projected))
    }

    /// The patch in the sheet's place in `draft`, an edge that stands farther off the plane than it
    /// says raised to that.
    pub fn place(
        &self,
        draft: &mut Draft,
        doc: Document,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Placed, Fail> {
        stop.check()
            .map_err(|_| Fail::Error(RepairError::Cancelled))?;
        budget
            .charge(1)
            .map_err(|_| Fail::Error(RepairError::Exhausted { item: 0, work: 0 }))?;
        let (face, projected) = self.face_in(draft, doc, budget, stop)?;
        let mut raised = Vec::new();
        for p in projected {
            let at = Entity::Edge(p.edge);
            raise_to(draft, at, p.gap.upper(), doc.resolution(), &mut raised)?;
        }
        Ok(Placed {
            fill: Fill::Plane,
            faces: vec![face],
            inner: Vec::new(),
            jumps: Vec::new(),
            raised,
            matched: None,
            iso: None,
            owed: Vec::new(),
        })
    }
}
