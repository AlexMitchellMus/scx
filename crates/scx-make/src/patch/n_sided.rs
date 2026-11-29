// Written for solidcorex. Apache-2.0.
//! The n-sided patch: `n` Coons patches round a centre, written as one sheet with its inner
//! sides shared (module docs of `patch`).

use std::sync::Arc;

use scx_brep::{
    Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord,
    RegionId, ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Curve, Curve2, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::coons::net;
use super::join::tangency;
use super::{
    H, InnerJoin, MAX_SIDES, MIN_SIDES, NSidedFaces, PatchError, PatchRefusal, PatchSide,
    PatchUnsupported, defect, held, lift, looped, project, side_bound, target, unit, worse,
};
use crate::Made;
use crate::error::{Defect, MakeError};

/// The n-sided patch bounded by `sides`, which meet end to end round one loop in the order
/// given, each running either way: a sheet of one four-sided face per side round a centre
/// (module docs of the `patch` module), the inner sides shared, and for each curve the
/// proved bound of its distance from the sheet and for each inner side the tangency
/// across it.
///
/// Each curve is halved at the middle of its parameter in standard form; the centre is the
/// mean of the middles, joined to each by a line. Face `i` is the Coons patch of the second
/// half of side `i`, the first half of side `i + 1` and the lines from their middles to the
/// centre. Three sides are made so too (three faces): a Coons patch of three would need a
/// collapsed side, which a NURBS face does not take.
///
/// # Errors
///
/// [`PatchRefusal::Count`] for fewer than [`MIN_SIDES`] or more than [`MAX_SIDES`] sides;
/// otherwise as [`super::coons`], and [`PatchUnsupported::Centre`] where a side's middle is
/// within the zone of the centre.
pub fn n_sided(
    sides: &[PatchSide],
    doc: &Document,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Made<NSidedFaces>, PatchError> {
    let n = sides.len();
    if !(MIN_SIDES..=MAX_SIDES).contains(&n) {
        return Err(PatchError::Refused(PatchRefusal::Count { given: n }));
    }
    let zone = doc.resolution().zone().mm();
    let work = looped(sides, zone)?;
    // The halves, A from the side's start to its middle and B from the middle on, sharing
    // the middle's homogeneous point.
    let mut halves = Vec::with_capacity(n);
    for side in &work {
        let (a, b) = side.work.split(0.5).map_err(PatchError::Compatible)?;
        let m = *a.points().last().ok_or(defect("a half's points"))?;
        let a = unit(&a)?;
        let b = unit(&b)?;
        let a = set_end(&a, false, m)?;
        let b = set_end(&b, true, m)?;
        halves.push((a, m, b));
    }
    let mut centre = Point3::new(0.0, 0.0, 0.0);
    for (_, m, _) in &halves {
        let p = project(*m);
        centre = Point3::new(centre.x + p.x, centre.y + p.y, centre.z + p.z);
    }
    let k = n as f64;
    let centre = Point3::new(centre.x / k, centre.y / k, centre.z / k);
    let c = lift(centre, 1.0);
    let mut lines = Vec::with_capacity(n);
    for (_, m, _) in &halves {
        if project(*m).distance(centre) <= zone {
            return Err(PatchError::Unsupported(PatchUnsupported::Centre));
        }
        lines.push(line(*m, c)?);
    }
    // Patch i: bottom B_i, right A_(i+1), top L_(i+1) reversed, left L_i.
    let mut patches = Vec::with_capacity(n);
    for i in 0..n {
        let j = (i + 1) % n;
        let (Some((_, _, b)), Some((a, _, _)), Some(li), Some(lj)) =
            (halves.get(i), halves.get(j), lines.get(i), lines.get(j))
        else {
            return Err(defect("a patch's sides"));
        };
        patches.push(net(b, a, &unit(&lj.reversed())?, li)?);
    }
    let (body, faces, inner) = sheet(&patches, &halves, centre, *doc)?;
    // The certificates: side k's half A on patch k - 1, its half B on patch k.
    let accuracy = target(*doc)?;
    let mut bounds = Vec::with_capacity(n);
    for (k, side) in work.iter().enumerate() {
        let (Some(before), Some(this)) = (patches.get((k + n - 1) % n), patches.get(k)) else {
            return Err(defect("a side's patches"));
        };
        let a = side_bound(
            before,
            side,
            [0.0, 0.5],
            [Point2::new(1.0, 0.0), Point2::new(1.0, 1.0)],
            accuracy,
            budget,
            stop,
        )?;
        let b = side_bound(
            this,
            side,
            [0.5, 1.0],
            [Point2::new(0.0, 0.0), Point2::new(1.0, 0.0)],
            accuracy,
            budget,
            stop,
        )?;
        bounds.push(worse(a, b));
    }
    let mut joins = Vec::with_capacity(n);
    for (k, &edge) in inner.iter().enumerate() {
        let (Some(this), Some(before)) = (patches.get(k), patches.get((k + n - 1) % n)) else {
            return Err(defect("an inner side's patches"));
        };
        let (Some(&fa), Some(&fb)) = (faces.get(k), faces.get((k + n - 1) % n)) else {
            return Err(defect("an inner side's faces"));
        };
        joins.push(InnerJoin {
            edge,
            faces: [fa, fb],
            tangency: tangency(this, before, budget, stop)?,
        });
    }
    Ok(Made {
        body,
        faces: NSidedFaces {
            faces,
            sides: bounds,
            joins,
        },
    })
}

/// `c` with its first (`start`) or last control point `h`.
fn set_end(c: &NurbsCurve<4>, start: bool, h: H) -> Result<NurbsCurve<4>, PatchError> {
    let mut pts = c.points().to_vec();
    let slot = if start {
        pts.first_mut()
    } else {
        pts.last_mut()
    };
    if let Some(p) = slot {
        *p = h;
    }
    NurbsCurve::new(c.knot_vector().clone(), pts, None).map_err(PatchError::Compatible)
}

/// The homogeneous line from `a` to `b` on `[0, 1]`.
fn line(a: H, b: H) -> Result<NurbsCurve<4>, PatchError> {
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(PatchError::Compatible)?;
    NurbsCurve::new(kv, vec![a, b], None).map_err(PatchError::Compatible)
}

/// An edge of a patch's iso curve over `[0, 1]`.
fn iso_edge(
    draft: &mut Draft,
    patch: &NurbsSurface<3>,
    axis: ParamAxis,
    t: f64,
    ends: [VertexId; 2],
) -> Result<EdgeId, PatchError> {
    let iso = patch.iso(axis, t).map_err(PatchError::Surface)?;
    let interval = unit_interval()?;
    Ok(draft
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: Curve::Nurbs(Arc::new(iso)),
                interval,
            },
            ends,
        ))
        .map_err(MakeError::from)?)
}

fn unit_interval() -> Result<Extent1d, PatchError> {
    Extent1d::new(0.0, 1.0).ok_or(defect("the unit interval"))
}

/// A use of `edge` with the pcurve `origin + t dir` over `[0, 1]`.
fn edge_use(
    edge: EdgeId,
    sense: Sense,
    origin: [f64; 2],
    dir: [f64; 2],
) -> Result<EdgeUse, PatchError> {
    let line = Line2::new(Point2::new(origin[0], origin[1]), Vec2::new(dir[0], dir[1]))
        .map_err(|e| PatchError::Make(MakeError::Defect(Defect::Curve(e))))?;
    Ok(EdgeUse::new(
        edge,
        sense,
        UseGeom::Pcurve {
            curve: Curve2::Line(line),
            interval: unit_interval()?,
        },
    ))
}

/// The sheet of the patches: its body, the faces, and the inner edges (`L_k` from side
/// `k`'s middle to the centre).
fn sheet(
    patches: &[NurbsSurface<3>],
    halves: &[(NurbsCurve<4>, H, NurbsCurve<4>)],
    centre: Point3,
    doc: Document,
) -> Result<(scx_brep::Brep, Vec<FaceId>, Vec<EdgeId>), PatchError> {
    let n = patches.len();
    let mut draft = Draft::new();
    let shell = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .map_err(MakeError::from)?;
    let vertex = |draft: &mut Draft, p| {
        draft
            .add_vertex(VertexRecord::new(p))
            .map_err(MakeError::from)
    };
    let vc = vertex(&mut draft, centre)?;
    let mut corners = Vec::with_capacity(n);
    let mut middles = Vec::with_capacity(n);
    for (a, m, _) in halves {
        let p = project(*a.points().first().ok_or(defect("a half's start"))?);
        corners.push(vertex(&mut draft, p)?);
        middles.push(vertex(&mut draft, project(*m))?);
    }
    let get = |v: &[VertexId], k: usize| v.get(k % n).copied().ok_or(defect("a vertex"));
    let mut half_b = Vec::with_capacity(n);
    let mut half_a = Vec::with_capacity(n);
    let mut inner = Vec::with_capacity(n);
    for k in 0..n {
        let (Some(this), Some(before)) = (patches.get(k), patches.get((k + n - 1) % n)) else {
            return Err(defect("an edge's patch"));
        };
        let (mk, pk, pk1) = (get(&middles, k)?, get(&corners, k)?, get(&corners, k + 1)?);
        half_b.push(iso_edge(&mut draft, this, ParamAxis::V, 0.0, [mk, pk1])?);
        half_a.push(iso_edge(&mut draft, before, ParamAxis::U, 1.0, [pk, mk])?);
        inner.push(iso_edge(&mut draft, this, ParamAxis::U, 0.0, [mk, vc])?);
    }
    let mut faces = Vec::with_capacity(n);
    for (i, patch) in patches.iter().enumerate() {
        let j = (i + 1) % n;
        let edge = |e: &[EdgeId], k: usize| e.get(k).copied().ok_or(defect("an edge"));
        let uses = vec![
            edge_use(edge(&half_b, i)?, Sense::Forward, [0.0, 0.0], [1.0, 0.0])?,
            edge_use(edge(&half_a, j)?, Sense::Forward, [1.0, 0.0], [0.0, 1.0])?,
            edge_use(edge(&inner, j)?, Sense::Forward, [1.0, 1.0], [-1.0, 0.0])?,
            edge_use(edge(&inner, i)?, Sense::Reversed, [0.0, 0.0], [0.0, 1.0])?,
        ];
        let record = FaceRecord::new(
            held(patch.clone()),
            [shell, shell],
            vec![LoopRecord::new(uses)],
        );
        faces.push(draft.add_face(record).map_err(MakeError::from)?);
    }
    let body = match draft.finish(&doc) {
        Ok((body, _)) => body,
        Err(un) => return Err(MakeError::Defect(Defect::Finish(un.cause)).into()),
    };
    Ok((body, faces, inner))
}
