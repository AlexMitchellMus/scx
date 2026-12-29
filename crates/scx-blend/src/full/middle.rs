// Written for solidcorex. Apache-2.0.
//! One full round over the patches of a split plane (issue 669).

use std::collections::BTreeSet;

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, FaceId, Refusal, UvSide};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_stitch::StitchError;
use scx_surface::Surface;

use super::{
    BlendedFull, Flat, Full, FullAsk, FullError, Named, SMOOTH, across, build_on, extent,
    one_solid, outlines, pay, shared,
};

/// The body the caller picked on. A wall edge can outlive the patch that bounded it.
pub(super) struct Panels<'a> {
    body: &'a Brep,
    faces: BTreeSet<FaceId>,
}

/// Only a split of the middle is undone. In particular a coplanar neighbour that
/// was not picked cannot be swallowed by the merge.
pub(super) fn round(
    body: &Brep,
    ask: &FullAsk,
    unsupported: FullError,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BlendedFull, FullError> {
    let [a, b] = &ask.sides;
    let (&first, &second) = a.first().zip(b.first()).ok_or(FullError::NoFaces)?;
    if a.iter().any(|&f| f != first) || b.iter().any(|&f| f != second) {
        return Err(unsupported);
    }
    let sides = [first, second];
    let panels = Panels {
        body,
        faces: ask.middle.iter().copied().collect(),
    };
    for &face in &panels.faces {
        one_solid(body, [first, second, face])?;
        Flat::read(body, face)?;
        outlines(body, face, budget, cx.stop)?;
    }

    // The stitcher proves that the planes agree, even with different frames.
    // It protects every edge with a fin outside the selection.
    let merged = cx
        .metered(budget, |cx| scx_stitch::merge_faces(body, &ask.middle, cx))
        .map_err(|why| match why {
            StitchError::Exhausted { limit } => FullError::Exhausted(Exhausted { limit }),
            StitchError::Cancelled => FullError::Stopped,
            _ => FullError::NotPlaced,
        })?
        .done;
    budget
        .charge(merged.report.work)
        .map_err(FullError::Exhausted)?;
    let middle = panels.single(&merged.body, sides, &merged.changes)?;
    // A cut may reach a wall or an end, or end inside the middle at another cut.
    // Restore only the vertices the removed dividers left on the rim. A true
    // corner or a branch still there must stay. A joined edge keeps an input id.
    let ends: BTreeSet<_> = merged
        .changes
        .edges
        .removed
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(scx_brep::Edge::ends)
        .collect();
    let mut draft = merged.body.edit();
    for vertex in ends {
        pay(1, budget, cx.stop)?;
        if draft.vertex(vertex).is_some() {
            match draft.join_edges_at_anew(vertex, cx.doc) {
                Ok(_) | Err(Refusal::NotACandidate | Refusal::Left(_)) => {}
                Err(Refusal::Exhausted(x)) => return Err(FullError::Exhausted(x)),
                Err(Refusal::Stopped) => return Err(FullError::Stopped),
                Err(_) => return Err(FullError::NotPlaced),
            }
        }
    }
    let (whole, joins) = draft.finish(cx.doc).map_err(|_| FullError::NotPlaced)?;
    let changes = merged.changes.then(joins, &whole, |o| o);
    let faces = Named { sides, middle };
    let round = Full::read(&whole, faces, Some(&panels), budget, cx.stop)?;
    let beside = left_out(&whole, faces, budget, cx.stop)?;
    let mut result = build_on(&whole, vec![round], None, Some(&panels), budget, cx)?;
    // One left out inside the strip is no opening: the round would take it unasked.
    for face in beside {
        pay(1, budget, cx.stop)?;
        if result.done.changes.faces.kept(face).is_empty() {
            return Err(FullError::MiddleStays { face });
        }
    }
    result.done.changes = changes.then(result.done.changes, &result.done.body, |o| o);
    Ok(result)
}

/// The faces beside the joined middle that run on in its plane and were not named.
fn left_out(
    whole: &Brep,
    faces: Named,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, FullError> {
    let zone = whole.resolution().zone().mm();
    let top = Flat::read(whole, faces.middle)?;
    let mut out = BTreeSet::new();
    for edge in outlines(whole, faces.middle, budget, stop)?
        .into_iter()
        .flatten()
    {
        let at = edge.start().point();
        let Some(next) = across(&edge, faces.middle).filter(|f| !faces.sides.contains(f)) else {
            continue;
        };
        pay(
            whole.face(next).map_or(0, |f| f.uses().count()),
            budget,
            stop,
        )?;
        let [low, high] = extent(whole, next, |p| (p - at).dot(top.out));
        if low >= -zone
            && high <= zone
            && Flat::read(whole, next)
                .is_ok_and(|f| f.out.dot(top.out) > 0.0 && f.out.cross(top.out).length() <= SMOOTH)
        {
            out.insert(next);
        }
    }
    Ok(out)
}

impl Panels<'_> {
    /// A disconnected patch, or one across a crease, would remain. Prefer
    /// the component spanning both walls, then the one with more patches.
    /// Break ties by id so reversing the picks cannot change the refusal.
    fn single(
        &self,
        joined: &Brep,
        sides: [FaceId; 2],
        changes: &scx_brep::Changes,
    ) -> Result<FaceId, FullError> {
        let merges = &changes.faces.merged;
        if let [group] = merges.as_slice()
            && self.faces.contains(&group.survivor)
            && group.absorbed.len() + 1 == self.faces.len()
            && group.absorbed.iter().all(|f| self.faces.contains(f))
        {
            return Ok(group.survivor);
        }
        let rank = |&f: &FaceId| {
            let spans = sides.iter().all(|&s| !shared(joined, f, s).is_empty());
            let took = merges
                .binary_search_by_key(&f, |m| m.survivor)
                .ok()
                .and_then(|i| merges.get(i))
                .map_or(0, |m| m.absorbed.len());
            (spans, took, std::cmp::Reverse(f))
        };
        let face = self
            .faces
            .iter()
            .copied()
            .filter(|&f| joined.face(f).is_some())
            .min_by_key(rank)
            .ok_or(FullError::NotPlaced)?;
        Err(FullError::MiddleStays { face })
    }

    /// The original middle at the rim edge reported by the edge builder.
    pub(super) fn at(&self, wall: FaceId, edge: EdgeId) -> Result<FaceId, FullError> {
        self.body
            .edge(edge)
            .and_then(|e| across(&e, wall))
            .filter(|f| self.faces.contains(f))
            .ok_or(FullError::NotPlaced)
    }

    /// The single-face width check found a corner beyond a wall. Locate it
    /// on the original patches, including one absorbed by an earlier patch.
    pub(super) fn outside(&self, place: impl Fn(Point3) -> f64, width: f64) -> Option<FaceId> {
        let zone = self.body.resolution().zone().mm();
        self.faces.iter().copied().find(|&face| {
            let [near, far] = extent(self.body, face, &place);
            near < -zone || far > width + zone
        })
    }

    /// The edge builder left a planar piece. Its interior identifies an
    /// original patch even if the piece was cut off from the joined face.
    /// A point is used only to name a refusal, never to accept the round.
    pub(super) fn owner(
        &self,
        result: &Brep,
        left: FaceId,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<FaceId, FullError> {
        let piece = result.face(left).ok_or(FullError::NotPlaced)?;
        outlines(result, left, budget, stop)?;
        let mut boundary = None;
        for uv in piece.record().inner_uvs() {
            let point = piece.surface().point(uv);
            for &face in &self.faces {
                pay(1, budget, stop)?;
                let original = self.body.face(face).ok_or(FullError::NotPlaced)?;
                let Surface::Plane(plane) = original.surface() else {
                    return Err(FullError::NotFlat { face });
                };
                let p = plane.frame().to_local(point);
                match original.record().contains_uv(Point2::new(p.x, p.y)) {
                    Some(UvSide::Inside) => return Ok(face),
                    // Inside the remnant but on a divider, either patch has material left.
                    Some(UvSide::Near) => boundary = Some(face),
                    Some(UvSide::Outside) | None => {}
                }
            }
        }
        boundary.ok_or(FullError::NotPlaced)
    }
}
