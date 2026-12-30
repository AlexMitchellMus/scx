// Written for solidcorex. Apache-2.0.
//! Whether a round by its width has that width on the body built (row `PF12367`).
//!
//! The width of a round is the distance between its two feet, the lines where the ball touches the two
//! faces it was asked between ([`crate::Size::ChordWidth`]). At a corner such a round is built as the
//! radius it is ([`crate::by_radius`]), and a face narrower than the ball's foot stands back takes that
//! foot away: the ball comes to rest on the face's far edge, or a wall beside it cuts the round off. The
//! body is then the one of that radius, and nowhere on it do two feet stand the width asked apart.
//!
//! So it is asked of the faces made, not of a size: a round has its width where both feet bound it and
//! nothing else does but what ends it. These end it: another round or a corner's patch, and the
//! faces at the ends of the edge asked, or of the edges it runs on into. Any other face beside it that is
//! not touched along a foot stands in the round's way, along all of it or a part.
//!
//! A foot is told by the normals: there the round's own is the face's.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, Use, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::Support;
use scx_surface::{Surface, SurfaceError};

use crate::chain::rolls_on;
use crate::insert::InsertError;
use crate::{BlendAsk, Blended, MadeBlend};

/// How far the normals at a foot may stand apart, radians: a net's fit and a pcurve's bound turn them by
/// far less, and the ball by this much is `1e-4` of its radius off its foot.
const AT_FOOT: f64 = 1e-4;

/// Where along an edge the round is read, as shares of its interval: off its middle and its ends, where
/// a round may cross a foot.
const READ_AT: [f64; 3] = [0.23, 0.52, 0.81];

/// The first of `widths`, edges of `body` asked by a width in `asks`, whose round in `made` has not that width.
///
/// # Errors
///
/// A spent budget or a stop.
// perf: on a round by a width at a corner only: three normals of the round and two feet for each edge
// round it, and the uses of the body's faces at the ends of the edges asked
pub(crate) fn lost(
    body: &Brep,
    (asks, widths): (&[BlendAsk], &BTreeSet<EdgeId>),
    made: &Blended,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<EdgeId>, InsertError> {
    let runs = Runs::new(body, widths, budget, stop)?;
    // the rounds and the corners' own faces
    let mut blends: BTreeSet<FaceId> = made.made.iter().map(crate::MadeFace::face).collect();
    blends.extend(made.corners.iter().flat_map(|c| c.faces.iter().copied()));
    let now = made.done.changes.faces.kept_index(|n| {
        stop.check().map_err(|_| InsertError::Stopped)?;
        budget.charge(n as u64).map_err(InsertError::Exhausted)
    })?;
    for m in &made.made {
        // (a piece an earlier step of the blend cut has an id of its own: its ask tells it)
        let piece = || {
            let ask = asks.get(m.ask).map_or(&[][..], |a| a.edges.as_slice());
            body.edge(m.edge).is_none() && ask.iter().any(|e| widths.contains(e))
        };
        if !widths.contains(&m.edge) && !piece() {
            continue;
        }
        let blend = match &m.blend {
            MadeBlend::Rolled(b) => b,
            // the ball touches one face and an edge
            MadeBlend::OnEdge(_) => return Ok(Some(m.edge)),
            // the largest that fits: its feet are the lines where it meets the next
            MadeBlend::Filled { .. } => continue,
        };
        let Some(face) = made.done.body.face(m.face) else {
            continue;
        };
        let supports = blend.supports().each_ref().map(Support::surface);
        // the faces it ends on, as they are now
        let mut ends = BTreeSet::new();
        for f in runs.ends_of(m.edge) {
            budget.charge(1)?;
            ends.extend(now.of(f));
        }
        let mut feet = [false; 2];
        for u in face.uses() {
            budget.charge(1)?;
            stop.check().map_err(|_| InsertError::Stopped)?;
            let at = foot(face.surface(), u, supports, budget, stop)?;
            if let Some(foot) = at.and_then(|i| feet.get_mut(i)) {
                *foot = true;
                continue;
            }
            let Some(edge) = made.done.body.edge(u.record().edge) else {
                continue;
            };
            let mut beside = edge.fins().map(|f| f.face).filter(|&f| f != m.face);
            if beside.any(|f| !blends.contains(&f) && !ends.contains(&f)) {
                return Ok(Some(m.edge));
            }
        }
        if feet != [true; 2] {
            return Ok(Some(m.edge));
        }
    }
    Ok(None)
}

/// Which of `supports` the round `s` touches all along `u`; `None` for neither.
fn foot(
    s: &Surface,
    u: Use<'_>,
    supports: [&Surface; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<usize>, InsertError> {
    let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
        return Ok(None);
    };
    'support: for (i, support) in supports.into_iter().enumerate() {
        for share in READ_AT {
            budget.charge(1)?;
            let t = along(*interval, share);
            let Some(own) = normal(s, u.uv_at(t)) else {
                continue 'support;
            };
            let foot = match support.invert(curve.point(t), None, None, budget, stop) {
                Ok(found) => found.foot().at,
                Err(SurfaceError::Exhausted(e)) => return Err(InsertError::Exhausted(e)),
                Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
                Err(_) => continue 'support,
            };
            let touches = |n: Vec3| n.cross(own).length() <= AT_FOOT;
            if !normal(support, foot).is_some_and(touches) {
                continue 'support;
            }
        }
        return Ok(Some(i));
    }
    Ok(None)
}

/// The place `share` of the way along `t`.
fn along(t: Extent1d, share: f64) -> f64 {
    t.min() + share * (t.max() - t.min())
}

/// The normal of `s` at `uv`.
fn normal(s: &Surface, uv: scx_num::vector2d::Point2) -> Option<Vec3> {
    s.normal(uv, [Approach::Above; 2]).map(UnitVec3::as_vec)
}

/// The edges asked by a width, and the faces of the body at the ends of each run of them.
struct Runs {
    /// The faces at the ends of the edges each one runs on into, and at its own.
    ends: BTreeMap<EdgeId, BTreeSet<FaceId>>,
}

impl Runs {
    fn new(
        body: &Brep,
        widths: &BTreeSet<EdgeId>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, InsertError> {
        let mut at: BTreeMap<VertexId, Vec<EdgeId>> = BTreeMap::new();
        for &e in widths {
            budget.charge(1)?;
            stop.check().map_err(|_| InsertError::Stopped)?;
            for v in ends(body, e) {
                at.entry(v).or_default().push(e);
            }
        }
        let mut faces: BTreeMap<VertexId, BTreeSet<FaceId>> = BTreeMap::new();
        for &v in at.keys() {
            stop.check().map_err(|_| InsertError::Stopped)?;
            let found = faces.entry(v).or_default();
            for e in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
                budget.charge(1)?;
                found.extend(e.fins().map(|f| f.face));
            }
        }
        let mut out = BTreeMap::new();
        for &first in widths {
            let mut run = BTreeSet::from([first]);
            let mut open = vec![first];
            let mut near = BTreeSet::new();
            while let Some(e) = open.pop() {
                budget.charge(1)?;
                stop.check().map_err(|_| InsertError::Stopped)?;
                for v in ends(body, e) {
                    near.extend(faces.get(&v).into_iter().flatten().copied());
                    for &next in at.get(&v).into_iter().flatten() {
                        budget.charge(1)?;
                        if !run.contains(&next) && rolls_on(body, e, next, v, None).unwrap_or(false)
                        {
                            run.insert(next);
                            open.push(next);
                        }
                    }
                }
            }
            out.insert(first, near);
        }
        Ok(Self { ends: out })
    }

    /// The faces at the ends of the run of `e`; of every run for an edge that is a piece of one.
    fn ends_of(&self, e: EdgeId) -> impl Iterator<Item = FaceId> + '_ {
        let own = self.ends.get(&e);
        let all = self.ends.values().filter(move |_| own.is_none());
        own.into_iter().chain(all).flatten().copied()
    }
}

/// The ends of `e`.
fn ends(body: &Brep, e: EdgeId) -> BTreeSet<VertexId> {
    let edge = body.edge(e).into_iter();
    edge.flat_map(scx_brep::Edge::ends).collect()
}
