// Written for solidcorex. Apache-2.0.
//! A face's poles that a closed chain's band takes with it (issue 1087): the rail of a chain that
//! runs all the way round its support passes a pole of it, so the pole lies between the edge and
//! the rail, in the strip the blend takes off. What is left of the support then has another shape
//! in its parameters than it had, which no re-ending of its seam makes.
//!
//! [`crate::short_seam`] reads the same for a round on a ball, before the trace and in closed form.
//! Here it is read off the traced rails, so for any size, section and surface, a net as the net it is.
//!
//! **Decided from the way the rail runs round the parameters.** On a surface that closes one way
//! (a ball's `u`) the parameters are a band, once round in `u`, its poles the band's two borders.
//! The rail, its links end to end, each moved by whole periods to start where the one before ends,
//! is one closed curve on it without crossings, and what is kept lies on its left (the way its edge's
//! uses run in the face's loop). Where it comes back to its own start in `u` it does not run round the
//! band, and it bounds a disc there. With the disc on its left, no pole is kept: they were all in the
//! strip, whether the edge itself ran round one of them, or they stood in the face with the edge a
//! hole beside them. The face is then that disc, the rail its whole border: it needs no seam and has no
//! pole. (A border that crosses the seam's meridian goes on over it in the next period, as a face a
//! Boolean leaves there does.)
//!
//! Which side the disc is on is the sign of the area the rail bounds in the parameters, read at
//! points of it at two spacings that have to agree ([`area`]).
//!
//! **Only where nothing else is on the face**: the chain's edges, the face's own seams and its
//! poles. With another edge on it (a hole) the face is left as it is, and the blend refused as before.
//! So is a rail that runs round the band past one of two poles: what is kept has the other pole still,
//! and a seam to it that starts on the rail.

use scx_brep::{Brep, EdgeId, EdgeShape, EdgeUse, FaceId, VertexId};
use scx_num::frame::Sense;
use scx_num::vector2d::{Point2, Vec2};

use crate::geom::BlendFace;
use crate::plan::Plan;

/// What goes with the strip a closed chain's band takes off a face with all of its poles.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct PolesGone {
    /// The face.
    pub(crate) face: FaceId,
    /// Its own seams, and its poles' collapsed edges.
    pub(crate) edges: Vec<EdgeId>,
    /// The vertices only those edges have.
    pub(crate) vertices: Vec<VertexId>,
}

/// The faces whose poles all lie in the band of one of the chains `all` (module docs).
// perf: a walk over the uses of each support of a chain, and 768 points of its rail on one with a pole
pub(crate) fn gone(body: &Brep, plan: &Plan, all: &[Vec<BlendFace>]) -> Vec<PolesGone> {
    // the seams the plan took out already ([`crate::short_seam`], [`crate::ball_seam`])
    let read = |face: FaceId| {
        plan.corners().iter().any(|c| {
            c.short_seams().iter().any(|s| s.face == face)
                || c.own_seams().iter().any(|s| s.face == face)
        })
    };
    let mut out: Vec<PolesGone> = Vec::new();
    for got in all {
        let mut faces: Vec<FaceId> = got
            .iter()
            .flat_map(BlendFace::rails)
            .filter(|r| !r.is_pole())
            .map(crate::geom::FaceRail::face)
            .collect();
        faces.sort_unstable();
        faces.dedup();
        for face in faces {
            if !read(face) && !out.iter().any(|g| g.face == face) {
                out.extend(gone_on(body, got, face));
            }
        }
    }
    out
}

/// [`gone`] of the chain `got` on `face`.
fn gone_on(body: &Brep, got: &[BlendFace], face: FaceId) -> Option<PolesGone> {
    let f = body.face(face)?;
    let (mut own, mut poles, mut rims) = (Vec::new(), false, Vec::new());
    for u in f.record().loops.iter().flat_map(|l| &l.uses) {
        let e = body.edge(u.edge)?;
        if matches!(e.shape(), EdgeShape::Collapsed) {
            poles = true;
            own.push(u.edge);
        } else if e.fins().all(|x| x.face == face) {
            own.push(u.edge);
        } else {
            // an edge of no link of the chain: something else is on the face
            let link = got.iter().find(|g| g.edges().single() == Some(u.edge))?;
            rims.push((u, link));
        }
    }
    if !poles || rims.is_empty() {
        return None;
    }
    let on_left = area(body, face, &rims)? > 0.0;
    if !on_left {
        return None;
    }
    own.sort_unstable();
    own.dedup();
    let mut vertices: Vec<VertexId> = own
        .iter()
        .filter_map(|&e| body.edge(e))
        .flat_map(scx_brep::Edge::ends)
        .collect();
    vertices.sort_unstable();
    vertices.dedup();
    let only_own =
        |v: &VertexId| (body.vertex(*v)).is_some_and(|v| v.edges().all(|e| own.contains(&e.id())));
    vertices.retain(only_own);
    Some(PolesGone {
        face,
        edges: own,
        vertices,
    })
}

/// The points each link's rail is read at, first and again twice as near.
const POINTS: u32 = 256;

/// The area the rails of `rims` on `face` bound in its parameters, on their left: more than nought
/// for a disc on the left of them. `None` where they are not one closed curve, or one that runs
/// round, or where the area read at two spacings is not told from nought.
fn area(body: &Brep, face: FaceId, rims: &[(&EdgeUse, &BlendFace)]) -> Option<f64> {
    let domain = body.face(face)?.surface().domain();
    let periods = [domain.u.period(), domain.v.period()];
    // one closed curve: each edge starts at the vertex the one before ends at
    let ends = |u: &EdgeUse| -> Option<[VertexId; 2]> {
        let [a, b] = body.edge(u.edge)?.ends();
        Some(match u.sense {
            Sense::Forward => [a, b],
            Sense::Reversed => [b, a],
        })
    };
    let spans: Vec<[VertexId; 2]> = rims.iter().map(|(u, _)| ends(u)).collect::<Option<_>>()?;
    let next = spans.iter().cycle().skip(1);
    if !spans.iter().zip(next).all(|(a, b)| a[1] == b[0]) {
        return None;
    }
    let coarse = bounded(face, rims, periods, POINTS)?;
    let fine = bounded(face, rims, periods, 2 * POINTS)?;
    // (written so that an area that is not a number is not told)
    ((fine - coarse).abs() < 0.25 * fine.abs()).then_some(fine)
}

/// The area the rails bound, by the polygon through `n` points a link.
fn bounded(
    face: FaceId,
    rims: &[(&EdgeUse, &BlendFace)],
    periods: [Option<f64>; 2],
    n: u32,
) -> Option<f64> {
    let whole = |d: f64, p: Option<f64>| p.map_or(0.0, |p| (d / p).round() * p);
    let mut points: Vec<Point2> = Vec::with_capacity(rims.len() * n as usize + 1);
    for (u, link) in rims {
        let mut rails = link.rails().iter().filter(|r| r.face() == face);
        let (Some(rail), None) = (rails.next(), rails.next()) else {
            return None;
        };
        if rail.is_pole() {
            return None;
        }
        let over = rail.over();
        let back = (u.sense == Sense::Reversed) != link.against;
        let mut moved = None;
        for i in 0..=n {
            let k = if back { n - i } else { i };
            let t = over.min() + over.length() * (f64::from(k) / f64::from(n));
            let at = rail.on_support().point(t);
            let by = *moved.get_or_insert_with(|| {
                let d = points.last().map_or(Vec2::ZERO, |&last| last - at);
                Vec2::new(whole(d.x, periods[0]), whole(d.y, periods[1]))
            });
            points.push(at + by);
        }
    }
    let (&first, &last) = (points.first()?, points.last()?);
    // back at its own start, not a period on
    let d = last - first;
    if [d.x, d.y]
        .into_iter()
        .zip(periods)
        .any(|(d, p)| p.is_some_and(|p| (d / p).abs() > 0.25))
    {
        return None;
    }
    let twice: f64 = points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .map(|(&a, &b)| (a - first).cross(b - first))
        .sum();
    Some(0.5 * twice)
}
