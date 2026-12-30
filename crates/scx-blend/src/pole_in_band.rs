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
//! **Which side the disc is on is proved**, not read at points: the rails, moved by whole periods to
//! run on end to end, are given as the one loop of a face on the support's surface, and
//! [`PaidRegion`] says whether that loop bounds what lies on its left. It encloses the area the
//! curves bound, halving them until its sign shows. Where it does not show, nothing is taken out and
//! the blend is refused as before. (That the rail does not cross itself is the trace's to keep and
//! the full check's to tell; a loop that does bounds no face, whatever is taken out.)
//!
//! **Only where nothing else is on the face**: the chain's edges, the face's own seams and its
//! poles. With another edge on it (a hole) the face is left as it is, and the blend refused as before.
//! So is a rail that runs round the band past one of two poles: what is kept has the other pole still,
//! and a seam to it that starts on the rail.

use scx_brep::{
    Brep, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, PaidRegion, UseGeom, VertexId,
};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::vector2d::Vec2;
use scx_surface::Surface;

use crate::geom::BlendFace;
use crate::insert::InsertError;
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

/// Uses walked for one unit of the budget.
const READ_PER_UNIT: usize = 16;

/// The faces whose poles all lie in the band of one of the chains `all` (module docs). A support on a
/// plane or a cylinder has none and costs nothing.
///
/// # Errors
///
/// [`InsertError`] for a spent allowance or a stop.
// perf: a walk over the uses of each support that can have a pole; on one that has, the area its
// rails bound, enclosed until its sign shows
pub(crate) fn gone(
    body: &Brep,
    plan: &Plan,
    all: &[Vec<BlendFace>],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<PolesGone>, InsertError> {
    // each step before it is done
    let mut pay = |n: u64| -> Result<(), InsertError> {
        stop.check().map_err(|_| InsertError::Stopped)?;
        Ok(budget.charge(n)?)
    };
    // the seams the plan took out already ([`crate::short_seam`], [`crate::ball_seam`])
    let read = |face: FaceId| {
        plan.corners().iter().any(|c| {
            c.short_seams().iter().any(|s| s.face == face)
                || c.own_seams().iter().any(|s| s.face == face)
        })
    };
    let can = |face: FaceId| {
        body.face(face)
            .is_some_and(|f| !matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_)))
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
            if can(face) && !read(face) && !out.iter().any(|g| g.face == face) {
                out.extend(gone_on(body, got, face, &mut pay)?);
            }
        }
    }
    Ok(out)
}

/// [`gone`] of the chain `got` on `face`; `pay` is asked for the units of each step before it.
fn gone_on(
    body: &Brep,
    got: &[BlendFace],
    face: FaceId,
    pay: &mut impl FnMut(u64) -> Result<(), InsertError>,
) -> Result<Option<PolesGone>, InsertError> {
    let Some(f) = body.face(face) else {
        return Ok(None);
    };
    let uses = || f.record().loops.iter().flat_map(|l| &l.uses);
    let walked = f.record().loops.iter().map(|l| l.uses.len()).sum::<usize>();
    pay((walked / READ_PER_UNIT) as u64)?;
    let edge = |u: &EdgeUse| body.edge(u.edge);
    let at_pole = |u: &EdgeUse| edge(u).is_some_and(|e| matches!(e.shape(), EdgeShape::Collapsed));
    if !uses().any(at_pole) {
        return Ok(None);
    }
    pay((1 + walked * got.len() / READ_PER_UNIT) as u64)?;
    let (mut own, mut rims) = (Vec::new(), Vec::new());
    for u in uses() {
        let Some(e) = edge(u) else {
            return Ok(None);
        };
        if at_pole(u) || e.fins().all(|x| x.face == face) {
            own.push(u.edge);
        } else {
            // an edge of no link of the chain: something else is on the face
            let Some(link) = got.iter().find(|g| g.edges().single() == Some(u.edge)) else {
                return Ok(None);
            };
            rims.push((u, link));
        }
    }
    let Some(rail) = one_loop(body, face, &rims) else {
        return Ok(None);
    };
    let alone = FaceRecord::new(f.surface().clone(), f.record().sides, vec![rail]);
    let region = PaidRegion::read(alone, pay)?;
    if region.is_bounded() != Some(true) {
        return Ok(None);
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
    Ok(Some(PolesGone {
        face,
        edges: own,
        vertices,
    }))
}

/// The rails of `rims` on `face` as one loop of it, each moved by whole periods to start where the one
/// before ends. `None` where the edges are no closed run, where two ends are a quarter of a period or
/// more apart (which way they join is not told, as beside a pole), and where the loop comes back a
/// period on: it runs round, and bounds no disc.
fn one_loop(body: &Brep, face: FaceId, rims: &[(&EdgeUse, &BlendFace)]) -> Option<LoopRecord> {
    let domain = body.face(face)?.surface().domain();
    let periods = [domain.u.period(), domain.v.period()];
    // one closed run: each edge starts at the vertex the one before ends at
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
    let turns = |d: Vec2| {
        let [u, v] = periods;
        [(d.x, u), (d.y, v)].map(|(d, p)| p.map_or(0.0, |p| d / p))
    };
    let joined = |d: Vec2| turns(d).into_iter().all(|t| t.abs() < 0.25);
    let mut uses = Vec::with_capacity(rims.len());
    let mut run = None;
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
        let (from, to, sense) = if back {
            (over.max(), over.min(), Sense::Reversed)
        } else {
            (over.min(), over.max(), Sense::Forward)
        };
        let drawn = rail.on_support().point(from);
        let by = run.map_or([0.0; 2], |(_, last)| turns(last - drawn).map(f64::round));
        let curve = scx_brep::pcurve::shifted(rail.on_support(), by, periods)?;
        let (start, end) = (curve.point(from), curve.point(to));
        if run.is_some_and(|(_, last)| !joined(start - last)) {
            return None;
        }
        run = Some((run.map_or(start, |(first, _)| first), end));
        let geom = UseGeom::Pcurve {
            curve,
            interval: over,
        };
        uses.push(EdgeUse::new(u.edge, sense, geom));
    }
    let (first, last) = run?;
    joined(first - last).then(|| LoopRecord::new(uses))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic)]

    use super::*;
    use crate::{BlendAsk, Chamfer, Size};
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::{block, sphere};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::blend::Section;

    /// The ball of radius 10 with its poles along `z` and its seam towards `x`, less what is under
    /// `z = 10 cos(rim)`, as a net where `net`; its rim chamfered by 1: the traced faces of the one
    /// chain, and the ball's face.
    fn chamfered(z: Vec3, x: Vec3, net: bool, rim: f64) -> (Brep, Vec<BlendFace>, FaceId) {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let mut cx = plain.cx(&doc);
        let mm = Length::from_mm;
        let ball = Frame::new(Point3::ORIGIN, z, x).unwrap();
        let ball = sphere(&ball, mm(10.0), &mut cx).unwrap().body;
        let h = 10.0 * scx_num::fmath::cos(rim);
        let under = Frame::new(Point3::new(-15.0, -15.0, h - 30.0), Vec3::Z, Vec3::X).unwrap();
        let under = block(&under, [mm(30.0); 3], &mut cx).unwrap().body;
        let mut body = boolean(&ball, &under, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
        let round = |f: &scx_brep::Face<'_>| matches!(f.surface(), Surface::Sphere(_));
        let face = body.faces().find(round).unwrap().id();
        let rim = |e: &scx_brep::Edge<'_>| {
            let on = e.fins().filter(|f| f.face == face).count();
            on == 1 && e.fins().count() == 2
        };
        let edges = body.edges().filter(rim).map(scx_brep::Edge::id).collect();
        if net {
            body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
        }
        let ask = BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
            section: Section::Chord,
        };
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let tol = doc.resolution().approx();
        let plan = crate::plan::plan(&body, &[ask], tol, &mut budget, &stop).unwrap();
        assert_eq!(plan.chains().len(), 1);
        let (got, _) = crate::geom::chain_faces(
            &body,
            &plan,
            0,
            tol,
            crate::BlendOptions::default().fit,
            crate::geom::NetPlan::PROVED,
            &mut budget,
            &stop,
        )
        .unwrap();
        (body, got, face)
    }

    /// What is left is a cap whose rim is `rim` round the ball from its top, and the chamfer's foot 0.1
    /// nearer: at `rim = 1.05`, 0.95. A pole 1 off the top is in the strip between the two and goes, with
    /// its seam, whichever way the seam runs; one 0.9 off stays, and one 1.1 off was cut off before.
    /// With the rim past the middle, at 1.65, two poles 1.58 and `pi - 1.58 = 1.562` off are both in the
    /// strip and go; two 1.5 and 1.642 off do not both. On the ball and on its net.
    #[test]
    fn only_a_pole_in_the_strip_goes() {
        for net in [false, true] {
            for (rim, lean, goes) in [
                (1.05, 1.0, true),
                (1.05, 0.9, false),
                (1.05, 1.1, false),
                (1.65, 1.58, true),
                (1.65, 1.5, false),
            ] {
                for turn in [0.0, 0.7, 2.0, 4.1] {
                    let (sn, c) = scx_num::fmath::sin_cos(lean);
                    let z = Vec3::new(sn, 0.0, c);
                    let (st, ct) = scx_num::fmath::sin_cos(turn);
                    let x = Vec3::new(c, 0.0, -sn) * ct + Vec3::Y * st;
                    let at = format!("net {net}, rim {rim}, lean {lean}, turn {turn}");
                    let (body, got, face) = chamfered(z, x, net, rim);
                    let gone = gone_on(&body, &got, face, &mut |_| Ok(())).unwrap();
                    assert_eq!(gone.is_some(), goes, "{at}");
                    let Some(gone) = gone else {
                        continue;
                    };
                    // the two poles' collapsed edges and the seam, in one piece or in two
                    let own = body.face(face).unwrap().uses().filter(|u| {
                        let e = u.edge();
                        e.fins().all(|f| f.face == face)
                    });
                    let mut own: Vec<EdgeId> = own.map(|u| u.edge().id()).collect();
                    own.sort_unstable();
                    own.dedup();
                    assert_eq!(gone.edges, own, "{at}");
                }
            }
        }
    }

    /// The reading ends at the allowance and at a stop, wherever on the way they come.
    #[test]
    fn the_reading_is_paid_for() {
        let (sn, c) = scx_num::fmath::sin_cos(1.0);
        let z = Vec3::new(sn, 0.0, c);
        let (body, got, face) = chamfered(z, Vec3::Y, true, 1.05);
        let run = |limit: u64, polls: usize| {
            let mut budget = Budget::new(limit);
            let mut left = polls;
            let out = gone_on(&body, &got, face, &mut |n| {
                left = left.checked_sub(1).ok_or(InsertError::Stopped)?;
                Ok(budget.charge(n)?)
            });
            (out, budget.used(), polls - left)
        };
        let (whole, work, polls) = run(u64::MAX, usize::MAX);
        assert!(whole.unwrap().is_some());
        assert!(run(work, polls).0.is_ok());
        for limit in 0..work {
            let out = run(limit, usize::MAX).0;
            assert!(matches!(out, Err(InsertError::Exhausted(_))), "{limit}");
        }
        for at in 0..polls {
            let out = run(u64::MAX, at).0;
            assert!(matches!(out, Err(InsertError::Stopped)), "{at}");
        }
    }
}
