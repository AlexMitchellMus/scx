// Written for solidcorex. Apache-2.0.
//! The rounded join (research 80 §6f, row `OF4`): [`Join::Round`](crate::Join::Round).
//!
//! Outward by `d`, a solid's rounded offset is the set of points within `d` of it: the body
//! with a slab on each face, a tube about each edge and a ball about each vertex. Inward by
//! `d`, it is the erosion: the points at least `d` inside, the body less those pieces.
//!
//! **Pieces only at gaps.** Across an edge, the two faces' offsets either overlap or part:
//!
//! - where they overlap (a concave edge outward, a convex edge inward), the result near the
//!   edge is the extended join: the offsets meet on a line or curve, the tube adds nothing
//!   (outward, a concave edge's tube lies within its two slabs) or removes nothing more
//!   (inward, a convex edge's).
//! - where they part (a convex edge outward, a concave edge inward), the gap is filled by the
//!   tube: the points at distance `d` from the edge, between the two offsets. A ball of
//!   radius `d` touching both offsets has its centre at distance 0 from both faces, so on
//!   the old edge, so this is exactly the rolling-ball round of radius `d` of the extended
//!   join's edge: a cylinder about a line, a torus about a circle. Outward it takes material
//!   away (the extended corner beyond the tube), inward it adds material back (the corner
//!   the extended join cut that is more than `d` from the old edge).
//! - where three rounded edges meet at a vertex, the ball about the vertex: the rolling
//!   ball's corner, a sphere centred on the old vertex.
//!
//! **Convexity** is proved along the whole edge ([`convex_along`], research 74 §87): an edge
//! convex (or concave) wherever its faces are not tangent parts (or not) by that side alone,
//! so a crease whose faces become tangent at its ends (two rim tubes crossing on a Steinmetz
//! ellipse) is read from its interior; an edge tangent everywhere never parts.
//!
//! So the join is built in three steps: [`extend`] (the extended join, ungated), the
//! rolling ball of `scx_blend` on the edges where the offsets part (radius `|d|`, the
//! circular section), and the executive's gate on the result (no two faces passing through
//! each other: tubes of edges far apart that collide are `TopologyChanges`).
//!
//! **A subset of faces** (§6f): only an edge between two asked faces can part; an edge
//! between an asked face and an unasked one is closed by extending the unasked face, which
//! the extended join already does, and a tube ends on the unasked face (the blend's end on
//! its end face). A ball comes only where three rounded edges meet, so only where every face
//! is asked.
//!
//! **A cone's apex** where the offsets part there (a convex tip grown) is rounded by a ball
//! about the apex, which no edge carries: [`OffsetUnsupported::Apex`], built for a solid of
//! revolution from its meridian section by the executive (research 74 §97, `CO18`).
//!
//! **Not built** (typed): faces moved by different distances across an edge whose offsets
//! part ([`JoinWhy::Unequal`]: no one ball rounds it); an edge whose convexity is not proved
//! or not the same along it ([`JoinWhy::Convexity`]); every shape the extended join refuses,
//! as it refuses it (a change of topology, a tangent meet); every corner or overflow the
//! blend refuses ([`OffsetError::Round`], naming the blend row that builds it).

use std::collections::BTreeMap;

use scx_blend::{BlendAsk, BlendOptions, Breaker, InsertError, Size, TurnChoice};
use scx_bodyq::{BodyqError, ConvexAlong, convex_along};
use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, FaceId, FaceSide};
use scx_num::fmath::tan;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::error::{JoinWhy, OffsetError, OffsetUnsupported};
use crate::join::{Offset, extend, gate};

/// The angle (radians) below which two faces across an edge are tangent and their offsets
/// do not part. A gap left unrounded below it is at most `d (1 / cos(a / 2) - 1)`, about
/// `1.3e-9 d`.
const SMOOTH: f64 = 1e-4;

/// `body` with `asks` offset and joined by [`Join::Round`](crate::Join::Round) (module docs).
/// The work is the extended join's plus the blend's.
pub(crate) fn round(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    if let Some(face) = apex(body, asks) {
        return Err(OffsetError::Unsupported(OffsetUnsupported::Apex { face }));
    }
    let ext = extend(body, asks, cx)?;
    let tubes = gaps(body, asks, cx)?;
    if tubes.is_empty() {
        gate(&ext.body, cx)?;
        return Ok(ext);
    }
    // The extended join keeps the topology (a change of it is refused above), so the old
    // edge ids name the extended body's edges.
    if let Some(&(e, _)) = tubes.iter().find(|(e, _)| ext.body.edge(*e).is_none()) {
        let faces = fins(body, e).map_or_else(Vec::new, |[a, b]| vec![a, b]);
        return Err(OffsetError::Unsupported(
            OffsetUnsupported::TopologyChanges { faces },
        ));
    }
    // One ask per radius, in the order of the radii's bits (all are positive), edges in id
    // order.
    let mut by: BTreeMap<u64, Vec<EdgeId>> = BTreeMap::new();
    for &(e, r) in &tubes {
        by.entry(r.to_bits()).or_default().push(e);
    }
    let blend_asks: Vec<BlendAsk> = by
        .into_iter()
        .map(|(bits, edges)| BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(f64::from_bits(bits))),
            section: Section::Circle,
        })
        .collect();
    // A tube that runs through a face it does not meet (two tubes crossing where the walls
    // pinch, research 80 `BL40`) is the self-crossing body the gate below refuses: the same
    // refusal, so a shell takes its erosion route as before the blend refused it itself.
    // The offset is the Minkowski sum: where two tubes meet across an edge of the other
    // convexity they cross in a crease (the mitre), never the ball's swept turn a fillet
    // takes by default (PF505).
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let blended =
        scx_blend::blend_with(&ext.body, &blend_asks, &opts, cx).map_err(|e| match e {
            InsertError::BreaksThrough(b) => {
                let faces = match b.by() {
                    Breaker::Round { edge, .. } => {
                        fins(body, edge).map_or_else(Vec::new, Vec::from)
                    }
                    Breaker::Fill { .. } => Vec::new(),
                };
                OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces })
            }
            e => OffsetError::Round(e),
        })?;
    for m in &blended.made {
        fold(&blended.done.body, m.face())?;
    }
    let done = blended.done;
    gate(&done.body, cx)?;
    let work = ext.report.work.saturating_add(done.report.work);
    let changes = ext.changes.then(done.changes, &done.body, |o| o);
    Ok(Done::new(done.body, changes, Report::empty(work)))
}

/// The samples of a blend face's check along `u` (a fold strip of 0.58 rad is a ninth of
/// the ellipse's turn, so 64 samples put at least five in it) and across `v`.
const FOLD_U: usize = 64;
const FOLD_V: usize = 5;

/// Refuses a blend face whose normal `Su x Sv` reverses over part of its box (research 80
/// `OF14`): the face's area would count the fold twice, its volume cancel it. The normals
/// of a sound face all lie in one half-space about the majority's direction, and a fold
/// reverses a strip of them. Faces of the analytic kinds (a plain round) cannot fold.
fn fold(body: &Brep, id: FaceId) -> Result<(), OffsetError> {
    let Some(face) = body.face(id) else {
        return Ok(());
    };
    let s = face.surface();
    if !matches!(s, Surface::Procedural(_) | Surface::Nurbs(_)) {
        return Ok(());
    }
    let Some(b) = face.uv_extent() else {
        return Ok(());
    };
    let (lo, hi) = (b.min(), b.max());
    let at = |i: usize, n: usize, a: f64, z: f64| a + (z - a) * (i as f64) / ((n - 1) as f64);
    // The normal of a sound face turns smoothly, however far it goes round; a fold reverses
    // it across the line where `Su x Sv` vanishes, so a step between neighbouring samples
    // that turns it by over a right angle finds the fold's edge (and a fold has two).
    let normal = |i: usize, j: usize| {
        let uv = Point2::new(at(i, FOLD_U, lo.x, hi.x), at(j, FOLD_V, lo.y, hi.y));
        s.normal(uv, [Approach::Above; 2]).map(|n| (uv, n.as_vec()))
    };
    let mut prev: [Option<(Point2, Vec3)>; FOLD_V] = [None; FOLD_V];
    for i in 0..FOLD_U {
        let mut below = None;
        for (j, p) in prev.iter_mut().enumerate() {
            let here = normal(i, j);
            for q in [*p, below].into_iter().flatten() {
                if let Some((uv, n)) = here
                    && n.dot(q.1) < 0.0
                {
                    return Err(OffsetError::Fold { face: id, at: uv });
                }
            }
            below = here;
            *p = here;
        }
    }
    Ok(())
}

/// The first asked cone face, in ask order, that reaches its apex where the offsets part
/// there: its radius grows with the offset (a convex tip grown, a concave tip shrunk), so
/// the rounded join is a ball about the apex (research 74 §97, `CO18`). The extended join
/// moves the apex along the axis to a sharp tip, and the ball would need an edge to roll
/// on, so the face is refused by name. A face whose radii are not known is taken to reach
/// the apex, as the offset itself takes it.
fn apex(body: &Brep, asks: &[(FaceId, Length)]) -> Option<FaceId> {
    let tol = body.resolution().zone().mm();
    asks.iter().find_map(|&(id, d)| {
        let face = body.face(id)?;
        let Surface::Cone(c) = face.surface() else {
            return None;
        };
        let along = if face.shell(FaceSide::Front).region().is_solid() {
            -d.mm()
        } else {
            d.mm()
        };
        if c.sense().sign() * along <= 0.0 {
            return None;
        }
        let (k, r) = (tan(c.half_angle()), c.radius().mm());
        let rho = |v: f64| (r + k * v).max(0.0);
        let least = face
            .uv_extent()
            .map_or(0.0, |b| rho(b.y_min()).min(rho(b.y_max())));
        (least <= tol).then_some(id)
    })
}

/// The two faces of `e`, when it has two fins.
pub(crate) fn fins(body: &Brep, e: EdgeId) -> Option<[FaceId; 2]> {
    let edge = body.edge(e)?;
    let mut it = edge.fins().map(|f| f.face);
    let (a, b) = (it.next()?, it.next()?);
    if it.next().is_some() {
        return None;
    }
    Some([a, b])
}

/// The edges of `body` whose offsets part, each with its tube's radius, in id order.
fn gaps(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Vec<(EdgeId, f64)>, OffsetError> {
    let dist: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
    let join = |edge, why| {
        OffsetError::Unsupported(OffsetUnsupported::Join {
            edge: Some(edge),
            why,
        })
    };
    let mut out = Vec::new();
    let mut budget = cx.budget();
    for edge in body.edges() {
        let e = edge.id();
        let Some([fa, fb]) = fins(body, e) else {
            continue;
        };
        // A seam: one face both sides, it continues itself.
        if fa == fb {
            continue;
        }
        let (Some(&da), Some(&db)) = (dist.get(&fa), dist.get(&fb)) else {
            continue;
        };
        if da == 0.0 && db == 0.0 {
            continue;
        }
        let bend = match convex_along(body, e, SMOOTH, &mut budget, cx.stop) {
            Ok(ConvexAlong::Convex) => Bend::Convex,
            Ok(ConvexAlong::Concave) => Bend::Concave,
            Ok(ConvexAlong::Tangent) => Bend::Tangent,
            Err(BodyqError::Exhausted { .. }) => return Err(OffsetError::Exhausted),
            Err(BodyqError::Cancelled) => return Err(OffsetError::Stopped),
            Ok(_) | Err(_) => return Err(join(e, JoinWhy::Convexity)),
        };
        let parts = |d: f64| match bend {
            Bend::Tangent => false,
            Bend::Convex => d > 0.0,
            Bend::Concave => d < 0.0,
        };
        if !(parts(da) || parts(db)) {
            continue;
        }
        if da.to_bits() != db.to_bits() {
            return Err(join(e, JoinWhy::Unequal));
        }
        out.push((e, da.abs()));
    }
    Ok(out)
}

/// An edge's convexity, proved along all of it: convex (or tangent) everywhere, concave
/// (or tangent) everywhere, or tangent everywhere.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Bend {
    Convex,
    Concave,
    Tangent,
}
