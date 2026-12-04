// Written for solidcorex. Apache-2.0.
//! The offset executive (research 80 §6d, row `OF3a`): [`offset_faces`] offsets a body's
//! faces, a distance per face, and joins them by [`Join::Extend`] or [`Join::Round`].
//!
//! **Steps.**
//!
//! 1. Each asked face's surface is offset by kind ([`offset_surfaces`], row `OF2`): a
//!    collapse of a surface is that face's refusal.
//! 2. **Edge meets.** Every edge of an asked face gets the closed-form intersection of its
//!    two faces' new surfaces (`scx_ssi::analytic`'s built pairs), and every vertex of such an
//!    edge the meet of its edges' curves with its faces' surfaces. Unasked neighbours keep
//!    their surfaces and are extended to the moved faces: `scx_local::replace_faces` (78
//!    `LO3`) does exactly this with the topology kept, so it is called, not repeated. A
//!    NURBS face goes on the certified net of its offset, and a pair with no closed form is
//!    traced by the general intersection held to the approximation tolerance (row `OF3n`,
//!    [`crate::meets`]); an uncertified net is [`OffsetUnsupported::Net`].
//! 3. **Reach.** Where the meets cannot follow the old edges (an edge's ends meet or cross,
//!    a pair never meets), the offset changes the topology. A convex body of planes then has
//!    an exact answer: its offset is the intersection of its faces' moved half-spaces, and
//!    one small linear programme decides whether that holds a solid
//!    ([`OffsetError::Collapses`] with the overshoot when it does not). The programme is
//!    charged to the budget, one unit per constraint read; there is no cap.
//! 4. **Gate.** The result's plane faces' loops are read as regions (no crossing), and the
//!    body is checked for faces passing through each other (`scx_check`, `CF3`). A crossing is
//!    [`OffsetUnsupported::TopologyChanges`]: never a self-crossing body.
//!
//! 5. **Topology changes** (row `OF3b`, [`Join::Extend`]). Where the replacement refuses a
//!    change of topology or the gate finds a crossing, a body of planes is offset again by
//!    winding number (`planar`): the raw offset's faces, with step faces where coplanar sides
//!    part, are resolved to where they wind at least once, and the result is gated as in
//!    step 4. A body of planes that is not convex and winds round nothing is
//!    [`OffsetError::NoSolid`].
//!
//! **Round** (row `OF4`). [`Join::Round`] is the extended offset with each edge where the
//! offsets part (convex outward, concave inward) rounded by a ball of the distance, whose
//! centre runs along the old edge: the edge tube, and a vertex ball where three tubes meet.
//! The rounding is `scx_blend`'s rolling ball on the extended offset (steps 1-3, ungated and
//! not resolved by step 5, since the tubes are named by the old edges), then the same gate.
//! A change of topology under [`Join::Round`] stays [`OffsetUnsupported::TopologyChanges`].
//!
//! **Revolutions** (research 74 §104, `CO22`). A closed group of asked faces of revolution
//! about one axis at one distance, smooth across its edges (a spheroid, a NURBS ball, a
//! cavity), is offset whole before the join, each face on the revolution of its offset
//! meridian, under either join; the rest of the asks are joined on the result.
//!
//! **Not built**: topology changes on curved faces (the pin's curved step gaps; a shell
//! reads some as a union of terms, the pin's cut ball among them, `terms`) and under
//! [`Join::Round`]; tangent meets; other procedural faces
//! ([`OffsetUnsupported::Kind`]); a vertex where a traced edge meets a third NURBS face
//! (`OF3n`, undecided). Each is typed, and there is no pipe.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId};
use scx_check::{Finding, Undecided};
use scx_curve::Curve;
use scx_local::{
    LocalCause, LocalError, LocalRefusal, ReplaceRefusal, ReplaceUnsupported, touching_loops_hold,
};
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::error::{JoinWhy, OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported};
use crate::faces::offsets_by;
use crate::meets::{Meet, meet_surface};
use crate::moved_round;
use crate::planar::{Planar, planar_offset};
use crate::reach::{Reach, convex_reach};

/// How the offsets of two faces across an edge are joined.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Join {
    /// Each face's offset is extended until it meets its neighbour's.
    Extend,
    /// The offset faces (the slabs' outer sides), with an edge tube where two offsets part
    /// and a vertex ball where tubes meet (research 80 §6f, row `OF4`):
    /// outward the body grown by a ball, inward the body eroded by one.
    Round,
}

/// The result kind of [`offset_faces`]: nothing is skipped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Offset {}

/// `body` with each face of `asks` offset by its distance away from the material (positive
/// grows a solid there), joined by `join` (module docs).
///
/// The work in the report is the replacement's intersections plus the reach's units.
///
/// # Errors
///
/// - [`OffsetError::NoFaces`], [`OffsetError::OtherDocument`];
/// - [`OffsetError::Faces`] for a face not in the body, asked twice, with solid on both
///   sides, or whose surface collapses;
/// - [`OffsetError::Collapses`] when the offset leaves no solid, [`OffsetError::NoSolid`]
///   when it leaves none of a body that is not convex;
/// - [`OffsetError::Unsupported`]: a tangent or non-closed-form meet, a face of another
///   kind, a change of topology; for [`Join::Round`], unequal distances or an undecided
///   convexity across an edge to round;
/// - [`OffsetError::Round`]: [`Join::Round`]'s tubes and balls refused by the blend;
/// - [`OffsetError::Exhausted`], [`OffsetError::Stopped`];
/// - [`OffsetError::Local`] for the replacement's other refusals and defects.
pub fn offset_faces(
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    match offset_faces_by(body, asks, join, cx) {
        // A change of topology the join cannot follow is named, where the pin names it, by the
        // face the move closes or the side a plane passes (row `PT16`, `crate::closes`).
        Err(
            e @ (OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
            | OffsetError::Local(LocalError::Refused(LocalRefusal::Replace(
                ReplaceRefusal::ConePastApex { .. },
            )))),
        ) => {
            let found = match &e {
                OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces }) => {
                    faces.as_slice()
                }
                _ => &[],
            };
            Err(crate::closes::named(body, asks, found, cx).unwrap_or(e))
        }
        made => made,
    }
}

/// [`offset_faces`] with the join's own refusals as they stand: the shell's and the thin
/// wall's routes read a change of topology to take their fallbacks.
pub(crate) fn offset_faces_by(
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    if body.resolution() != cx.doc.resolution() {
        return Err(OffsetError::OtherDocument);
    }
    if asks.is_empty() {
        return Err(OffsetError::NoFaces);
    }
    // Closed groups of revolutions are offset whole first (research 74 §104, `CO22`); the
    // join takes the rest on the carried body, whose face ids stand.
    let made = match crate::revolved::carry(body, asks, cx) {
        Err(e) => Err(e),
        // A smooth body of closed-form faces asked whole at one distance keeps its topology
        // (row `PT16`, `crate::smooth`): read only where the face-by-face join refuses it.
        Ok(None) => match joined(body, asks, join, cx) {
            Err(e) if !matches!(e, OffsetError::Stopped) => {
                match crate::smooth::carry(body, asks, cx)? {
                    Some(c) => gate(&c.body, cx)
                        .map(|()| Done::new(c.body, c.changes, Report::empty(c.work))),
                    None => Err(e),
                }
            }
            made => made,
        },
        Ok(Some(c)) if c.rest.is_empty() => {
            gate(&c.body, cx).map(|()| Done::new(c.body, c.changes, Report::empty(c.work)))
        }
        Ok(Some(c)) => joined(&c.body, &c.rest, join, cx).map(|done| {
            let work = c.work.saturating_add(done.report.work);
            let changes = c.changes.then(done.changes, &done.body, |o| o);
            Done::new(done.body, changes, Report::empty(work))
        }),
    };
    match made {
        // A ball offset inward by its radius or more leaves no solid (research 80 `OF10`).
        Err(e) if ball_reach(body, asks, &e).is_some() => Err(OffsetError::Collapses {
            short: ball_reach(body, asks, &e).unwrap_or(0.0),
        }),
        // A face that collapses, a cone's apex the round join would ball, a change of
        // topology, a seam or a meet the face-by-face join cannot follow: a solid of
        // revolution offset whole is read in its meridian plane, where the offset is exact
        // by construction (research 74 §97 and §99, `CO18`, `CO19`, `CO20`); any other
        // body keeps the refusal.
        Err(e) if sectioned(&e) => match crate::regions::by_section(body, asks, join, cx)? {
            Some(done) => Ok(done),
            None => Err(e),
        },
        made => made,
    }
}

/// The faces of `asks` offset one by one and joined by `join`.
fn joined(
    body: &Brep,
    asks: &[(FaceId, Length)],
    join: Join,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    match join {
        Join::Extend => match crate::blends::with_blends(body, asks, cx)? {
            Some(done) => Ok(done),
            None => extend_resolved(body, asks, &[], cx),
        },
        Join::Round => crate::round::round(body, asks, cx),
    }
}

/// How far past its radius a ball is offset inward, when `refused` is a face's radius
/// collapsing and the body is a ball: every face on one sphere (the same centre and radius
/// within the intersection tolerance), solid on one side (so inside: the outside reaches infinity), and
/// every face asked at the same distance `d <= -r`. The regularized offset is then empty
/// (research 80 `OF10`): at `d = -r` the erosion is the centre alone, a set of no volume, so
/// `short` is zero, as for a block whose walls just meet; beyond it, `|d| - r`.
fn ball_reach(body: &Brep, asks: &[(FaceId, Length)], refused: &OffsetError) -> Option<f64> {
    let OffsetError::Faces(OffsetFacesError::Face {
        cause:
            OffsetSurfaceError::Collapses {
                part: crate::error::Part::Radius,
                ..
            },
        ..
    }) = refused
    else {
        return None;
    };
    let tol = body.resolution().xsect().mm();
    let d = asks.first()?.1.mm();
    if asks.len() != body.faces().len() || asks.iter().any(|&(_, a)| a.mm() != d) {
        return None;
    }
    let mut ball: Option<(Point3, f64)> = None;
    for face in body.faces() {
        let Surface::Sphere(s) = face.surface() else {
            return None;
        };
        if !asks.iter().any(|&(f, _)| f == face.id()) {
            return None;
        }
        let solid = |side| face.shell(side).region().is_solid();
        if solid(scx_brep::FaceSide::Front) == solid(scx_brep::FaceSide::Back) {
            return None;
        }
        let (c, r) = (s.frame().origin(), s.radius().mm());
        match ball {
            None => ball = Some((c, r)),
            Some((c0, r0)) if c.distance(c0) <= tol && (r - r0).abs() <= tol => {}
            Some(_) => return None,
        }
    }
    let (_, r) = ball?;
    (-d >= r - tol).then(|| (-d - r).max(0.0))
}

/// Whether the face-by-face refusal is one the meridian section may settle: any refusal
/// of the offset's own making, not the input's (a face not asked rightly, another
/// document), a stop, the budget or a defect, which the section would only hide.
const fn sectioned(e: &OffsetError) -> bool {
    match e {
        OffsetError::Faces(OffsetFacesError::Face { cause, .. }) => {
            !matches!(cause, OffsetSurfaceError::Stopped)
        }
        OffsetError::Collapses { .. }
        | OffsetError::NoSolid
        | OffsetError::Unsupported(_)
        | OffsetError::Round(_) => true,
        OffsetError::Local(l) => matches!(l, LocalError::Refused(_) | LocalError::Unsupported(_)),
        _ => false,
    }
}

/// [`Join::Extend`] on faces that touch no blend: the extended join, gated, with a refusal or
/// a crossing that a change of topology may cause offset again by winding number (module
/// docs, step 5). `rounds` are the asked faces that are rounds moved in place
/// ([`crate::moved_round`]), the only procedural faces let in. The work is the
/// replacement's plus the budget's, or the budget's alone when step 5 builds the body.
pub(crate) fn extend_resolved(
    body: &Brep,
    asks: &[(FaceId, Length)],
    rounds: &[FaceId],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    kinds(body, asks, rounds)?;
    let mut budget = cx.budget();
    let done = match extended(body, asks, &mut budget, cx) {
        Ok(done) => done,
        Err(refused) => return resolve(body, asks, refused, &mut budget, cx),
    };
    if let Err(e) = gate(&done.body, cx) {
        return resolve(body, asks, e, &mut budget, cx);
    }
    Ok(done)
}

/// The faces of `asks` offset and joined by [`Join::Extend`], not yet gated and never
/// resolved by winding number (the topology is kept or refused): the work in the report is
/// the replacement's plus the budget's.
pub(crate) fn extend(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    kinds(body, asks, &[])?;
    let mut budget = cx.budget();
    extended(body, asks, &mut budget, cx)
}

/// Steps 1-3 on a budget the caller keeps (so step 5 charges the same one).
fn extended(
    body: &Brep,
    asks: &[(FaceId, Length)],
    budget: &mut scx_num::budget::Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    // Analytic faces read no aim and no budget (OF2's closed forms); a NURBS face's offset
    // stands on its certified net, fitted within the approximation tolerance (OF3n). An edge
    // is fitted out to its extension margin (PT80), the one growth.
    let aim = body.resolution().approx().mm();
    let done = replaced_on_nets(body, asks, aim, budget, cx)?
        .map_err(|e| replaced(body, asks, e, budget))?;
    // A plane face whose loops now cross (an inner loop's wall moved past the outer loop's)
    // is rebuilt from the stretches that bound it, as the pin's `resolve_crossing_loops`
    // rebuilds its offset faces before the merge (`scx_local::resolve_crossing_loops`).
    let planes: BTreeSet<FaceId> = done
        .body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)) && f.loops().len() > 1)
        .map(Face::id)
        .collect();
    let done: Done<scx_local::Replaced> =
        match scx_local::resolve_crossing_loops(&done.body, &planes, cx)
            .map_err(|e| replaced(body, asks, e, budget))?
        {
            Some(r) => {
                let changes = done.changes.then(r.changes, &r.body, |o| o);
                let work = done.report.work.saturating_add(r.report.work);
                Done::new(r.body, changes, Report::empty(work))
            }
            None => Done::new(done.body, done.changes, Report::empty(done.report.work)),
        };
    Ok(Done::new(
        done.body,
        done.changes,
        Report::empty(done.report.work.saturating_add(budget.used())),
    ))
}

/// The replacement with every asked face on its offset's surface, NURBS faces on nets grown
/// by their extension margins ([`meet_surface`]).
fn replaced_on_nets(
    body: &Brep,
    asks: &[(FaceId, Length)],
    aim: f64,
    budget: &mut scx_num::budget::Budget,
    cx: &mut Cx<'_>,
) -> Result<Result<Done<scx_local::Replaced>, LocalError>, OffsetError> {
    let stop = cx.stop;
    let distances: BTreeMap<FaceId, f64> = asks.iter().map(|&(f, d)| (f, d.mm())).collect();
    let made = offsets_by(body, asks, stop, |face, along| {
        meet_surface(face, along, &distances, aim, budget, stop)
    })
    .map_err(OffsetError::Faces)?;
    let mut with: Vec<(FaceId, Surface)> = Vec::with_capacity(made.len());
    let mut alongs: BTreeMap<FaceId, f64> = BTreeMap::new();
    let mut nets = false;
    let mut rounds: Vec<FaceId> = Vec::new();
    let mut rails: BTreeMap<EdgeId, Curve> = BTreeMap::new();
    for (face, _, along, meet) in made {
        match meet {
            Meet::Exact(s) => {
                nets |= matches!(s, Surface::Nurbs(_));
                with.push((face, s));
            }
            Meet::Net(s) => {
                nets = true;
                with.push((face, s));
            }
            Meet::Round(round) => {
                nets = true;
                with.push((face, round.net));
                rails.extend(round.rails);
                rounds.push(face);
            }
            Meet::No(why) => {
                return Err(OffsetError::Unsupported(OffsetUnsupported::Net {
                    face,
                    why,
                }));
            }
        }
        alongs.insert(face, along.mm());
    }
    // An edge between two faces tangent along it and moved alike is moved along their shared
    // normal, not met: their nets touch there and have no transverse section (row `PF81`).
    // So is one whose other face holds it moved (row `PF773`, [`crate::smooth::moved_edges`]).
    // Only a net's edges are read.
    if !nets {
        return Ok(scx_local::replace_faces(body, &with, cx));
    }
    let new: BTreeMap<FaceId, &Surface> = with.iter().map(|(f, s)| (*f, s)).collect();
    let mut given = crate::smooth::moved_edges(body, &alongs, &new, budget, stop);
    given.extend(rails);
    let mut made = scx_local::replace_faces_given(body, &with, given, cx);
    if let Ok(done) = &mut made
        && !rounds.is_empty()
    {
        done.body = moved_round::recorded(&done.body, &rounds, cx)?;
    }
    Ok(made)
}

/// A refusal that a change of topology may cause, offset again by winding number when the
/// body is all planes (module docs, step 5); any other refusal stands.
fn resolve(
    body: &Brep,
    asks: &[(FaceId, Length)],
    refused: OffsetError,
    budget: &mut scx_num::budget::Budget,
    cx: &mut Cx<'_>,
) -> Result<Done<Offset>, OffsetError> {
    let changes = |e: &OffsetError| {
        matches!(
            e,
            OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { .. })
        )
    };
    let resolvable = changes(&refused)
        || matches!(
            refused,
            OffsetError::Unsupported(OffsetUnsupported::Join {
                why: JoinWhy::Tangent,
                ..
            }) | OffsetError::Local(_)
        );
    if !resolvable {
        return Err(refused);
    }
    match planar_offset(body, asks, budget, cx) {
        Ok(None) => Err(refused),
        Ok(Some(Planar::Empty)) => Err(match convex_reach(body, asks, budget) {
            Ok(Some(Reach::Empty { short })) => OffsetError::Collapses { short },
            Ok(_) => OffsetError::NoSolid,
            Err(_) => OffsetError::Exhausted,
        }),
        Ok(Some(Planar::Solid(built))) => {
            let (brep, changes) = *built;
            gate(&brep, cx)?;
            Ok(Done::new(brep, changes, Report::empty(budget.used())))
        }
        // The winding path's own refusal hides no more telling cause.
        Err(e) if changes(&e) && !changes(&refused) => Err(refused),
        Err(e) => Err(e),
    }
}

/// No asked face and no neighbour across its edges is procedural but `rounds`: the general surface
/// intersection reads no procedural surface yet (`OF3n` as built).
fn kinds(body: &Brep, asks: &[(FaceId, Length)], rounds: &[FaceId]) -> Result<(), OffsetError> {
    for &(id, _) in asks {
        // A face not in the body is the face step's refusal.
        let Some(face) = body.face(id) else { continue };
        let mut near: BTreeSet<FaceId> = BTreeSet::from([id]);
        for u in face.uses() {
            near.extend(u.edge().fins().map(|f| f.face));
        }
        for f in near {
            if !rounds.contains(&f)
                && body
                    .face(f)
                    .is_some_and(|n| matches!(n.surface(), Surface::Procedural(_)))
            {
                return Err(OffsetError::Unsupported(OffsetUnsupported::Kind {
                    face: f,
                }));
            }
        }
    }
    Ok(())
}

/// The replacement's refusal as the offset's: a change of topology is first asked of the
/// reach.
fn replaced(
    body: &Brep,
    asks: &[(FaceId, Length)],
    e: LocalError,
    budget: &mut scx_num::budget::Budget,
) -> OffsetError {
    let unsupported = |u| OffsetError::Unsupported(u);
    match e {
        LocalError::Refused(LocalRefusal::Replace(ReplaceRefusal::GapDoesNotClose { faces })) => {
            match convex_reach(body, asks, budget) {
                Ok(Some(Reach::Empty { short })) => OffsetError::Collapses { short },
                Ok(_) => unsupported(OffsetUnsupported::TopologyChanges { faces }),
                Err(_) => OffsetError::Exhausted,
            }
        }
        LocalError::Unsupported(LocalCause::Replace(u)) => match u {
            ReplaceUnsupported::TangentMeet { edge } => unsupported(OffsetUnsupported::Join {
                edge: Some(edge),
                why: JoinWhy::Tangent,
            }),
            ReplaceUnsupported::Procedural { face } => {
                unsupported(OffsetUnsupported::Kind { face })
            }
            other => OffsetError::Local(LocalError::Unsupported(LocalCause::Replace(other))),
        },
        LocalError::Stopped => OffsetError::Stopped,
        other => OffsetError::Local(other),
    }
}

/// The result's plane faces have loops that do not cross, and no two faces of the body pass
/// through each other.
pub(crate) fn gate(body: &Brep, cx: &mut Cx<'_>) -> Result<(), OffsetError> {
    let changes =
        |faces: Vec<FaceId>| OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces });
    for face in body.faces() {
        if !plane_loops_hold(body, face.id()) {
            return Err(changes(vec![face.id()]));
        }
    }
    let found = scx_check::faces_cross(body, cx).map_err(|e| match e {
        scx_check::CheckError::Cancelled => OffsetError::Stopped,
        _ => OffsetError::Exhausted,
    })?;
    for finding in &found.list {
        if let Finding::FacesCross { a, b, .. } = finding {
            return Err(changes(vec![*a, *b]));
        }
    }
    if found
        .undecided
        .iter()
        .any(|u| matches!(u, Undecided::FacesCross { .. }))
    {
        return Err(OffsetError::Exhausted);
    }
    Ok(())
}

/// Whether the loops of face `f`, if it lies on a plane, make a region in the plane's own
/// coordinates (lines, arcs and circles; a face with another edge is left to the full
/// check). A region the planar read cannot decide is not taken as one. Loops that touch at a
/// vertex, as below two pins that touch along an edge (#25285), are judged there as the
/// replacement judges them ([`touching_loops_hold`]).
fn plane_loops_hold(body: &Brep, f: FaceId) -> bool {
    let Some(face) = body.face(f) else {
        return true;
    };
    let Surface::Plane(pl) = face.surface() else {
        return true;
    };
    let fr = pl.frame();
    let Some(mut loops) = plane_loops(face, fr.origin(), fr.x().as_vec(), fr.y().as_vec()) else {
        return true;
    };
    if loops.is_empty() {
        return true;
    }
    let outer = loops.remove(0);
    Region::new(outer, loops, body.resolution()).is_ok()
        || touching_loops_hold(body, f) == Some(true)
}

/// The loops of a plane face as segments in the coordinates `((p - o).x, (p - o).y)` of
/// orthonormal `x, y` in its plane (lines, arcs and circles), in the face's loop order;
/// `None` for another edge.
pub(crate) fn plane_loops(
    face: Face<'_>,
    o: Point3,
    x: Vec3,
    y: Vec3,
) -> Option<Vec<Vec<Segment>>> {
    let z = x.cross(y);
    let at = |p: Point3| Point2::new((p - o).dot(x), (p - o).dot(y));
    let mut loops: Vec<Vec<Segment>> = Vec::new();
    for lp in face.loops() {
        let mut segs = Vec::new();
        for u in lp.uses() {
            let (s, e) = (u.start().point(), u.end().point());
            let seg = match u.edge().shape() {
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } => Segment::line(at(s), at(e)),
                EdgeShape::Curve {
                    curve: Curve::Circle(c),
                    ..
                } => {
                    let turn = c.frame().z().as_vec().dot(z) * c.sense().sign() * u.sense().sign();
                    let sense = if turn > 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    };
                    let centre = at(c.frame().origin());
                    if u.start().id() == u.end().id() {
                        Segment::circle(centre, c.radius().mm(), sense)
                    } else {
                        Segment::arc(centre, at(s), at(e), sense)
                    }
                }
                _ => return None,
            };
            segs.push(seg);
        }
        loops.push(segs);
    }
    Some(loops)
}
