// Written for solidcorex. Apache-2.0.
//! The tip of a web, cut off at the flat face it came out over (row PF9669).
//!
//! Two walls beside a moved face can meet in an edge that ends on it: the web between two bores
//! that open into one another, under a bevel. The replacement slides that corner along the edge
//! to the face's new place and looks at nothing on the way. Where the edge passes the plane of the
//! face that both walls end on (the top beside the bevel), the tip then stands over that face, or,
//! the other way about, a groove goes down through the floor it stood on. Every loop is sound and
//! no two faces cross, so neither the crossing search nor the full check sees it.
//!
//! The walls end on that face, and so does the moved one. So the crossing ends there: the tip is
//! cut off on the plane (a groove filled up to it), and a piece of the face appears between them,
//! as where the same shape is cut at once.
//!
//! **Which.** A corner of three faces, before and after, that goes from one side of the plane of a
//! fourth to the other, where one of the three lay wholly on the first side and has an edge with
//! the fourth, and each of the other two has one too, or lies on the first one's outline between
//! two such edges (the middle ones of several bores in a row). It does not matter which of the
//! faces moved. Not where one of the three lies in the fourth's plane: a piece of a split flat, moved off
//! the rest of it, leaves a step.
//!
//! **How.** By a block that stands on the plane over the tip and a little way round it. A tip that
//! runs on into another wall, or a block that meets anything but the walls of the tip, is refused
//! by name ([`MoveRefusal::WebOver`]). So is a higher tip whose piece of the face would be no wider
//! than two zones: the crossings on its two sides, each known to the zone, are not told apart.
//!
//! A tip no higher than the zone is left: the plane holds it at the resolution. A later move that
//! brings it out farther cuts it.
//!
//! perf: every edit reads its corners that moved against the planes beside them; one Boolean of the
//! whole body for each tip.

use std::collections::{BTreeMap, BTreeSet};

use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, EdgeShape, Entity, Face, FaceId, Origin, Vertex, VertexId};
use scx_make::Span;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

use crate::draft::out_side;
use crate::error::LocalError;
use crate::motion::MoveRefusal;
use crate::plug::carried;
use crate::swept::both;
use crate::wedge::tool_faces_as;

/// Points read on an edge that rises over the plane, for the room its tip takes.
const STEPS: u8 = 8;

/// Zones the block goes round a tip at least. With 64 the Boolean lost its crossings with arcs of
/// radius 100; from 1000 on it did not.
const ROOM: f64 = 1024.0;

/// A plane: a point of it and its natural normal.
type Flat = (Point3, Vec3);

/// A tip in the moved body.
struct Tip {
    /// The corner.
    at: VertexId,
    /// The face it came out over, in the body as it was.
    past: FaceId,
    /// The faces it may be of, in the body as it was.
    walls: BTreeSet<FaceId>,
    /// The way it stands off the plane.
    way: Vec3,
}

/// The plane `f` lies on: its own, or the one that holds a net's points to within the zone. The net
/// is only read here, never written as the plane.
fn flat(f: Face<'_>, zone: f64) -> Option<Flat> {
    match f.surface() {
        Surface::Plane(p) => Some((p.frame().origin(), p.frame().z().as_vec())),
        Surface::Nurbs(net) => {
            let n = net.domain();
            let mid = Point2::new(0.5 * (n.min().x + n.max().x), 0.5 * (n.min().y + n.max().y));
            let z = f.surface().normal(mid, [Approach::Below; 2])?.as_vec();
            let on = (f.surface().point(mid), z);
            let held = |p: &[f64; 3]| height(Point3::new(p[0], p[1], p[2]), on).abs() <= zone;
            net.points().points().iter().all(held).then_some(on)
        }
        _ => None,
    }
}

fn height(p: Point3, (o, z): Flat) -> f64 {
    (p - o).dot(z)
}

/// The faces round a vertex.
fn round(v: Vertex<'_>) -> BTreeSet<FaceId> {
    let edges = v.edges();
    edges.flat_map(|e| e.fins().map(|x| x.face)).collect()
}

/// The faces across the edges of `f`.
fn beside(body: &Brep, f: FaceId) -> BTreeSet<FaceId> {
    let uses = body.face(f).into_iter().flat_map(Face::uses);
    uses.flat_map(|u| u.edge().fins().map(|x| x.face))
        .filter(|&g| g != f)
        .collect()
}

/// The faces across the outline of `f` between two edges it has with `past`.
fn between(f: Face<'_>, past: FaceId) -> BTreeSet<FaceId> {
    let mut out = BTreeSet::new();
    for lp in f.loops() {
        let across: Vec<Option<FaceId>> = lp
            .uses()
            .map(|u| u.edge().fins().map(|x| x.face).find(|&g| g != f.id()))
            .collect();
        if across.iter().filter(|&&g| g == Some(past)).count() >= 2 {
            out.extend(across.into_iter().flatten().filter(|&g| g != past));
        }
    }
    out
}

/// The side of the plane `on` that `f` lies on, by its corners; `None` where they are on both, or
/// all in the plane.
fn side(f: Face<'_>, on: Flat, zone: f64) -> Option<f64> {
    let heights = f.uses().map(|u| height(u.edge().start().point(), on));
    let (least, most) = heights.fold((0.0_f64, 0.0_f64), |(a, b), h| (a.min(h), b.max(h)));
    match (least < -zone, most > zone) {
        (true, false) => Some(-1.0),
        (false, true) => Some(1.0),
        _ => None,
    }
}

/// Whether `f` is a flat face in the plane `on`.
fn lies_in(f: Face<'_>, on: Flat, zone: f64) -> bool {
    flat(f, zone).is_some()
        && f.uses()
            .all(|u| height(u.edge().start().point(), on).abs() <= zone)
}

/// The corners of `done` that came out over a face beside them (module docs, "Which").
fn tips<K>(body: &Brep, done: &Done<K>, zone: f64) -> Vec<Tip> {
    let mut near: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    let mut out = Vec::new();
    // A corner that stays passes only a plane that moved.
    let moved = |f: &Face<'_>| {
        let to = done.body.face(f.id());
        to.is_none_or(|g| g.surface() != f.surface())
    };
    let by_moved: BTreeSet<FaceId> = body
        .faces()
        .filter(moved)
        .flat_map(|f| beside(body, f.id()))
        .collect();
    for v in body.vertices() {
        let Some(to) = done.body.vertex(v.id()) else {
            continue;
        };
        let faces = round(v);
        let stays = to.point() == v.point() && faces.is_disjoint(&by_moved);
        if stays || faces.len() != 3 || round(to).len() != 3 {
            continue;
        }
        for f in &faces {
            near.entry(*f).or_insert_with(|| beside(body, *f));
        }
        let next: BTreeSet<FaceId> = faces
            .iter()
            .filter_map(|f| near.get(f))
            .flatten()
            .copied()
            .filter(|g| !faces.contains(g))
            .collect();
        for past in next {
            let now = carried(&done.body, &done.changes, past).and_then(|g| done.body.face(g));
            let (Some(old), Some(new)) = (
                body.face(past).and_then(|f| flat(f, zone)),
                now.and_then(|f| flat(f, zone)),
            ) else {
                continue;
            };
            let (h0, h1) = (height(v.point(), old), height(to.point(), new));
            // One plane has one normal before and after, or the heights say nothing.
            if h1.abs() <= zone || old.1.dot(new.1) <= 0.0 {
                continue;
            }
            // A piece of the same flat, moved off the rest of it, leaves a step and no tip.
            let level = |f: &FaceId| body.face(*f).is_some_and(|f| lies_in(f, old, zone));
            if faces.iter().any(level) {
                continue;
            }
            // Already over the plane before.
            if h0 * h1 > 0.0 && h0.abs() > zone {
                continue;
            }
            // A wall that an opening cuts in two ends there with its other piece.
            let across = near.entry(past).or_insert_with(|| beside(body, past));
            let ends = |g: &FaceId| {
                let on = body.face(*g).map(Face::surface);
                across.contains(g)
                    || across
                        .iter()
                        .any(|h| body.face(*h).map(Face::surface) == on)
            };
            let mut walls = BTreeSet::new();
            for f in faces.iter().filter(|f| ends(f)) {
                let Some(face) = body.face(*f) else {
                    continue;
                };
                if side(face, old, zone).is_none_or(|s| s * h1 > 0.0) {
                    continue;
                }
                let run = between(face, past);
                if faces.iter().all(|g| g == f || ends(g) || run.contains(g)) {
                    walls.extend(run);
                    walls.extend(&faces);
                }
            }
            if !walls.is_empty() {
                out.push(Tip {
                    at: v.id(),
                    past,
                    walls,
                    way: new.1 * h1.signum(),
                });
            }
        }
    }
    out
}

/// The corners of the tip from `at` over the plane `on` (its normal the way the tip stands) and
/// points on its edges down to the plane.
fn reach(body: &Brep, at: VertexId, on: Flat, zone: f64) -> (BTreeSet<VertexId>, Vec<Point3>) {
    let mut seen = BTreeSet::from([at]);
    let mut points = Vec::new();
    let mut next = vec![at];
    while let Some(v) = next.pop().and_then(|v| body.vertex(v)) {
        for e in v.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let first = e.start().id() == v.id();
            let far = if first { e.end() } else { e.start() };
            let (from, mut to) = if first {
                (interval.min(), interval.max())
            } else {
                (interval.max(), interval.min())
            };
            if height(far.point(), on) > zone {
                if seen.insert(far.id()) {
                    next.push(far.id());
                }
            } else {
                // Only the room to cut in: what is left standing is read after.
                let mut over = from;
                for _ in 0..f64::MANTISSA_DIGITS {
                    let mid = 0.5 * (over + to);
                    if height(curve.point(mid), on) > 0.0 {
                        over = mid;
                    } else {
                        to = mid;
                    }
                }
            }
            points.extend((0..=STEPS).map(|i| {
                let s = f64::from(i) / f64::from(STEPS);
                curve.point(from + (to - from) * s)
            }));
        }
    }
    (seen, points)
}

/// Whether `points`, a tip's, all lie within two zones of the plane of one of `own`, the faces at its
/// corners. The piece of the face that it would leave is then no wider than that (module docs, "How").
fn within(body: &Brep, own: &BTreeSet<FaceId>, points: &[Point3], zone: f64) -> bool {
    let mut planes = own
        .iter()
        .filter_map(|&f| body.face(f).and_then(|f| flat(f, zone)));
    planes.any(|p| points.iter().all(|&q| height(q, p).abs() <= 2.0 * zone))
}

/// What one block takes off, or fills: a tip, or a row of them, each with a wall in common with
/// the next.
struct Cut {
    points: Vec<Point3>,
    /// How far round the points the block goes.
    room: f64,
    /// The faces at the tips' corners.
    own: BTreeSet<FaceId>,
    /// The faces the block may meet.
    walls: BTreeSet<FaceId>,
    /// The face it stands on, and its plane, the normal the way the tips stand.
    onto: FaceId,
    on: Flat,
    refusal: MoveRefusal,
}

/// The block that stands on the plane of `cut` over its points, an edge of it along `rail`, and its
/// face on the plane.
fn block(cut: &Cut, rail: Vec3, cx: &mut Cx<'_>) -> Result<Option<(Brep, FaceId)>, LocalError> {
    let (on, room) = (cut.on, cut.room);
    let Some(&at) = cut.points.first() else {
        return Ok(None);
    };
    let Some(frame) = Frame::new(at - on.1 * height(at, on), on.1, rail) else {
        return Ok(None);
    };
    let range = |axis: Vec3| {
        let along = cut.points.iter().map(|&p| (p - frame.origin()).dot(axis));
        along.fold((0.0_f64, 0.0_f64), |(a, b), t| (a.min(t), b.max(t)))
    };
    let (x, y) = (range(frame.x().as_vec()), range(frame.y().as_vec()));
    let top = range(on.1).1;
    let corners = [
        Point2::new(x.0 - room, y.0 - room),
        Point2::new(x.1 + room, y.0 - room),
        Point2::new(x.1 + room, y.1 + room),
        Point2::new(x.0 - room, y.1 + room),
    ];
    let sides = corners.iter().zip(corners.iter().cycle().skip(1));
    let outline = sides.map(|(&a, &b)| Segment::line(a, b)).collect();
    let Ok(region) = Region::new(outline, Vec::new(), cx.doc.resolution()) else {
        return Ok(None);
    };
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(top + room));
    let made = scx_make::extrude(&region, &frame, span, cx);
    Ok(crate::plug::made(made, cx)?.map(|m| (m.body, m.faces.start)))
}

/// `done`, a local edit of `body`, with every web's tip that it brought out over the face its walls
/// end on cut off there, and every groove so brought through one filled (module docs).
///
/// # Errors
///
/// [`MoveRefusal::WebOver`] where the tip is not made to end on that face, or its piece of the face
/// is too narrow to be told;
/// [`LocalError::Stopped`] when the stop flag was set, [`LocalError::Boolean`] with the Boolean's
/// refusal, and the defects of the bodies read.
pub fn without_web_tips<K>(
    body: &Brep,
    mut done: Done<K>,
    cx: &mut Cx<'_>,
) -> Result<Done<K>, LocalError> {
    let zone = cx.doc.resolution().zone().mm();
    let mut met: BTreeSet<(VertexId, FaceId)> = BTreeSet::new();
    let mut cuts: Vec<Cut> = Vec::new();
    for tip in tips(body, &done, zone) {
        if met.contains(&(tip.at, tip.past)) {
            continue;
        }
        let refusal = MoveRefusal::WebOver {
            walls: tip.walls.iter().copied().collect(),
            face: tip.past,
        };
        let onto = carried(&done.body, &done.changes, tip.past);
        let Some((onto, (o, _))) =
            onto.and_then(|f| Some((f, done.body.face(f).and_then(|f| flat(f, zone))?)))
        else {
            return Err(refusal.into());
        };
        let on = (o, tip.way);
        let (corners, points) = reach(&done.body, tip.at, on, zone);
        let kept = tip.walls.iter().flat_map(|&f| done.changes.faces.kept(f));
        let walls: BTreeSet<FaceId> = kept.collect();
        let vertices = corners.iter().filter_map(|&v| done.body.vertex(v));
        let own: BTreeSet<FaceId> = vertices.flat_map(round).collect();
        met.extend(corners.into_iter().map(|v| (v, tip.past)));
        if within(&done.body, &own, &points, zone) || !own.is_subset(&walls) {
            return Err(refusal.into());
        }
        // An arc between two of the points bulges by less than half their distance.
        let far = points
            .iter()
            .map(|&p| points.first().map_or(0.0, |&q| p.distance(q)));
        let room = far.fold(ROOM * zone, f64::max);
        let row = cuts.iter_mut().find(|c| {
            c.onto == onto && c.on.1.dot(on.1) > 0.0 && c.own.intersection(&own).count() >= 2
        });
        if let Some(c) = row {
            c.points.extend(points);
            c.room = c.room.max(room);
            c.own.extend(own);
            c.walls.extend(walls);
        } else {
            cuts.push(Cut {
                points,
                room,
                own,
                walls,
                onto,
                on,
                refusal,
            });
        }
    }
    let mut tools = Vec::with_capacity(cuts.len());
    for cut in cuts {
        let rail = cut
            .own
            .iter()
            .filter_map(|&f| done.body.face(f).and_then(|f| flat(f, zone)))
            .map(|(_, n)| cut.on.1.cross(n))
            .find(|r| r.length() > 0.1)
            .unwrap_or_else(|| cut.on.1.any_perp().as_vec());
        let face = done.body.face(cut.onto).and_then(|f| flat(f, zone));
        let (Some(out), Some((_, z)), Some(tool)) = (
            out_side(&done.body, cut.onto)?,
            face,
            block(&cut, rail, cx)?,
        ) else {
            return Err(cut.refusal.into());
        };
        let op = if z.dot(cut.on.1) * out > 0.0 {
            BooleanOp::Subtract
        } else {
            BooleanOp::Union
        };
        tools.push((tool, op, cut));
    }
    for ((tool, foot), op, cut) in tools {
        let step = both(&done.body, &tool, op, cx)?;
        let mut changes = step.changes;
        // A side of the block that leaves a trace met something else, or fell short of the tip.
        let strange = |o: &Origin| matches!(o, Origin::Operand(_, Entity::Face(g)) if *g != foot);
        let mine = |f: &FaceId| *f == cut.onto || cut.walls.contains(f);
        let faces = &changes.faces;
        if !faces.removed.iter().all(mine)
            || faces.created.iter().any(|c| c.1.iter().any(strange))
            || faces.merged.iter().any(|m| m.taken.iter().any(strange))
        {
            return Err(cut.refusal.into());
        }
        tool_faces_as(&mut changes, |g| (g == foot).then_some(cut.onto));
        done = done.then(Done::new(step.body, changes, step.report.kind()));
    }
    Ok(done)
}
