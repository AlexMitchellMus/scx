// Written for solidcorex. Apache-2.0.
//! A merged group's seam run on to its boundary: the pin's `complete_merged_face_seam`
//! (WR-599, `SmMerge::BooleanPostProcess` after each face merge), in the shape
//! [`super::splice`] meets it (PF1167; the sphere and torus, an arc, ledger-boolean-2).
//!
//! Faces of the two operands on one cylinder merge into a face that wraps (a disc standing on
//! a bar's round end, `PF1167`'s peg). The disc's seam ends where the disc met the bar, at a
//! vertex the merge leaves inside the face: walked across the edges inside, the merged loops
//! each wind round the cylinder alone. The pin deletes the edges inside and completes the seam
//! across the whole face, splitting the boundary edge it crosses. Here the seam's ruling is
//! run on from that inner vertex, away from the seam, to the first boundary edge it crosses;
//! that edge is split there, and the piece of ruling between is a new line edge that cuts the
//! face it crosses in two. On a sphere or a torus the ruling is the meridian circle through the
//! seam (the surface's section by the seam's half-plane through the axis), and the run-on an
//! arc of it. The walk then joins the loops through it, and the stage that joins
//! edges ([`super::join_edges`]) makes the seam and its run-on one edge.
//!
//! Everything is decided before the draft is touched:
//! - the survivor's surface is a cylinder or a cone, and the group holds exactly one seam (an
//!   edge used twice by one of its faces): a line, its ends within the zone of one ruling
//!   (the seam's own; the survivor's surface may start its angle elsewhere, and the exact
//!   writer places the seam's two uses a period apart wherever it lies); or the surface is a
//!   sphere or a torus and the seam an arc of the meridian circle in that half-plane (its
//!   centre and radius within the zone of the meridian's);
//! - exactly one end of the seam is inside the group: every other edge there is an edge
//!   inside ([`super::inside`]);
//! - no boundary vertex but the seam's ends lies on the ruling (within the zone of its plane,
//!   not behind the axis; a sphere's pole is one): a run-on that ends at a vertex, or passes
//!   one, is not ported yet;
//! - on a sphere, a crossing lies before the pole the run-on goes towards (past it the
//!   meridian leaves the half-plane): one that meets the pole first is not ported yet;
//! - the crossings of the ruling with the group's boundary edges are certified counts
//!   ([`scx_brep::seam::crossings`]), the nearest one past the inner vertex lies strictly
//!   inside its edge and farther than the zone from every other, and the face that edge bounds
//!   in the group also passes the inner vertex.
//!
//! A group that is not this shape (the first three points, read from topology, the seam's
//! line and the vertices' places) goes on to [`super::splice`]'s slits as before: a route chosen up front, not after a
//! failure. A group of this shape whose run-on is not proved (the last point) is refused as its
//! walk was (`Winds`), with no other route tried.

use std::collections::BTreeSet;

use scx_brep::{
    Document, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, LoopRecord, PcurveWriteError, VertexId,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use std::f64::consts::{FRAC_PI_2, TAU};

use super::{defect, inside};
use crate::error::BooleanError;
use crate::imprint::Imprint;

/// The run-on, written into the draft: the new line `edge` and the loops of the `face` it
/// cuts, in two, as [`super::spliced`] walks them in place of the face's own.
pub(super) struct Cut {
    pub(super) face: FaceId,
    pub(super) edge: EdgeId,
    pub(super) loops: Vec<LoopRecord>,
}

/// What [`plan`] found for a group.
pub(super) enum Route {
    /// The group is not the shape (module docs), read from its topology, the seam's line and
    /// the vertices' places alone: [`super::splice`] goes on to slits, as before.
    NotShape,
    /// The shape, but the run-on is not proved (a crossing count not certified, two
    /// crossings within the zone, the nearest at an edge's end, or no one face to cut): the
    /// group is refused as its walk was (`Winds`), with no other route tried. The draft is
    /// unchanged.
    Unproved,
    /// The run-on written into the draft, or the exact writer's refusal of its own pcurves.
    Cut(Result<Cut, PcurveWriteError>),
}

/// The run-on of the group `faces`'s seam (module docs), `zone` the body's resolution.
pub(super) fn plan(
    m: &mut Imprint,
    faces: &[FaceId],
    survivor: FaceId,
    zone: f64,
    doc: Document,
) -> Result<Route, BooleanError> {
    let Some(shape) = shape(m, faces, survivor, zone) else {
        return Ok(Route::NotShape);
    };
    let found = match place(m, faces, &shape, zone) {
        Placed::Found(found) => found,
        Placed::Pole => return Ok(Route::NotShape),
        Placed::Unproved => return Ok(Route::Unproved),
    };
    write(m, &found, doc).map(Route::Cut)
}

/// The shape [`plan`] reads first: the seam, its inner end `v` at `pv`, the run along the
/// seam's `ruling` in the half-plane `frame`, and the group's edges (`used`, those inside
/// `inner`).
struct Shape {
    seam: EdgeId,
    ends: [VertexId; 2],
    v: VertexId,
    pv: Point3,
    ruling: Ruling,
    frame: scx_num::frame::Frame,
    used: BTreeSet<EdgeId>,
    inner: BTreeSet<EdgeId>,
}

/// The ruling the run-on follows from the inner vertex, away from the seam's other end.
#[derive(Clone, Copy)]
enum Ruling {
    /// A cylinder's or a cone's: a line, run along `dir`.
    Line { dir: Vec3 },
    /// A sphere's or a torus's: the meridian circle about `centre` of radius `r` in the
    /// half-plane, its angle `phi` measured from the frame's x towards its z (the axis), run
    /// in the sense `s` (+1 or -1) from `phi_v`, at most `limit` (a sphere's pole; a whole
    /// turn on a torus).
    Arc {
        centre: Point3,
        r: f64,
        phi_v: f64,
        s: f64,
        limit: f64,
    },
}

impl Ruling {
    /// How far along the run `p` (a point of the ruling) lies past `pv`: a length on a line,
    /// an arc length on a circle; `None` past the arc's limit.
    fn travel(&self, frame: &scx_num::frame::Frame, pv: Point3, p: Point3) -> Option<f64> {
        match *self {
            Self::Line { dir } => Some((p - pv).dot(dir)),
            Self::Arc {
                centre,
                r,
                phi_v,
                s,
                limit,
            } => {
                let turn = (s * (phi(frame, centre, p) - phi_v)).rem_euclid(TAU);
                (turn <= limit).then_some(turn * r)
            }
        }
    }
}

/// The angle of `p` about `centre` in the half-plane of `frame`, from its x towards its z.
fn phi(frame: &scx_num::frame::Frame, centre: Point3, p: Point3) -> f64 {
    let d = p - centre;
    scx_num::fmath::atan2(d.dot(frame.z().as_vec()), d.dot(frame.x().as_vec()))
}

/// What [`plan`] decided: the inner vertex `v`, and the boundary edge crossed at `t` by the
/// face `face`'s loop `lp`.
struct Found {
    v: VertexId,
    edge: EdgeId,
    t: f64,
    face: FaceId,
    lp: usize,
    ruling: Ruling,
    frame: scx_num::frame::Frame,
}

/// What [`place`] found.
enum Placed {
    Found(Found),
    /// On a sphere, no crossing before the pole the run-on goes towards: not the shape.
    Pole,
    /// The run-on is not proved.
    Unproved,
}

fn shape(m: &Imprint, faces: &[FaceId], survivor: FaceId, zone: f64) -> Option<Shape> {
    let survivor = m.draft.face(survivor)?;
    // A cylinder or a cone: either's seam ruling is a line in the half-plane through its
    // axis, so the run-on along it is a line on the surface. A cone's ruling meets the axis
    // only at the apex, where the crossings stop (no crossing within the zone of the axis).
    // A sphere or a torus: its section by the half-plane is the meridian circle about the
    // tube's centre (`major` out along the half-plane's x; none for a sphere).
    let (axis, meridian) = match survivor.surface() {
        Surface::Cylinder(cyl) => (*cyl.frame(), None),
        Surface::Cone(cone) => (*cone.frame(), None),
        Surface::Sphere(ball) => (*ball.frame(), Some((0.0, ball.radius().mm()))),
        Surface::Torus(ring) => (*ring.frame(), Some((ring.major().mm(), ring.minor().mm()))),
        _ => return None,
    };
    // The edges the group's faces use, and those one face uses twice.
    let mut used: BTreeSet<EdgeId> = BTreeSet::new();
    let mut twice: BTreeSet<EdgeId> = BTreeSet::new();
    for &f in faces {
        let mut once: BTreeSet<EdgeId> = BTreeSet::new();
        for u in m.draft.face(f)?.record().loops.iter().flat_map(|l| &l.uses) {
            used.insert(u.edge);
            if !once.insert(u.edge) {
                twice.insert(u.edge);
            }
        }
    }
    let inner: BTreeSet<EdgeId> = inside(m, faces).into_iter().collect();
    let seam = match twice.iter().copied().collect::<Vec<_>>().as_slice() {
        [s] => *s,
        _ => return None,
    };
    let edge = m.draft.edge(seam)?;
    let Some(EdgeShape::Curve { curve, interval }) = edge.shape() else {
        return None;
    };
    // A line on a cylinder or a cone, an arc of a circle on a sphere or a torus.
    let arc = match (curve, meridian) {
        (Curve::Line(_), None) => None,
        (Curve::Circle(c), Some(_)) => Some(*c),
        _ => return None,
    };
    let ends = edge.ends();
    let point = |v: VertexId| m.draft.vertex(v).map(scx_brep::Vertex::point);
    let [p0, p1] = [point(ends[0])?, point(ends[1])?];
    // The seam's ruling: the half-plane through the axis on the seam's side (through its
    // middle: a sphere's seam may end at a pole, on the axis); its ends a zone at most off it.
    let up = axis.z().as_vec();
    let frame = scx_num::frame::Frame::new(
        axis.origin(),
        up,
        curve.point(interval.mid()) - axis.origin(),
    )?;
    let off = |p: Point3| (p - frame.origin()).dot(frame.y().as_vec()).abs();
    if ends[0] == ends[1] || off(p0) > zone || off(p1) > zone || p0.distance(p1) <= zone {
        return None;
    }
    if arc.is_none() && (p1 - p0).dot(up).abs() <= zone {
        return None;
    }
    let is_inner = |v: VertexId| {
        let Some(view) = m.draft.vertex(v) else {
            return false;
        };
        let mut others = view
            .edges()
            .map(scx_brep::Edge::id)
            .filter(|&e| e != seam)
            .peekable();
        others.peek().is_some() && others.all(|e| inner.contains(&e))
    };
    let (v, far) = match (is_inner(ends[0]), is_inner(ends[1])) {
        (true, false) => (ends[0], p1),
        (false, true) => (ends[1], p0),
        _ => return None,
    };
    let pv = point(v)?;
    let ruling = match (arc, meridian) {
        (Some(c), Some((major, r))) => {
            // The seam is an arc of the meridian: its circle's centre and radius the
            // meridian's within the zone.
            let centre = frame.origin() + frame.x().as_vec() * major;
            if c.frame().origin().distance(centre) > zone || (c.radius().mm() - r).abs() > zone {
                return None;
            }
            let (phi_v, phi_far) = (phi(&frame, centre, pv), phi(&frame, centre, far));
            // Away from the seam's other end: the seam's arc from `far` to `v` is the shorter
            // way round on a sphere's half circle; on a torus, the way the seam does not run.
            let back = (phi_v - phi_far + TAU / 2.0).rem_euclid(TAU) - TAU / 2.0;
            let s = if back > 0.0 { 1.0 } else { -1.0 };
            // A sphere's meridian leaves the half-plane at the pole the run goes towards.
            let limit = if major == 0.0 {
                FRAC_PI_2 - s * phi_v
            } else {
                TAU
            };
            Ruling::Arc {
                centre,
                r,
                phi_v,
                s,
                limit,
            }
        }
        _ => Ruling::Line {
            dir: if (pv - far).dot(up) > 0.0 { up } else { -up },
        },
    };
    // A boundary vertex on the ruling (within the zone of its plane, not behind the axis):
    // the run-on may end there, splitting no edge, or pass it; not ported yet, so slits as
    // before. Read from the vertices' places, before anything is counted.
    let side = |p: Point3| (p - frame.origin()).dot(frame.x().as_vec());
    let on_ruling = used
        .iter()
        .filter(|e| !inner.contains(e) && **e != seam)
        .filter_map(|&e| m.draft.edge(e))
        .flat_map(scx_brep::Edge::ends)
        .filter(|w| !ends.contains(w))
        .filter_map(point)
        .any(|p| off(p) <= zone && side(p) >= -zone);
    if on_ruling {
        return None;
    }
    Some(Shape {
        seam,
        ends,
        v,
        pv,
        ruling,
        frame,
        used,
        inner,
    })
}

/// The run-on's crossing and the face it cuts, each proved.
fn place(m: &Imprint, faces: &[FaceId], sh: &Shape, zone: f64) -> Placed {
    let pole = matches!(sh.ruling, Ruling::Arc { limit, .. } if limit < TAU);
    match proved(m, faces, sh, zone) {
        Ok(found) => Placed::Found(found),
        Err(true) if pole => Placed::Pole,
        Err(_) => Placed::Unproved,
    }
}

/// [`place`]'s reading: `Err(true)` where no crossing lies along the run (every count
/// certified), `Err(false)` where a step is not proved.
fn proved(m: &Imprint, faces: &[FaceId], sh: &Shape, zone: f64) -> Result<Found, bool> {
    let Shape {
        seam,
        ends,
        v,
        pv,
        ruling,
        ref frame,
        ref used,
        ref inner,
    } = *sh;
    let point = |w: VertexId| m.draft.vertex(w).map(scx_brep::Vertex::point);
    // The nearest crossing past `v` of the ruling with an edge of the group's boundary;
    // edges at the seam's ends meet the ruling there.
    let mut hits: Vec<(f64, EdgeId, f64)> = Vec::new();
    for &e in used.iter().filter(|e| !inner.contains(e) && **e != seam) {
        let view = m.draft.edge(e).ok_or(false)?;
        if view.ends().iter().any(|w| ends.contains(w)) {
            continue;
        }
        let Some(EdgeShape::Curve { curve, interval }) = view.shape() else {
            continue;
        };
        for (t, _) in scx_brep::seam::crossings(curve, *interval, frame, zone).ok_or(false)? {
            let Some(h) = ruling.travel(frame, pv, curve.point(t)) else {
                continue;
            };
            if h > zone {
                hits.push((h, e, t));
            }
        }
    }
    hits.sort_by(|a, b| a.0.total_cmp(&b.0));
    let &(h, e, t) = hits.first().ok_or(true)?;
    if hits.get(1).is_some_and(|n| n.0 - h <= zone) {
        return Err(false);
    }
    let view = m.draft.edge(e).ok_or(false)?;
    let c = view
        .shape()
        .and_then(|s| match s {
            EdgeShape::Curve { curve, interval } if interval.min() < t && t < interval.max() => {
                Some(curve.point(t))
            }
            _ => None,
        })
        .ok_or(false)?;
    if view
        .ends()
        .iter()
        .any(|&w| point(w).is_none_or(|q| q.distance(c) <= zone))
    {
        return Err(false);
    }
    // The one face of the group the crossed edge bounds, and its loop through `v`.
    let members: BTreeSet<FaceId> = faces.iter().copied().collect();
    let mut fins = view.fins().filter(|f| members.contains(&f.face));
    let (Some(fin), None) = (fins.next(), fins.next()) else {
        return Err(false);
    };
    // The loop that uses the crossed edge once and arrives at `v` once.
    let lp = m
        .draft
        .face(fin.face)
        .ok_or(false)?
        .record()
        .loops
        .iter()
        .position(|l| {
            let count = |hit: &dyn Fn(&EdgeUse) -> bool| l.uses.iter().filter(|u| hit(u)).count();
            count(&|u| u.edge == e) == 1
                && count(&|u| {
                    m.draft
                        .edge(u.edge)
                        .is_some_and(|g| g.geometry().end(u.sense) == v)
                }) == 1
        })
        .ok_or(false)?;
    Ok(Found {
        v,
        edge: e,
        t,
        face: fin.face,
        lp,
        ruling,
        frame: *frame,
    })
}

/// Splits the crossed edge, adds the run-on and cuts its face's loop in two at its ends.
fn write(
    m: &mut Imprint,
    f: &Found,
    doc: Document,
) -> Result<Result<Cut, PcurveWriteError>, BooleanError> {
    // `place` proved `t` strictly inside the edge's curve interval, which is all a split
    // asks of a live edge with a curve.
    let (c, _) = m.draft.split_edge(f.edge, f.t).map_err(|_| defect())?;
    let at = |m: &Imprint, v: VertexId| m.draft.vertex(v).map(scx_brep::Vertex::point);
    let (pc, pv) = (at(m, c).ok_or_else(defect)?, at(m, f.v).ok_or_else(defect)?);
    let shape = match f.ruling {
        Ruling::Line { .. } => EdgeShape::Curve {
            curve: Curve::Line(Line::through(pc, pv).map_err(|_| defect())?),
            interval: Extent1d::new(0.0, 1.0).ok_or_else(defect)?,
        },
        Ruling::Arc { centre, r, s, .. } => {
            // From `c` back to `v`, against the run: the meridian turned the run's other way
            // (`y` = `-s` times the half-plane's z), so its angle rises from `c`.
            let (x, z) = (f.frame.x().as_vec(), f.frame.z().as_vec());
            let frame =
                scx_num::frame::Frame::new(centre, x.cross(z) * -s, x).ok_or_else(defect)?;
            let circle = Circle::new(frame, scx_num::units::Length::from_mm(r), Sense::Forward)
                .map_err(|_| defect())?;
            let from = -s * phi(&f.frame, centre, pc);
            let turn = f.ruling.travel(&f.frame, pv, pc).ok_or_else(defect)? / r;
            EdgeShape::Curve {
                curve: Curve::Circle(circle),
                interval: Extent1d::new(from, from + turn).ok_or_else(defect)?,
            }
        }
    };
    let n = m
        .draft
        .add_edge(EdgeGeom::new(shape, [c, f.v]))
        .map_err(|_| defect())?;
    let face = m.draft.face(f.face).ok_or_else(defect)?;
    let surface = face.surface().clone();
    let mut loops = face.record().loops.clone();
    let lp = loops.get(f.lp).ok_or_else(defect)?;
    let arrive = |w: VertexId| {
        let mut at = lp.uses.iter().enumerate().filter(|(_, u)| {
            m.draft
                .edge(u.edge)
                .is_some_and(|g| g.geometry().end(u.sense) == w)
        });
        match (at.next(), at.next()) {
            (Some((i, _)), None) => Some(i),
            _ => None,
        }
    };
    let (Some(ic), Some(iv)) = (arrive(c), arrive(f.v)) else {
        return Err(defect());
    };
    let mut written = match m.draft.exact_loops(
        &surface,
        &[vec![(n, Sense::Forward), (n, Sense::Reversed)]],
        &doc,
    ) {
        Ok(w) => w,
        Err(e) => return Ok(Err(e)),
    };
    let mut pair = written.pop().ok_or_else(defect)?.uses.into_iter();
    let (Some(up), Some(down)) = (pair.next(), pair.next()) else {
        return Err(defect());
    };
    // From `c` round to `v`, back down the run-on; from `v` round to `c`, up it.
    let len = lp.uses.len();
    let run = |from: usize, to: usize| -> Vec<EdgeUse> {
        let steps = (to + len - from) % len;
        (1..=steps)
            .filter_map(|k| lp.uses.get((from + k) % len).cloned())
            .collect()
    };
    let mut a = run(ic, iv);
    a.push(down);
    let mut b = run(iv, ic);
    b.push(up);
    loops.splice(f.lp..=f.lp, [LoopRecord::new(a), LoopRecord::new(b)]);
    Ok(Ok(Cut {
        face: f.face,
        edge: n,
        loops,
    }))
}
