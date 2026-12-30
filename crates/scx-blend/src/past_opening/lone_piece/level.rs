// Written for solidcorex. Apache-2.0.
//! A picked edge that ends on a step's face which another blend has cut back within this one's section
//! (row `PF12383`): a stepped inside corner whose upper piece was rounded first, and whose lower piece is
//! then chamfered. The end face is what the step leaves about the corner, so the line the blend ends in
//! there runs out of it over the earlier blend's edge and back in. The ordinary end trims that face by
//! the whole line, and the face's boundary crosses itself.
//!
//! **The end** is the end face's plane, as at any end on a step: where the part goes on past the plane the
//! blend stops against it, and beside that the blend's own end is bare. So each piece is blended as it is
//! alone.
//!
//! **Where it applies** is read before any blend: a straight concave edge between flat faces or cylinders
//! along it, asked one constant size, ends alone on one plane the part's pocket goes on past, and an edge of
//! that face where it goes on, not one at the vertex, crosses the section strictly between its feet; or a
//! foot passes the end of the end face along its side and the side goes on: there the other piece was
//! blended first and wider, and the ordinary end has no face to stop that foot on. A convex edge's end is
//! the ordinary blend's, which runs past such a face by the end's plane.
//!
//! **How it is built** ([`super::beside_openings`]): a block standing on the plane is joined to the part,
//! which makes the end face whole about the section; the blend ends on it; what the block gave is cut away.
//!
//! An end that is not read so (a convex edge, a law, two lengths, a conic) is left to the ordinary blend, and
//! where one was made whose end face crosses itself or the blend, the call is refused ([`held`]). So is a part
//! whose earlier blend rolled on spline faces: the end face is not read as a plane there.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, VertexId};
use scx_num::budget::Budget;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{CurveSurfaceHit, Cylinder, Plane, Surface, intersect_curve};

use super::super::{FIND, Quadric, constant, end_onward, faces_at, faces_of, pay};
use super::{Feet, Forms, LoneEnd, Side, about, allowance, resolved, stands_off};
use crate::carry_on::{stopped, stops};
use crate::insert::{Blended, InsertError};
use crate::plan::{Character, character};
use crate::{Bend, BlendAsk, Size};

/// An end the blend is made at as it is, and its end face looked at after ([`held`]).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Unread {
    edge: EdgeId,
    wall: FaceId,
    /// Whether the end lies on more faces of one plane than one: a blend made before ends there too.
    parted: bool,
}

/// What [`end`] reads.
enum Read {
    /// The end face holds the section, or another rule ends the blend.
    Whole,
    /// An edge of the end face crosses it.
    Crossed(Box<LoneEnd>),
    /// Not told.
    Unread,
}

/// The ends of the picked edges of `asks` whose end face an edge crosses within the section
/// ([module docs](self)), and those not read. `known` are the ends at openings, read before, and `before`
/// the scratch's count from which this call is charged.
///
/// # Errors
///
/// A spent budget and a stop.
// perf: PF12383: at each free end of a pick, the forms of three faces and the boxes of its end face's edges
// held against the section's, 16 of them a unit; past that only where one comes as near: the edge's bend and
// that of each such edge, and an intersection with it
pub(crate) fn level_ends(
    body: &Brep,
    asks: &[BlendAsk],
    known: &[LoneEnd],
    before: u64,
    forms: &mut Forms,
    cx: &mut Cx<'_>,
) -> Result<(Vec<LoneEnd>, Vec<Unread>), InsertError> {
    let mut budget = cx.budget();
    budget.charge(cx.scratch.charged().saturating_sub(before))?;
    let start = budget.used();
    let found = read(body, asks, known, forms, &mut budget, cx);
    cx.scratch.note_charged(budget.used().saturating_sub(start));
    found
}

/// [`level_ends`] on `budget`.
fn read(
    body: &Brep,
    asks: &[BlendAsk],
    known: &[LoneEnd],
    forms: &mut Forms,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Vec<LoneEnd>, Vec<Unread>), InsertError> {
    let ask_of: BTreeMap<EdgeId, &BlendAsk> = asks
        .iter()
        .flat_map(|a| a.edges.iter().map(move |e| (*e, a)))
        .collect();
    let picked: Vec<EdgeId> = ask_of.keys().copied().collect();
    // the vertices more than one pick ends at: two blends meet at a corner there
    let (mut once, mut met) = (BTreeSet::new(), BTreeSet::new());
    for v in picked
        .iter()
        .filter_map(|e| body.edge(*e))
        .flat_map(scx_brep::Edge::ends)
    {
        if !once.insert(v) {
            met.insert(v);
        }
    }
    let (mut out, mut unread) = (Vec::new(), Vec::new());
    for (&e, ask) in &ask_of {
        let (Some(edge), &[s0, s1]) = (body.edge(e), &faces_of(body, e)[..]) else {
            continue;
        };
        for v in edge.ends() {
            if met.contains(&v) || known.iter().any(|l| (l.edge, l.v) == (e, v)) {
                continue;
            }
            pay(1, budget, cx)?;
            let mut walls = faces_at(body, v);
            walls.retain(|f| *f != s0 && *f != s1);
            match end(body, ask, (e, v, [s0, s1], &walls), forms, budget, cx)? {
                Read::Whole => {}
                Read::Crossed(l) => out.push(*l),
                Read::Unread => {
                    let parted = walls.len() > 1;
                    let at = |&wall| Unread {
                        edge: e,
                        wall,
                        parted,
                    };
                    unread.extend(walls.iter().map(at));
                }
            }
        }
    }
    Ok((out, unread))
}

/// The outward normal of the face at `at`, on its boundary.
fn outward(
    body: &Brep,
    f: FaceId,
    at: Point3,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Vec3>, InsertError> {
    if let Some(n) = crate::cliff::outward_at(body, f, at) {
        return Ok(Some(n));
    }
    match scx_bodyq::outward_normal_near(body, f, at, budget, cx.stop) {
        Ok(n) => Ok(n),
        Err(e) if stops(e.kind()) => Err(stopped(e.kind(), cx)),
        Err(_) => Ok(None),
    }
}

/// The end `v` of the pick `e` of `ask` between `faces`, on the end face `walls`: more than one face
/// where a blend made before left its own end beside the step's face, on its plane.
fn end(
    body: &Brep,
    ask: &BlendAsk,
    (e, v, faces, walls): (EdgeId, VertexId, [FaceId; 2], &[FaceId]),
    forms: &mut Forms,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Read, InsertError> {
    let (Some(edge), Some((at, chord, _)), Some(&wall)) =
        (body.edge(e), end_onward(body, e, v), walls.first())
    else {
        return Ok(Read::Whole);
    };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(Read::Whole);
    };
    let tol = cx.doc.resolution().approx().mm();
    let Some((_, line)) = crate::flat::line_of(curve, *interval, tol) else {
        return Ok(Read::Whole);
    };
    let onward = if line.dot(chord) < 0.0 { -line } else { line };
    // every edge of the end face but those at the vertex, whose crossings are the feet
    let mut rim = Vec::new();
    for (i, u) in walls
        .iter()
        .filter_map(|f| body.face(*f))
        .flat_map(Face::loops)
        .flat_map(scx_brep::Loop::uses)
        .enumerate()
    {
        if i.is_multiple_of(16) {
            pay(1, budget, cx)?;
        }
        if !u.edge().ends().contains(&v) {
            rim.push(u.edge());
        }
    }
    if rim.is_empty() {
        return Ok(Read::Whole);
    }
    let Some(Quadric::Plane { normal, .. }) = forms.quadric(body, wall, budget, cx)? else {
        return Ok(Read::Whole);
    };
    let across = normal.dot(onward);
    if across.abs() <= FIND {
        return Ok(Read::Whole);
    }
    let zone = body.resolution().zone().mm();
    for f in walls.iter().skip(1) {
        let on = matches!(forms.quadric(body, *f, budget, cx)?, Some(Quadric::Plane { origin, normal: n })
            if n.cross(normal).length() <= FIND && (origin - at).dot(n).abs() <= zone);
        // two end faces on two planes
        if !on {
            return Ok(Read::Whole);
        }
    }
    let mut sides = Vec::with_capacity(2);
    for f in faces {
        if let (Some(q), Some(out)) = (
            forms.quadric(body, f, budget, cx)?,
            outward(body, f, at, budget, cx)?,
        ) {
            sides.extend(Side::of(&q, onward, at, out));
        }
    }
    let Ok(sides) = <[Side; 2]>::try_from(sides) else {
        return Ok(Read::Unread);
    };
    let size = constant(&ask.size).and_then(|_| Feet::of(ask, e, faces, &sides));
    let Some(size) = size else {
        return Ok(Read::Unread);
    };
    // the section on the plane, whichever way the edge bends
    let onto = |c: Vec3| at + c - onward * (c.dot(normal) / across);
    let both: Vec<Vec3> = [Bend::Convex, Bend::Concave]
        .into_iter()
        .filter_map(|b| about(&sides, onward, size, b))
        .flatten()
        .collect();
    let Some(hull) = Extent3d::hull(both.iter().map(|c| onto(*c))) else {
        return Ok(Read::Unread);
    };
    let reach = both.iter().map(|c| c.length()).fold(0.0, f64::max);
    let fine = resolved(body, at, reach, cx);
    rim.retain(|x| {
        x.curve_box()
            .is_none_or(|b| b.min_distance_squared(&hull) <= fine * fine)
    });
    if rim.is_empty() {
        return Ok(Read::Whole);
    }
    let bend = match character(body, e, size.1, budget, cx.stop) {
        Ok(Character::Sharp(Bend::Concave)) => Bend::Concave,
        Err(x) if stops(x.kind()) => return Err(InsertError::Plan(x)),
        Ok(_) | Err(_) => return Ok(Read::Unread),
    };
    // where the pocket goes on past the end face, the edge there is convex. A concave one stands under a wall
    // that runs back along the pick, over whose end the blend runs: the ordinary blend's
    let mut past = Vec::with_capacity(rim.len());
    for x in rim {
        match character(body, x.id(), size.1, budget, cx.stop) {
            Ok(Character::Sharp(b)) if b == bend => {}
            Err(e) if stops(e.kind()) => return Err(InsertError::Plan(e)),
            Ok(_) | Err(_) => past.push(x),
        }
    }
    let rim = past;
    if rim.is_empty() {
        return Ok(Read::Whole);
    }
    // the end face looks back along the edge
    let Some(looks) = outward(body, wall, at, budget, cx)?.map(|n| n.dot(onward)) else {
        return Ok(Read::Unread);
    };
    if looks > 0.0 {
        return Ok(Read::Unread);
    }
    let Some(corners) = about(&sides, onward, size, bend) else {
        return Ok(Read::Unread);
    };
    let Some(cut) = Cut::of(ask, &sides, &corners, (at, onward), size.1, bend) else {
        return Ok(Read::Unread);
    };
    let mut crossed = false;
    for x in rim {
        let EdgeShape::Curve { curve, interval } = x.shape() else {
            continue;
        };
        pay(1, budget, cx)?;
        let (on, over, res) = (&cut.surface, &cut.over, body.resolution());
        let hits = match intersect_curve(curve, interval, on, over, res, budget, cx.stop) {
            Ok(hits) => hits,
            Err(x) if stops(x.kind()) => return Err(stopped(x.kind(), cx)),
            Err(_) => return Ok(Read::Unread),
        };
        crossed |= hits.iter().any(|h| match h {
            CurveSurfaceHit::Point { point, .. } => cut.between_feet(*point, fine),
            CurveSurfaceHit::Overlap { .. } => false,
        });
    }
    if !crossed {
        let at = (v, faces, walls);
        crossed = passes(body, at, &cut, across, (normal, fine), budget, cx)?;
    }
    if !crossed {
        return Ok(Read::Unread);
    }
    Ok(Read::Crossed(Box::new(LoneEnd {
        edge: e,
        next: None,
        v,
        wall,
        // the block is a quarter of this thick, half the section
        gap: 2.0 * reach,
        at,
        onward,
        plane: (at, normal * across.signum()),
        about: corners,
        ball: match cut.surface {
            Surface::Cylinder(_) => {
                stands_off(&sides, onward, [size.1; 2], bend).map(|c| (c, size.1))
            }
            _ => None,
        },
        far: f64::INFINITY,
        sides,
        bend,
        size,
        fill: false,
        level: true,
        near: allowance(body, at, reach, cx),
        fine,
    })))
}

/// Whether a foot of the section on the end face's plane lies past the end of the end face's own straight
/// edge along that side, and on the side still: it goes on past the plane there, where the piece of the
/// corner over the step was blended wider than this one is.
fn passes(
    body: &Brep,
    (v, faces, walls): (VertexId, [FaceId; 2], &[FaceId]),
    cut: &Cut,
    across: f64,
    (normal, fine): (Vec3, f64),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<bool, InsertError> {
    let tol = cx.doc.resolution().approx().mm();
    for (side, foot) in faces.into_iter().zip(cut.feet) {
        let on = cut.at + foot - cut.onward * (foot.dot(normal) / across);
        for x in body.vertex(v).into_iter().flat_map(scx_brep::Vertex::edges) {
            pay(1, budget, cx)?;
            let along = |f: FaceId| x.fins().any(|u| u.face == f);
            let EdgeShape::Curve { curve, interval } = x.shape() else {
                continue;
            };
            if !along(side)
                || !walls.iter().any(|f| along(*f))
                || crate::flat::line_of(curve, *interval, tol).is_none()
            {
                continue;
            }
            let far = x.ends().into_iter().find(|w| *w != v);
            let Some(far) = far.and_then(|w| body.vertex(w)) else {
                continue;
            };
            if on.distance(cut.at) <= far.point().distance(cut.at) + fine {
                continue;
            }
            match scx_bodyq::face_contains(body, side, on, budget, cx.stop) {
                Ok(true) => return Ok(true),
                Err(e) if stops(e.kind()) => return Err(stopped(e.kind(), cx)),
                Ok(false) | Err(_) => {}
            }
        }
    }
    Ok(false)
}

/// The blend's face carried on, and where on it the blend lies.
struct Cut {
    surface: Surface,
    over: Extent2d,
    at: Point3,
    onward: Vec3,
    feet: [Vec3; 2],
}

impl Cut {
    /// The flat of a chamfer, or the cylinder of a round; `None` for another section.
    fn of(
        ask: &BlendAsk,
        sides: &[Side; 2],
        corners: &[Vec3],
        (at, onward): (Point3, Vec3),
        reach: f64,
        bend: Bend,
    ) -> Option<Self> {
        // each side's last corner
        let first = if matches!(sides[0], Side::Arc(..)) {
            2
        } else {
            1
        };
        let feet = [*corners.get(first)?, *corners.last()?];
        let wide = 4.0 * corners.iter().map(|c| c.length()).fold(reach, f64::max);
        let (surface, over) = match (&ask.size, ask.section) {
            (Size::Chamfer(_), Section::Chord) => {
                let normal = onward.cross(feet[1] - feet[0]);
                let frame = Frame::new(at + feet[0], normal, onward)?;
                let over = Extent2d::from_bounds(-wide, -wide, wide, wide)?;
                (Surface::Plane(Plane::new(frame)), over)
            }
            (Size::Radius(_), Section::Circle) => {
                let c = stands_off(sides, onward, [reach; 2], bend)?;
                let frame = Frame::new(at + c, onward, c)?;
                let round = Cylinder::new(frame, Length::from_mm(reach), Sense::Forward).ok()?;
                // round it by arc length
                let turn = round.domain().u.period()?;
                let over = Extent2d::from_bounds(0.0, -wide, turn, wide)?;
                (Surface::Cylinder(round), over)
            }
            _ => return None,
        };
        Some(Self {
            surface,
            over,
            at,
            onward,
            feet,
        })
    }

    /// Whether `p`, a point of the surface, lies on the blend's own section and off its feet by more than
    /// `fine`: between them, and on the edge's side of the line through them or on it.
    fn between_feet(&self, p: Point3, fine: f64) -> bool {
        let c = p - self.at;
        let c = c - self.onward * c.dot(self.onward);
        let [f0, f1] = self.feet;
        let run = f1 - f0;
        let long = run.dot(run);
        let along = (c - f0).dot(run) / long;
        // off the line through the feet
        let off = |q: Vec3| q - f0 - run * ((q - f0).dot(run) / long);
        let edge = off(Vec3::ZERO);
        along > 0.0
            && along < 1.0
            && off(c).dot(edge) >= -fine * edge.length()
            && (c - f0).length() > fine
            && (c - f1).length() > fine
    }
}

/// `made`, the blend of `body`, refused where the end face of an end of `unread` crosses itself and did not
/// in `body`. `before` is the scratch's count from which this call is charged.
///
/// # Errors
///
/// [`InsertError::EndFaceCrossed`]; a spent budget and a stop.
pub(crate) fn held(
    mut made: Blended,
    body: &Brep,
    unread: &[Unread],
    before: u64,
    cx: &mut Cx<'_>,
) -> Result<Blended, InsertError> {
    if unread.is_empty() {
        return Ok(made);
    }
    // the blend's report may count more than the scratch
    let spent = cx.scratch.charged().saturating_sub(before);
    let spent = spent.max(made.done.report.work);
    let mut budget = cx.budget();
    budget.charge(spent)?;
    let crossed = first_crossed(&made, body, unread, &mut budget, cx);
    let looked = budget.used().saturating_sub(spent);
    cx.scratch.note_charged(looked);
    made.done.report.work += looked;
    match crossed? {
        None => Ok(made),
        Some(Unread { edge, wall, .. }) => Err(InsertError::EndFaceCrossed { edge, wall }),
    }
}

/// The first end of `unread` whose end face, as `made` left it, is proved to cross itself, or, where a
/// blend made before ends there too, about whose blend two faces are proved to cross.
fn first_crossed(
    made: &Blended,
    body: &Brep,
    unread: &[Unread],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Option<Unread>, InsertError> {
    for end in unread {
        let mut crossed = |of: &Brep, f: FaceId| {
            of.face(f).map_or(Ok(false), |face| {
                scx_check::loops_crossed(of, face, budget, cx.stop)
                    .map(|found| found.is_some())
                    .map_err(|e| stopped(e.kind(), cx))
            })
        };
        for f in made.done.changes.faces.kept(end.wall) {
            // a face that came crossed is not the blend's doing
            if crossed(&made.done.body, f)? && !crossed(body, end.wall)? {
                return Ok(Some(*end));
            }
        }
        if !end.parted {
            continue;
        }
        // the faces made for the edge and those beside them, the new ends on the plane among them, and
        // what is left of the end face, which may lie over a new end without an edge of the blend
        let mut near: BTreeSet<FaceId> =
            made.done.changes.faces.kept(end.wall).into_iter().collect();
        for m in made.made.iter().filter(|m| m.edge == end.edge) {
            near.insert(m.face);
            for u in made.done.body.face(m.face).into_iter().flat_map(Face::uses) {
                pay(1, budget, cx)?;
                near.extend(u.edge().fins().map(|x| x.face));
            }
        }
        let pairs: Vec<(FaceId, FaceId)> = near
            .iter()
            .flat_map(|a| near.range(a..).skip(1).map(move |b| (*a, *b)))
            .collect();
        match scx_check::faces_cross_pairs(&made.done.body, &pairs, budget, cx.stop) {
            Ok((found, _)) if found.is_empty() => {}
            Ok(_) => return Ok(Some(*end)),
            Err(e) => return Err(stopped(e.kind(), cx)),
        }
    }
    Ok(None)
}
