// Written for solidcorex. Apache-2.0.
//! Close the gap by replacing the middle of each wall with the two rounds.
//! The contact edges are known rulings. Splitting the original rims on their
//! own parameters keeps their curves, pcurves and lineage on both sides.

use std::sync::Arc;

use scx_brep::op::Cx;
use scx_brep::{
    Brep, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord, Origin,
    UseGeom, VertexId,
};
use scx_curve::{Circle, Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{
    Frame,
    Sense::{self, Forward, Reversed},
};
use scx_num::interval::round_up;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_surface::blend::{Blend, Section, Side, Size, Support};
use scx_surface::{Aim, Cylinder, GapError, Short, Surface, pcurve_edge_gap};

use super::{BetweenError, Definition, Filled, Round, WallFace, contact, paid, poles};
use crate::MadeBlend;
use crate::between::{MadeBetween, sheet};
use crate::insert::use_bound;

/// The part of each rim that goes, and the two uprights that take its ends.
struct Cut {
    middle: [EdgeId; 2],
    rails: [Rail; 2],
}

struct Rail {
    edge: EdgeId,
    ends: [VertexId; 2],
    support: Support,
    gap: f64,
}

fn edge(
    draft: &mut Draft,
    ends: [VertexId; 2],
    curve: Curve,
    interval: Extent1d,
) -> Result<EdgeId, BetweenError> {
    draft
        .add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
        .map_err(|_| Definition)
}

/// A distance over the entire interval, with the budget and the stop shared with
/// the search for the centres. Each of the two lifts gets half the allowance.
fn bound(
    surface: &Surface,
    image: &EdgeUse,
    shape: &EdgeShape,
    face: FaceId,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<f64, BetweenError> {
    let EdgeShape::Curve { curve, interval } = shape else {
        return Err(Definition);
    };
    let UseGeom::Pcurve { curve: pc, .. } = &image.geom else {
        return Err(Definition);
    };
    let allowance = cx.doc.resolution().approx().mm() * 0.5;
    let aim = Aim::Bound {
        allowance,
        width: allowance / 32.0,
    };
    match pcurve_edge_gap(surface, pc, curve, interval, aim, budget, cx.stop) {
        Ok(b) if b.upper() < allowance => Ok(b.upper()),
        Err(GapError::Undecided {
            why: Short::Exhausted(e),
            ..
        }) => Err(BetweenError::Exhausted(e)),
        Err(GapError::Undecided {
            why: Short::Stopped,
            ..
        }) => Err(BetweenError::Stopped),
        _ => Err(contact(face, cx)),
    }
}

/// Write one ruling, with its supporting net's native vertical pcurve.
fn rail(
    draft: &mut Draft,
    w: &WallFace<'_>,
    ends: [VertexId; 2],
    (u, sense): (f64, Sense),
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(Rail, EdgeUse), BetweenError> {
    let height = w.rise().length();
    let interval = Extent1d::new(0.0, height).ok_or(Definition)?;
    let line = Line::new(w.at(u), w.up).map_err(BetweenError::curve)?;
    let id = edge(draft, ends, Curve::Line(line), interval)?;
    let [lo, hi] = w.v;
    let pc = Curve2::Line(
        Line2::new(Point2::new(u, lo), Vec2::new(0.0, (hi - lo) / height))
            .map_err(BetweenError::curve)?,
    );
    let s = w.face.surface();
    let support = Support::new(Arc::new(s.clone()), Side::Front, pc.clone());
    let mut image = EdgeUse::new(
        id,
        sense,
        UseGeom::Pcurve {
            curve: pc,
            interval,
        },
    );
    let geom = draft.edge_mut(id).ok_or(Definition)?;
    let gap = bound(s, &image, &geom.shape, w.face.id(), budget, cx)?;
    image.bound = use_bound(Some(gap)).map_err(|_| Definition)?;
    Ok((
        Rail {
            edge: id,
            ends,
            support,
            gap,
        },
        image,
    ))
}

/// Split a wall in two at the rulings. Traversing the old loop after the
/// middle of the lower rim gives the high-u piece up to the upper middle,
/// and the low-u piece after that.
fn cut(
    draft: &mut Draft,
    w: &WallFace<'_>,
    params: [f64; 2],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Cut, BetweenError> {
    let mut split = |e, end| {
        // the edge's uses are sought in every loop of the plane it bounds
        for l in draft.face(end).ok_or(Definition)?.loops() {
            paid(1 + l.uses().len(), budget, cx.stop)?;
        }
        let v = draft
            .split_edge_at(e, &params)
            .map_err(|_| BetweenError::WallCut { edge: e })?;
        let [(a, middle), (b, _)] = v[..] else {
            return Err(Definition);
        };
        Ok((a, middle, b))
    };
    let [bottom, top] = w.edges;
    let [floor, cap] = w.ends;
    let (a, lo, b) = split(bottom, floor)?;
    let (c, hi, d) = split(top, cap)?;
    let [u, v] = params;
    let (first, up) = rail(draft, w, [a, c], (u, Forward), budget, cx)?;
    let (last, down) = rail(draft, w, [b, d], (v, Reversed), budget, cx)?;
    let id = w.face.id();
    let other = draft
        .edit_face(id, |face| {
            let uses = &mut face.loops.first_mut()?.uses;
            let start = uses.iter().position(|u| u.edge == lo)?;
            uses.rotate_left(start + 1);
            uses.pop()?;
            let end = uses.iter().position(|u| u.edge == hi)?;
            let mut low = uses.split_off(end + 1);
            uses.pop()?;
            uses.push(down);
            low.push(up);
            Some(FaceRecord::new(
                face.surface.clone(),
                face.sides,
                vec![LoopRecord::new(low)],
            ))
        })
        .flatten()
        .ok_or(Definition)?;
    let other = draft.add_face(other).map_err(|_| Definition)?;
    draft
        .derive(other, Origin::Face(id))
        .map_err(|_| Definition)?;
    Ok(Cut {
        middle: [lo, hi],
        rails: [first, last],
    })
}

struct ArcEnds {
    made: MadeBetween,
    rims: [EdgeId; 2],
}

/// The cylinder faces into material. Its lower arc runs from A to B in
/// front, B to A behind, always counter-clockwise about the ball's axis.
fn arc(
    draft: &mut Draft,
    walls: &[WallFace<'_>; 2],
    (r, behind): (&Round, bool),
    rails: [&Rail; 2],
    ask: usize,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<ArcEnds, BetweenError> {
    let [a, b] = walls;
    let [ra, rb] = rails;
    let [u, v] = r.u;
    let mut ends = [(a.at(u) - r.centre, ra), (b.at(v) - r.centre, rb)];
    if behind {
        ends.reverse();
    }
    let [(x, start), (y, end)] = ends;
    let frame = Frame::new(r.centre, a.up, x).ok_or(Definition)?;
    let angle = fmath::atan2(x.cross(y).dot(a.up), x.dot(y));
    let over = Extent1d::new(0.0, angle).ok_or(BetweenError::NoBall)?;
    let radius = Length::from_mm(r.radius);
    let s = Surface::Cylinder(Cylinder::new(frame, radius, Forward).map_err(|_| Definition)?);
    let mut arc_at = |frame, from, to| {
        let circle = Circle::new(frame, radius, Forward).map_err(BetweenError::curve)?;
        edge(draft, [from, to], Curve::Circle(circle), over)
    };
    let [sl, sh] = start.ends;
    let [el, eh] = end.ends;
    let lo = arc_at(frame, sl, el)?;
    let hi = arc_at(
        Frame::new(r.centre + a.rise(), a.up, x).ok_or(Definition)?,
        sh,
        eh,
    )?;
    let edges = vec![
        (lo, Forward),
        (end.edge, Forward),
        (hi, Reversed),
        (start.edge, Reversed),
    ];
    let mut loops = draft
        .exact_loops(&s, &[edges], cx.doc)
        .map_err(|_| Definition)?;
    let between = [a.face.id(), b.face.id()];
    let mut check = |rail: &Rail, id| {
        let image = loops
            .iter_mut()
            .flat_map(|l| &mut l.uses)
            .find(|u| u.edge == rail.edge)
            .ok_or(Definition)?;
        let geom = draft.edge_mut(rail.edge).ok_or(Definition)?;
        let off = bound(&s, image, &geom.shape, id, budget, cx)?;
        image.bound = use_bound(Some(off)).map_err(|_| Definition)?;
        let gap = round_up(off + rail.gap);
        if gap > cx.doc.resolution().approx().mm() {
            return Err(contact(id, cx));
        }
        geom.accuracy = sheet::on_surfaces(off.max(rail.gap));
        Ok(Length::from_mm(gap))
    };
    let contact = Some([check(ra, a.face.id())?, check(rb, b.face.id())?]);
    let [outside, solid] = a.face.record().sides;
    let face = draft
        .add_face(FaceRecord::new(s, [solid, outside], loops))
        .map_err(|_| Definition)?;
    let spine = Curve::Line(Line::new(r.centre, a.up).map_err(BetweenError::curve)?);
    let supports = rails.map(|rail| rail.support.clone());
    let blend = Blend::new(supports, spine, Size::Constant(radius), Section::Circle)
        .map_err(|_| Definition)?;
    let made = MadeBetween {
        face,
        between,
        ask,
        blend: MadeBlend::Rolled(blend),
        contact,
    };
    Ok(ArcEnds {
        made,
        rims: [lo, hi],
    })
}

type Path = Vec<(EdgeId, Sense)>;

/// Open the loop at the piece of rim that the filling covers.
fn opened(
    draft: &Draft,
    id: FaceId,
    (middle, sense): (EdgeId, Sense),
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(usize, Path), BetweenError> {
    let face = draft.face(id).ok_or(Definition)?;
    for (i, l) in face.loops().enumerate() {
        paid(1 + l.uses().len(), budget, stop)?;
        let uses = l.uses().map(|u| (u.record().edge, u.record().sense));
        let Some(at) = uses.clone().position(|e| e == (middle, sense)) else {
            continue;
        };
        // the loop once more, from past the piece of rim round to it
        paid(l.uses().len(), budget, stop)?;
        let path = uses.clone().skip(at + 1).chain(uses.take(at)).collect();
        return Ok((i, path));
    }
    Err(BetweenError::WallCut { edge: middle })
}

/// Replace two inner loops of the floor by one, and two outer loops of
/// separate caps by one. Both arcs are new. All other edges are retained.
fn join(
    draft: &mut Draft,
    faces: [FaceId; 2],
    middle: [EdgeId; 2],
    arcs: [EdgeId; 2],
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<(), BetweenError> {
    let [a, b] = faces;
    let [ma, mb] = middle;
    let floor = a == b;
    let sense = if floor { Forward } else { Reversed };
    let (i, mut path) = opened(draft, a, (ma, sense.reversed()), budget, cx.stop)?;
    let (j, tail) = opened(draft, b, (mb, sense.reversed()), budget, cx.stop)?;
    if (floor && (i == j || i == 0 || j == 0))
        || (!floor
            && (i != 0
                || j != 0
                || faces
                    .into_iter()
                    .any(|id| draft.face(id).is_none_or(|f| f.loops().len() != 1))))
    {
        return Err(BetweenError::WallCut { edge: ma });
    }
    let [first, last] = arcs;
    path.push((first, sense));
    path.extend(tail);
    path.push((last, sense));
    // each edge's image on the plane
    for (e, _) in &path {
        let edge = draft.edge(*e).ok_or(Definition)?;
        paid(1 + edge.shape().map_or(0, poles), budget, cx.stop)?;
    }
    let surface = draft.face(a).ok_or(Definition)?.surface();
    let mut loops = draft
        .exact_loops(surface, &[path], cx.doc)
        .map_err(|_| Definition)?;
    let joined = loops.pop().ok_or(Definition)?;
    if !floor {
        draft.merge_face(b, a).ok_or(Definition)?;
    }
    draft
        .edit_face(a, |f| {
            if floor {
                f.loops.remove(i.max(j));
            }
            *f.loops.get_mut(i.min(j))? = joined;
            Some(())
        })
        .flatten()
        .ok_or(Definition)?;
    for e in middle {
        draft.remove_edge(e).ok_or(Definition)?;
    }
    Ok(())
}

pub(super) fn close(
    body: &Brep,
    walls: &[WallFace<'_>; 2],
    rounds: &[Round; 2],
    ask: usize,
    budget: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Filled, BetweenError> {
    let mut draft = body.edit();
    let [a, b] = walls;
    let [front, back] = rounds;
    let [af, bf] = front.u;
    let [ab, bb] = back.u;
    let ca = cut(&mut draft, a, [ab, af], budget, cx)?;
    let cb = cut(&mut draft, b, [bf, bb], budget, cx)?;
    let [ra, fa] = &ca.rails;
    let [fb, rb] = &cb.rails;
    let f = arc(&mut draft, walls, (front, false), [fa, fb], ask, budget, cx)?;
    let r = arc(&mut draft, walls, (back, true), [ra, rb], ask, budget, cx)?;
    let [floor, top] = a.ends;
    let [other, cap] = b.ends;
    join(
        &mut draft,
        [floor, other],
        [ca.middle[0], cb.middle[0]],
        [f.rims[0], r.rims[0]],
        budget,
        cx,
    )?;
    join(
        &mut draft,
        [top, cap],
        [ca.middle[1], cb.middle[1]],
        [r.rims[1], f.rims[1]],
        budget,
        cx,
    )?;
    cx.stop.check()?;
    let (body, changes) = draft.finish(cx.doc).map_err(|_| BetweenError::NotPlaced)?;
    Ok(Filled {
        body,
        changes,
        made: vec![f.made, r.made],
        warnings: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_brep::{Document, op::PlainCx};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::Plane;

    use super::*;

    /// The two ends and the middle agree exactly. In between, the image
    /// leaves the edge by more than the whole approximation allowance.
    #[test]
    fn agreement_at_three_stations_does_not_certify_the_rail() {
        let doc = Document::default();
        let limit = doc.resolution().approx();
        let off = 20.0 * limit.mm();
        let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let poles = vec![[0.0, 0.0], [1.0 / 3.0, off], [2.0 / 3.0, -off], [1.0, 0.0]];
        let pc = Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, poles, None).unwrap()));
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        let image = EdgeUse::new(
            EdgeId::from_raw(1),
            Forward,
            UseGeom::Pcurve {
                curve: pc,
                interval,
            },
        );
        let curve = Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap());
        let shape = EdgeShape::Curve { curve, interval };
        let surface = Surface::Plane(Plane::new(Frame::WORLD));
        let face = FaceId::from_raw(1);
        let mut plain = PlainCx::new();
        let cx = plain.cx(&doc);
        assert_eq!(
            bound(
                &surface,
                &image,
                &shape,
                face,
                &mut Budget::unlimited(),
                &cx
            ),
            Err(BetweenError::Contact { face, limit })
        );
    }

    /// A plate with `n` round holes, and the piece of rim a hole's loop starts with.
    #[test]
    fn the_loops_before_the_sought_one_are_paid_for_and_poll_the_stop() {
        use scx_planar::{Region, Segment};
        let mut works = Vec::new();
        for n in [32_u32, 64, 128] {
            let doc = Document::default();
            let ring = |at: Point2, r: f64| -> Vec<Segment> {
                let corners = [[r, 0.0], [0.0, r], [-r, 0.0], [0.0, -r]];
                let corner = |k: usize| {
                    let [x, y] = corners[k % 4];
                    at + Vec2::new(x, y)
                };
                (0..4)
                    .map(|k| Segment::line(corner(k), corner(k + 1)))
                    .collect()
            };
            let holes = (0..n)
                .map(|k| ring(Point2::new(4.0 * f64::from(k), 0.0), 1.0))
                .collect();
            let middle = Point2::new(2.0 * f64::from(n), 0.0);
            let outer = ring(middle, 4.0 * f64::from(n) + 10.0);
            let region = Region::new(outer, holes, doc.resolution()).unwrap();
            let span = scx_make::Span::new(Length::ZERO, Length::from_mm(5.0));
            let mut plain = PlainCx::new();
            let body = scx_make::extrude(&region, &Frame::WORLD, span, &mut plain.cx(&doc))
                .unwrap()
                .body;
            let floor = body
                .faces()
                .find(|f| f.loops().len() == n as usize + 1)
                .unwrap();
            let last = floor.loops().last().unwrap().uses().next().unwrap();
            let sought = (last.edge().id(), last.sense());
            let draft = body.edit();
            let find = |limit: u64, stop: &Stop| {
                let mut budget = Budget::new(limit);
                let found = opened(&draft, floor.id(), sought, &mut budget, stop);
                (found, budget.used())
            };
            let (found, used) = find(u64::MAX, &Stop::new());
            let (i, path) = found.unwrap();
            assert_eq!((i, path.len()), (n as usize, 3));
            // a loop and its four uses each, and the found one again
            assert_eq!(used, 5 * (u64::from(n) + 1) + 4);
            let (short, _) = find(used - 5, &Stop::new());
            assert!(matches!(short, Err(BetweenError::Exhausted(_))));
            let stop = Stop::new();
            stop.set();
            let (stopped, paid) = find(u64::MAX, &stop);
            assert!(matches!(stopped, Err(BetweenError::Stopped)));
            assert_eq!(paid, 0);
            works.push(used);
        }
        assert_eq!(works[2] - works[1], 2 * (works[1] - works[0]));
    }
}
