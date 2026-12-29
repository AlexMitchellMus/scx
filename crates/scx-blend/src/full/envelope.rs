// Written for solidcorex. Apache-2.0.
//! Build a single open full round on curved supports. A translated
//! section gives a cylinder. Two circular rims with a constant section
//! about an axis give a torus, including where the end planes cut the
//! contacts back by different amounts. Let the edge builder trim them.
//! Only accept the result after checking *its* centres against all three
//! original supports, independently of the stations used to plan it.

use std::collections::BTreeSet;
use std::f64::consts::TAU;

use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::{
    BlendedFull, Contacts, Full, FullAsk, FullError, MadeFull, NEAR, Named, Under, build, outlines,
    pay, shared,
};
use crate::full_exact::Plan;
use crate::full_trace::{self, Failure};
use crate::{BlendAsk, Size};

fn failure(e: Failure) -> FullError {
    match e {
        Failure::Stopped => FullError::Stopped,
        Failure::Exhausted(x) => FullError::Exhausted(x),
        e => FullError::Trace(e),
    }
}

pub(super) fn curved(
    body: &Brep,
    faces: Named,
    unsupported: FullError,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<BlendedFull, FullError> {
    let Named { sides, middle } = faces;
    // Leave closed rings and strips with holes, ledges or broken ends
    // to their own planners. Each support here is one four-sided strip.
    for id in [middle, sides[0], sides[1]] {
        let loops = outlines(body, id, budget, cx.stop)?;
        if !matches!(loops.as_slice(), [rim] if rim.len()==4 && rim.iter().all(|e| matches!(e.shape(),
            EdgeShape::Curve { curve: Curve::Line(_) | Curve::Circle(_), .. })))
        {
            return Err(unsupported);
        }
    }
    let edges = sides.map(|side| shared(body, middle, side));
    let [[a], [b]] = edges.each_ref().map(Vec::as_slice) else {
        return Err(unsupported);
    };
    let rim = |id| {
        body.edge(id).and_then(|e| {
            if e.ends()[0] == e.ends()[1] {
                return None;
            }
            match e.shape() {
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                } => Some(false),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                } => Some(true),
                _ => None,
            }
        })
    };
    let (Some(circular), Some(second)) = (rim(*a), rim(*b)) else {
        return Err(unsupported);
    };
    // A circular and a straight rim can require a varying radius.
    if circular != second {
        return Err(unsupported);
    }
    let ask = FullAsk {
        sides: sides.map(|s| vec![s]),
        middle: vec![middle],
    };
    let traced = match full_trace::bounded(body, &ask, budget, cx.stop) {
        Err(Failure::Ends) => return Err(unsupported),
        Err(e) => return Err(failure(e)),
        Ok(t) => t,
    };
    let start = traced.trace.stations.first().ok_or(FullError::NotPlaced)?;
    for ((wall, rim), foot) in sides.into_iter().zip([*a, *b]).zip(start.contacts) {
        let room = room(body, wall, rim, foot, budget, cx.stop)?;
        if let Some([reaches, needed]) = room
            && reaches < needed - body.resolution().zone().mm()
        {
            return Err(FullError::TooShort {
                face: wall,
                reaches: Length::from_mm(reaches.max(0.0)),
                needed: Length::from_mm(needed),
                radius: start.radius,
            });
        }
    }
    let rounds = if circular {
        // Use the physical width instead of a Newton iterate as the
        // diameter. The contact certificate after the build also rejects
        // non-coaxial walls and tilted caps.
        let surfaces = sides.map(|id| body.face(id).map(scx_brep::Face::surface));
        let width = match surfaces {
            [Some(Surface::Cylinder(a)), Some(Surface::Cylinder(b))] => {
                (a.radius().mm() - b.radius().mm()).abs()
            }
            [Some(Surface::Plane(a)), Some(Surface::Plane(b))] => (a.frame().origin()
                - b.frame().origin())
            .dot(a.frame().z().as_vec())
            .abs(),
            _ => return Err(unsupported),
        };
        let r = Length::from_mm(width * 0.5);
        if !crate::radius_supported(r.mm(), body.resolution().zone().mm()) {
            return Err(FullError::TooNarrow { radius: r });
        }
        pay(traced.trace.stations.len(), budget, cx.stop)?;
        if traced
            .trace
            .stations
            .iter()
            .any(|s| (s.radius.mm() - r.mm()).abs() > body.resolution().zone().mm())
        {
            return Err(unsupported);
        }
        vec![BlendAsk {
            edges: edges.concat(),
            size: Size::Radius(r),
            section: Section::Circle,
        }]
    } else {
        traced.trace.rounds.ok_or(unsupported)?
    };
    let [
        BlendAsk {
            size: Size::Radius(chosen),
            ..
        },
    ] = rounds.as_slice()
    else {
        return Err(FullError::NotPlaced);
    };
    let radii = [*chosen; 2];
    let round = Full {
        faces,
        edges,
        plan: Plan {
            rounds,
            design: radii,
            construction: radii,
        },
        contacts: Contacts::Flat([Vec::new(), Vec::new()]),
    };
    let mut result = build(body, vec![round], None, budget, cx)?;
    let before = budget.used();
    let mut bounds = traced.contact_bounds;
    // The usual middle check looks for a remaining plane. Here the
    // middle itself may have been cylindrical.
    pay(result.made.len(), budget, cx.stop)?;
    let made: BTreeSet<FaceId> = result.made.iter().map(MadeFull::face).collect();
    let kept = &result.done.changes.faces;
    let kept = kept.kept_index(|n| pay(n, budget, cx.stop))?;
    let mut leftover = false;
    for id in kept.of(middle) {
        pay(1, budget, cx.stop)?;
        leftover |= result.done.body.face(id).is_some() && !made.contains(&id);
    }
    if result.made.is_empty() || leftover {
        return Err(FullError::MiddleStays { face: middle });
    }
    for made in &result.made {
        let face = result
            .done
            .body
            .face(made.face())
            .ok_or(FullError::NotPlaced)?;
        for l in face.loops() {
            pay(1 + l.uses().len(), budget, cx.stop)?;
        }
        let actual = full_trace::envelope(body, start, face).map_err(failure)?;
        for (m, e) in bounds.iter_mut().zip(actual) {
            if e.mm() > m.mm() {
                *m = e;
            }
        }
    }
    result.book(budget.used() - before, cx);
    result.contact_bounds = Some(bounds);
    Ok(result)
}

/// How far a flat wall goes on from its `rim` at its shortest, and how far down the ball
/// touches it (`foot`): the stations of the trace see the wall only where they stand, and its
/// far edge can come up between two of them. `None` for a round wall, whose far edge is a line
/// along its axis or a circle about it, as far down at every station.
fn room(
    body: &Brep,
    wall: FaceId,
    rim: EdgeId,
    foot: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[f64; 2]>, FullError> {
    let face = body.face(wall).ok_or(FullError::NotPlaced)?;
    if !matches!(face.surface(), Surface::Plane(_)) {
        return Ok(None);
    }
    let edge = body.edge(rim).ok_or(FullError::NotPlaced)?;
    let far = face
        .uses()
        .map(scx_brep::Use::edge)
        .filter(|e| !e.ends().iter().any(|v| edge.ends().contains(v)));
    let mut reaches = f64::INFINITY;
    if let EdgeShape::Curve {
        curve: Curve::Circle(c),
        ..
    } = edge.shape()
    {
        // the ball's feet lie on a circle about the rim's centre
        let (at, radius) = (c.frame().origin(), c.radius().mm());
        let deep = (foot - at).length() - radius;
        for e in far {
            pay(1, budget, stop)?;
            let [near, away] = distances(&e, at).ok_or(FullError::Unread { edge: e.id() })?;
            reaches = reaches.min(if deep < 0.0 {
                radius - away
            } else {
                near - radius
            });
        }
        return Ok(Some([reaches, deep.abs()]));
    }
    let [at, to] = [edge.start(), edge.end()].map(scx_brep::Vertex::point);
    let along: Vec3 = (to - at).normalized().ok_or(FullError::NotPlaced)?.into();
    let deep = (foot - at) - along * (foot - at).dot(along);
    let under = Under {
        at,
        along,
        down: deep.normalized().ok_or(FullError::NotPlaced)?.into(),
        stretch: [0.0, (to - at).length()],
        near: NEAR * body.resolution().zone().mm(),
    };
    for e in far {
        pay(1, budget, stop)?;
        if let Some([least, _]) = under.edge_depths(&e, budget, stop)? {
            reaches = reaches.min(least.lo);
        }
    }
    Ok(Some([reaches, deep.length()]))
}

/// The least and the greatest distance of a line or an arc from a point of its plane.
fn distances(edge: &Edge<'_>, from: Point3) -> Option<[f64; 2]> {
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let ends = [edge.start(), edge.end()].map(|v| v.point() - from);
    let [a, b] = ends.map(Vec3::length);
    let (mut near, mut away) = (a.min(b), a.max(b));
    match curve {
        Curve::Line(_) => {
            let run = ends[1] - ends[0];
            let share = -ends[0].dot(run) / run.dot(run);
            if share > 0.0 && share < 1.0 {
                near = near.min((ends[0] + run * share).length());
            }
        }
        Curve::Circle(c) => {
            let [least, most] = arc_distances(c, *interval, from);
            near = near.min(least);
            away = away.max(most);
        }
        _ => return None,
    }
    Some([near, away])
}

/// The least and the greatest distance of the points of an arc from a point of its plane, where
/// it passes the line through both centres. Neither, so infinite, where it does not: its ends
/// are then the nearest and the farthest.
fn arc_distances(circle: &Circle, interval: Extent1d, from: Point3) -> [f64; 2] {
    let (frame, radius) = (circle.frame(), circle.radius().mm());
    let off = frame.origin() - from;
    let gap = off.length();
    // Angles are taken from the arc's start, whose direction is found from its own parameter: a
    // turn far from zero is not told by the parameter's rounding. The curve's parameter runs with
    // its sense, which the frame's angle does not.
    let (sin, cos) = fmath::sin_cos(interval.min());
    let (x, y) = (
        off.dot(*frame.x()),
        circle.sense().sign() * off.dot(*frame.y()),
    );
    let [level, up] = [cos * x + sin * y, cos * y - sin * x];
    // what rounding in the two places can turn the line through them by
    let size = |p: Point3| p.x.abs().max(p.y.abs()).max(p.z.abs());
    let turned = 8.0 * f64::EPSILON * (size(from) + size(frame.origin())) / gap;
    let slack = AT_A_CUT + turned;
    // an angle that is not told, as at one centre, counts as on the arc
    let on = |past: f64| {
        let past = (past + slack).rem_euclid(TAU);
        past.is_nan() || past <= interval.length() + 2.0 * slack
    };
    let near = if on(fmath::atan2(-up, -level)) {
        (gap - radius).abs()
    } else {
        f64::INFINITY
    };
    let away = if on(fmath::atan2(up, level)) {
        gap + radius
    } else {
        0.0
    };
    [near, away]
}

/// How far past an arc's end, rad, its nearest or farthest point is still taken to be on it: more
/// than rounding makes of the angle from its start. One taken in there makes the wall shorter by
/// no more than the radius times this, never longer.
const AT_A_CUT: f64 = 1e-9;

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use scx_brep::Document;
    use scx_num::frame::{Frame, Sense};
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment, Sense as Turn};
    use scx_testkit::bodies::made;
    use std::f64::consts::PI;

    fn p3(x: f64, y: f64, z: f64) -> Point3 {
        Point3::new(x, y, z)
    }

    /// The least and the greatest distance as sampled, ends included.
    fn sampled(c: &Circle, [lo, hi]: [f64; 2], from: Point3) -> [f64; 2] {
        let n = 20_000;
        (0..=n)
            .map(|i| c.point(lo + (hi - lo) * f64::from(i) / f64::from(n)) - from)
            .map(Vec3::length)
            .fold([f64::INFINITY, 0.0], |[a, b], d| [a.min(d), b.max(d)])
    }

    /// An arc read from its own sense: on frames turned any way about either normal, run either
    /// way, over intervals that hold the nearest point, the farthest, both or neither, or end on
    /// one. The two ways to write one arc answer the same.
    #[test]
    fn an_arc_is_as_far_as_it_is_whichever_way_it_is_written() {
        let r = 2.7;
        for (gap, k) in [(97.3, 0_u32), (1.0, 3), (2.5, 5), (1e-3, 11)] {
            for (turned, z) in (0..12).flat_map(|i| [(i, 1.0), (i, -1.0)]) {
                let a = f64::from(turned) * PI / 6.0;
                let x = Vec3::new(fmath::cos(a), fmath::sin(a), 0.0);
                let b = f64::from(k) * 0.7;
                let centre = p3(gap * fmath::cos(b), gap * fmath::sin(b), 0.0);
                let up = Vec3::new(0.0, 0.0, z);
                let frame = Frame::new(centre, up, x).unwrap();
                for (from, long) in (0..12).flat_map(|i| [0.4, 1.8, 3.3, 5.9].map(|l| (i, l))) {
                    let lo = f64::from(from) * PI / 6.0 - PI;
                    let c = Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap();
                    let over = Extent1d::new(lo, lo + long).unwrap();
                    let ends = [lo, lo + long].map(|t| (c.point(t) - Point3::ORIGIN).length());
                    let read = |c: &Circle, over: Extent1d| {
                        let [near, away] = arc_distances(c, over, Point3::ORIGIN);
                        [
                            near.min(ends[0].min(ends[1])),
                            away.max(ends[0].max(ends[1])),
                        ]
                    };
                    let [near, away] = read(&c, over);
                    let [least, most] = sampled(&c, [lo, lo + long], Point3::ORIGIN);
                    assert!((near - least).abs() < 1e-6 && (away - most).abs() < 1e-6);
                    let [back_near, back_away] = read(&c.reversed(), over.negated());
                    assert!((near - back_near).abs() < 1e-12 * gap.max(1.0));
                    assert!((away - back_away).abs() < 1e-12 * gap.max(1.0));
                }
            }
        }
    }

    /// The foot of a bent plate whose crest passes the contact, stored in the world's directions
    /// and run the other way: its farthest point is inside it.
    #[test]
    fn the_crest_of_an_arc_run_the_other_way_is_seen() {
        let at = p3(-0.562_515_740_625, 97.298_393_964_350_45, 0.0);
        let frame = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
        let c = Circle::new(frame, Length::from_mm(2.7), Sense::Reversed).unwrap();
        let over = Extent1d::new(4.150_953_843_497_108, 5.962_691_299_406_408).unwrap();
        let [near, away] = arc_distances(&c, over, Point3::ORIGIN);
        assert!(near.is_infinite());
        assert!((away - 100.000_02).abs() < 1e-9, "{away}");
    }

    /// An arc whose parameters lie so far out that they are 2^-7 apart passes its farthest or its
    /// nearest point a twentieth of the way along. It is seen, also written the other way, and not
    /// on the arc that goes on from its end.
    #[test]
    fn a_crest_is_seen_however_far_out_the_parameters_are() {
        let lo = f64::from_bits(0x42cc_9297_2436_e037);
        assert!((lo - 62_831_853_071_808.43).abs() < 0.01, "{lo}");
        let hi = lo + 0.03125;
        let z = Vec3::Z;
        let frame = Frame::new(p3(100.0, 0.0, 0.0), z, Vec3::X).unwrap();
        let c = Circle::new(frame, Length::from_mm(100.0), Sense::Forward).unwrap();
        let ends = [lo, hi].map(|t| (c.point(t) - Point3::ORIGIN).length());
        assert!(ends[0].max(ends[1]) < 200.0 - 5e-5, "{ends:?}");
        let first = Extent1d::new(lo, hi).unwrap();
        let next = Extent1d::new(hi, hi + 0.03125).unwrap();
        for (c, first, next) in [
            (c, first, next),
            (c.reversed(), first.negated(), next.negated()),
        ] {
            let [near, away] = arc_distances(&c, first, Point3::ORIGIN);
            assert!(near.is_infinite() && (away - 200.0).abs() < 1e-12, "{away}");
            let [near, away] = arc_distances(&c, first, p3(300.0, 0.0, 0.0));
            assert!((near - 100.0).abs() < 1e-12 && away == 0.0, "{near}");
            for from in [Point3::ORIGIN, p3(300.0, 0.0, 0.0)] {
                let [near, away] = arc_distances(&c, next, from);
                assert!(near.is_infinite() && away == 0.0, "{near} {away}");
            }
        }
        // one centre: every point is as far
        assert_eq!(arc_distances(&c, first, frame.origin()), [100.0, 100.0]);
    }

    /// A flat wall beside a bent rim, 2 up to the contact on a circle of `contact`, its other end
    /// an arc of 2.7 whose crest passes that circle by `up`: `outside` with the wall and the crest
    /// on the far side of the rim.
    fn wall(contact: f64, up: f64, outside: bool) -> Brep {
        let (r, x) = (2.7, -0.578_125);
        let sign = if outside { 1.0 } else { -1.0 };
        let rim = contact - sign * 2.0;
        let q = (contact + sign * (r - up)) / contact;
        let at = Point2::new(x * q, (contact * contact - x * x).sqrt() * q);
        let top = |x: f64| Point2::new(x, (rim * rim - x * x).sqrt());
        let foot = |x: f64| {
            let rise = (r * r - (x - at.x) * (x - at.x)).sqrt();
            Point2::new(x, at.y - sign * rise)
        };
        let origin = Point2::new(0.0, 0.0);
        let mut sides = vec![
            Segment::arc(at, foot(-2.0), foot(2.0), Turn::Reversed),
            Segment::line(foot(2.0), top(2.0)),
            Segment::arc(origin, top(2.0), top(-2.0), Turn::Forward),
            Segment::line(top(-2.0), foot(-2.0)),
        ];
        if outside {
            sides = vec![
                Segment::arc(origin, top(-2.0), top(2.0), Turn::Reversed),
                Segment::line(top(2.0), foot(2.0)),
                Segment::arc(at, foot(2.0), foot(-2.0), Turn::Reversed),
                Segment::line(foot(-2.0), top(-2.0)),
            ];
        }
        let doc = Document::default();
        let region = Region::new(sides, Vec::new(), doc.resolution()).unwrap();
        let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(4.0));
        let made = made::extrude(&region, &Frame::WORLD, span, &doc);
        made.unwrap().body
    }

    /// What is left of the wall above such a crest, at a contact radius of 100 and of 1,000, on
    /// either side of the rim and with the crest on either side of the limit, from the edges as
    /// built and from each written the other way.
    #[test]
    fn a_wall_beside_a_bent_rim_is_measured_to_its_crest() {
        let doc = Document::default();
        for (contact, outside) in [(100.0, false), (100.0, true), (1e3, false), (1e3, true)] {
            for up in [-1e-3, 0.0, 2e-5, 0.4] {
                let b = wall(contact, up, outside);
                let mut turned = b.edit();
                for e in b.edges() {
                    turned.turn_edge(e.id());
                }
                let turned = turned.finish(&doc).map_err(|u| u.cause).unwrap().0;
                for b in [b, turned] {
                    let flat = |f: &scx_brep::Face<'_>| {
                        f.uses().all(|u| u.edge().start().point().z == 0.0)
                    };
                    let wall = b.faces().find(flat).unwrap();
                    let rim = contact + if outside { -2.0 } else { 2.0 };
                    let round = |e: &Edge<'_>| match e.shape() {
                        EdgeShape::Curve {
                            curve: Curve::Circle(c),
                            ..
                        } => (c.radius().mm() - rim).abs() < 1e-6,
                        _ => false,
                    };
                    let edge = wall.uses().map(scx_brep::Use::edge).find(round).unwrap();
                    let foot = p3(0.0, contact, 0.0);
                    let mut budget = Budget::unlimited();
                    let got = room(&b, wall.id(), edge.id(), foot, &mut budget, &Stop::new());
                    let [reaches, needed] = got.unwrap().unwrap();
                    assert!((needed - 2.0).abs() < 1e-9, "{needed}");
                    let off = (reaches - (2.0 - up)).abs();
                    assert!(off < 1e-9, "{contact} {outside} {up}: {reaches}");
                }
            }
        }
    }
}
