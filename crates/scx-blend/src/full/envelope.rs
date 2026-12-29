// Written for solidcorex. Apache-2.0.
//! Build a single open full round on curved supports. A translated
//! section gives a cylinder. Two circular rims with a constant section
//! about an axis give a torus, including where the end planes cut the
//! contacts back by different amounts. Let the edge builder trim them.
//! Only accept the result after checking *its* centres against all three
//! original supports, independently of the stations used to plan it.

use scx_brep::op::Cx;
use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::{
    BlendedFull, Contacts, Full, FullAsk, FullError, NEAR, Named, Under, build, outlines, pay,
    shared,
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
    let leftover = result
        .done
        .changes
        .faces
        .kept(middle)
        .into_iter()
        .any(|id| {
            result.done.body.face(id).is_some() && !result.made.iter().any(|m| m.face() == id)
        });
    if result.made.is_empty() || leftover {
        return Err(FullError::MiddleStays { face: middle });
    }
    for made in &result.made {
        let face = result
            .done
            .body
            .face(made.face())
            .ok_or(FullError::NotPlaced)?;
        pay(1 + face.uses().count(), budget, cx.stop)?;
        let actual = full_trace::envelope(body, start, face).map_err(failure)?;
        for (m, e) in bounds.iter_mut().zip(actual) {
            if e.mm() > m.mm() {
                *m = e;
            }
        }
    }
    let checked = budget.used() - before;
    cx.scratch.note_charged(checked);
    result.done.report.work += checked;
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
            let (frame, radius) = (c.frame(), c.radius().mm());
            let off = frame.origin() - from;
            let gap = off.length();
            // nearest and farthest on the line through both centres, where the arc has them
            let far = fmath::atan2(off.dot(*frame.y()), off.dot(*frame.x()));
            let turn = 2.0 * core::f64::consts::PI;
            let on = |angle: f64| {
                gap == 0.0 || (angle - interval.min()).rem_euclid(turn) <= interval.length()
            };
            if on(far) {
                away = away.max(gap + radius);
            }
            if on(far + 0.5 * turn) {
                near = near.min((gap - radius).abs());
            }
        }
        _ => return None,
    }
    Some([near, away])
}
