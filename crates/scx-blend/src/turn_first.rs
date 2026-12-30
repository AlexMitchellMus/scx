// Written for solidcorex. Apache-2.0.
//! A rail that comes to a turn before it leaves its face (row `PF12542`).
//!
//! **The case.** Two picked edges of a flat face meet at a corner with one sharp edge more, as at a
//! corner of a recess's rim. The trace runs each rail on past the corner until it leaves the face.
//! Beside a rounded wall foot it leaves over the smooth edge where the round begins, and such a
//! crossing is a double root: the rail touches the surface across, and the leave is not settled.
//! But the turn ends both rails where they cross, on the face, short of that edge. So what the rail
//! meets further on is none of the blend's, however near the corner it lies.
//!
//! **The rule** ([`turns_first`]). The rail of one round comes to the other's rail before the point
//! `q` where it leaves exactly where that other rail stands between the rail's foot beside the
//! corner and `q`. On the shared plane the other round's rail is its edge's own line or circle moved
//! by its setback, so this is one signed distance, read at the two points: they lie on two sides
//! of the setback. Nothing is read of what lies past the corner, and no size is compared with the
//! room there.
//!
//! **A ball turning about the corner.** Where the shared face turns in at the corner (a recess's), the
//! round of both edges by one radius turns about the corner's own upright: its contact there is the
//! circle about the corner, and each rail ends at its own foot beside it, short of where the two
//! lines would cross. A leave behind that foot then comes after the turn, if the edge it crosses
//! keeps clear of that circle. A chamfer is mitred, and reaches where the lines cross.
//!
//! **At the room itself** the other rail lies on the smooth edge and the leave on both; a leave
//! within the body's zone of the rail counts as past it.
//!
//! **Read** where the shared face is a plane, and the other edge is a line between two planes or
//! a circle of a cylinder square to it, and the other size is no law. A leave at any other
//! turn stays as it was.

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, VertexId};
use scx_curve::Curve;
use scx_num::fmath;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::fill_past_rim::{Ruling, SQUARE};
use crate::plan::Bend;
use crate::round_into_wall::leaving;
use crate::{BlendAsk, Leave, Run, Size};

/// The curve a picked edge of a plane face lies on, carried on past the edge's ends.
enum Along {
    /// A point of the line, and the unit direction in the plane, square to it, into the face.
    Line(Point3, Vec3),
    /// The circle's centre and radius, and whether the face lies outside it.
    Circle(Point3, f64, bool),
}

impl Along {
    /// How far `p`, a point of the plane, lies from the curve, to the face's side positive.
    fn off(&self, p: Point3) -> f64 {
        match *self {
            Self::Line(at, into) => (p - at).dot(into),
            Self::Circle(centre, radius, outside) => {
                let d = (p - centre).length() - radius;
                if outside { d } else { -d }
            }
        }
    }

    /// The unit direction into the face at `p`, a point of the curve.
    fn inward(&self, p: Point3) -> Option<Vec3> {
        match *self {
            Self::Line(_, into) => Some(into),
            Self::Circle(centre, _, outside) => {
                let out = Vec3::from((p - centre).normalized()?);
                Some(if outside { out } else { -out })
            }
        }
    }

    /// The point `back` into the face from `p`, a point of the curve.
    fn foot(&self, p: Point3, back: f64) -> Option<Point3> {
        Some(match *self {
            Self::Line(_, into) => p + into * back,
            Self::Circle(centre, _, outside) => {
                let out = Vec3::from((p - centre).normalized()?);
                p + out * if outside { back } else { -back }
            }
        })
    }
}

/// The curve of the picked edge `e` of the plane face `on` beside its end at `corner`, and how far
/// from it the contact line of its blend `ask` runs on that face.
fn contact(
    body: &Brep,
    e: EdgeId,
    on: FaceId,
    corner: Point3,
    ask: &BlendAsk,
    concave: bool,
) -> Option<(Along, f64)> {
    let up = crate::runout::outward(body, on)?;
    let edge = body.edge(e)?;
    let mut fins = edge.fins().map(|f| f.face);
    let faces = [fins.next()?, fins.next()?];
    if fins.next().is_some() || !faces.contains(&on) {
        return None;
    }
    let [first, second] = faces;
    let wall = if first == on { second } else { first };
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    // the direction into a face, from an edge along `t`: against the other's outward normal at a
    // convex edge, along it at a concave one
    let into = |n: Vec3, t: Vec3, other: Vec3| {
        let across = Vec3::from(n.cross(t).normalized()?);
        Some(if (across.dot(other) > 0.0) == concave {
            across
        } else {
            -across
        })
    };
    let (along, angle) = match Ruling::of(body.face(wall)?.surface())? {
        Ruling::Plane { .. } => {
            let tol = body.resolution().approx().mm();
            crate::flat::line_of(curve, *interval, tol)?;
            let t = edge.end().point() - edge.start().point();
            let out = crate::runout::outward(body, wall)?;
            let (here, there) = (into(up, t, out)?, into(out, t, up)?);
            let angle = fmath::acos(here.dot(there).clamp(-1.0, 1.0));
            (Along::Line(corner, here), angle)
        }
        Ruling::Axis { axis, .. } if axis.cross(up).length() <= SQUARE => {
            let Curve::Circle(c) = curve else {
                return None;
            };
            let toward = scx_bodyq::cylinder_face(body, wall)
                .ok()?
                .material_toward_axis;
            // the wall's outward normal leads out where its material lies toward the axis
            let along = Along::Circle(c.frame().origin(), c.radius().mm(), toward == concave);
            (along, std::f64::consts::FRAC_PI_2)
        }
        Ruling::Axis { .. } => return None,
    };
    let [on_first, on_second] = match &ask.size {
        Size::Radius(r) => [r.mm() / fmath::tan(0.5 * angle); 2],
        Size::Law(_) => return None,
        size => size.setbacks(e, faces, angle).ok()??,
    };
    let back = if first == on { on_first } else { on_second };
    (back.is_finite() && back > 0.0).then_some((along, back))
}

/// Whether the blends `asked` at a corner are one ball's round of two convex edges.
fn ball_turns(asked: &[(EdgeId, &BlendAsk)], bend_of: &BTreeMap<EdgeId, Bend>) -> bool {
    let round = |a: &BlendAsk| matches!((&a.size, a.section), (Size::Radius(_), Section::Circle));
    asked
        .iter()
        .all(|(e, a)| round(a) && bend_of.get(e) == Some(&Bend::Convex))
}

/// Whether `ask` is a round of a radius of at most `most`.
fn at_most(ask: &BlendAsk, most: f64) -> bool {
    matches!(&ask.size, Size::Radius(r) if r.mm() <= most)
}

/// Whether the line or circle the edge `e` lies on keeps farther than `room` from `p` everywhere, by the
/// resolution or more, a circle in a plane through `p`. Nearer, the face between would close to a point
/// there. `false` for any other curve.
fn clear_of(body: &Brep, e: EdgeId, p: Point3, room: f64) -> bool {
    let tol = body.resolution().approx().mm();
    let read = || {
        let edge = body.edge(e)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        if crate::flat::line_of(curve, *interval, tol).is_some() {
            let way = Vec3::from((edge.end().point() - edge.start().point()).normalized()?);
            return Some((p - edge.start().point()).cross(way).length());
        }
        let Curve::Circle(c) = curve else {
            return None;
        };
        let from = p - c.frame().origin();
        let flat = from.dot(c.frame().z().as_vec()).abs() <= tol;
        flat.then(|| (from.length() - c.radius().mm()).abs())
    };
    // (what measures the resolution stays: a rounding of it is let pass)
    read().is_some_and(|d| d - room >= 0.999 * tol)
}

/// Whether the rail of `run` that leaves its face at `l`, toward the run's end `v`, comes to the rail of
/// the other blend asked at `v` before it (the module docs). `false` where `v` is no turn of two
/// asked edges and one more, where the two run on smoothly into each other, or the other rail is not read.
pub(crate) fn turns_first(
    body: &Brep,
    asks: &[BlendAsk],
    bend_of: &BTreeMap<EdgeId, Bend>,
    run: &Run,
    l: &Leave,
    v: VertexId,
) -> bool {
    let read = || {
        let on = *run.faces().get(l.rail())?;
        let vertex = body.vertex(v)?;
        let at: Vec<EdgeId> = vertex.edges().map(scx_brep::Edge::id).collect();
        let mine = run.at_vertex(body, v);
        let asked: Vec<(EdgeId, &BlendAsk)> = asks
            .iter()
            .flat_map(|a| a.edges.iter().map(move |&e| (e, a)))
            .filter(|(e, _)| at.contains(e))
            .collect();
        if at.len() != 3 || asked.len() != 2 {
            return None;
        }
        let corner = vertex.point();
        let read = |&(e, ask): &(EdgeId, &BlendAsk)| {
            let concave = *bend_of.get(&e)? == Bend::Concave;
            contact(body, e, on, corner, ask, concave)
        };
        let (own, own_back) = asked.iter().find(|a| a.0 == mine).and_then(read)?;
        // the rail's own foot beside the corner
        let from = own.foot(corner, own_back)?;
        let other = asked.iter().find(|a| a.0 != mine)?;
        // (edges that run on smoothly into each other make one rail, and no turn)
        if run.covers(other.0) || crate::plan::continues_at(body, mine, other.0, v) {
            return None;
        }
        let (along, back) = read(other)?;
        let zone = body.resolution().zone().mm();
        let own_way = leaving(body, mine, v)?;
        // the ball turning about the corner: both rails end beside it, at their own feet
        let turned_about = along
            .inward(corner)
            .is_some_and(|into| own_way.dot(into) < -SQUARE)
            && ball_turns(asked.as_slice(), bend_of)
            && (back - own_back).abs() <= zone
            && asked.iter().all(|(_, a)| at_most(a, back + zone));
        if turned_about
            && (l.point() - from).dot(own_way) < zone
            && clear_of(body, l.edge(), corner, back)
        {
            return Some(true);
        }
        let (here, there) = (along.off(from) - back, along.off(l.point()) - back);
        Some((here <= 0.0 && there >= -zone) || (here >= 0.0 && there <= zone))
    };
    read().unwrap_or(false)
}
