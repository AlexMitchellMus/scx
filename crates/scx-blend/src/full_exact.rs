// Written for solidcorex. Apache-2.0.
//! Edge laws for the two analytic full rounds with a flat middle face (issue 669).
//!
//! A ball whose centre projects to an end of the middle is not, in general, the ball
//! whose contact with a wall reaches that end. Each law uses stations on its own rim.
//! On a leaning wall the contact at the cut can lie beyond the rim's last station.
//! The rolling-ball builder continues the rulings to the cuts by the original end planes.
//! Neither the solid nor the radius range shown to the designer grows with that run.

use scx_brep::{Brep, Edge, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};

use crate::between::material;
use crate::full::{STRAY, extent};
use crate::{BlendAsk, EdgeLaw, Size, radius_supported};

mod leaning;
pub(crate) use leaning::Rail;
use leaning::Side;

/// One middle face, bounded by two walls and either two plane ends or no ends.
#[derive(Debug, Clone)]
pub struct Plan {
    /// Apply these together with [`crate::blend`]. Both sides meet at the middle contact.
    pub rounds: Vec<BlendAsk>,
    /// Extremes over centres projected inside the original middle face.
    pub design: [Length; 2],
    /// Extremes needed to reach all three contacts at both end planes.
    pub construction: [Length; 2],
}

/// Why the faces admit no such analytic plan.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Refusal {
    /// The named face is missing, is not a boundary of this solid or does not meet the middle.
    Face(FaceId),
    /// The two walls do not both turn into the middle or both turn away.
    Step,
    /// The wall does not reach the contact before another edge cuts it off.
    TooShort {
        /// The wall.
        face: FaceId,
        /// Available depth on the wall.
        reaches: Length,
        /// Required depth there.
        needed: Length,
    },
    /// The ball is smaller than the supported size.
    TooNarrow(Length),
    /// A different construction is needed, including the parallel, flat case: walls that run
    /// together by less than a tenth of the resolution over the middle face.
    Other,
}

fn edge(body: &Brep, middle: FaceId, wall: FaceId) -> Result<Edge<'_>, Refusal> {
    let mut found = body
        .face(middle)
        .into_iter()
        .flat_map(scx_brep::Face::uses)
        .map(scx_brep::Use::edge)
        .filter(|e| e.fins().len() == 2 && e.fins().any(|f| f.face == wall));
    let first = found.next().ok_or(Refusal::Face(wall))?;
    if found.next().is_some() {
        return Err(Refusal::Other);
    }
    Ok(first)
}

fn plane(body: &Brep, face: FaceId) -> Result<Vec3, Refusal> {
    let Some(Surface::Plane(p)) = body.face(face).map(scx_brep::Face::surface) else {
        return Err(Refusal::Other);
    };
    let (front, _) = material(body, face).ok_or(Refusal::Face(face))?;
    let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
    Ok(if front { -n } else { n })
}

/// Read a complete annulus or a straight-sided wedge. Each side is one wall. A caller
/// can dispatch [`Refusal::Other`] to the ordinary parallel or traced construction.
pub fn plan(body: &Brep, walls: [FaceId; 2], middle: FaceId) -> Result<Plan, Refusal> {
    read(body, walls, middle, None).map(|(plan, _)| plan)
}

/// How much the middle face's width changes over it between walls along `along`, two unit
/// directions: the sine of their angle times the longer of the face's two spreads, along the
/// one and along the other. The same for the walls in either order.
pub(crate) fn drift(body: &Brep, middle: FaceId, along: [Vec3; 2]) -> f64 {
    let [u, v] = along;
    let spread = |d: Vec3| {
        let [from, to] = extent(body, middle, |p| (p - Point3::ORIGIN).dot(d));
        to - from
    };
    u.cross(v).length() * spread(u).max(spread(v))
}

/// [`plan`], where the caller may have decided already that the walls run together
/// ([`drift`]): that is not asked again, so the last bits of a second reading cannot answer
/// otherwise.
pub(crate) fn read(
    body: &Brep,
    walls: [FaceId; 2],
    middle: FaceId,
    together: Option<bool>,
) -> Result<(Plan, Vec<Rail>), Refusal> {
    let [a, b] = walls;
    if a == b || a == middle || b == middle {
        return Err(Refusal::Other);
    }
    let (_, solid) = material(body, middle).ok_or(Refusal::Face(middle))?;
    for wall in walls {
        if !matches!(material(body, wall), Some((_, id)) if id == solid) {
            return Err(Refusal::Face(wall));
        }
    }
    let normal = plane(body, middle)?;
    let edges = [edge(body, middle, a)?, edge(body, middle, b)?];
    let count = body
        .face(middle)
        .ok_or(Refusal::Face(middle))?
        .uses()
        .count();
    match count {
        2 => ring(body, walls, edges, normal).map(|plan| (plan, Vec::new())),
        // The two straight rims of a triangular middle already meet on it.
        // The last ball would have radius zero, regardless of the two leans.
        3 if edges.into_iter().all(line)
            && edges[0].ends().iter().any(|v| edges[1].ends().contains(v))
            && walls.into_iter().all(|wall| plane(body, wall).is_ok()) =>
        {
            Err(Refusal::TooNarrow(Length::from_mm(0.0)))
        }
        4 => wedge(body, walls, edges, (middle, normal), together),
        _ => Err(Refusal::Other),
    }
}

// An opening cuts the finished round. A notch open to the outside, on the other
// hand, is part of the very outline whose reach must be proved.
fn wall_outline(body: &Brep, face: FaceId, rim: EdgeId) -> Result<scx_brep::Loop<'_>, Refusal> {
    let outer = body
        .face(face)
        .ok_or(Refusal::Face(face))?
        .loops()
        .next()
        .ok_or(Refusal::Other)?;
    if !outer.uses().any(|u| u.edge().id() == rim) {
        return Err(Refusal::Other);
    }
    Ok(outer)
}

fn depth(face: FaceId, have: f64, need: f64, zone: f64) -> Result<(), Refusal> {
    if have < need - zone {
        return Err(Refusal::TooShort {
            face,
            reaches: Length::from_mm(have),
            needed: Length::from_mm(need),
        });
    }
    Ok(())
}

fn ring(
    body: &Brep,
    walls: [FaceId; 2],
    edges: [Edge<'_>; 2],
    normal: Vec3,
) -> Result<Plan, Refusal> {
    let zone = body.resolution().zone().mm();
    let rim = |wall, e: Edge<'_>| {
        let Some(Surface::Cylinder(c)) = body.face(wall).map(scx_brep::Face::surface) else {
            return Err(Refusal::Other);
        };
        let EdgeShape::Curve {
            curve: Curve::Circle(circle),
            ..
        } = e.shape()
        else {
            return Err(Refusal::Other);
        };
        if e.start().id() != e.end().id()
            || Vec3::from(c.frame().z()).cross(normal).length() * c.radius().mm() > zone
        {
            return Err(Refusal::Other);
        }
        let (front, _) = material(body, wall).ok_or(Refusal::Face(wall))?;
        let uv = Point2::new(0.0, 0.0);
        let outward = Vec3::from(c.normal(uv)).dot(c.point(uv) - c.frame().origin()) > 0.0;
        Ok((circle.frame().origin(), c.radius().mm(), outward != front))
    };
    let (p, a, out_a) = rim(walls[0], edges[0])?;
    let (q, b, out_b) = rim(walls[1], edges[1])?;
    if (p - q).length() > zone {
        return Err(Refusal::Other);
    }
    if out_a == out_b {
        return Err(Refusal::Step);
    }
    let r = 0.5 * (a - b).abs();
    let radius = Length::from_mm(r);
    if !radius_supported(r, zone) {
        return Err(Refusal::TooNarrow(radius));
    }
    let down = if out_a == (a > b) { -normal } else { normal };
    for (face, rim) in walls.into_iter().zip(edges) {
        let mut have = f64::INFINITY;
        let outer = wall_outline(body, face, rim.id())?;
        for e in outer.uses().map(scx_brep::Use::edge) {
            if e.id() == rim.id() || e.fins().all(|f| f.face == face) {
                continue;
            }
            let EdgeShape::Curve {
                curve: Curve::Circle(c),
                ..
            } = e.shape()
            else {
                return Err(Refusal::Other);
            };
            have = have.min((c.frame().origin() - p).dot(down));
        }
        if !have.is_finite() {
            return Err(Refusal::Other);
        }
        depth(face, have, r, zone)?;
    }
    let ask = BlendAsk {
        edges: edges.map(Edge::id).to_vec(),
        size: Size::Radius(radius),
        section: Section::Circle,
    };
    Ok(Plan {
        rounds: vec![ask],
        design: [radius; 2],
        construction: [radius; 2],
    })
}

fn line(e: Edge<'_>) -> bool {
    matches!(e.shape(), EdgeShape::Curve { curve, .. } if curve.as_line().is_some())
}

fn range(a: f64, b: f64) -> [Length; 2] {
    [a.min(b), a.max(b)].map(Length::from_mm)
}

// A linear rolling-ball law between two planes gives the exact cone (BL56c).
// Each edge has its own station parameter, but both laws follow the same centres.
fn wedge(
    body: &Brep,
    walls: [FaceId; 2],
    edges: [Edge<'_>; 2],
    (middle, normal): (FaceId, Vec3),
    together: Option<bool>,
) -> Result<(Plan, Vec<Rail>), Refusal> {
    let zone = body.resolution().zone().mm();
    let [a, b] = edges;
    let [na, nb] = [plane(body, walls[0])?, plane(body, walls[1])?];
    // no two corners of the middle are farther apart, along the round or across it
    let corners = edges.map(|e| [e.start().point(), e.end().point()]);
    let length = corners
        .iter()
        .flatten()
        .flat_map(|p| corners.iter().flatten().map(|q| (*q - *p).length()))
        .fold(0.0, f64::max);
    if !edges.into_iter().all(line) {
        return Err(Refusal::Other);
    }
    let together = together.unwrap_or_else(|| {
        let along = [na, nb].map(|n| normal.cross(n).normalized().map(Vec3::from));
        matches!(along, [Some(u), Some(v)] if drift(body, middle, [u, v]) > STRAY * zone)
    });
    if !together || na.cross(nb) == Vec3::ZERO {
        return Err(Refusal::Other);
    }
    let [pa, pb] = edges.map(|e| e.start().point());
    let gap = pb - pa;
    let rib = gap.dot(na) < 0.0;
    if rib != (gap.dot(nb) > 0.0) {
        return Err(Refusal::Step);
    }
    let [i, j, down] = [na, nb, normal].map(|n| if rib { -n } else { n });
    let (left, right) = (Side::new(i, down)?, Side::new(j, down)?);
    let mut ends = Vec::new();
    let mut design = Vec::new();
    let ids = edges.map(Edge::id);
    for e in body
        .face(middle)
        .ok_or(Refusal::Face(middle))?
        .uses()
        .map(scx_brep::Use::edge)
    {
        if ids.contains(&e.id()) {
            continue;
        }
        let end = e
            .fins()
            .find(|f| f.face != middle)
            .ok_or(Refusal::Other)?
            .face;
        if !line(e) || plane(body, end)?.dot(normal).abs() * length > zone {
            return Err(Refusal::Other);
        }
        let [u, v] = e.ends();
        let (p, q) = if a.ends().contains(&u) && b.ends().contains(&v) {
            (e.start().point(), e.end().point())
        } else if a.ends().contains(&v) && b.ends().contains(&u) {
            (e.end().point(), e.start().point())
        } else {
            return Err(Refusal::Other);
        };
        ends.push(end);
        // Divide each distance by that corner's setback per unit radius.
        // On pq the two resulting linear functions agree at the design ball.
        let (x, y) = ((p - q).dot(right.across), (q - p).dot(left.across));
        if x <= zone || y <= zone {
            return Err(Refusal::Other);
        }
        design.push(x * y / (x * left.lean + y * right.lean));
    }
    let &[lo, hi] = design.as_slice() else {
        return Err(Refusal::Other);
    };
    let mut least = lo.min(hi);
    let mut most = lo.max(hi);
    let mut rounds = Vec::new();
    let mut rails = Vec::new();
    for (face, e, side, opposite, other) in [
        (walls[0], a, left, right, pb),
        (walls[1], b, right, left, pa),
    ] {
        let values = side.law(opposite, e, other)?;
        let smallest = least.min(values[0]).min(values[1]);
        if !radius_supported(smallest, zone) {
            return Err(Refusal::TooNarrow(Length::from_mm(smallest)));
        }
        let rail = side.rail(body, face, e, &ends, values)?;
        // The builder continues the rulings to the ends. Report the radii at
        // the actual wall cuts, which can lie past the edge-law endpoints.
        least = least.min(rail.radii[1]);
        most = most.max(rail.radii[0]);
        rails.push(rail);
        let law = EdgeLaw::new(
            Measure::Radius,
            LawRound::RollingBall,
            &values.map(Length::from_mm),
            e.start().id(),
        )
        .map_err(|_| Refusal::Other)?;
        rounds.push(BlendAsk {
            edges: vec![e.id()],
            size: Size::law(law),
            section: Section::Circle,
        });
    }
    Ok((
        Plan {
            rounds,
            design: range(lo, hi),
            construction: range(least, most),
        },
        rails,
    ))
}
