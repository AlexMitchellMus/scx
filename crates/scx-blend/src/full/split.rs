// Written for solidcorex. Apache-2.0.
//! One straight full round across smooth splits of its walls.

use scx_brep::{Brep, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_surface::blend::Section;

use super::{Contacts, Corner, Flat, Full, FullAsk, FullError, Named, one_solid, outlines};
use crate::full_exact::Plan;
use crate::full_trace::{Failure, trace};
use crate::{Bend, BlendAsk, Size, radius_supported};

/// A split changes the trims, not the planes. Restrict this construction to
/// one straight strip with square sides. The end cuts must preserve the
/// section. In particular neither a wedge nor a ring is built here.
pub(super) fn read(
    body: &Brep,
    ask: &FullAsk,
    unsupported: FullError,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Full, FullError> {
    let &[middle] = ask.middle.as_slice() else {
        return Err(unsupported);
    };
    let plane = |id: FaceId| body.face(id).map(scx_brep::Face::surface);
    let top = Flat::read(body, middle)?;
    let mut walls = Vec::new();
    for group in &ask.sides {
        let &first = group.first().ok_or(FullError::NoFaces)?;
        if group.iter().any(|&id| plane(id) != plane(first)) {
            return Err(unsupported);
        }
        let wall = Flat::read(body, first)?;
        if wall.out.dot(top.out) != 0.0 {
            return Err(unsupported);
        }
        walls.push(wall);
    }
    let &[a, b] = walls.as_slice() else {
        return Err(unsupported);
    };
    if a.out != -b.out {
        return Err(unsupported);
    }
    let sides = [a.face, b.face];
    one_solid(body, [a.face, b.face, middle])?;
    outlines(body, middle, budget, stop)?;
    let ca = Corner::read(body, &top, &a, &b)?;
    let cb = Corner::read(body, &top, &b, &a)?;
    let width = (ca.at - cb.at).dot(a.out);
    let radius = width.abs() * 0.5;
    let zone = body.resolution().zone().mm();
    if !radius.is_finite() || !radius_supported(radius, zone) {
        return Err(FullError::TooNarrow {
            radius: Length::from_mm(radius),
        });
    }
    let falls = width > 0.0;
    let mut edges = [Vec::new(), Vec::new()];
    // Never let one panel borrow depth from its neighbour. Even a ledge
    // between two stations must be caught by the whole-outline check.
    for ((group, rim), (wall, other)) in ask.sides.iter().zip(&mut edges).zip([(a, b), (b, a)]) {
        for &face in group {
            super::pay(1, budget, stop)?;
            let panel = Flat::read(body, face)?;
            if panel.out != wall.out {
                return Err(unsupported);
            }
            let corner = Corner::read(body, &top, &panel, &other)?;
            let (reaches, _) = corner.reach(body, (&top, &panel), falls, radius, budget, stop)?;
            if reaches < radius - zone {
                return Err(FullError::TooShort {
                    face,
                    reaches: Length::from_mm(reaches),
                    needed: Length::from_mm(radius),
                    radius: Length::from_mm(radius),
                });
            }
            rim.extend(corner.edges);
        }
        rim.sort_unstable();
    }
    let path = trace(body, ask, budget, stop).map_err(|e| match e {
        Failure::Stopped => FullError::Stopped,
        Failure::Exhausted(x) => FullError::Exhausted(x),
        e => FullError::Trace(e),
    })?;
    if path.rounds.is_none()
        || path
            .stations
            .iter()
            .any(|s| (s.radius.mm() - radius).abs() > zone || (s.bend == Bend::Convex) != falls)
    {
        return Err(unsupported);
    }
    let radius = Length::from_mm(radius);
    let round = BlendAsk {
        edges: edges.concat(),
        size: Size::Radius(radius),
        section: Section::Circle,
    };
    Ok(Full {
        faces: Named { sides, middle },
        edges,
        plan: Plan {
            rounds: vec![round],
            design: [radius; 2],
            construction: [radius; 2],
        },
        // A single ask cannot compete for its wall with another ask.
        contacts: Contacts::Flat([Vec::new(), Vec::new()]),
    })
}
