// Written for solidcorex. Apache-2.0.
//! One straight full round across smooth splits of its walls.

use std::collections::BTreeMap;

use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::{
    Contacts, Corner, Flat, Full, FullAsk, FullError, Named, STRAY, across, extent, one_solid,
    outlines, pay,
};
use crate::full_exact::Plan;
use crate::full_trace::{Failure, one_section};
use crate::{BlendAsk, Size, radius_supported};

/// A split changes the trims, not the planes. Restrict this construction to
/// one straight strip with square sides. The end cuts must preserve the
/// section. In particular neither a wedge nor a ring is built here.
///
/// Square, opposite and on one plane hold within [`STRAY`] of the resolution over the
/// strip and its walls, as the numbers of a turned part are rounded. The section then
/// settles the ball: no station of a trace is asked, as one can fall on an opening of a
/// wall, which does not count against the contact.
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
    let zone = body.resolution().zone().mm();
    let stray = STRAY * zone;
    // the middle's edges by the face across each, read once for all the panels
    let mut rims: BTreeMap<FaceId, Vec<EdgeId>> = BTreeMap::new();
    for e in outlines(body, middle, budget, stop)?.into_iter().flatten() {
        if let Some(wall) = across(&e, middle) {
            rims.entry(wall).or_default().push(e.id());
        }
    }
    for rim in rims.values_mut() {
        rim.sort_unstable();
        rim.dedup();
    }
    let top = Flat::read(body, middle)?;
    let from = corner_of(body, middle).ok_or(FullError::NotSolid { face: middle })?;
    let mut long = far(body, middle, |p| (p - from).length());
    let mut walls = Vec::new();
    for group in &ask.sides {
        let &first = group.first().ok_or(FullError::NoFaces)?;
        let wall = Flat::read(body, first)?;
        let on = corner_of(body, first).ok_or(FullError::NotSolid { face: first })?;
        for &face in group {
            outlines(body, face, budget, stop)?;
            long = long.max(far(body, face, |p| (p - from).length()));
            // where it is one plane with the first, every corner of it is on that plane
            if !matches!(
                body.face(face).map(scx_brep::Face::surface),
                Some(Surface::Plane(_))
            ) || far(body, face, |p| (p - on).dot(wall.out).abs()) > stray
            {
                return Err(unsupported);
            }
        }
        walls.push(wall);
    }
    let &[a, b] = walls.as_slice() else {
        return Err(unsupported);
    };
    let square = |w: &Flat| w.out.dot(top.out).abs() * long <= stray;
    if !(square(&a) && square(&b) && (a.out + b.out).length() * long <= stray) {
        return Err(unsupported);
    }
    let sides = [a.face, b.face];
    one_solid(body, [a.face, b.face, middle])?;
    // a panel the middle does not meet is looked for around it: two more outlines
    let corner = |wall: &Flat, other: &Flat, budget: &mut Budget| {
        let edges = rims.get(&wall.face).cloned().unwrap_or_default();
        if edges.is_empty() {
            outlines(body, middle, budget, stop)?;
            outlines(body, wall.face, budget, stop)?;
        }
        Corner::on(body, &top, wall, other, edges)
    };
    let ca = corner(&a, &b, budget)?;
    let cb = corner(&b, &a, budget)?;
    let width = (ca.at - cb.at).dot(a.out);
    let radius = width.abs() * 0.5;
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
            pay(1, budget, stop)?;
            let panel = Flat::read(body, face)?;
            // a panel turned over bounds the material from its other side
            if panel.out.dot(wall.out) <= 0.0 {
                return Err(unsupported);
            }
            let on = corner(&panel, &other, budget)?;
            let (reaches, _) = on.reach(body, (&top, &panel), falls, radius, budget, stop)?;
            if reaches < radius - zone {
                return Err(FullError::TooShort {
                    face,
                    reaches: Length::from_mm(reaches),
                    needed: Length::from_mm(radius),
                    radius: Length::from_mm(radius),
                });
            }
            rim.extend(on.edges);
        }
        rim.sort_unstable();
    }
    let straight = one_section(body, ask, budget, stop).map_err(|e| match e {
        Failure::Stopped => FullError::Stopped,
        Failure::Exhausted(x) => FullError::Exhausted(x),
        e => FullError::Trace(e),
    })?;
    if !straight {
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

/// A corner of `face`.
fn corner_of(body: &Brep, face: FaceId) -> Option<Point3> {
    let first = body.face(face)?.uses().next()?;
    Some(first.edge().start().point())
}

/// The greatest of `measure` over the corners of `face`.
fn far(body: &Brep, face: FaceId, measure: impl Fn(Point3) -> f64) -> f64 {
    extent(body, face, measure)[1]
}
