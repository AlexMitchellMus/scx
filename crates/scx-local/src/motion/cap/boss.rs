// Written for solidcorex. Apache-2.0.
//! The fixed end of a rectangular boss is a hole in the plate's upper face.
//! Read that loop as the foot of the prism. The plane of the cut ends at
//! the foot: extending the cut to the plate's outside would cut the plate.

use super::{
    BTreeMap, BTreeSet, Brep, CLOSE, EdgeShape, Level, LocalError, Plan, Point3, corners_on,
    out_side, past, wall_of,
};
use crate::MoveRefusal;
use scx_brep::{Face, Loop};
use scx_curve::Curve;
use scx_surface::{Plane, Surface};

/// A block and one boss. Only the deck has a second loop. In particular
/// this excludes holes in the boss and extra trims on the deck.
fn deck<'a>(
    body: &'a Brep,
    tick: &mut impl FnMut() -> Result<(), LocalError>,
) -> Result<Option<Loop<'a>>, LocalError> {
    let mut foot = None;
    for face in body.faces() {
        tick()?;
        if !matches!(face.surface(), Surface::Plane(_)) || face.loops().len() > 2 {
            return Ok(None);
        }
        for lp in face.loops() {
            if lp.len() != 4 || (lp.index() == 1 && foot.replace(lp).is_some()) {
                return Ok(None);
            }
            for u in lp.uses() {
                tick()?;
                if u.edge().fins().len() != 2
                    || !matches!(
                        u.edge().shape(),
                        EdgeShape::Curve {
                            curve: Curve::Line(_),
                            ..
                        }
                    )
                {
                    return Ok(None);
                }
            }
        }
    }
    Ok(foot)
}

/// Called for a quadrilateral end on an eleven-face solid. The walls
/// must stand up from the deck, each from one foot edge to one lid edge.
pub(super) fn plan(
    body: &Brep,
    top: Face<'_>,
    target: &Plane,
    sign: f64,
    zone: f64,
    tick: &mut impl FnMut() -> Result<(), LocalError>,
) -> Result<Option<Plan>, LocalError> {
    let Some(foot) = deck(body, tick)? else {
        return Ok(None);
    };
    let base = foot.face();
    let (Surface::Plane(p), Surface::Plane(q)) = (top.surface(), base.surface()) else {
        return Ok(None);
    };
    let Some(side) = out_side(body, base.id())? else {
        return Ok(None);
    };
    let axis = q.frame().z().as_vec() * side;
    let normal = target.frame().z().as_vec() * sign;
    let point = target.frame().origin();
    let tangent = axis.cross(normal);
    if (p.frame().z().as_vec() * sign - axis).length() > 1e-12
        || normal.dot(axis) <= crate::replace::SQUARE
        || tangent.length() <= 1e-12
    {
        return Ok(None);
    }
    let mut rims = BTreeSet::new();
    for u in top.uses() {
        tick()?;
        // A pocket's floor is on the other side of the deck.
        if past(q.frame().origin(), axis, u.start().point()).lo <= zone {
            return Ok(None);
        }
        rims.insert(u.edge().id());
    }
    let mut edges = BTreeSet::new();
    let mut along = false;
    for u in foot.uses() {
        tick()?;
        let e = u.edge().id();
        let Some(wall) = wall_of(body, e, base.id()).and_then(|id| body.face(id)) else {
            return Ok(None);
        };
        let Surface::Plane(w) = wall.surface() else {
            return Ok(None);
        };
        let out = w.frame().z().as_vec();
        let Some(bottom) = wall.uses().find(|v| v.edge().id() == e) else {
            return Ok(None);
        };
        // The side across from the foot must be on the picked face.
        if out.dot(axis).abs() > 1e-12 || !rims.remove(&bottom.next().next().edge().id()) {
            return Ok(None);
        }
        let Some(next) =
            wall_of(body, u.next().edge().id(), base.id()).and_then(|id| body.face(id))
        else {
            return Ok(None);
        };
        let Surface::Plane(next) = next.surface() else {
            return Ok(None);
        };
        if out.dot(next.frame().z().as_vec()).abs() > 1e-12 {
            return Ok(None);
        }
        along |= out.dot(tangent).abs() <= 1e-12 * tangent.length();
        for v in wall.uses() {
            tick()?;
            edges.insert(v.edge().id());
        }
    }
    if !along || !rims.is_empty() || edges.len() != 12 {
        return Ok(None);
    }
    let level = Level {
        point,
        normal,
        cos: past(Point3::ORIGIN, normal, Point3::new(axis.x, axis.y, axis.z)),
        zone,
    };
    let Some(read) = corners_on(foot.uses(), &level, false, tick)? else {
        return Ok(None);
    };
    if !read.met {
        // The four walls still stand. Use ordinary replacement.
        return Ok(None);
    }
    if !read.under {
        // A line on the deck alone cannot bound the foot. A plane
        // strictly beyond it would take material from the plate.
        for u in foot.uses() {
            tick()?;
            if [u.start(), u.end()]
                .iter()
                .all(|v| level.off(v.point()).mag() <= CLOSE * zone)
            {
                return Err(MoveRefusal::Touches {
                    faces: vec![top.id()],
                }
                .into());
            }
        }
        // A thin but positive remnant is not a cut through the plate.
        if !read.on.is_empty() {
            return Ok(None);
        }
        return Err(MoveRefusal::PassesThrough {
            faces: [top.id(), base.id()],
        }
        .into());
    }
    Ok(Some(Plan {
        boss: Some(edges),
        fixed: base.id(),
        normal,
        point,
        axis,
        on: read.on,
        arcs: BTreeMap::new(),
        snapped: read.snapped,
        thin: read.thin,
    }))
}
