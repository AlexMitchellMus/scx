// Written for solidcorex. Apache-2.0.
//! A face beside a moved plane that the move closes to nothing on the way, taken out before
//! the move (row `PF875`, research 88 "offset port slice 5 as built"): a port of the pin's
//! `first_closing` and `closes_at` (`offset_faces.rs`).
//!
//! The pin moves the planes in passes: where a face beside them closes short of the distance
//! (a chamfer between a pocket's floor and its wall once the floor rises by the chamfer's
//! height), it moves them that far, the local operation squeezes the face out, and the rest of
//! the move is made on the body without it. Moved in one step, the face beside would be
//! carried past its own far edges and turned inside out. scx decides the same events up
//! front and makes one move: a face closing at height `h` closes to the edge where the moved
//! plane at `h` meets the face across its far edges, which is where that face and the plane
//! meet once the closing face is deleted and its neighbours extended to close the gap
//! ([`scx_local::delete_faces`]). So the body less the closing faces, moved by the whole
//! distance, is the pin's last pass. Heights are read on the body as given: deleting a face
//! moves no plane, so a later event's height from the unmoved plane is the pin's height on
//! the moved body plus the distance already moved.
//!
//! The events are read only where every asked face is a plane moved by one distance and the
//! body is outside the winding route's domain ([`crate::planar::takes`]), which builds a
//! body of planes whatever closes on the way; a closing at the distance itself (within the
//! tolerances) counts, where the pin's one pass squeezes the face out of the same body.

use scx_brep::op::{Cx, Done, Report};
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_local::{LocalError, delete_faces};
use scx_num::certified::gamma;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::{OffsetError, OffsetUnsupported};
use crate::join::Offset;

/// A moved plane: its point and outward unit normal.
#[derive(Clone, Copy)]
struct Plane {
    origin: Point3,
    normal: Vec3,
}

/// `body` less the faces that the move of `asks` closes on the way (module docs), or `None`
/// where no face closes or the events are not read.
///
/// # Errors
///
/// [`OffsetUnsupported::TopologyChanges`] naming the closing face and the moved faces where
/// its gap does not close; the deletion's defect or stop as [`OffsetError::Local`].
pub(crate) fn squeezed(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let Some(&(_, d)) = asks.first() else {
        return Ok(None);
    };
    let distance = d.mm();
    if asks
        .iter()
        .any(|&(f, x)| x.mm() != distance || outward_plane(body, f).is_none())
        || crate::planar::takes(body, asks)
    {
        return Ok(None);
    }
    let moved: Vec<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    let tol = body.resolution().zone().mm();
    let mut done: Option<Done<Offset>> = None;
    // Every pass deletes a face that is not moved, so there are fewer than the body's faces.
    for _ in 0..body.faces().len() {
        cx.stop.check().map_err(|_| OffsetError::Stopped)?;
        let cur = done.as_ref().map_or(body, |x| &x.body);
        let Some(c) = first_closing(cur, &moved, distance, tol) else {
            break;
        };
        let cut = delete_faces(cur, &[c], cx).map_err(|e| match e {
            LocalError::Refused(_) | LocalError::Unsupported(_) => {
                let mut faces = vec![c];
                faces.extend_from_slice(&moved);
                OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces })
            }
            e => OffsetError::Local(e),
        })?;
        done = Some(match done {
            None => Done::new(cut.body, cut.changes, Report::empty(cut.report.work)),
            Some(prev) => {
                let work = prev.report.work.saturating_add(cut.report.work);
                let changes = prev.changes.then(cut.changes, &cut.body, |o| o);
                Done::new(cut.body, changes, Report::empty(work))
            }
        });
    }
    Ok(done)
}

/// The face that the move of the planes `moved` by `distance` closes first, at or short of
/// the distance by the tolerances ([`closes_at`]); `None` when none closes on the way, when a
/// moved face is not a plane, or when a moved plane meets a face that stays before it, within
/// the same tolerances: moved there, the moved face would merge with the face that stays and
/// the pin's next pass would carry both on.
fn first_closing(body: &Brep, moved: &[FaceId], distance: f64, tol: f64) -> Option<FaceId> {
    let mut planes = Vec::with_capacity(moved.len());
    for &f in moved {
        planes.push((f, outward_plane(body, f)?));
    }
    let mut first: Option<(f64, FaceId)> = None;
    let mut stays: Option<f64> = None;
    for &(f, p) in &planes {
        for u in body.face(f)?.uses() {
            for c in u.edge().fins().map(|x| x.face) {
                if moved.contains(&c) {
                    continue;
                }
                let Some(Closing {
                    height,
                    tolerance,
                    meets_staying,
                }) = closes_at(body, c, p, moved, tol)
                else {
                    continue;
                };
                if height * distance <= 0.0 {
                    continue;
                }
                let near = height.abs() - tolerance;
                if meets_staying {
                    if stays.is_none_or(|x| near < x) {
                        stays = Some(near);
                    }
                } else if near <= distance.abs() && first.is_none_or(|(x, _)| height.abs() < x) {
                    first = Some((height.abs(), c));
                }
            }
        }
    }
    first
        .filter(|&(h, _)| stays.is_none_or(|s| h < s))
        .map(|(_, c)| c)
}

/// Face `f`'s plane with its normal turned out of the solid, `None` for a face that is not a
/// plane or has solid on both sides or neither.
fn outward_plane(body: &Brep, f: FaceId) -> Option<Plane> {
    let face = body.face(f)?;
    let Surface::Plane(pl) = face.surface() else {
        return None;
    };
    let solid = |side| face.shell(side).region().is_solid();
    let z = pl.frame().z().as_vec();
    let normal = match (
        solid(scx_brep::FaceSide::Front),
        solid(scx_brep::FaceSide::Back),
    ) {
        (false, true) => z,
        (true, false) => -z,
        _ => return None,
    };
    Some(Plane {
        origin: pl.frame().origin(),
        normal,
    })
}

/// A face beside a moved plane that closes to nothing as the plane moves ([`closes_at`]):
/// the height along the plane's normal where it closes, the largest of its vertices' slacks,
/// and whether the moved plane meets a face that stays there.
struct Closing {
    height: f64,
    tolerance: f64,
    meets_staying: bool,
}

/// Vertex point `x`'s height above `p` along its normal, and how far it may be from a plane
/// at that height: its tolerance `acc` and a bound on the height's rounding (each difference
/// of coordinates rounded once, then three products and their sum, so at most gamma(5) of the
/// sum of the products' magnitudes).
fn height(p: Plane, x: Point3, acc: f64) -> (f64, f64) {
    let (n, d) = (p.normal, x - p.origin);
    let magnitude = n.x.abs() * d.x.abs() + n.y.abs() * d.y.abs() + n.z.abs() * d.z.abs();
    (n.dot(d), acc + gamma(5) * magnitude)
}

/// The height along `p`'s normal at which face `c`, beside a moved face on the plane `p`,
/// closes to nothing as that plane moves along its normal (the pin's `closes_at`). `c` is a
/// plane bounded by lines, each of its vertices on `p` or on the parallel plane at that
/// height (each to its own tolerance and the rounding of its height, [`height`]), with at
/// least one vertex on each. Every edge of it on `p` is an edge of a moved face, and no other
/// edge of it is. Then the face lies between the two planes, its far edges stay where they
/// are, and the moved plane at that height holds them: it closes to an edge where the moved
/// plane meets the face across. `None` for any other face. Where a face across a far edge is
/// a plane lying in the moved plane at that height (a pocket's top beside its wall, the floor
/// raised to the top), the move meets a face that stays there and the faces would merge:
/// the closing is marked `meets_staying`, no event, and a bound for the events beyond it.
fn closes_at(body: &Brep, c: FaceId, p: Plane, moved: &[FaceId], tol: f64) -> Option<Closing> {
    let face = body.face(c)?;
    if !matches!(face.surface(), Surface::Plane(_)) {
        return None;
    }
    let acc = |v: scx_brep::Vertex<'_>| tol.max(v.accuracy().map_or(0.0, |r| r.acc.length().mm()));
    let mut far: Vec<(f64, f64)> = Vec::new();
    let mut far_edges = Vec::new();
    let mut tolerance = 0.0_f64;
    let mut on_p = false;
    for u in face.uses() {
        let e = u.edge();
        if !matches!(
            e.shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        ) {
            return None;
        }
        let mut ends_far = 0;
        for v in [e.start(), e.end()] {
            let (h, slack) = height(p, v.point(), acc(v));
            tolerance = tolerance.max(acc(v));
            if h.abs() > slack {
                ends_far += 1;
                far.push((h, slack));
            } else {
                on_p = true;
            }
        }
        let beside_moved = e.fins().any(|x| moved.contains(&x.face));
        if beside_moved != (ends_far == 0) {
            return None;
        }
        if ends_far == 2 {
            far_edges.push(e.id());
        }
    }
    let &(top, top_slack) = far.iter().max_by(|x, y| x.0.abs().total_cmp(&y.0.abs()))?;
    let at_top = |(h, slack): (f64, f64)| (h - top).abs() <= slack + top_slack;
    if !on_p || !far.iter().all(|&x| at_top(x)) {
        return None;
    }
    let mut meets_staying = false;
    for e in far_edges {
        for g in body.edge(e)?.fins().map(|x| x.face) {
            let Some(gf) = body.face(g) else { continue };
            if g == c || !matches!(gf.surface(), Surface::Plane(_)) {
                continue;
            }
            let in_moved_plane = gf.uses().all(|x| {
                let e = x.edge();
                [e.start(), e.end()]
                    .into_iter()
                    .all(|v| at_top(height(p, v.point(), acc(v))))
            });
            meets_staying |= in_moved_plane;
        }
    }
    Some(Closing {
        height: top,
        tolerance,
        meets_staying,
    })
}
