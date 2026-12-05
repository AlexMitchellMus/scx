// Written for solidcorex. Apache-2.0.
//! An empty lens (the pin's `offset_executive/empty_lens.rs`, research 88 "offset port slice
//! 14 as built"): a face of two edges whose offset shrinks to nothing, its two neighbours
//! meeting each other directly where it was.
//!
//! **The lens.** A plane face `P` of one loop of two edges, each between `P` and a neighbour
//! (`N1`, `N2`, two faces), convex along its whole length, whose two vertices are where only
//! `P`, `N1` and `N2` meet: the cut a plane takes off the rim between two faces (a flat across
//! a cylinder's top edge). The planar winding route drops a lens of planes.
//!
//! **The strip** (research 88 "offset port slice 15 as built"). A plane face `P` of one loop
//! of four edges to four distinct faces, every edge convex: a chamfer across an edge between
//! `N1` and `N2`, its ends on the faces at the edge's ends. Moved in, its offset shrinks to the
//! line `N1' ∩ N2'` and past it to nothing, as a lens's does.
//!
//! **The event.** Moved in, the lens's offset `P'` can shrink to nothing: the offsets of `N1`
//! and `N2` no longer reach `P'`, and the edges `N1 ∩ N2` at the lens's two vertices run on
//! into each other. Its trim then has no corners, and the face-by-face offset would refuse it
//! as a change of topology.
//!
//! **The route, decided up front** ([`empty`]). The face's offset is empty when the moved
//! neighbours' meet `C' = N1' ∩ N2'` lies wholly on `P'`'s inner side, within the resolution
//! (a face moved to a line or a point goes too: the pin's `empty::collapsed`), while the meet
//! before the move lies beyond `P` (the face cuts it off: neighbours that part towards `P` do
//! not qualify). It is decided in closed form:
//! - a lens on a cylinder and a plane across its axis: `C'` is the circle of the moved
//!   radius in the moved plane, its greatest height along `P`'s outward normal `n`
//!   `n·c + r' |n - (n·a)a|` ([`meet_top`]); for a cylinder of radius 10 and height 20 cut by
//!   `z - x = 29`, all moved in by `d`, empty where `d >= 1/(2 - √2)`;
//! - a strip whose opposite neighbours `N1`, `N2` are planes meeting in a line square to `n`:
//!   its height is constant, from a point of the line ([`line_top`]).
//!
//! Convexity is read last, on a face that passes. Other faces take the face-by-face offset,
//! as before.
//!
//! **What is built.** An empty face is deleted ([`scx_local::delete_faces`]: a lens's `N1`
//! and `N2` meet along their own rim, a chamfer's close to the sharp edge) and what is left is
//! offset. Near the lens the body is the one
//! without it cut by `P`'s side, every edge there convex, so its sharp offset is the other's
//! offset cut by `P'`'s side; that cut takes nothing when the whole offset lies on `P'`'s
//! inner side, which is checked ([`Lens::inside`]: every face's extent along `n`, planes,
//! cylinders and cones by their edges, a sphere by its ball, a NURBS face by its net, at most
//! `P'`'s height). A deletion refused, or an offset not shown inside, is
//! [`OffsetUnsupported::TopologyChanges`] naming the lens.
//!
//! The pin decides the event from its edges' trims (neither curve reaches the third offset at
//! either vertex) and mates the neighbours' offsets across the lens; here the neighbours are
//! mated before the offset, the event decided from the closed-form meet and proved on the
//! result. The pin's `empty::collapsed` removes, after the offset, a plane face whose straight
//! edges' hull is a line within the tolerance; here such a face is a strip or a lens that the
//! up-front test takes. Not built: a lens or strip on a curved face, a concave one (a notch's
//! ceiling), a lens across a neighbour's seam, other neighbour pairs, more than one at once,
//! and a collapsed face of other shapes.

use std::collections::BTreeSet;

use scx_bodyq::{ConvexAlong, convex_along};
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Face, FaceId, FaceSide};
use scx_local::{Deleted, LocalError};
use scx_num::budget::Budget;
use scx_num::frame::Sense;
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector3d::{Alignment, Vec3};
use scx_surface::Surface;

use crate::consumed::extent;
use crate::error::{OffsetError, OffsetUnsupported};
use crate::thin::outward_plane;

/// `face`'s two neighbours where it is a lens (module docs; its convexity is read by
/// [`convex`]).
fn lens_of(face: Face<'_>) -> Option<[FaceId; 2]> {
    let mut loops = face.loops();
    let (Some(lp), None) = (loops.next(), loops.next()) else {
        return None;
    };
    let edges: Vec<_> = lp.uses().map(scx_brep::Use::edge).collect();
    let [a, b] = edges.as_slice() else {
        return None;
    };
    if a.id() == b.id() {
        return None;
    }
    let other = |e: &scx_brep::Edge<'_>| {
        let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        match fins.as_slice() {
            [x, y] if *x == face.id() && *y != face.id() => Some(*y),
            [x, y] if *y == face.id() && *x != face.id() => Some(*x),
            _ => None,
        }
    };
    let (Some(n1), Some(n2)) = (other(a), other(b)) else {
        return None;
    };
    if n1 == n2 {
        return None;
    }
    let three = BTreeSet::from([face.id(), n1, n2]);
    let corners = [a.start(), a.end()].into_iter().all(|v| {
        let at: BTreeSet<FaceId> = v.edges().flat_map(|e| e.fins().map(|f| f.face)).collect();
        at == three
    });
    corners.then_some([n1, n2])
}

/// The distance `face` is asked to move by, zero where it is not asked.
fn asked(asks: &[(FaceId, Length)], face: FaceId) -> f64 {
    asks.iter()
        .find(|&&(f, _)| f == face)
        .map_or(0.0, |&(_, d)| d.mm())
}

/// The greatest height along `n` of the moved neighbours' meet `C' = N1' ∩ N2'` near the
/// lens, in closed form; `None` where the pair is not a cylinder and a plane across its axis,
/// or the moved cylinder shrinks to its axis. `C'` is then the circle of the moved cylinder's
/// radius in the moved plane, and its greatest height `n·c + r' |n - (n·a)a|`.
fn meet_top(body: &Brep, pair: [FaceId; 2], asks: &[(FaceId, Length)], n: Vec3) -> Option<f64> {
    let faces = pair.map(|f| body.face(f));
    let [Some(x), Some(y)] = faces else {
        return None;
    };
    let (cyl, plane) = match (x.surface(), y.surface()) {
        (Surface::Cylinder(_), Surface::Plane(_)) => (x, y),
        (Surface::Plane(_), Surface::Cylinder(_)) => (y, x),
        _ => return None,
    };
    let Surface::Cylinder(c) = cyl.surface() else {
        return None;
    };
    let (o2, m) = outward_plane(plane)?;
    let axis = c.frame().z().as_vec();
    if m.alignment(axis, EFF_ZERO_RAD) == Alignment::Neither {
        return None;
    }
    // The cylinder's way out: its natural normal (away from the axis when forward) turned
    // out of its material.
    let natural = if c.sense() == Sense::Forward {
        1.0
    } else {
        -1.0
    };
    let away = if cyl.shell(FaceSide::Front).region().is_solid() {
        -natural
    } else {
        natural
    };
    let r = c.radius().mm() + away * asked(asks, cyl.id());
    if r <= body.resolution().xsect().mm() {
        return None;
    }
    let level = m.dot(o2.to_vec()) + asked(asks, plane.id());
    let a0 = c.frame().origin();
    let t = (level - m.dot(a0.to_vec())) / m.dot(axis);
    let centre = a0 + axis * t;
    let across = n - axis * n.dot(axis);
    Some(n.dot(centre.to_vec()) + r * across.length())
}

/// `face`'s two pairs of opposite neighbours where it is a strip (module docs; its convexity
/// is read by [`convex`]).
fn strip_of(face: Face<'_>) -> Option<[[FaceId; 2]; 2]> {
    let mut loops = face.loops();
    let (Some(lp), None) = (loops.next(), loops.next()) else {
        return None;
    };
    let edges: Vec<_> = lp.uses().map(scx_brep::Use::edge).collect();
    let [a, b, c, d] = edges.as_slice() else {
        return None;
    };
    let other = |e: &scx_brep::Edge<'_>| {
        let fins: Vec<FaceId> = e.fins().map(|f| f.face).collect();
        match fins.as_slice() {
            [x, y] if *x == face.id() && *y != face.id() => Some(*y),
            [x, y] if *y == face.id() && *x != face.id() => Some(*x),
            _ => None,
        }
    };
    let n = [other(a)?, other(b)?, other(c)?, other(d)?];
    if n.iter().collect::<BTreeSet<_>>().len() != 4 {
        return None;
    }
    Some([[n[0], n[2]], [n[1], n[3]]])
}

/// Whether every edge of `face` is convex along its whole length.
fn convex(body: &Brep, face: Face<'_>, cx: &Cx<'_>) -> bool {
    let mut budget = Budget::unlimited();
    face.loops().flat_map(scx_brep::Loop::uses).all(|u| {
        matches!(
            convex_along(body, u.edge().id(), EFF_ZERO_RAD, &mut budget, cx.stop),
            Ok(ConvexAlong::Convex)
        )
    })
}

/// The height along `n` of the moved planes' meet `N1' ∩ N2'`, a line along the strip;
/// `None` where the pair is not two planes meeting in a line square to `n`. With unit normals
/// `m1`, `m2` at levels `c1`, `c2` and `u = m1 × m2`, a point of the line is
/// `(c1 (m2 × u) + c2 (u × m1)) / |u|²`.
fn line_top(body: &Brep, pair: [FaceId; 2], asks: &[(FaceId, Length)], n: Vec3) -> Option<f64> {
    let [Some(x), Some(y)] = pair.map(|f| body.face(f)) else {
        return None;
    };
    let (o1, m1) = outward_plane(x)?;
    let (o2, m2) = outward_plane(y)?;
    if m1.alignment(m2, EFF_ZERO_RAD) != Alignment::Neither {
        return None;
    }
    let u = m1.cross(m2);
    if !u.is_perpendicular_to(n, EFF_ZERO_RAD) {
        return None;
    }
    let c1 = m1.dot(o1.to_vec()) + asked(asks, x.id());
    let c2 = m2.dot(o2.to_vec()) + asked(asks, y.id());
    let q = (m2.cross(u) * c1 + u.cross(m1) * c2) * (1.0 / u.dot(u));
    Some(n.dot(q))
}

/// The body with its lens deleted, where `body` has a lens whose offset by `asks` is empty
/// (module docs): its moved neighbours' meet lies wholly below its moved plane, by
/// [`meet_top`]. `None` where there is no such lens.
///
/// # Errors
///
/// [`OffsetUnsupported::TopologyChanges`] naming the lens where its deletion is refused;
/// [`OffsetError::Stopped`].
pub(crate) fn empty(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Lens>, OffsetError> {
    let tol = body.resolution().xsect().mm();
    let found = body.faces().find_map(|f| {
        let (o, n) = outward_plane(f)?;
        let level = n.dot(o.to_vec());
        let height = level + asked(asks, f.id());
        // The neighbours' meet cut off by the face, and below the face's moved plane once
        // moved (within the resolution: a face moved to a line goes too, the pin's
        // `empty::collapsed`).
        let gone = |before: Option<f64>, after: Option<f64>| {
            before.is_some_and(|t| t > level + tol) && after.is_some_and(|t| t <= height + tol)
        };
        let empty = if let Some(pair) = lens_of(f) {
            gone(meet_top(body, pair, &[], n), meet_top(body, pair, asks, n))
        } else if let Some(pairs) = strip_of(f) {
            pairs
                .into_iter()
                .any(|pair| gone(line_top(body, pair, &[], n), line_top(body, pair, asks, n)))
        } else {
            false
        };
        (empty && convex(body, f, cx)).then_some((f.id(), n, height))
    });
    let Some((lens, n, height)) = found else {
        return Ok(None);
    };
    let cut = scx_local::delete_faces(body, &[lens], cx).map_err(|e| match e {
        LocalError::Refused(_) | LocalError::Unsupported(_) => refused(lens),
        LocalError::Stopped => OffsetError::Stopped,
        e => OffsetError::Local(e),
    })?;
    Ok(Some(Lens {
        cut,
        face: lens,
        n,
        height,
    }))
}

/// The refusal for a lens whose offset is not shown empty.
fn refused(lens: FaceId) -> OffsetError {
    OffsetError::Unsupported(OffsetUnsupported::TopologyChanges { faces: vec![lens] })
}

/// An empty lens deleted ([`empty`]).
pub(crate) struct Lens {
    /// The body without it.
    pub(crate) cut: Done<Deleted>,
    face: FaceId,
    /// Its outward normal.
    n: Vec3,
    /// Its moved plane's height along `n`.
    height: f64,
}

impl Lens {
    /// Checks that the offset `done` of the body without the lens lies on the inner side of
    /// the lens's moved plane, so the lens's offset cuts nothing from it.
    ///
    /// # Errors
    ///
    /// [`OffsetUnsupported::TopologyChanges`] naming the lens where a face is not shown
    /// inside.
    pub(crate) fn inside(&self, done: &Brep) -> Result<(), OffsetError> {
        let tol = done.resolution().xsect().mm();
        if done
            .faces()
            .all(|f| extent(f, self.n).is_some_and(|(_, hi)| hi <= self.height + tol))
        {
            Ok(())
        } else {
            Err(refused(self.face))
        }
    }
}
