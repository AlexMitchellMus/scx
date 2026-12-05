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
//! **The event.** Moved in, the lens's offset `P'` can shrink to nothing: the offsets of `N1`
//! and `N2` no longer reach `P'`, and the edges `N1 ∩ N2` at the lens's two vertices run on
//! into each other. Its trim then has no corners, and the face-by-face offset would refuse it
//! as a change of topology.
//!
//! **The route, decided up front** ([`empty`]). The lens's offset is empty when the moved
//! neighbours' meet `C' = N1' ∩ N2'` lies wholly on `P'`'s inner side. It is decided in
//! closed form where `N1` and `N2` are a cylinder and a plane across its axis: `C'` is the
//! circle of the moved radius in the moved plane, its greatest height along `P`'s outward
//! normal `n` is `n·c + r' |n - (n·a)a|`, and the lens is empty where that is below `P'`'s
//! height by more than the resolution (for a cylinder of radius 10 and height 20 cut by
//! `z - x = 29`, all moved in by `d`, where `d > 1/(2 - √2)`). Other pairs take the
//! face-by-face offset, as before.
//!
//! **What is built.** An empty lens is deleted ([`scx_local::delete_faces`]: `N1` and `N2`
//! meet along their own rim) and what is left is offset. Near the lens the body is the one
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
//! result. Not built: a lens on a curved face, a concave lens (a notch's ceiling), a lens
//! across a neighbour's seam, neighbours other than a cylinder and a plane across it, more
//! than one lens at once.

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

/// `face`'s two neighbours where it is a lens of `body` (module docs).
fn lens_of(body: &Brep, face: Face<'_>, cx: &Cx<'_>) -> Option<[FaceId; 2]> {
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
    let mut budget = Budget::unlimited();
    let convex = corners
        && [a, b].into_iter().all(|e| {
            matches!(
                convex_along(body, e.id(), EFF_ZERO_RAD, &mut budget, cx.stop),
                Ok(ConvexAlong::Convex)
            )
        });
    convex.then_some([n1, n2])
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
        let pair = lens_of(body, f, cx)?;
        let height = n.dot(o.to_vec()) + asked(asks, f.id());
        let top = meet_top(body, pair, asks, n)?;
        (top < height - tol).then_some((f.id(), n, height))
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
