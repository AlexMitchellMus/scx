// Written for solidcorex. Apache-2.0.
//! A corner that touches a line of its own wall, between planes (row PF11531).
//!
//! A bar stands on a wall, and one corner of its foot is on the wall's edge to a floor: one vertex of
//! four faces and five edges. Moved, the floor's line and the bar's corner go apart, though by no more
//! than the tolerance both are still on every face there. [`super::shared_corner`] would keep them
//! one vertex, and a body that has lost its touch would carry it on. So its choice is not asked
//! where the corner is seen to part: where the bar's corner is left inside the wall, clear of the
//! line, or where the vertex was off its own faces before this move already.

use std::collections::BTreeSet;

use scx_brep::{FaceId, Vertex};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};

use super::reach::three_planes;

/// The share of the tolerance below which two places are one: what rounding leaves far from the
/// origin is less, and a move that counts is more.
const SAME: f64 = 1.0e-2;

/// Whether the corner `v`, of planes alone, parts from the line it touches as its faces move to
/// `now`.
pub(super) fn parts<'s>(
    v: Vertex<'_>,
    was: impl Fn(FaceId) -> Option<&'s Surface>,
    now: impl Fn(FaceId) -> Option<&'s Surface>,
    tol: f64,
) -> bool {
    try_parts(v, was, now, tol).unwrap_or(false)
}

fn try_parts<'s>(
    v: Vertex<'_>,
    was: impl Fn(FaceId) -> Option<&'s Surface>,
    now: impl Fn(FaceId) -> Option<&'s Surface>,
    tol: f64,
) -> Option<bool> {
    let same = tol * SAME;
    let at = v.point();
    // Each edge's two faces, and the way it leaves the corner.
    let mut edges: Vec<([FaceId; 2], Vec3)> = Vec::with_capacity(5);
    for e in v.edges() {
        let mut fins = e.fins().map(|f| f.face);
        let (Some(a), Some(b), None) = (fins.next(), fins.next(), fins.next()) else {
            return None;
        };
        if edges.len() == 5 || a == b {
            return None;
        }
        let far = [e.start(), e.end()]
            .into_iter()
            .find(|w| w.id() != v.id())?;
        edges.push(([a.min(b), a.max(b)], far.point() - at));
    }
    if edges.len() != 5 {
        return None;
    }
    // The line runs on through the corner, two edges on the same two faces.
    let on = |pair: [FaceId; 2]| edges.iter().filter(move |e| e.0 == pair);
    let pair = edges.iter().find(|e| on(e.0).count() == 2)?.0;
    let foot: Vec<&([FaceId; 2], Vec3)> = edges.iter().filter(|e| e.0 != pair).collect();
    let round: BTreeSet<FaceId> = foot.iter().flat_map(|e| e.0).collect();
    let (wall, floor) = match pair.map(|f| round.contains(&f)) {
        [true, false] => (pair[0], pair[1]),
        [false, true] => (pair[1], pair[0]),
        _ => return None,
    };
    let sides: Vec<FaceId> = round.into_iter().filter(|&f| f != wall).collect();
    let &[g, h] = sides.as_slice() else {
        return None;
    };
    for f in [wall, floor, g, h] {
        if height(plane(was(f)?)?, at).abs() > same {
            return Some(true);
        }
    }
    // The side of the line the corner's foot is on.
    let up = plane(was(floor)?)?.frame().z().as_vec();
    let inner = (foot.iter().filter(|e| e.0.contains(&wall)))
        .map(|e| e.1.dot(up))
        .max_by(|a, b| a.abs().total_cmp(&b.abs()))?;
    // Measured about the corner, so that far from the origin nothing is lost.
    let [w, g, h] = [plane(now(wall)?)?, plane(now(g)?)?, plane(now(h)?)?];
    let n = [w, g, h].map(|p| p.frame().z().as_vec());
    let tip = three_planes(n, [w, g, h].map(|p| -height(p, at)))?;
    let line = plane(now(floor)?)?;
    let over = line.frame().z().as_vec().dot(tip) + height(line, at);
    Some(over * inner.signum() > same)
}

const fn plane(s: &Surface) -> Option<&Plane> {
    match s {
        Surface::Plane(p) => Some(p),
        _ => None,
    }
}

/// How far `p` is over the plane, along its normal.
fn height(on: &Plane, p: Point3) -> f64 {
    on.frame().z().as_vec().dot(p - on.frame().origin())
}
