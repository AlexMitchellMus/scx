// Written for solidcorex. Apache-2.0.
//! The faces that lie round a line through a body's air: whether an opening in them, cut across the
//! creases between them, closes round the line ([`faces_round`]).
//!
//! An opening inside one face is in that face's outline
//! ([`point_within_face_outline`](scx_bodyq::point_within_face_outline)). One cut across a crease is
//! a notch in each face there and inside none of them, but inside the faces taken as one: walked
//! from face to face over the edges they share, its rim is a closed loop. Whatever shape it has, it
//! is told by the turn of that loop about the line (issue #1378).

use std::collections::{BTreeMap, BTreeSet};

use core::f64::consts::{PI, TAU};

use scx_brep::{Brep, EdgeShape, Face, FaceId, FaceSide, Use};
use scx_curve::Curve;
use scx_num::budget::{Stop, Stopped};
use scx_num::fmath::atan2;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};

/// Halvings of an edge until a piece is told from the line: past them the edge meets it.
const HALVINGS: usize = 40;

/// The faces of `start` whose opening closes round the z axis of `at`, where the faces are taken as
/// one over the edges two of them share. Each of `start` has its normal out of the material leaning
/// against the axis, so seen against the axis each loop of their boundary runs with their material on
/// its left: the outer one once round counter-clockwise, and the rim of an opening round the axis
/// once clockwise.
///
/// The turn of each loop is proved: its edges are halved until each piece, by its enclosure, keeps
/// off the axis. A loop with an edge that meets the axis closes round nothing.
///
/// # Errors
///
/// [`Stopped`].
pub(crate) fn faces_round(
    body: &Brep,
    start: &BTreeSet<FaceId>,
    at: &Frame,
    stop: &Stop,
) -> Result<BTreeSet<FaceId>, Stopped> {
    // The uses on the boundary of the faces taken as one that no walk has passed yet.
    let mut left: BTreeMap<(FaceId, usize, usize), Use<'_>> = BTreeMap::new();
    let key = |u: Use<'_>| (u.face().id(), u.lp().index(), u.position());
    for u in start
        .iter()
        .filter_map(|&f| body.face(f))
        .flat_map(Face::uses)
    {
        if across(u, start).is_none() {
            left.insert(key(u), u);
        }
    }
    let mut found = BTreeSet::new();
    while let Some((_, first)) = left.pop_first() {
        let (mut turn, mut faces) = (Some(0.0), BTreeSet::new());
        let mut u = first;
        loop {
            stop.check()?;
            faces.insert(u.face().id());
            if let Some(sum) = turn {
                turn = turn_of(u, at, stop)?.map(|t| sum + if forward(u) { t } else { -t });
            }
            // On past each edge the next face shares, round the vertex where they meet.
            u = after(u);
            while let Some(over) = across(u, start) {
                u = after(over);
            }
            if key(u) == key(first) || left.remove(&key(u)).is_none() {
                break;
            }
        }
        if turn.is_some_and(|t| (t + TAU).abs() < PI) {
            found.extend(faces);
        }
    }
    Ok(found)
}

/// Whether the walk runs `u`'s loop as it is stored: a loop has its face on its left seen from the
/// front, and the walk has it so seen from outside the material.
fn forward(u: Use<'_>) -> bool {
    !u.face().shell(FaceSide::Front).region().is_solid()
}

/// The use the walk runs after `u` in its loop.
fn after(u: Use<'_>) -> Use<'_> {
    if forward(u) { u.next() } else { u.prev() }
}

/// The other use of `u`'s edge, where the edge lies between two of the faces `of` or twice on one.
fn across<'a>(u: Use<'a>, of: &BTreeSet<FaceId>) -> Option<Use<'a>> {
    let edge = u.edge();
    let mut uses = edge.uses();
    let (Some(a), Some(b), None) = (uses.next(), uses.next(), uses.next()) else {
        return None;
    };
    let other = if a.fin() == u.fin() { b } else { a };
    of.contains(&other.face().id()).then_some(other)
}

/// How far `u`'s edge, run as its loop runs it, turns counter-clockwise about the axis of `at` seen
/// against it, or `None` where it is not told from meeting the axis.
fn turn_of(u: Use<'_>, at: &Frame, stop: &Stop) -> Result<Option<f64>, Stopped> {
    let edge = u.edge();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Ok(Some(0.0));
    };
    let turn = turn_over(curve, [interval.min(), interval.max()], at, stop)?;
    Ok(turn.map(|t| t * u.sense().sign()))
}

/// [`turn_of`] for `curve` from `a` to `b`.
fn turn_over(
    curve: &Curve,
    [a, b]: [f64; 2],
    at: &Frame,
    stop: &Stop,
) -> Result<Option<f64>, Stopped> {
    // Seen against the axis: x by y runs clockwise there.
    let (x, y) = (at.x().as_vec(), -at.y().as_vec());
    let from_axis = |p: Point3<Ivl>| {
        let d = p - at.origin().map(Ivl::from);
        let along = |v: Vec3| d.dot(v.map(Ivl::from));
        [along(x), along(y)]
    };
    let mut sum = 0.0;
    let mut work = vec![(a, b, 0)];
    while let Some((a, b, depth)) = work.pop() {
        stop.check()?;
        // A box that holds the axis on none of its sides lies in a half plane beside it, so the
        // piece turns by less than half a turn: by the angle between its ends.
        let [u, v] = from_axis(curve.point_over(Ivl::new(a, b)));
        if u.lo > 0.0 || u.hi < 0.0 || v.lo > 0.0 || v.hi < 0.0 {
            let [p, q] = [a, b].map(|t| from_axis(curve.point_over(Ivl::from(t))).map(Ivl::mid));
            sum += atan2(p[0] * q[1] - p[1] * q[0], p[0] * q[0] + p[1] * q[1]);
            continue;
        }
        let mid = 0.5 * (a + b);
        if depth >= HALVINGS || !(mid > a && mid < b) {
            return Ok(None);
        }
        work.push((mid, b, depth + 1));
        work.push((a, mid, depth + 1));
    }
    Ok(Some(sum))
}
