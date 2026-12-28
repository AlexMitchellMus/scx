// Written for solidcorex. Apache-2.0.
//! The part of a plane end face that a blend cuts off, read for [`super::At::cut_off`]: the
//! vertex it is seen from, and the loops that may lie in it. Every edge side, loop and use that
//! is looked at costs a unit, found or not, and a stop is heard at each.
//!
//! **One vertex, never a choice.** Asked only of an end at a vertex of three edges: the blended
//! edge and one other edge of each support, both on the one end face there, the home face. The
//! end faces stand in turn from rail 0's end to rail 1's, so a face before the home face is
//! reached by rail 0 alone, run out along its own support past the far end of that support's
//! edge, and a face after it by rail 1. That far end is the vertex. The other support's edge can
//! end on the shared edge too (a home face of three sides), but there the shared edge is kept.

use scx_brep::{Brep, EdgeId, EdgeShape, Face, FaceId, Loop, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;

use crate::InsertError;

/// An end of several faces: the faces in turn from rail 0's end to rail 1's, the edges each next
/// two share, and the supports the two rails run on. Empty for an end on one face.
#[derive(Clone, Copy)]
pub(super) struct Turn<'a> {
    pub(super) faces: &'a [FaceId],
    pub(super) shared: &'a [EdgeId],
    pub(super) supports: [FaceId; 2],
}

/// The vertex of the end face `face` that the blend of `edge` cuts off, on an end at `vertex`
/// whose cut of `face` is the `first` from rail 0's end or a later one. `None` where the face
/// has `vertex` itself, and where no edge at `vertex` leads to an edge it shares.
pub(super) fn seen_from(
    body: &Brep,
    (face, first): (FaceId, bool),
    (edge, vertex): (EdgeId, VertexId),
    turn: Turn<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<VertexId>, InsertError> {
    let [s0, s1] = turn.supports;
    let Some(v) = body.vertex(vertex).filter(|_| !turn.shared.is_empty()) else {
        return Ok(None);
    };
    let (mut home, mut far) = (None, [None; 2]);
    for e in v.edges().filter(|e| e.id() != edge) {
        let (mut side, mut other) = (None, None);
        for fin in e.fins() {
            stop.check()?;
            budget.charge(1)?;
            match fin.face {
                f if f == s0 => side = Some(0),
                f if f == s1 => side = Some(1),
                f => other = Some(f),
            }
        }
        home = home.or(other);
        if let Some(to) = side.and_then(|k: usize| far.get_mut(k)) {
            *to = e.ends().into_iter().find(|w| *w != vertex);
        }
    }
    let mut stands = turn.faces.iter();
    let at = if first {
        stands.position(|f| *f == face)
    } else {
        stands.rposition(|f| *f == face)
    };
    let home = turn.faces.iter().position(|f| Some(*f) == home);
    let (Some(at), Some(home), [w0, w1]) = (at, home, far) else {
        return Ok(None);
    };
    let Some(w) = (match at.cmp(&home) {
        core::cmp::Ordering::Less => w0,
        core::cmp::Ordering::Equal => None,
        core::cmp::Ordering::Greater => w1,
    }) else {
        return Ok(None);
    };
    for x in turn.shared.iter().filter_map(|x| body.edge(*x)) {
        for fin in x.fins() {
            stop.check()?;
            budget.charge(1)?;
            if fin.face == face && x.ends().contains(&w) {
                return Ok(Some(w));
            }
        }
    }
    Ok(None)
}

/// The first point of each loop of `face` that starts in the box `corner` and takes no part in
/// the end: it has neither the end's `vertex` nor an edge of `shared`.
pub(super) fn loops_in(
    face: Face<'_>,
    corner: &Extent3d,
    vertex: VertexId,
    shared: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Point3>, InsertError> {
    let mut found = Vec::new();
    for l in face.loops() {
        stop.check()?;
        budget.charge(1)?;
        let mut points = l.uses().filter_map(|u| match u.edge().shape() {
            EdgeShape::Curve { curve, interval } => Some(curve.point(interval.min())),
            EdgeShape::Collapsed => None,
        });
        if let Some(p) = points.next()
            && corner.contains_point(p, 0.0)
            && !takes_part(l, vertex, shared, budget, stop)?
        {
            found.push(p);
        }
    }
    Ok(found)
}

/// Whether the loop is trimmed at the end: the edges of `shared` are re-ended there, so a loop
/// with one is cut open, wherever its first point is.
fn takes_part(
    l: Loop<'_>,
    vertex: VertexId,
    shared: &[EdgeId],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    for u in l.uses() {
        stop.check()?;
        budget.charge(1)?;
        let e = u.edge();
        if e.ends().contains(&vertex) || shared.contains(&e.id()) {
            return Ok(true);
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::Span;
    use scx_num::fmath::{cos, sin};
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    use super::*;

    const SIDES: u32 = 300;

    /// A bar of [`SIDES`] sides about the `z` axis, radius `r`.
    fn bar(r: f64, z: [f64; 2]) -> Brep {
        let p = |i: u32| {
            let a = f64::from(i % SIDES) / f64::from(SIDES) * core::f64::consts::TAU;
            Point2::new(r * cos(a), r * sin(a))
        };
        let doc = Document::default();
        let sides = (0..SIDES).map(|i| Segment::line(p(i), p(i + 1))).collect();
        let region = Region::new(sides, vec![], doc.resolution()).unwrap();
        let [a, b] = z.map(Length::from_mm);
        scx_make::extrude(
            &region,
            &Frame::WORLD,
            Span::new(a, b),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    }

    /// A miss over two loops of [`SIDES`] uses each is paid in full, one unit a loop and one a
    /// use: a unit less runs out, and a stop is heard. The vertex and the edge asked for are on
    /// the other end of the bar.
    #[test]
    fn a_miss_over_many_uses_is_paid_for_and_stops() {
        let doc = Document::default();
        let body = boolean(
            &bar(20.0, [0.0, 5.0]),
            &bar(10.0, [-1.0, 6.0]),
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let z = |v: VertexId| body.vertex(v).unwrap().point().z;
        let away = body
            .edges()
            .find(|e| e.ends().iter().all(|v| z(*v).abs() < 1e-9))
            .unwrap();
        let top = body
            .faces()
            .find(|f| {
                f.uses()
                    .all(|u| u.edge().ends().iter().all(|v| z(*v) > 4.0))
            })
            .unwrap();
        assert_eq!(top.loops().len(), 2);
        let everywhere = Extent3d::from_corners(
            Point3::new(-30.0, -30.0, -30.0),
            Point3::new(30.0, 30.0, 30.0),
        )
        .unwrap();
        let ask = |units: u64, stop: &Stop| {
            let mut budget = Budget::new(units);
            let shared = [away.id()];
            let got = loops_in(top, &everywhere, away.ends()[0], &shared, &mut budget, stop);
            (got, budget.used())
        };
        let whole = 2 + 2 * u64::from(SIDES);
        let (got, used) = ask(whole, &Stop::new());
        assert_eq!((got.unwrap().len(), used), (2, whole));
        for units in [0, 1, 2, u64::from(SIDES), whole - 1] {
            let (got, _) = ask(units, &Stop::new());
            assert!(matches!(got, Err(InsertError::Exhausted(_))), "{units}");
        }
        let stop = Stop::new();
        stop.set();
        assert!(matches!(ask(whole, &stop).0, Err(InsertError::Stopped)));
    }

    /// The vertex is read from the edges at the corner, whatever the face's size: nothing for an
    /// end on one face, a few units for a miss beside a face of [`SIDES`] sides.
    #[test]
    fn the_vertex_is_read_at_the_corner_alone() {
        let body = bar(20.0, [0.0, 5.0]);
        let z = |v: VertexId| body.vertex(v).unwrap().point().z;
        let up = body
            .edges()
            .find(|e| (z(e.ends()[0]) - z(e.ends()[1])).abs() > 1.0);
        let up = up.unwrap();
        let faces: Vec<FaceId> = up.fins().map(|f| f.face).collect();
        let [bottom, top] = [0.0, 5.0].map(|h| {
            let on = |v: &VertexId| (z(*v) - h).abs() < 1e-9;
            body.faces()
                .find(|f| f.uses().all(|u| u.edge().ends().iter().all(on)))
                .unwrap()
                .id()
        });
        let foot = up.ends().into_iter().find(|v| z(*v) < 1.0).unwrap();
        let away = body.edges().find(|e| e.fins().any(|f| f.face == top));
        let ask = |shared: &[EdgeId], units: u64, stop: &Stop| {
            let mut budget = Budget::new(units);
            let turn = Turn {
                faces: &[bottom, top],
                shared,
                supports: [faces[0], faces[1]],
            };
            let got = seen_from(
                &body,
                (top, false),
                (up.id(), foot),
                turn,
                &mut budget,
                stop,
            );
            (got, budget.used())
        };
        let (got, used) = ask(&[], 0, &Stop::new());
        assert_eq!((got.unwrap(), used), (None, 0));
        let shared = [away.unwrap().id()];
        // two edges at the corner and the shared one, two sides each
        let (got, used) = ask(&shared, 6, &Stop::new());
        assert_eq!((got.unwrap(), used), (None, 6));
        for units in 0..6 {
            let (got, _) = ask(&shared, units, &Stop::new());
            assert!(matches!(got, Err(InsertError::Exhausted(_))), "{units}");
        }
        let stop = Stop::new();
        stop.set();
        assert!(matches!(
            ask(&shared, 6, &stop).0,
            Err(InsertError::Stopped)
        ));
    }

    /// On a home face of three sides both supports' edges end on the edge it shares with the
    /// top. The vertex is the one of the rail that ran past, whichever rail that is and in
    /// whichever order the rails come.
    #[test]
    fn of_two_linked_ends_the_one_the_rail_ran_past() {
        let points = [
            [0.0, 0.0, 0.0],
            [20.0, 0.0, 0.0],
            [0.0, 20.0, 0.0],
            [0.0, 0.0, 8.0],
            [3.0, 0.0, 10.0],
            [20.0, 0.0, 10.0],
            [0.0, 20.0, 10.0],
            [0.0, 12.0, 10.0],
        ]
        .map(|[x, y, z]| Point3::new(x, y, z));
        let faces: [&[usize]; 6] = [
            &[0, 2, 1],
            &[0, 1, 5, 4, 3],
            &[2, 0, 3, 7, 6],
            &[1, 2, 6, 5],
            &[4, 5, 6, 7],
            &[3, 4, 7],
        ];
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let body = scx_make::polyhedron(&points, &faces, &mut plain.cx(&doc))
            .unwrap()
            .body;
        let at = |i: usize| {
            body.vertices()
                .find(|v| v.point().distance(points[i]) < 1e-9)
                .unwrap()
                .id()
        };
        let edge = |i: usize, j: usize| {
            let ends = [at(i), at(j)];
            body.edges()
                .find(|e| ends.iter().all(|v| e.ends().contains(v)))
                .unwrap()
                .id()
        };
        // the face with all these corners
        let face = |on: &[usize]| {
            body.faces()
                .find(|f| {
                    on.iter()
                        .all(|&i| f.uses().any(|u| u.edge().ends().contains(&at(i))))
                })
                .unwrap()
                .id()
        };
        let (front, left) = (face(&[0, 1, 5]), face(&[0, 2, 6]));
        let (top, home) = (face(&[5, 6, 7]), face(&[3, 4, 7]));
        let shared = [edge(4, 7)];
        let ask = |faces: [FaceId; 2], supports: [FaceId; 2], of: FaceId| {
            let turn = Turn {
                faces: &faces,
                shared: &shared,
                supports,
            };
            seen_from(
                &body,
                (of, faces[0] == of),
                (edge(0, 3), at(3)),
                turn,
                &mut Budget::new(6),
                &Stop::new(),
            )
            .unwrap()
        };
        // the front's rail runs past its edge's far end, then the left's
        assert_eq!(ask([top, home], [front, left], top), Some(at(4)));
        assert_eq!(ask([home, top], [left, front], top), Some(at(4)));
        assert_eq!(ask([top, home], [left, front], top), Some(at(7)));
        assert_eq!(ask([home, top], [front, left], top), Some(at(7)));
        // the home face has the vertex itself
        assert_eq!(ask([top, home], [front, left], home), None);
    }
}
