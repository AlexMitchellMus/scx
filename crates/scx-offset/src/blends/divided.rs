// Written for solidcorex. Apache-2.0.
//! A round in two pieces where it runs over a division of a wall (issue 2829).
//!
//! A wall can be several faces that go smoothly on into each other: the quarters of an oval, the two
//! arcs an egg's profile is made of. A foot round that runs over the line between two of them is a face
//! for each. The user picked one run of edges and cannot turn the wall away from it, so the two are one
//! round and no chain of several: they share one support, and the edge between them runs from it to the
//! line between the two others.
//!
//! - Where the pieces are made again ([`pieces`]), they come off together and go back in one ask.
//! - Where they move in place ([`run_on`]), each keeps its walls, and they still go smoothly on into
//!   each other afterwards: the ball touches both walls at one point of their line, with one normal.

use scx_blend::Size as AskSize;
use scx_brep::{Brep, Edge, Face, FaceId, Use, UseGeom};
use scx_num::units::Length;
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface};

use super::{Carried, Route, normal_at};

/// Whether `c` is a round of one radius stored as rolled.
pub(super) fn stored(body: &Brep, c: &Carried) -> bool {
    c.section == Section::Circle
        && matches!(c.size, AskSize::Radius(_))
        && body.face(c.face).is_some_and(|f| {
            matches!(f.surface(), Surface::Procedural(p)
                if matches!(p.definition(), Definition::Blend(_)))
        })
}

/// Whether `c` and `o`, both made again by a blend at one size, are two pieces of one round (module docs).
pub(super) fn pieces(body: &Brep, c: &Carried, o: &Carried) -> bool {
    matches!(c.route, Route::Reblend | Route::Exact(_))
        && c.route == o.route
        && one_round(body, c, o)
}

/// Whether `c` and `o`, both moved in place by one distance, are two pieces of one round (module docs)
/// that still run smoothly on into each other afterwards.
pub(super) fn run_on(body: &Brep, c: &Carried, o: &Carried) -> bool {
    let (Route::Moved(d), Route::Moved(by)) = (c.route, o.route) else {
        return false;
    };
    let (Some(face), Some(next)) = (body.face(c.face), body.face(o.face)) else {
        return false;
    };
    d == by
        && one_round(body, c, o)
        && shared(face, o.face).all(|u| {
            next.uses()
                .find(|v| v.edge().id() == u.edge().id())
                .is_some_and(|v| smooth(body, [(face, u), (next, v)], d))
        })
}

/// Whether `c` and `o`, both [`stored`] at one size, have one support in common, and every edge the two
/// share ends on the edge between their two others.
fn one_round(body: &Brep, c: &Carried, o: &Carried) -> bool {
    if c.size != o.size || !stored(body, c) || !stored(body, o) {
        return false;
    }
    let lone = |x: &Carried, y: &Carried| {
        let mut own = x.supports.into_iter().filter(|s| !y.supports.contains(s));
        own.next().filter(|_| own.next().is_none())
    };
    let (Some(a), Some(b), Some(face)) = (lone(c, o), lone(o, c), body.face(c.face)) else {
        return false;
    };
    let divides = |e: Edge<'_>| {
        let on = |f: FaceId| e.fins().any(|n| n.face == f);
        on(a) && on(b)
    };
    shared(face, o.face).all(|u| {
        (u.edge().ends().into_iter())
            .filter_map(|v| body.vertex(v))
            .any(|v| v.edges().any(divides))
    })
}

/// The uses of `face` along the edges it shares with `other`.
fn shared(face: Face<'_>, other: FaceId) -> impl Iterator<Item = Use<'_>> {
    face.uses()
        .filter(move |u| u.edge().fins().any(|n| n.face == other))
}

/// Whether the two uses of one edge, each with its face, have one normal at its ends and its middle: they
/// part by no more than a move by `d` takes a point of the edge a tenth of the zone apart.
fn smooth(body: &Brep, uses: [(Face<'_>, Use<'_>); 2], d: Length) -> bool {
    let within = 0.1 * body.resolution().zone().mm();
    [0.0, 0.5, 1.0].into_iter().all(|part| {
        let normals = uses.map(|(face, u)| match u.geom() {
            UseGeom::Pcurve { curve, interval } => {
                normal_at(face, curve.point(interval.min() + part * interval.length()))
            }
            UseGeom::Point(_) => None,
        });
        // (two surfaces of one run may face either way)
        matches!(normals, [Some(m), Some(n)] if m.cross(n).length() * d.mm().abs() <= within)
    })
}
