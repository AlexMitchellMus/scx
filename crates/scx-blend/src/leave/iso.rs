// Written for solidcorex. Apache-2.0.
//! A smooth seam on a NURBS support read as an iso line of the support (row `PF1230`).
//!
//! Where a rail on an earlier round's net (or any NURBS support) reaches the round's G1 seam
//! onto a NURBS face, the face across is tangent to the support along the edge: the square
//! system of [`super::patch`] has a double root there and is undecided, and a NURBS support
//! has no implicit fence ([`super::fence`]). The seam is often the net's own rim, or another
//! line of constant `u` or `v`: the edge's pcurve on the support's face is that iso line.
//! Then the rail's foot crosses the edge where its own parameter crosses the line's value, a
//! one-dimensional root along the rail: `g = u - u0` (or `v - v0`), read from each
//! station's proved box and, for its slope, from the rail's sweep. The proved box holds the
//! exact foot's parameters and the sweep its rate, so the sign change and the strict slope
//! are proofs; the crossing's point is then checked to lie on the edge's own span to its
//! accuracy, as every crossing is ([`super::Leaver::offer`]).
//!
//! Only where the support's parameters are the face's: the face's own NURBS surface, or the
//! exact net of a procedural blend face ([`crate::geom::exact_net`]), whose points are the
//! net's at the same `uv`. An iso line is exact on the support whatever the use's recorded
//! bound (row `PF2075`): that bound is `|S(p(t)) - C(t)|`, the edge's own curve against the
//! pcurve's image, inside the body's resolution, and the crossing read on the line is still
//! held to the edge's span within that bound and the edge's accuracy
//! ([`super::Leaver::offer`]).

use scx_brep::{Brep, FaceId, UseGeom};
use scx_curve::Curve2;
use scx_surface::Surface;

use super::Candidate;

/// The iso line `(axis, value)` that candidate `c`'s edge's pcurve on `face` is, where the
/// support `support` is the face's surface in the face's own parameters (module docs);
/// `None` otherwise.
pub(super) fn iso(
    body: &Brep,
    face: FaceId,
    support: &Surface,
    c: &Candidate<'_>,
) -> Option<(usize, f64)> {
    let Surface::Nurbs(net) = support else {
        return None;
    };
    let f = body.face(face)?;
    let same = match f.surface() {
        Surface::Nurbs(own) => own == net,
        Surface::Procedural(p) => p.exact_net().is_some_and(|n| n == &**net),
        _ => false,
    };
    if !same {
        return None;
    }
    let mut found = None;
    for lp in f.loops() {
        for u in lp.uses() {
            if u.edge().id() != c.edge {
                continue;
            }
            // a seam's two uses on one face are not a crossing: listed as such already
            if found.is_some() {
                return None;
            }
            let UseGeom::Pcurve { curve, .. } = u.geom() else {
                return None;
            };
            found = Some(iso_of(curve)?);
        }
    }
    found
}

/// The parameter and value that `curve` holds constant, where it is a line of constant `u`
/// or `v` exactly.
pub(super) fn iso_of(curve: &Curve2) -> Option<(usize, f64)> {
    match curve {
        Curve2::Line(l) => {
            let (o, d) = (l.origin(), l.direction());
            if d.x == 0.0 && d.y != 0.0 {
                Some((0, o.x))
            } else if d.y == 0.0 && d.x != 0.0 {
                Some((1, o.y))
            } else {
                None
            }
        }
        Curve2::Nurbs(n) => {
            let pts = n.points();
            let first = pts.first()?;
            (0..2).find_map(|axis| {
                let at = first.get(axis).copied()?;
                pts.iter()
                    .all(|q| q.get(axis).copied() == Some(at))
                    .then_some((axis, at))
            })
        }
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::Line2;
    use scx_num::vector2d::{Point2, Vec2};

    #[test]
    fn a_line_of_constant_u_or_v_is_an_iso_line_and_a_slanted_one_is_not() {
        let line = |o: (f64, f64), d: (f64, f64)| {
            Curve2::Line(Line2::new(Point2::new(o.0, o.1), Vec2::new(d.0, d.1)).unwrap())
        };
        assert_eq!(iso_of(&line((0.25, 3.0), (0.0, -2.0))), Some((0, 0.25)));
        assert_eq!(iso_of(&line((0.5, 1.0), (1.0, 0.0))), Some((1, 1.0)));
        assert_eq!(iso_of(&line((0.5, 1.0), (1.0, 1e-300))), None);
    }
}
