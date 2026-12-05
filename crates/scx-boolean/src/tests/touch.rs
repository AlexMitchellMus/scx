// Written for solidcorex. Apache-2.0.
//! PF1229: a tangent hit of two edges inside the stretch along which they are within
//! coincidence of each other, where that stretch reaches an end vertex of one of them that the
//! other edge already touches, is that vertex's touch: one merged point, not two (the tangent
//! form of the pin's one proto vertex per crossing, #17595). Stage 3 alone, on contacts set by
//! hand on blocks: `a`'s bottom front edge runs along x through `b`'s corner at x = 0.5, and
//! `b`'s bottom front edge runs on along it from there.

use scx_brep::{Brep, EdgeId, EdgeShape, VertexId};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;

use super::{cuboid, pt};
use crate::contact::{Contact, Member, On, Touched};
use crate::geom::{Operands, Side};
use crate::points::merge;

/// The edge of `body` whose two ends are `p` and `q`, either way.
fn edge_between(body: &Brep, p: Point3, q: Point3) -> EdgeId {
    body.edges()
        .find(|e| {
            let [s, t] = e.ends().map(|v| body.vertex(v).unwrap().point());
            (s == p && t == q) || (s == q && t == p)
        })
        .unwrap()
        .id()
}

fn vertex_at(body: &Brep, p: Point3) -> VertexId {
    body.vertices().find(|v| v.point() == p).unwrap().id()
}

/// The parameter of `p` on edge `e` of `body`.
fn t_on(body: &Brep, e: EdgeId, p: Point3) -> f64 {
    let EdgeShape::Curve { curve, .. } = body.edge(e).unwrap().shape() else {
        panic!("a block's edge has a curve");
    };
    curve.invert(p, None).unwrap().foot().at
}

fn contact(a: (On, Point3), b: (On, Point3), reach: f64, tangent: bool) -> Contact {
    Contact {
        members: [
            Member {
                on: a.0,
                point: a.1,
            },
            Member {
                on: b.0,
                point: b.1,
            },
        ],
        reach,
        tangent,
        sampled: [None, None],
    }
}

/// The points merged from `b`'s corner touching `a`'s edge and a hit of the two edges `far`
/// along x from the corner, `tangent` or not, with `a` `a_hi` long in x.
fn merged(far: f64, tangent: bool, a_hi: f64) -> Vec<(Option<(Side, VertexId)>, Point3)> {
    let doc = scx_brep::Document::default();
    let r = doc.resolution().zone().mm();
    let a = cuboid([0.0; 3], [a_hi, 1.0, 1.0], doc);
    let b = cuboid([0.5, 0.0, 0.0], [2.0, 1.0, 1.0], doc);
    let corner = pt([0.5, 0.0, 0.0]);
    let hit = pt([0.5 + far * r, 0.0, 0.0]);
    let ea = edge_between(&a, pt([0.0; 3]), pt([a_hi, 0.0, 0.0]));
    let gb = edge_between(&b, corner, pt([2.0, 0.0, 0.0]));
    let vb = vertex_at(&b, corner);
    let on_a = |p: Point3| {
        (
            On::Edge {
                edge: ea,
                t: t_on(&a, ea, p),
            },
            p,
        )
    };
    let contacts = [
        contact(on_a(corner), (On::Vertex(vb), corner), r, false),
        contact(
            on_a(hit),
            (
                On::Edge {
                    edge: gb,
                    t: t_on(&b, gb, hit),
                },
                hit,
            ),
            r,
            tangent,
        ),
    ];
    let ops = Operands { a: &a, b: &b };
    let points = merge(
        ops,
        &Touched::default(),
        &contacts,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let mut seen: Vec<_> = points.iter().map(|p| (p.anchor, p.at)).collect();
    seen.sort_by(|p, q| p.1.x.total_cmp(&q.1.x));
    seen
}

/// The tangent hit 8.7 resolutions along the shared stretch (as the cone-wall round's cap
/// arc against the body's bottom edge, 8.66e-5 from the corner): one point, `b`'s corner.
#[test]
fn a_tangent_hit_in_the_stretch_to_a_touched_corner_is_that_touch() {
    let doc = scx_brep::Document::default();
    let b = cuboid([0.5, 0.0, 0.0], [2.0, 1.0, 1.0], doc);
    let vb = vertex_at(&b, pt([0.5, 0.0, 0.0]));
    assert_eq!(
        merged(8.7, true, 1.0),
        vec![(Some((Side::B, vb)), pt([0.5, 0.0, 0.0]))]
    );
}

/// A hit that is not tangent is a crossing placed by its own solve: it stays its own point.
#[test]
fn a_crossing_hit_beside_a_touched_corner_stays_its_own_point() {
    assert_eq!(merged(8.7, false, 1.0).len(), 2);
}

/// `a`'s edge ending 4 resolutions past the corner: the stretch of `b`'s edge from the corner
/// to the hit 8.7 resolutions along leaves `a`'s edge past its end, so it is not proved within
/// the reach and the two stay apart.
#[test]
fn a_tangent_hit_past_the_shared_stretch_stays_its_own_point() {
    let r = scx_brep::Document::default().resolution().zone().mm();
    assert_eq!(merged(8.7, true, 0.5 + 4.0 * r).len(), 2);
}
