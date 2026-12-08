// Written for solidcorex. Apache-2.0.
//! The pin's #26028 (#26014), `a_tangent_chain_round_beside_wide_faces_builds`: two six-sided
//! outlines with rounded corners, one in the front plane (x, -z) and one in the side plane
//! (y, z), each extruded 120 symmetric and intersected. A 2 mm round on the tangent chain of
//! the corner edge at (30.6, 21.2, 85) builds: the faces beside the chain are far wider than
//! 2 mm. In the pin the ball's contact on a short edge of the chain lay a hair past the smooth
//! edge of an r 12 round, so the roll-over onto the face beyond was proposed and then refused
//! (the pin's `contact_at`).
//!
//! The pin test's bound: the round takes `r^2 (cot(a / 2) - (pi - a) / 2)` per unit length
//! where its faces meet at the angle `a`, which is within 3.3 degrees of a right angle here:
//! 0.749 to 0.982 mm^2 per mm at r 2. The lower bound is less 10 % for the chain's bends.
//!
//! In scx (row PF1929) both faces of the chain's link below the r 12 rounds end at smooth
//! seams at the vertex where the next link, on both r 12 rounds, starts: the front's plane
//! runs on into its r 12 round, the side's plane into its own. Each rail crosses its seam
//! before that join, the front's first: the roll-on is chained, one piece on the front's
//! round and the side's plane to the side's crossing, then one on both rounds to the join
//! (`trace::roll_on::chained` across both seams). The pin instead traces the link on its
//! faces' surfaces past the seams (#26028); its result has one face per link (pin probe at
//! 303f928276: 26 faces, removed 114.0452454863 along 139.4146606376).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::{closest_to_point, tangent_edge_chain};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, edge_length, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The closed outline through `corners` (in order), each corner `i` of `rounds` rounded by an
/// arc of its radius tangent to both sides, as a sketch's corner fillet makes it (the pin
/// test's `rounded_outline`): the arc's ends lie `r / tan(a / 2)` from the corner along each
/// side, its centre `r / sin(a / 2)` from the corner on the bisector.
fn rounded_outline(corners: &[[f64; 2]], rounds: &[(usize, f64)]) -> Vec<Segment> {
    let n = corners.len();
    let at = |i: usize| Point2::new(corners[i % n][0], corners[i % n][1]);
    let unit = |a: Point2, b: Point2| {
        let (dx, dy) = (b.x - a.x, b.y - a.y);
        let l = fmath::hypot(dx, dy);
        (dx / l, dy / l)
    };
    // each corner's arc ends (before, after) and the arc, or the corner itself twice
    let ends: Vec<(Point2, Point2, Option<Segment>)> = (0..n)
        .map(|i| {
            let p = at(i);
            let Some(&(_, r)) = rounds.iter().find(|&&(c, _)| c == i) else {
                return (p, p, None);
            };
            let (ax, ay) = unit(p, at(i + n - 1));
            let (bx, by) = unit(p, at(i + 1));
            let half = 0.5 * fmath::acos((ax * bx + ay * by).clamp(-1.0, 1.0));
            let t = r / fmath::tan(half);
            let (mx, my) = unit(Point2::new(0.0, 0.0), Point2::new(ax + bx, ay + by));
            let s = r / fmath::sin(half);
            let c = Point2::new(p.x + mx * s, p.y + my * s);
            let t0 = Point2::new(p.x + ax * t, p.y + ay * t);
            let t1 = Point2::new(p.x + bx * t, p.y + by * t);
            let start = fmath::atan2(t0.y - c.y, t0.x - c.x);
            let end = fmath::atan2(t1.y - c.y, t1.x - c.x);
            let mut sweep = end - start;
            if sweep > PI {
                sweep -= 2.0 * PI;
            } else if sweep < -PI {
                sweep += 2.0 * PI;
            }
            let sense = if sweep > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            (t0, t1, Some(Segment::arc(c, t0, t1, sense)))
        })
        .collect();
    let mut segs = Vec::new();
    for i in 0..n {
        let (_, out, _) = ends[i];
        let (into, _, arc) = ends[(i + 1) % n];
        segs.push(Segment::line(out, into));
        if let Some(arc) = arc {
            segs.push(arc);
        }
    }
    segs
}

/// `segs` in the frame at `origin` with normal `z` and x axis `x`, extruded 120 along `z`.
fn extruded(segs: Vec<Segment>, origin: Point3, z: Vec3, x: Vec3) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(origin, z, x).unwrap();
    made::extrude(&region, &frame, Span::new(mm(0.0), mm(120.0)), &doc)
        .unwrap()
        .body
}

/// The edge of `b` nearest `p`, within 0.5 (the issue's pick, a little off the edge).
fn edge_near(b: &Brep, p: [f64; 3]) -> EdgeId {
    let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let at = Point3::new(p[0], p[1], p[2]);
    let near = closest_to_point(b, &[], &edges, at, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    assert!(near.distance.mm() < 0.5, "{p:?}: {near:?}");
    match near.member {
        scx_brep::Entity::Edge(e) => e,
        other => panic!("{p:?}: {other:?}"),
    }
}

#[test]
fn a_tangent_chain_round_beside_wide_faces_builds() {
    // the front plane: (x, -z), normal +y; the side plane: (y, z), normal +x
    let front = extruded(
        rounded_outline(
            &[
                [34.0, 12.0],
                [39.0, -6.0],
                [32.0, -42.0],
                [29.0, -125.0],
                [47.0, -229.0],
                [-34.0, 12.0],
            ],
            &[(1, 12.0), (2, 80.0)],
        ),
        Point3::new(0.0, -60.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let side = extruded(
        rounded_outline(
            &[
                [-27.0, -12.0],
                [22.5, 125.0],
                [21.0, 85.0],
                [24.0, 42.0],
                [31.0, 6.0],
                [27.0, -12.0],
            ],
            &[(2, 100.0), (3, 60.0), (4, 12.0)],
        ),
        Point3::new(-60.0, 0.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    );
    let body = with_cx(|cx| boolean(&front, &side, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    let before = vol(&body);
    let pick = edge_near(&body, [30.6, 21.2, 85.0]);
    let chain = tangent_edge_chain(
        &body,
        &[pick],
        &[],
        scx_bodyq::ChainAngles::one(2.0 * PI / 180.0),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert!(chain.undecided.is_empty(), "{:?}", chain.undecided);
    let length: f64 = chain
        .edges
        .iter()
        .map(|&e| {
            edge_length(
                body.edge(e).unwrap(),
                RelAccuracy::new(1e-9).unwrap(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum();
    let ask = BlendAsk {
        edges: chain.edges.clone(),
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    let made = with_cx(|cx| blend(&body, &[ask], cx))
        .unwrap_or_else(|e| panic!("the 2 mm round on the chain {:?}: {e:?}", chain.edges))
        .done
        .body;
    let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap().class);
    assert_eq!(class, Class::Solid);
    let removed = before - vol(&made);
    assert!(
        0.9 * 0.749 * length < removed && removed < 0.982 * length,
        "removed {removed} along {length} ({} edges)",
        chain.edges.len()
    );
    // the pin's removed volume (probe at 303f928276); scx's pieces are the exact ball across
    // both seams, the pin's the link's own faces' surfaces past them
    assert!((removed - PIN_REMOVED).abs() < 1e-6, "removed {removed}");
}

/// The pin's removed volume, 114.0452454863 (its volumes to 1e-9 relative).
const PIN_REMOVED: f64 = 114.045_245_486_3;
