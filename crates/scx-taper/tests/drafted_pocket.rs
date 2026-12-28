// Written for solidcorex. Apache-2.0.
//! The edges of pockets with drafted walls (row PF10146): which way each turns along its whole
//! length, as `scx_bodyq::convex_along` reads it from the walls' own definition. A pocket's mouth
//! is convex and its floor concave at every lean, and the seams of a smooth wall are tangent.
#![allow(clippy::unwrap_used, clippy::panic)]

use scx_bodyq::{ConvexAlong, convex_along};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_taper::{Corner, Span, Taper, extrude};

/// The floor's height and the top's.
const FLOOR: f64 = 4.0;
const TOP: f64 = 8.0;

fn raised(outer: Vec<Segment>, from: f64, to: f64, degrees: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
    let frame = Frame::new(Point3::new(0.0, 0.0, from), Vec3::Z, Vec3::X).unwrap();
    extrude(
        &region,
        &frame,
        Span::new(Length::ZERO, Length::from_mm(to - from)),
        Taper::new(degrees.to_radians(), Corner::Extend),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The ellipse of semi-axes 6 and 4 in its quarters.
fn ellipse() -> Vec<Segment> {
    let p = Point2::new;
    let ends = [p(6.0, 0.0), p(0.0, 4.0), p(-6.0, 0.0), p(0.0, -4.0)];
    let to = ends.iter().cycle().skip(1);
    (ends.iter().zip(to))
        .map(|(&a, &b)| {
            Segment::ellipse(
                p(0.0, 0.0),
                Vec2::new(6.0, 0.0),
                4.0 / 6.0,
                [a, b],
                Sense::Forward,
            )
        })
        .collect()
}

/// A closed cubic about the origin whose spans meet with one tangent.
fn cubic() -> Vec<Segment> {
    let p = Point2::new;
    let ends = [p(6.0, 0.0), p(0.0, 5.0), p(-7.0, 0.0), p(0.0, -4.0)];
    let ways = [
        Vec2::new(0.0, 3.0),
        Vec2::new(-3.0, 0.0),
        Vec2::new(0.0, -3.0),
        Vec2::new(3.0, 0.0),
    ];
    let all = ends.iter().zip(&ways);
    (all.clone().zip(all.cycle().skip(1)))
        .map(|((&a, &from), (&b, &to))| Segment::cubic(a, a + from, b - to, b))
        .collect()
}

#[test]
fn a_drafted_pocket_is_convex_at_its_mouth_and_concave_at_its_floor() {
    let square = [(-20.0, -20.0), (20.0, -20.0), (20.0, 20.0), (-20.0, 20.0)];
    let square = square.map(|(x, y)| Point2::new(x, y));
    let sides = square.iter().zip(square.iter().cycle().skip(1));
    let block = raised(
        sides.map(|(&a, &b)| Segment::line(a, b)).collect(),
        0.0,
        TOP,
        0.0,
    );
    for (name, outer) in [("ellipse", ellipse()), ("cubic", cubic())] {
        for degrees in [-20.0, -3.0, 3.0, 12.0] {
            let tool = raised(outer.clone(), FLOOR, TOP + 2.0, degrees);
            let doc = Document::default();
            let mut op = PlainCx::new();
            let body = boolean(&block, &tool, BooleanOp::Subtract, &mut op.cx(&doc))
                .unwrap()
                .body;
            let mut count = [0; 3];
            for e in body.edges() {
                let [a, b] = e.ends().map(|v| body.vertex(v).unwrap().point());
                if a.x.abs().max(a.y.abs()) > 15.0 {
                    continue;
                }
                let at = |z: f64| (a.z - z).abs() < 1e-6 && (b.z - z).abs() < 1e-6;
                let (i, want) = if at(TOP) {
                    (0, ConvexAlong::Convex)
                } else if at(FLOOR) {
                    (1, ConvexAlong::Concave)
                } else {
                    (2, ConvexAlong::Tangent)
                };
                let got = convex_along(&body, e.id(), 1e-4, &mut Budget::unlimited(), &Stop::new());
                assert_eq!(got.unwrap(), want, "{name} at {degrees}: {a:?} to {b:?}");
                if let Some(n) = count.get_mut(i) {
                    *n += 1;
                }
            }
            assert_eq!(count, [4, 4, 4], "{name} at {degrees}");
        }
    }
}
