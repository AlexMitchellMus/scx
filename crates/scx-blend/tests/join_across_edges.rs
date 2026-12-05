// Written for solidcorex. Apache-2.0.
//! A join with two edges between its blends on one side (the pin's `make_join_topology`
//! `RefusedAcrossEdges`, `fillet_corner/topology/join.rs`): a 20 x 10 x 10 box whose front
//! face is split by two lines from the middle of its top front edge to its bottom edge, so
//! the top front edge is two edges meeting at that point, and between them on the front two
//! edges (those lines) leave the vertex. Both halves rounded together take the whole edge's
//! round off, `(1 - pi/4) r^2` along 20: the pin builds that too (its refusal is not reached
//! on faces of one plane), and so does scx. Where the side pieces are a plane and a cylinder
//! tangent at the joint (a stadium's rim, its front wall split by a line from the tangent
//! vertex) the pin refuses with no room and no fit; scx builds Pappus's volume.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Line};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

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

fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in b.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn front(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| {
            f.bounding_box().is_some_and(|x| {
                x.contains_point(Point3::new(10.0, 0.0, 5.0), 1e-6) && x.y_length() < 1e-3
            })
        })
        .unwrap()
        .id()
}

/// `region` extruded 10 up, its front face (the plane `y = 0`) split by lines from `apex`
/// to each of `feet` on the bottom.
fn split_front(region: &Region, apex: Point3, feet: &[Point3]) -> Brep {
    let doc = Document::default();
    let b = made::extrude(
        region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
        &doc,
    )
    .unwrap()
    .body;
    let cuts: Vec<scx_boolean::Cut> = feet
        .iter()
        .map(|&foot| {
            let line = Line::through(apex, foot).unwrap();
            scx_boolean::Cut::over(Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap())
        })
        .collect();
    let f = front(&b);
    with_cx(|cx| scx_boolean::imprint_curves(&b, f, &cuts, cx))
        .unwrap()
        .done
        .body
}

/// The box with its front face split by the two lines.
fn split_box() -> Brep {
    let c = [(0.0, 0.0), (20.0, 0.0), (20.0, 10.0), (0.0, 10.0)].map(|(x, y)| Point2::new(x, y));
    let rect = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(rect, vec![], Document::default().resolution()).unwrap();
    let feet = [7.0, 13.0].map(|x| Point3::new(x, 0.0, 0.0));
    split_front(&region, Point3::new(10.0, 0.0, 10.0), &feet)
}

/// A stadium plate 10 thick (straights `y = 0` and `y = 20` over `0 <= x <= 20`, half
/// discs R 10 about `(0, 10)` and `(20, 10)`), its front wall split by a line from the
/// tangent vertex `(20, 0, 10)` down to `(17, 0, 0)`: at that vertex the front wall's two
/// pieces and the half cylinder meet, two edges between the front top edge and the arc on
/// the wall side.
fn split_stadium() -> Brep {
    let q = |x: f64, y: f64| Point2::new(x, y);
    let outline = vec![
        Segment::line(q(0.0, 0.0), q(20.0, 0.0)),
        Segment::arc(q(20.0, 10.0), q(20.0, 0.0), q(20.0, 20.0), Sense::Forward),
        Segment::line(q(20.0, 20.0), q(0.0, 20.0)),
        Segment::arc(q(0.0, 10.0), q(0.0, 20.0), q(0.0, 0.0), Sense::Forward),
    ];
    let region = Region::new(outline, vec![], Document::default().resolution()).unwrap();
    split_front(
        &region,
        Point3::new(20.0, 0.0, 10.0),
        &[Point3::new(17.0, 0.0, 0.0)],
    )
}

#[test]
fn a_join_with_two_edges_between_on_one_side_takes_the_whole_edges_round() {
    let b = split_box();
    assert_eq!(b.faces().count(), 8);
    let halves = vec![
        edge_at(&b, Point3::new(5.0, 0.0, 10.0)),
        edge_at(&b, Point3::new(15.0, 0.0, 10.0)),
    ];
    for r in [0.5, 2.0] {
        let asks = [BlendAsk {
            edges: halves.clone(),
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }];
        let got = with_cx(|cx| blend(&b, &asks, cx));
        let out = got.unwrap().done.body;
        let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
        assert_eq!(report.class, Class::Solid, "{report:?}");
        let want = 2000.0 - (1.0 - FRAC_PI_4) * r * r * 20.0;
        let v = vol(&out);
        assert!((v - want).abs() <= 1e-9 * want, "r {r}: {v} vs {want}");
    }
}

/// The stadium's top rim rounded r 2 whole, the join at the tangent vertex having two edges
/// between on the wall side. The pin refuses it there (`RefusedAcrossEdges`, no room, no fit
/// named). scx builds it, and the volume is Pappus's: the plate less the round's corner
/// piece `A = (1 - pi/4) r^2` along the two straights and swept round the two half discs at
/// its centroid's radius `R - x`, `x = r^3 (5/6 - pi/4) / A` in from the rim.
#[test]
fn a_rim_round_across_two_edges_at_a_tangent_vertex_is_pappus() {
    let b = split_stadium();
    let rim: Vec<EdgeId> = [(10.0, 0.0), (30.0, 10.0), (10.0, 20.0), (-10.0, 10.0)]
        .into_iter()
        .map(|(x, y)| edge_at(&b, Point3::new(x, y, 10.0)))
        .collect();
    let r = 2.0;
    let asks = [BlendAsk {
        edges: rim,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    let got = with_cx(|cx| blend(&b, &asks, cx));
    let out = got.unwrap().done.body;
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    let a = (1.0 - FRAC_PI_4) * r * r;
    let x = r * r * r * (5.0 / 6.0 - FRAC_PI_4) / a;
    let want = 4000.0 + 1000.0 * PI - 40.0 * a - 2.0 * PI * (10.0 - x) * a;
    let v = vol(&out);
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
}
