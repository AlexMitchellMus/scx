// Written for solidcorex. Apache-2.0.
//! The tight corner's room proof (row `PF102`, `tight::on_face`) reads a rail end that lies on
//! the edge of its wall as on the wall: the walls' contacts put it there, a rounding outside
//! the wall's loops in uv. A 45-degree kite whose upright is rounded at 0.5, then its two top
//! edges and the upright's arc at 2, bridges the arc; it refused `TooTight` while that end read
//! as off the wall.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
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

fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }
}

/// The line edge of `body` through `q`.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    body.edges()
        .find(|e| {
            let [a, b] = e.ends().map(|v| body.vertex(v).unwrap().point());
            let (ab, aq) = (b - a, q - a);
            let s = aq.dot(ab) / ab.dot(ab);
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            ) && (0.0..=1.0).contains(&s)
                && (aq - ab * s).length() < 1e-6
        })
        .unwrap()
        .id()
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[test]
fn a_rail_end_on_its_wall_s_edge_is_on_the_wall() {
    let doc = Document::default();
    let (l, h) = (40.0_f64, 10.0_f64);
    let t = 22.5_f64.to_radians();
    let (ct, st) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
    let pts = [
        [0.0, 0.0],
        [l * ct, -l * st],
        [l / ct, 0.0],
        [l * ct, l * st],
    ];
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(h));
    let kite = made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body;
    let upright = edge_at(&kite, Point3::new(0.0, 0.0, 0.5 * h));
    let one = with_cx(|cx| blend(&kite, &[ask(vec![upright], 0.5)], cx))
        .unwrap()
        .done
        .body;
    let arc = one
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve {
                curve: Curve::Circle(_),
                interval,
            } => {
                let EdgeShape::Curve { curve, .. } = e.shape() else {
                    return false;
                };
                (curve.point(interval.mid()).z - h).abs() < 1e-9
            }
            _ => false,
        })
        .unwrap()
        .id();
    let top = [
        edge_at(&one, Point3::new(0.5 * l * ct, -0.5 * l * st, h)),
        edge_at(&one, Point3::new(0.5 * l * ct, 0.5 * l * st, h)),
    ];
    let out = with_cx(|cx| blend(&one, &[ask(vec![top[0], arc, top[1]], 2.0)], cx))
        .unwrap()
        .done
        .body;
    with_cx(|cx| {
        let r = scx_check::check(&out, cx, Scope::Full).unwrap();
        assert_eq!(r.class, Class::Solid);
        assert!(r.list.is_empty(), "{:?}", r.list);
    });
    // the tight corner's body: the pin's [10, 21, 13] (curve edges)
    let curves = out
        .edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Curve { .. }))
        .count();
    assert_eq!(
        [out.faces().count(), curves, out.vertices().count()],
        [10, 21, 13]
    );
    assert!(vol(&out) < vol(&one));
}
