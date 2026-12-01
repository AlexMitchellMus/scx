// Written for solidcorex. Apache-2.0.
//! Blends of both convexities whose rails cross before their corner (research 80
//! "`BL35j` as built"), refused by that cause.
//!
//! The tangent peg: a bar 40 × 16 × 10 joined with a cylinder `R = 8` about `(40, 8)`,
//! 20 high, so the bar's front face `y = 0` runs tangent into the cylinder along `x = 40`.
//! The front top edge (convex) and the concave arc where the bar's top meets the cylinder
//! both leave `V = (40, 0, 10)` along `-x`: the top closes to a cusp at `V`, and blends of
//! size `d` on the two edges have rails on the top, `y = d` and the circle of radius `8 + d`,
//! that cross at `X = (40 - sqrt(32 d), d, 10)`, before `V`. That corner is refused as
//! [`InsertError::RailsCross`] naming both edges, for chamfers and rounds alike.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::Stop;
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn extrude(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

/// The tangent peg.
fn peg() -> Brep {
    let c = [q(0.0, 0.0), q(40.0, 0.0), q(40.0, 16.0), q(0.0, 16.0)];
    let bar = extrude(
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect(),
        0.0,
        10.0,
    );
    let cyl = extrude(
        vec![Segment::circle(q(40.0, 8.0), 8.0, Sense::Forward)],
        0.0,
        20.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&bar, &cyl, BooleanOp::Union, &mut cx).unwrap().body
}

/// The edge whose curve passes nearest `at` at its middle.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - at).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {at:?}");
    best.1.unwrap()
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
}

#[test]
fn the_peg_s_front_edge_and_concave_arc_together_are_refused_as_crossing_rails() {
    let body = peg();
    let front = edge_at(&body, Point3::new(20.0, 0.0, 10.0));
    let arc = edge_at(&body, Point3::new(32.0, 8.0, 10.0));
    let asks = |size: Size, section: Section| {
        [BlendAsk {
            edges: vec![front, arc],
            size,
            section,
        }]
    };
    for (size, section) in [
        (Size::Radius(mm(2.0)), Section::Circle),
        (Size::Radius(mm(5.0)), Section::Circle),
        (
            Size::Chamfer(scx_blend::Chamfer::Equal(mm(2.0))),
            Section::Chord,
        ),
    ] {
        let err = run(&body, &asks(size, section)).unwrap_err();
        let InsertError::RailsCross { edges, .. } = err.clone() else {
            panic!("{section:?}: {err:?}");
        };
        assert!(edges == [front, arc] || edges == [arc, front], "{edges:?}");
        assert_eq!(err.name(), "blend_rails_cross");
        assert_eq!(err.kind(), ErrorKind::Unsupported);
        assert_eq!(err.row(), None);
    }
}
