// Written for solidcorex. Apache-2.0.
//! PF1930 (pin #2349, `issue_2349_closed_angle`): the closed Turn. A teardrop prism's top rim
//! is one closed edge (the pin's one cubic (0, 0) (20, -10) (20, 10) (0, 0), here its two
//! halves joined into one wall) that meets itself at an angle at the tip. The pin rounds it:
//! the round meets itself on a mitre, as two rounds turning at a side edge do, 5 faces, its
//! side vertex where the rail on the wall crosses the wall's seam, at (0, 0, 10 - r) (the wall
//! is upright, so the rail is at the ball centre's height).
//!
//! scx refuses it in the plan (the closed chain turns at its vertex, `NotSmooth`). The route
//! found (PF1930): split the edge at its middle (the pin's `need_split`), so the corner is an
//! ordinary Turn of two edges, and read the rail's crossing of the wall's sharp seam with
//! itself (`leave::candidates_of` passes over an edge with both fins on one face).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude_joined};
use scx_num::budget::Stop;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The teardrop prism, 10 tall, and its top rim.
fn teardrop() -> (Brep, EdgeId) {
    let doc = Document::default();
    let q = |x: f64, y: f64| Point2::new(x, y);
    // the pin's one cubic, split at its middle by de Casteljau
    let spans = vec![
        Segment::Cubic {
            start: q(0.0, 0.0),
            c1: q(10.0, -5.0),
            c2: q(15.0, -2.5),
            end: q(15.0, 0.0),
        },
        Segment::Cubic {
            start: q(15.0, 0.0),
            c1: q(15.0, 2.5),
            c2: q(10.0, 5.0),
            end: q(0.0, 0.0),
        },
    ];
    let region = Region::new(spans, vec![], doc.resolution()).unwrap();
    let body = extrude_joined(
        &region,
        &[vec![false, true]],
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(10.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let rim = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.min()).z - 10.0).abs() < 1e-8
                    && (curve.point(interval.max()).z - 10.0).abs() < 1e-8
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    (body, rim)
}

#[test]
fn the_teardrop_is_one_wall_and_one_closed_rim() {
    let (body, rim) = teardrop();
    assert_eq!(body.faces().count(), 3);
    let e = body.edge(rim).unwrap();
    assert_eq!(e.start().id(), e.end().id());
}

#[test]
#[ignore = "PF1930: the closed Turn is refused in the plan (NotSmooth at the tip)"]
fn a_teardrop_rim_round_meets_itself_on_a_mitre() {
    let (body, rim) = teardrop();
    for r in [0.5, 1.0, 1.5] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = vec![BlendAsk {
            edges: vec![rim],
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }];
        let out = blend(&body, &asks, &mut cx).unwrap().done.body;
        let class = scx_check::check(&out, &mut cx, Scope::Import)
            .unwrap()
            .class;
        assert_eq!(class, Class::Solid, "r {r}");
        assert_eq!(out.faces().count(), 5, "r {r}");
        let side = Point3::new(0.0, 0.0, 10.0 - r);
        assert!(
            out.vertices().any(|v| (v.point() - side).length() <= 1e-9),
            "r {r}: no side vertex at the rail's crossing of the seam"
        );
    }
}
