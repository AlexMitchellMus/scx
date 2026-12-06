// Written for solidcorex. Apache-2.0.
//! A round along a straight edge past a face it is wider than, where a support is a wall
//! no closed form takes (PF1302, the pin's `create_cliff_roll_over_side_fg` on a side face
//! of any surface, continued past its face): the wall of an extruded cubic.
//!
//! The plate: the profile (0, 0) -> (10, 0) -> (10, w) -> cubic to (0, 6) -> (0, 0),
//! extruded 3 along z. The upright edge at (10, w) lies between the plane x = 10 (a strip
//! `w` wide) and the cubic's wall. A round there wider than the strip runs off it.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The plate with the strip `w` wide, and its upright edge at (10, w).
fn plate(doc: Document, w: f64) -> (Brep, EdgeId) {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, w)),
        Segment::Cubic {
            start: p(10.0, w),
            c1: p(7.0, 3.0),
            c2: p(3.0, 6.0),
            end: p(0.0, 6.0),
        },
        Segment::line(p(0.0, 6.0), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = extrude(
        &region,
        &Frame::WORLD,
        Span::new(Length::from_mm(0.0), Length::from_mm(3.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let q = Point3::new(10.0, w, 1.5);
    let edge = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - q).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    (body, edge)
}

fn round(doc: Document, body: &Brep, edge: EdgeId, r: f64) -> Result<Brep, InsertError> {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    blend(body, &[ask], &mut cx).map(|d| d.done.body)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The plate's volume less the corner the round takes, 3 times the area between the corner,
/// the arc and the plate's edges (quadrature over the cubic, 2e5 steps, good to about 1e-9).
const TRUTH: [(f64, f64); 3] = [
    (0.5, 118.801_743_189_058_34),
    (1.5, 118.575_560_577_371_25),
    (2.0, 118.379_448_535_245_86),
];

fn built(doc: Document, b: &Brep) -> (Class, f64) {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let c = scx_check::check(b, &mut cx, Scope::Import).unwrap().class;
    (c, volume(b))
}

/// Rounds that stay on the strip, or touch past it only where the plane is continued, build
/// and take the corner's true volume.
#[test]
fn a_round_on_a_traced_wall_takes_the_true_corner() {
    let doc = Document::default();
    for &(r, truth) in &TRUTH[..2] {
        let (body, edge) = plate(doc, 0.8);
        let b = round(doc, &body, edge, r).unwrap();
        let (c, v) = built(doc, &b);
        assert_eq!(c, Class::Solid, "r {r}");
        assert!((v - truth).abs() < 1e-6, "r {r}: {v} against {truth}");
    }
}

/// A round wider than the strip rolls past it onto the plane continued; on the traced wall the
/// region is written (the support continued, pcurves fitted) but the Boolean takes no NURBS
/// face against an edge yet, so it is refused by name, not as a wall of the wrong kind.
#[test]
fn a_round_past_the_strip_on_a_traced_wall_is_refused_by_name() {
    let doc = Document::default();
    let (body, edge) = plate(doc, 0.8);
    match round(doc, &body, edge, TRUTH[2].0) {
        Err(InsertError::Unrolled {
            why: scx_blend::RollWhy::TracedWall { .. },
            ..
        }) => {}
        Ok(b) => {
            let (c, v) = built(doc, &b);
            assert_eq!(c, Class::Solid);
            assert!((v - TRUTH[2].1).abs() < 1e-6, "{v} against {}", TRUTH[2].1);
        }
        Err(e) => panic!("{e:?}"),
    }
}
