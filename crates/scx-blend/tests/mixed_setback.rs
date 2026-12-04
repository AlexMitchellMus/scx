// Written for solidcorex. Apache-2.0.
//! A corner of both convexities set back (PF901 group 16). The body is a step, a 30 x 20 x 10
//! box with a 15 x 20 x 10 box on it at `x` in `[0, 15]`; at `V = (15, 0, 10)` two convex edges
//! (along x and up) and the concave one (along y) meet, and the front face has a reflex angle.
//!
//! **Circles of two sizes on the two convex edges**, the concave one sharp: the front face's
//! rails end past the sharp edges' lines, on the face.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Blended, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The step: its outline in x and z, extruded along y.
fn step() -> Brep {
    let q = [
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 10.0],
        [15.0, 10.0],
        [15.0, 20.0],
        [0.0, 20.0],
    ]
    .map(|[x, z]| Point2::new(x, z));
    let doc = Document::default();
    let sides = (0..6).map(|i| Segment::line(q[i], q[(i + 1) % 6]));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    // the frame's y is the world's z, its z the world's -y
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    let span = Span::new(mm(-20.0), mm(0.0));
    made::extrude(&region, &frame.unwrap(), span, &doc)
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let at = |e: &EdgeId| match body.edge(*e).unwrap().shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - q).length() < 1e-9,
        EdgeShape::Collapsed => false,
    };
    body.edges().map(scx_brep::Edge::id).find(at).unwrap()
}

/// The corner's edges: along x (convex), along y (concave) and up (convex).
fn corner(body: &Brep) -> [EdgeId; 3] {
    [p(22.5, 0.0, 10.0), p(15.0, 10.0, 10.0), p(15.0, 0.0, 15.0)].map(|q| edge_at(body, q))
}

fn ask(edge: EdgeId, r: f64, section: Section) -> BlendAsk {
    BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(r)),
        section,
    }
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, &BlendOptions::default(), &mut cx)
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let mut budget = Budget::unlimited();
    volume(b, accuracy, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

#[test]
fn unequal_rounds_beside_a_reflex_angle_end_on_the_face() {
    let body = step();
    let [x, _, z] = corner(&body);
    for r in [[2.0, 1.0], [1.0, 2.0]] {
        let asks = [ask(x, r[0], Section::Circle), ask(z, r[1], Section::Circle)];
        let got = run(&body, &asks).unwrap();
        let b = &got.done.body;
        sound(b);
        assert_eq!((b.faces().len(), got.fills.len()), (14, 1));
        // the rounds' own ends: each rail of the front face lies `r` inside it, so below the
        // lower box's top (the x round) and inside the upper box's side (the upright one)
        let ends: Vec<Point3> = b.vertices().map(scx_brep::Vertex::point).collect();
        let on = |q: &&Point3| q.y.abs() < 1e-9 && q.x > 1.0 && q.x < 29.0;
        let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
        let low = ends
            .iter()
            .filter(on)
            .find(|q| near(q.z, 10.0 - r[0]) && q.x > 15.0);
        let up = ends
            .iter()
            .filter(on)
            .find(|q| near(q.x, 15.0 - r[1]) && q.z > 10.0);
        let (low, up) = (low.unwrap(), up.unwrap());
        // the fill takes away more than nothing and less than the rounds run on to the corner
        let cut = 1.0 - core::f64::consts::FRAC_PI_4;
        let area = r.map(|r| r * r * cut);
        let gone = 9000.0 - vol(b);
        let least = area[0] * (30.0 - low.x) + area[1] * (20.0 - up.z);
        let most = area[0] * 15.0 + area[1] * 10.0;
        assert!(least < gone && gone < most, "{gone} of {least} to {most}");
    }
}
