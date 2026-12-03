// Written for solidcorex. Apache-2.0.
//! A round whose certified march its box test holds far under the rails' own steps (row
//! `BB1b`). A disc turned about z, its crown the cap of a sphere of radius 800 centred on the
//! axis far below, carries an obround vane 4 wide; the vane's foot, where it meets the crown,
//! is rounded 2. The station system's interval evaluation on the sphere overestimates by its
//! far centre, so the certified march's first step on the vane's flat side is held about 570
//! times under the step the rails' own shape asks, and the march would take about 66,000
//! knots in one attempt (16,000 on each flat side) where the pin's sampled trace
//! (`blend::fillet_solver`) takes under a hundred. The trace is the pin's, recorded as
//! `Owed::TraceContraction`, and the blend ends within a budget the certified march alone
//! would spend: built, or refused by name, never out of budget (main's certified march
//! spends it in the plan: `Plan(Exhausted)`).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_blend::{BlendAsk, BlendOptions, InsertError, PlanError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{Span, Turn, extrude, revolve};
use scx_num::budget::Stop;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn region(outer: Vec<Segment>) -> Region {
    Region::new(outer, vec![], Document::default().resolution()).unwrap()
}

/// The crowned disc with the vane joined to it.
fn vane_on_crown() -> Brep {
    let doc = Document::default();
    let zc = 3.0 - 100.0 * 63.0_f64.sqrt();
    let section = region(vec![
        Segment::line(pt(0.0, 0.0), pt(100.0, 0.0)),
        Segment::line(pt(100.0, 0.0), pt(100.0, 3.0)),
        Segment::arc(
            pt(0.0, zc),
            pt(100.0, 3.0),
            pt(0.0, zc + 800.0),
            Sense::Forward,
        ),
        Segment::line(pt(0.0, zc + 800.0), pt(0.0, 0.0)),
    ]);
    let xz = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let disc = revolve(&section, &xz, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let fwd = Sense::Forward;
    let obround = region(vec![
        Segment::line(pt(22.0, -2.0), pt(88.0, -2.0)),
        Segment::arc(pt(88.0, 0.0), pt(88.0, -2.0), pt(88.0, 2.0), fwd),
        Segment::line(pt(88.0, 2.0), pt(22.0, 2.0)),
        Segment::arc(pt(22.0, 0.0), pt(22.0, 2.0), pt(22.0, -2.0), fwd),
    ]);
    let vane = extrude(
        &obround,
        &Frame::WORLD,
        Span::new(mm(1.0), mm(31.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&disc, &vane, BooleanOp::Union, &mut cx)
        .unwrap()
        .body
}

/// The edges of the vane's foot: 2 from its segment, between the crown and its top.
fn foot(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..5).all(|k| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0;
                let p = curve.point(t);
                let x = p.x.clamp(22.0, 88.0);
                (scx_num::fmath::hypot(p.x - x, p.y) - 2.0).abs() < 1e-6 && p.z > 3.0 && p.z < 30.0
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

#[test]
fn a_vane_foot_on_a_far_centred_crown_ends_within_the_budget() {
    let body = vane_on_crown();
    let edges = foot(&body);
    assert_eq!(
        edges.len(),
        6,
        "the foot: two flat sides, four quarter ends"
    );
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    }];
    let doc = Document::default();
    // the certified march alone spends about 66,000 units in the first attempt
    let settings = Settings::new().with_budget(BUDGET);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    match blend_with(&body, &asks, &BlendOptions::default(), &mut cx) {
        Ok(done) => assert!(done.done.body.faces().len() > body.faces().len()),
        Err(
            e @ (InsertError::Exhausted(_)
            | InsertError::Stopped
            | InsertError::Plan(PlanError::Exhausted(_) | PlanError::Stopped)),
        ) => {
            panic!("the trace spent the budget: {e:?}")
        }
        Err(_) => {}
    }
}

/// The work the blend may spend: under the certified march's first attempt alone.
const BUDGET: u64 = 50_000;
