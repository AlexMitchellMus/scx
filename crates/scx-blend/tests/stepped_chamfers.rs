// Written for solidcorex. Apache-2.0.
//! Row `PF528`: two chamfers that share no support turn over one cylinder, on the part of the
//! pin's #23831 (`23831-chamfer-chain-folds-onto-a-step-over-a-cove`), made here.
//!
//! The part is a block 28 wide with a block 20 wide on it, one cove of radius 5 running up the
//! front of both, and a slope at 45 degrees, 4 high, filling the corner of the step. The step's slope meets
//! the cove at a vertex of four edges, so a chamfer of the front's edge down the wide block
//! and one up the slope share no support there: each is between one side of the cove and a
//! plane of its own.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// Where the slope of the step meets the cove.
const TURN: Point3 = Point3::new(-4.993_595_976_083_25, 29.0, 14.0);

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn extruded(segs: Vec<Segment>, half: f64) -> Brep {
    extruded_on(&Frame::WORLD, segs, half)
}

fn extruded_on(frame: &Frame, segs: Vec<Segment>, half: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(-half), Length::from_mm(half));
    made::extrude(&region, frame, span, &doc).unwrap().body
}

/// The edge whose middle is nearest `at`.
fn edge_at(body: &Brep, at: [f64; 3]) -> EdgeId {
    let at = Point3::new(at[0], at[1], at[2]);
    let off = |e: &Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (curve.point(interval.mid()) - at).length(),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    body.edges()
        .min_by(|a, b| off(a).total_cmp(&off(b)))
        .unwrap()
        .id()
}

fn chamfered(body: &Brep, at: &[[f64; 3]], d: f64) -> Blended {
    let asks = [BlendAsk {
        edges: at.iter().map(|p| edge_at(body, *p)).collect(),
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
        section: Section::Chord,
    }];
    with_cx(|cx| blend(body, &asks, cx)).unwrap()
}

fn part() -> Brep {
    let p = Point2::new;
    let centre = p(-9.9, 29.962_912_017_836_1);
    let (low, mid, high) = (
        p(-5.257_616_545_573_7, 28.105_958_636_065_74),
        p(TURN.x, TURN.y),
        p(-4.9, 29.962_912_017_836_1),
    );
    let round = |ps: &[Point2]| -> Vec<Segment> {
        ps.windows(2).map(|w| Segment::line(w[0], w[1])).collect()
    };
    let mut wide = round(&[mid, p(20.9, 29.0), p(12.9, 9.0), p(-12.9, 9.0), low]);
    wide.push(Segment::arc(centre, low, mid, Sense::Forward));
    let mut narrow = round(&[high, p(-4.9, 65.0), p(20.9, 65.0), p(20.9, 29.0), mid]);
    narrow.push(Segment::arc(centre, mid, high, Sense::Forward));
    let (low, high) = (extruded(wide, 14.0), extruded(narrow, 14.0));
    // the upper block's faces across, its step at 45 degrees up from the lower one's side
    let across = round(&[
        p(14.0, 29.0),
        p(10.0, 33.0),
        p(10.0, 65.0),
        p(-10.0, 65.0),
        p(-10.0, 29.0),
        p(14.0, 29.0),
    ]);
    let side = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let across = extruded_on(&side, across, 30.0);
    let cut = |a: &Brep, b: &Brep, op| with_cx(|cx| boolean(a, b, op, cx).unwrap().body);
    let high = cut(&high, &across, BooleanOp::Intersect);
    let part = cut(&low, &high, BooleanOp::Union);
    assert!(
        (vol(&part) - 33_231.903_546_8).abs() <= 1e-6,
        "{}",
        vol(&part)
    );
    // the union joins the two blocks' coves; the model keeps them apart at the step
    let cove = part
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let step = Surface::Plane(Plane::new(
        Frame::new(TURN, Vec3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
    ));
    with_cx(|cx| {
        split_faces(&part, &[cove], &[Tool::Surface(&step)], cx)
            .unwrap()
            .body
    })
}

fn sound(body: &Brep) {
    let class = with_cx(|cx| scx_check::check(body, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    with_cx(|cx| scx_check::contract(body, cx, Contacts::Refused)).unwrap();
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge of `body` between `a` and `b`, both within 2e-6.
fn between(body: &Brep, a: Point3, b: Point3) -> Edge<'_> {
    let mut found: Vec<Edge<'_>> = body
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let [p, q] = [interval.min(), interval.max()].map(|t| curve.point(t));
            let near = |p: Point3, q: Point3| (p - q).length() <= 2e-6;
            (near(p, a) && near(q, b)) || (near(p, b) && near(q, a))
        })
        .collect();
    assert_eq!(found.len(), 1, "{a:?} to {b:?}");
    found.remove(0)
}

const DOWN: [f64; 3] = [-9.078_8, 18.553, 14.0];
const COVE: [f64; 3] = [-5.125_6, 28.553, 14.0];
const SLOPE: [f64; 3] = [-4.946_8, 29.481_5, 13.518_5];
const UP: [f64; 3] = [-4.9, 31.481_5, 11.518_5];

/// The four edges up the front, chamfered 1. At the step the two chamfers end on three edges,
/// the pin's: the piece of the slope's rail run on to the other chamfer, the seam the two
/// share, and that other chamfer's cut by the slope. The volume is the pin's and, to 1e-11 of
/// it, an integral of the removed sections computed apart from both.
#[test]
fn two_chamfers_that_share_no_support_meet_on_a_seam_and_a_cut_each() {
    let out = chamfered(&part(), &[DOWN, COVE, SLOPE, UP], 1.0).done.body;
    sound(&out);
    let (v, truth) = (vol(&out), 33_218.773_339_7);
    assert!((v - truth).abs() <= 1e-9 * truth, "{v} against {truth}");
    let p = Point3::new;
    let on_rail = p(-4.993_595_976, 29.0, 12.778_368_841);
    let low = p(-5.033_481_371, 28.815_307_368, 13.0);
    let high = p(-4.098_290_911, 29.140_256_841, 13.859_743_159);
    let own = p(-3.977_770_652, 29.0, 14.0);
    between(&out, on_rail, low);
    between(&out, high, own);
    let seam = between(&out, low, high);
    let owed = seam.accuracy().and_then(|r| r.basis.owed());
    assert_eq!(owed, Some(Owed::RibTrace));
}

/// Row `PF937`: the slope's edge and the one above it alone, which the pin chamfers (volume
/// 33229.355110949524 of the model's body). The join is read, but the chain's free end at the
/// step is not built: the cove below the step, one of the two end faces there, carries on the
/// chamfer's own support, so it cuts the chamfer along its rail and nowhere across it.
#[test]
fn a_chamfer_that_ends_where_its_own_cylinder_carries_on_is_refused() {
    let part = part();
    let (slope, cove) = (edge_at(&part, SLOPE), edge_at(&part, COVE));
    let asks = [BlendAsk {
        edges: vec![slope, edge_at(&part, UP)],
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0))),
        section: Section::Chord,
    }];
    let refused = with_cx(|cx| blend(&part, &asks, cx)).unwrap_err();
    let InsertError::EndFaces { vertex, cause } = &refused else {
        panic!("{refused:?}");
    };
    assert!((part.vertex(*vertex).unwrap().point() - TURN).length() <= 1e-9);
    let shown = format!("{cause:?}");
    let crossing = format!("Crossing {{ edge: {slope:?}, other: {cove:?} }}");
    assert!(shown.contains(&crossing), "{shown}");
    assert_eq!(refused.kind(), ErrorKind::Unsupported);
}
