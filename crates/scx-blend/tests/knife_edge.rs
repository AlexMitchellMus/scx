// Written for solidcorex. Apache-2.0.
//! Row `BL63b`: a rail that reaches a knife edge, where a concave cylinder meets a plane
//! tangentially and the two faces fold back onto each other (a cusp), on a part made here.
//!
//! The plan, `L = 42` long and `R = 21` deep, 10 high: the front `y = 0` from `x = 0` to
//! `x = L`, a concave quarter cylinder of radius `R` about `(L, -R)` from `(L, 0)` back to
//! `(L - R, -R)`, the back `y = -R` and the left side `x = 0`. At `(L, 0)` the cylinder's
//! normal is the front's, `+y`: the faces meet in a knife edge. A round of radius `r` on the
//! top's arc edge has its cylinder rail at height `10 - r`, which starts on the knife edge's
//! line `x = L, y = 0`: there the front plane's form has a double root along the rail (no sign
//! change), and only the knife edge's fence (the plane through the axis and the ruling) shows
//! the crossing. [`plan`] leaves that run unsettled; [`plan_across_seams`] reads the crossing
//! at the closed-form point `(L, 0, 10 - r)`, and the blend takes that plan and builds the
//! round as one checked solid, the same bytes twice. (With the top's front edge asked too,
//! the turn at the knife's top vertex is refused `Rib`, an Open of the row.)

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, InsertError, Overflow, Size, blend, plan, plan_across_seams};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const L: f64 = 42.0;
const R: f64 = 21.0;
const H: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The knife-edge block (module docs).
fn knife() -> Brep {
    let doc = Document::default();
    let segs = vec![
        Segment::line(q(0.0, 0.0), q(0.0, -R)),
        Segment::line(q(0.0, -R), q(L - R, -R)),
        // from (-R, 0) to (0, R) about the centre: clockwise, the short way
        Segment::arc(q(L, -R), q(L - R, -R), q(L, 0.0), Sense::Reversed),
        Segment::line(q(L, 0.0), q(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(H)), &doc)
        .unwrap()
        .body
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
fn a_rail_reaching_a_knife_edge_crosses_it_at_its_ruling() {
    let body = knife();
    let s = core::f64::consts::FRAC_1_SQRT_2 * R;
    let arc = edge_at(&body, Point3::new(L - s, -R + s, H));
    let tol = Document::default().resolution().approx();
    for r in [1.0, 2.0] {
        let asks = [BlendAsk {
            edges: vec![arc],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        let first = plan(&body, &asks, tol, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(
            first
                .overflows()
                .iter()
                .any(|o| matches!(o, Overflow::Unsettled { .. })),
            "r {r}: {:?}",
            first.overflows()
        );
        let across =
            plan_across_seams(&body, &asks, tol, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert!(!across.on_neighbours());
        assert!(
            !across
                .overflows()
                .iter()
                .any(|o| matches!(o, Overflow::Unsettled { .. })),
            "r {r}: {:?}",
            across.overflows()
        );
        // the cylinder rail's leave at the knife edge's ruling, at the round's foot height
        let want = Point3::new(L, 0.0, H - r);
        let near = across
            .chains()
            .iter()
            .flat_map(|c| c.leaves().iter().flatten())
            .map(|l| ((l.point() - want).length(), l.bound()))
            .fold((f64::INFINITY, 0.0), |a, b| if b.0 < a.0 { b } else { a });
        assert!(near.0 <= near.1 + 1e-6, "r {r}: {near:?}");

        let a = run(&body, &asks).unwrap().done.body;
        let b = run(&body, &asks).unwrap().done.body;
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let report = scx_check::check(&a, &mut cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "r {r}: {report:?}");
        scx_check::contract(&a, &mut cx, Contacts::Refused).unwrap();
        assert_eq!(
            scx_record::encode(&a).unwrap(),
            scx_record::encode(&b).unwrap()
        );
    }
}
