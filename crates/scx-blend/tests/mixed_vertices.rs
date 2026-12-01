// Written for solidcorex. Apache-2.0.
//! The Mixed corner's vertices (row `BL35m`, research 80 "`BL35m` as built"), against their
//! closed forms on the tangent peg.
//!
//! The peg: a bar `0 <= x <= 40`, `0 <= y <= 16`, `0 <= z <= 10` joined with a cylinder
//! `R = 8` about `(40, 8)`, 20 high; `V = (40, 0, 10)`, `T` the top `z = 10`, `F1` the front
//! `y = 0`, `F2` the cylinder, the seam the line `x = 40, y = 0`. For blends of size `d` on
//! the front edge and the concave arc the rails on `T` are `y = d` and the circle of radius
//! `8 + d`, so `X = V + (-sqrt(32 d), d, 0)`, `A = V + (-sqrt(d^2 + 16 d), 0, -d)`,
//! `B = V + (-sqrt(16 d - d^2), d, d)`, `P = V - (0, 0, d)`, `Q = V + (0, 0, d)`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, MixedError, Plan, Size, mixed_vertices, plan};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const TOL: f64 = 1e-6;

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

fn plan_of(body: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Plan {
    let mut budget = Budget::new(100_000_000);
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    plan(body, &[ask], mm(TOL), &mut budget, &Stop::new()).unwrap()
}

fn near(got: Point3, want: Point3, what: &str) {
    let d = (got - want).length();
    assert!(d <= 1e-9, "{what}: {got:?} is {d} from {want:?}");
}

#[test]
fn the_peg_s_mixed_corner_has_its_six_vertices_in_closed_form() {
    let body = peg();
    let front = edge_at(&body, Point3::new(20.0, 0.0, 10.0));
    let arc = edge_at(&body, Point3::new(32.0, 8.0, 10.0));
    let v = Point3::new(40.0, 0.0, 10.0);
    for (d, size, section) in [
        // (size d, the ask, its section)
        (
            2.0_f64,
            Size::Chamfer(Chamfer::Equal(mm(2.0))),
            Section::Chord,
        ),
        (2.0, Size::Radius(mm(2.0)), Section::Circle),
        (5.0, Size::Radius(mm(5.0)), Section::Circle),
        (7.0, Size::Radius(mm(7.0)), Section::Circle),
    ] {
        // either order of the asked edges names the same B1 and B2
        for edges in [vec![front, arc], vec![arc, front]] {
            let p = plan_of(&body, edges, size, section);
            let corner = p.corners().iter().find(|c| c.blended().len() == 2).unwrap();
            let m = mixed_vertices(&body, &p, corner.vertex(), mm(TOL)).unwrap();
            let what = format!("{section:?} {d}");
            assert_eq!(m.blends, [front, arc], "{what}");
            near(m.v, v, &what);
            near(
                m.x,
                v + scx_num::vector3d::Vec3::new(-(32.0 * d).sqrt(), d, 0.0),
                &format!("{what} X"),
            );
            near(
                m.a,
                v + scx_num::vector3d::Vec3::new(-(d * d + 16.0 * d).sqrt(), 0.0, -d),
                &format!("{what} A"),
            );
            near(
                m.b,
                v + scx_num::vector3d::Vec3::new(-(16.0 * d - d * d).sqrt(), d, d),
                &format!("{what} B"),
            );
            near(
                m.p,
                v + scx_num::vector3d::Vec3::new(0.0, 0.0, -d),
                &format!("{what} P"),
            );
            near(
                m.q,
                v + scx_num::vector3d::Vec3::new(0.0, 0.0, d),
                &format!("{what} Q"),
            );
        }
    }
}

#[test]
fn a_corner_that_is_not_mixed_is_refused_by_name() {
    let body = peg();
    let front = edge_at(&body, Point3::new(20.0, 0.0, 10.0));
    let p = plan_of(&body, vec![front], Size::Radius(mm(2.0)), Section::Circle);
    let corner = p.corners().first().unwrap();
    let err = mixed_vertices(&body, &p, corner.vertex(), mm(TOL)).unwrap_err();
    assert!(matches!(err, MixedError::NotMixed { .. }), "{err:?}");
    assert_eq!(err.name(), "mixed_not_mixed");
    assert_eq!(err.kind(), ErrorKind::Unsupported);
}
