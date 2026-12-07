// Written for solidcorex. Apache-2.0.
//! The pin's WR-710 (#2256, `fillet_corner::p3::mixed_corner_rails_cross`) on a corner that
//! is not the Mixed one: the tangent peg with a curved top.
//!
//! The part: the bar `0 <= x <= 40`, `0 <= y <= 16` under the cylinder of radius
//! `RT = 100` about the line `x = 20, z = ZC` (along `y`), `ZC = 10 - sqrt(RT^2 - 20^2)`, so
//! its top is that cylinder, `z = 10` at `x = 0` and `x = 40`; joined with the upright
//! cylinder `R = 8` about `(40, 8)`, `0 <= z <= 20`. The front face `y = 0` runs tangent into
//! the upright cylinder along `x = 40` (a straight tangent seam), and the front top edge
//! (convex, an arc in `y = 0`) and the concave edge where the top meets the upright cylinder
//! leave `V = (40, 0, 10)` along one tangent in the same sense, `(-1, 0, 0.2041..)`: the top
//! closes to a cusp at `V`, as on the flat peg. The top is no plane, so the corner is not the
//! pin's Mixed one (`classify_mixed` asks a plane `T`); of three edges and of opposite
//! convexity, the pin refuses it at the corner (WR-710: the rails cross before the corner,
//! so the 3x2 patch built across them leaves the faces).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, CornerKind, CornerRoute, InsertError, Size, blend, classify, plan,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const RT: f64 = 100.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn zc() -> f64 {
    10.0 - (RT * RT - 400.0).sqrt()
}

fn extrude(segs: Vec<Segment>, frame: &Frame, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, frame, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, how, &mut cx).unwrap().body
}

/// The curved-top peg (module docs).
fn peg() -> Brep {
    let c = [q(0.0, 0.0), q(40.0, 0.0), q(40.0, 16.0), q(0.0, 16.0)];
    let bar = extrude(
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect(),
        &Frame::WORLD,
        0.0,
        13.0,
    );
    // local (u, v) is world (x, z); local z is world -y
    let side = Frame::from_axes(Point3::ORIGIN, Vec3::X, -Vec3::Y).unwrap();
    let roof = extrude(
        vec![Segment::circle(q(20.0, zc()), RT, Sense::Forward)],
        &side,
        -17.0,
        1.0,
    );
    let bar = op(&bar, &roof, BooleanOp::Intersect);
    let cyl = extrude(
        vec![Segment::circle(q(40.0, 8.0), 8.0, Sense::Forward)],
        &Frame::WORLD,
        0.0,
        20.0,
    );
    op(&bar, &cyl, BooleanOp::Union)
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
    assert!(best.0 < 1e-3, "no edge at {at:?}: {}", best.0);
    best.1.unwrap()
}

fn top_z(x: f64) -> f64 {
    zc() + (RT * RT - (x - 20.0) * (x - 20.0)).sqrt()
}

/// The vertex at `V`.
fn v_of(body: &Brep) -> scx_brep::VertexId {
    let v = Point3::new(40.0, 0.0, 10.0);
    body.vertices()
        .find_map(|x| ((x.point() - v).length() < 1e-9).then_some(x.id()))
        .expect("a vertex at V")
}

/// The pin's WR-710 refusal (probed on the pin at 303f928276, `solidcore_ops::blend` with
/// `Corners::Filled`: `Unsupported`, "a corner whose edges differ in convexity, where the rails
/// cross, is not supported (#2256)" at r 1, 2 and 5, on a body of the same 7 faces and 15
/// edges): scx routes the corner [`CornerRoute::RailsCross`] and refuses it there, at every
/// size; no Roll-over is tried, the top being no plane (the pin's `classify_cusp` asks one).
#[test]
fn rounds_together_on_the_curved_top_peg_are_refused_where_their_rails_cross_as_the_pin() {
    let body = peg();
    assert_eq!((body.faces().len(), body.edges().len()), (7, 15));
    let v = v_of(&body);
    let front = edge_at(&body, Point3::new(20.0, 0.0, top_z(20.0)));
    let arc = edge_at(&body, Point3::new(32.0, 8.0, top_z(32.0)));
    for r in [1.0, 2.0, 5.0] {
        let ask = BlendAsk {
            edges: vec![front, arc],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let asks = core::slice::from_ref(&ask);
        let p = plan(
            &body,
            asks,
            mm(1e-6),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let corner = p.corners().iter().find(|c| c.vertex() == v).unwrap();
        assert_eq!(corner.kind(), CornerKind::Mixed, "r{r}");
        assert!(
            matches!(
                classify(&body, &p, asks, corner, &BlendOptions::default()),
                CornerRoute::RailsCross { edges } if edges.contains(&front) && edges.contains(&arc)
            ),
            "r{r}"
        );
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let refused = blend(&body, asks, &mut cx).map(|_| ());
        assert!(
            matches!(
                refused,
                Err(InsertError::RailsCross { vertex, rolled: None, .. }) if vertex == v
            ),
            "r{r}: {refused:?}"
        );
    }
}
