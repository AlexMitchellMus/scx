// Written for solidcorex. Apache-2.0.
//! The ledge corner of the fillet case `10876-fillet-ledge-convex-and-concave-edges-at-bore`
//! (row `PF901` group 9, the pin's #10876 and #16286): a ledge's convex edge with a bore's
//! bottom runs into the concave edge of the ledge and the wall behind it, where the bore's
//! cylinder runs on smoothly into its flat wall.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The bore's radius.
const RB: f64 = 12.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sound(case: &str, b: &Brep) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{case}");
}

fn near(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-11 * b.abs(), "{a} {b}");
}

/// The edge of `b` whose middle is nearest `p`.
fn edge_near(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let far = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=64)
            .map(|i| interval.min() + interval.length() * f64::from(i) / 64.0)
            .map(|t| (curve.point(t) - p).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    };
    b.edges()
        .min_by(|a, b| far(a).total_cmp(&far(b)))
        .unwrap()
        .id()
}

fn round(b: &Brep, edges: &[EdgeId], r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|d| d.done.body)
}

/// The ledge, its corner V at the origin: the prism along y from -9 to 18 of a block
/// `[-30, 6] x [-20, 12]` (x, z) with the bore (the half circle of radius 12 about x = -12
/// below z = 0, flat walls above) taken out of it, and of that what lies in front of the wall
/// and over the ledge, `y - lean z < 0 < z + lean y`, cut away. `lean` 0 is the case's corner;
/// otherwise the ledge's top cuts the bore's cylinder along an ellipse.
fn ledge(lean: f64) -> Brep {
    let p = Point2::new;
    let outer = vec![
        Segment::line(p(-30.0, -20.0), p(6.0, -20.0)),
        Segment::line(p(6.0, -20.0), p(6.0, 12.0)),
        Segment::line(p(6.0, 12.0), p(0.0, 12.0)),
        Segment::line(p(0.0, 12.0), p(0.0, 0.0)),
        Segment::arc(p(-RB, 0.0), p(0.0, 0.0), p(-2.0 * RB, 0.0), Sense::Reversed),
        Segment::line(p(-2.0 * RB, 0.0), p(-2.0 * RB, 12.0)),
        Segment::line(p(-2.0 * RB, 12.0), p(-30.0, 12.0)),
        Segment::line(p(-30.0, 12.0), p(-30.0, -20.0)),
    ];
    let at = |o: Point3, z: Vec3| Frame::new(o, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    with_cx(|cx| {
        let region = Region::new(outer, Vec::new(), cx.doc.resolution()).unwrap();
        // the frame's z is -y, so its y is z
        let f = at(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, -1.0, 0.0));
        let body = extrude(&region, &f, Span::new(mm(-18.0), mm(9.0)), cx)
            .unwrap()
            .body;
        let up = Vec3::new(0.0, lean, 1.0);
        let along = Vec3::new(0.0, 1.0, -lean) / (1.0 + lean * lean).sqrt();
        let o = Point3::new(-40.0, 0.0, 0.0) - along * 20.0;
        let cut = scx_make::block(&at(o, up), [60.0, 20.0, 30.0].map(mm), cx)
            .unwrap()
            .body;
        boolean(&body, &cut, BooleanOp::Subtract, cx).unwrap().body
    })
}

/// [`ledge`]`(0)`'s volume.
fn ledge_volume() -> f64 {
    let half_bore = 0.5 * PI * RB * RB;
    9.0 * (36.0 * 20.0 - half_bore) + 18.0 * (36.0 * 32.0 - 24.0 * 12.0 - half_bore)
}

/// Where the round's rail lies on the ledge's top, from the bore's edge.
fn rail(r: f64) -> f64 {
    ((RB + r) * (RB + r) - r * r).sqrt() - RB
}

/// The section the convex round takes off (the pin's `ledge_rolled_change`, its `a1`): by
/// Green's theorem, `1/2` the integral of `u dw - w du` from the bore's edge along its circle to the
/// round, back along the round's arc, and along the top.
fn section(r: f64) -> f64 {
    let ua = rail(r);
    let phi = fmath::asin(-r / (RB + r));
    let along_bore = RB * RB * (phi - fmath::sin(phi));
    let arc = |psi: f64| ua * r * fmath::sin(psi) + r * r * psi + r * r * fmath::cos(psi);
    0.5 * (along_bore + arc(0.5 * PI) - arc(fmath::atan2(r, -(ua + RB))))
}

/// The ledge's convex edge alone: its round ends at V in the wall's plane, continued over the
/// bore, and the end's side on the bore is the arc that plane cuts (a straight side is off the
/// cylinder, and was refused there).
#[test]
fn a_round_on_a_bore_s_ledge_ends_on_the_bore_s_arc() {
    let b = ledge(0.0);
    near(vol(&b), ledge_volume());
    let e1 = edge_near(&b, [0.0, -4.5, 0.0]);
    for r in [0.1, 0.5, 2.0] {
        let made = round(&b, &[e1], r).unwrap();
        sound("ledge", &made);
        near(vol(&made), ledge_volume() - 9.0 * section(r));
        assert_eq!(made.faces().len(), b.faces().len() + 2);
        // the side: from V down the bore to the round, in the plane y = 0
        let side = edge_near(&made, [-0.5 * r * r / RB.max(r), 0.0, -0.5 * r]);
        let side = made.edge(side).unwrap();
        let EdgeShape::Curve { curve, .. } = side.shape() else {
            panic!("a collapsed side");
        };
        let scx_curve::Curve::Circle(c) = curve else {
            panic!("{curve:?}");
        };
        assert!((c.radius().mm() - RB).abs() <= 1e-12, "{c:?}");
        assert!(
            side.fins()
                .any(|f| matches!(made.face(f.face).unwrap().surface(), Surface::Cylinder(_)))
        );
    }
}

/// The ledge's top leaning along the bore: its edge with the bore is an ellipse, and the plane
/// square to it at V cuts the bore's cylinder in an ellipse too, no arc. That side is not
/// built: the end is refused on the bore, and no body is made.
#[test]
fn an_end_that_cuts_the_bore_obliquely_is_refused() {
    for lean in [-0.01, -0.2] {
        let b = ledge(lean);
        let e1 = edge_near(&b, [0.0, -4.5, 4.5 * lean]);
        match round(&b, &[e1], 0.5) {
            Err(InsertError::Loop { face }) => assert!(
                matches!(b.face(face).unwrap().surface(), Surface::Cylinder(_)),
                "{lean}"
            ),
            got => panic!("{lean} {:?}", got.map(|b| vol(&b))),
        }
    }
}
