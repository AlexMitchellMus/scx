// Written for solidcorex. Apache-2.0.
//! The pin's #1474 (`issue_1474_nx1_corner_tangent_round_end.rs`): a block 40 x 30 x 5 with
//! a cylinder r 10.5 standing on its top, the cylinder's axis on the block's front edge so
//! half of it overhangs. The concave arc where the cylinder meets the top, rounded R 2: at
//! each end of the arc the overhang's rim runs on tangentially with the other convexity,
//! and the round ends on the front face's plane. The volume is Pappus's over the half
//! turn.
//!
//! The pin's WR-593 (`wr_593_nx1_tangent_corner_edge.rs`): a stadium bar whose top meets a
//! cylinder of the bar's end radius standing on its round end, the bar's flat sides running
//! tangent into the cylinder. The concave half circle rounded r 2: at each end the tangent
//! edge where the flat side meets the round end is the corner's edge, and the round is the
//! half-turn sweep trimmed by the side planes `y = +-R`. The truth is that trimmed sweep's
//! integral, taken here by a change of variable that leaves it smooth.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::redundant_closure_for_method_calls
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const R_CYL: f64 = 10.5;
const H_CYL: f64 = 10.0;
const RADIUS: f64 = 2.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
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

/// The block x -20..20, y 0..30, z 0..5 and the cylinder on its top, axis on the front
/// edge (x = y = 0).
fn block_with_overhanging_cylinder() -> Brep {
    let doc = Document::default();
    let block = scx_make::block(
        &frame([-20.0, 0.0, 0.0]),
        [40.0, 30.0, 5.0].map(mm),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let cyl = scx_make::cylinder(
        &frame([0.0, 0.0, 5.0]),
        mm(R_CYL),
        mm(H_CYL),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&block, &cyl, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The concave arc on the block's top (z = 5, radius 10.5, y > 0).
fn junction_arc(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                (m.z - 5.0).abs() < 1e-6
                    && (fmath::hypot(m.x, m.y) - R_CYL).abs() < 1e-6
                    && m.y > 1e-3
            }
            EdgeShape::Collapsed => false,
        })
        .map(|e| e.id())
        .collect()
}

fn has_vertex(b: &Brep, p: Point3) -> bool {
    b.vertices().any(|v| (v.point() - p).length() < 1e-6)
}

#[test]
fn round_ends_on_the_front_face_plane() {
    let body = block_with_overhanging_cylinder();
    let arc = junction_arc(&body);
    assert_eq!(arc.len(), 1);
    let asks = [BlendAsk {
        edges: arc,
        size: Size::Radius(mm(RADIUS)),
        section: Section::Circle,
    }];
    let got = with_cx(|cx| blend(&body, &asks, cx));
    let out = got.unwrap().done.body;
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    // each end of the round lies in the front face's plane y = 0: its rail on the top at
    // radius 12.5, its rail on the cylinder 2 up
    for x in [-1.0, 1.0] {
        assert!(has_vertex(
            &out,
            Point3::new(x * (R_CYL + RADIUS), 0.0, 5.0)
        ));
        assert!(has_vertex(&out, Point3::new(x * R_CYL, 0.0, 5.0 + RADIUS)));
    }
    let section = RADIUS * RADIUS * (1.0 - PI / 4.0);
    let centroid = R_CYL + RADIUS * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let want = 40.0 * 30.0 * 5.0 + PI * R_CYL * R_CYL * H_CYL + PI * centroid * section;
    let v = vol(&out);
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
}

/// WR-593's stadium bar (sides `y = -+R` from `x = 0` to `L`, round ends about `x = 0` and
/// `x = L`), 0..H, and the cylinder R about `x = L` on it, H..2H.
fn peg() -> Brep {
    const R: f64 = 5.0;
    const L: f64 = 20.0;
    const H: f64 = 10.0;
    let doc = Document::default();
    let q = |x: f64, y: f64| Point2::new(x, y);
    let outline = vec![
        Segment::line(q(0.0, -R), q(L, -R)),
        Segment::arc(q(L, 0.0), q(L, -R), q(L, R), Sense::Forward),
        Segment::line(q(L, R), q(0.0, R)),
        Segment::arc(q(0.0, 0.0), q(0.0, R), q(0.0, -R), Sense::Forward),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let bar = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(H)), &doc)
        .unwrap()
        .body;
    let post = scx_make::cylinder(
        &frame([L, 0.0, H]),
        mm(R),
        mm(H),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&bar, &post, BooleanOp::Union, cx))
        .unwrap()
        .body
}

#[test]
fn a_concave_arc_between_tangent_sides_rounds_to_the_trimmed_sweep() {
    const R: f64 = 5.0;
    const L: f64 = 20.0;
    const H: f64 = 10.0;
    let body = peg();
    let arc: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                (m.z - H).abs() < 1e-6
                    && m.x < L - 1.0
                    && (fmath::hypot(m.x - L, m.y) - R).abs() < 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .map(|e| e.id())
        .collect();
    assert_eq!(arc.len(), 1);
    let asks = [BlendAsk {
        edges: arc,
        size: Size::Radius(mm(RADIUS)),
        section: Section::Circle,
    }];
    let got = with_cx(|cx| blend(&body, &asks, cx));
    let out = got.unwrap().done.body;
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    // at radius rho from the axis the side planes cut 2 acos(R / rho) off the half turn;
    // the round's height above the top there is r - sqrt(r^2 - t^2), t = rho - R - r.
    // With t = -r cos(phi) the integrand is smooth on [0, pi/2]: composite Simpson
    let r = RADIUS;
    let f = |phi: f64| {
        let rho = R + r * (1.0 - fmath::cos(phi));
        let h = r - r * fmath::sin(phi);
        (PI - 2.0 * fmath::acos((R / rho).min(1.0))) * rho * h * r * fmath::sin(phi)
    };
    let n = 20_000;
    let step = PI / 2.0 / f64::from(n);
    let simpson: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * f(f64::from(i) * step)
        })
        .sum::<f64>()
        * step
        / 3.0;
    let peg = H * (2.0 * R * L + PI * R * R) + H * PI * R * R;
    let want = peg + simpson;
    let v = vol(&out);
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
}
