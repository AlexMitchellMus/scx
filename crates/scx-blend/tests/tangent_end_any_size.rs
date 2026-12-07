// Written for solidcorex. Apache-2.0.
//! The pin's #25754 (#25641): a round ending on a side exactly in its cylinder's tangent plane
//! builds at any size. The pin refused it past about R 20, where its tangent-end rib's
//! certificate ran out of halvings near the tangent end; it now halves weakly contracting
//! pieces further. scx solves the rib from its tangent end and samples it
//! (`rib_march::from_tangent_end`, owing `RibTangentEnd`), so the port is these bodies'
//! results against the closed form.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// A cylinder of radius `big` and height `height` about the upright line through `(axis, 0)`
/// from `z = base`, joined to the box from `x = x0`, `length` long, `2 big` wide and `top` high
/// on `z = 0`, its sides in the cylinder's tangent planes `y = -+big`; the round is `r`.
#[derive(Clone, Copy, Debug)]
struct Shape {
    big: f64,
    r: f64,
    height: f64,
    top: f64,
    length: f64,
    axis: f64,
    base: f64,
    x0: f64,
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn body(s: Shape) -> Brep {
    let cylinder = with_cx(|cx| {
        scx_make::cylinder(&frame([s.axis, 0.0, s.base]), mm(s.big), mm(s.height), cx)
    })
    .unwrap()
    .body;
    let block = with_cx(|cx| {
        scx_make::block(
            &frame([s.x0, -s.big, 0.0]),
            [mm(s.length), mm(2.0 * s.big), mm(s.top)],
            cx,
        )
    })
    .unwrap()
    .body;
    with_cx(|cx| boolean(&cylinder, &block, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The edges between the box's top and the cylinder: arcs of radius `big` at `z = top` on the
/// box's side of the axis.
fn top_arcs(b: &Brep, s: Shape) -> Vec<EdgeId> {
    let side = if s.x0 < s.axis { -1.0 } else { 1.0 };
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                (m.z - s.top).abs() < 1e-6
                    && (m.x - s.axis) * side > 1.0
                    && (fmath::hypot(m.x - s.axis, m.y) - s.big).abs() < 1e-4
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The pin's `tangent_box_round_volume_of` at `d = 0`: the cylinder plus the box, less what
/// they share, plus the round's spandrel over the top, at the radius `rho` from the axis (`R`
/// to `R + r`) its height `r - sqrt(r^2 - (R + r - rho)^2)` over the angles `2 asin(R / rho)`
/// the top holds there; with `rho = R + r - r sin(phi)`, Gauss-Legendre's 5-point rule on 400
/// panels of `phi`.
fn want(s: Shape) -> f64 {
    let (big, r) = (s.big, s.r);
    let cylinder = PI * big * big * s.height;
    let block = s.length * 2.0 * big * s.top;
    let shared = PI * big * big / 2.0 * s.top;
    let spandrel = |phi: f64| {
        let rho = big + r - r * fmath::sin(phi);
        let angles = 2.0 * fmath::asin(big / rho);
        angles * rho * r * (1.0 - fmath::cos(phi)) * r * fmath::cos(phi)
    };
    let nodes = [
        (0.0, 0.568_888_888_888_888_9),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
        (-0.538_469_310_105_683_1, 0.478_628_670_499_366_47),
        (0.906_179_845_938_664, 0.236_926_885_056_189_08),
        (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
    ];
    let panels = 400_u32;
    let h = PI / 2.0 / f64::from(panels);
    let round: f64 = (0..panels)
        .map(|i| {
            let mid = (f64::from(i) + 0.5) * h;
            nodes
                .iter()
                .map(|&(x, w)| w * spandrel(mid + 0.5 * h * x))
                .sum::<f64>()
        })
        .sum::<f64>()
        * 0.5
        * h;
    cylinder + block - shared + round
}

/// #25641 (`a_round_ends_on_a_side_in_its_cylinders_tangent_plane_at_any_size`): #20421's
/// shape scaled 1.64 (R 20.5, the first size the pin refused) and the issue's own (R 28 about
/// x = 100 from z = -10, the box from x = 0, 56 wide and 38 high, r 6) each build one solid
/// with the closed-form volume within the pin's 2e-7 relative (its bound from the round's
/// 4e-5 tolerance over the round and its end faces).
#[test]
fn a_round_ends_on_a_side_in_its_cylinders_tangent_plane_at_any_size() {
    let k = 1.64;
    let rig = Shape {
        big: 12.5 * k,
        r: 2.0 * k,
        height: 50.0 * k,
        top: 25.0 * k,
        length: 50.0 * k,
        axis: 0.0,
        base: 0.0,
        x0: 0.0,
    };
    let issue = Shape {
        big: 28.0,
        r: 6.0,
        height: 58.0,
        top: 38.0,
        length: 100.0,
        axis: 100.0,
        base: -10.0,
        x0: 0.0,
    };
    for s in [rig, issue] {
        let b = body(s);
        let edges = top_arcs(&b, s);
        assert!(!edges.is_empty(), "{s:?}");
        let ask = BlendAsk {
            edges,
            size: Size::Radius(mm(s.r)),
            section: Section::Circle,
        };
        let got = with_cx(|cx| blend(&b, &[ask], cx))
            .unwrap_or_else(|e| panic!("R {}: {e:?}", s.big))
            .done
            .body;
        let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
        assert_eq!(class, Class::Solid, "R {}", s.big);
        let v = volume(
            &got,
            RelAccuracy::new(1e-11).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let w = want(s);
        assert!(((v - w) / w).abs() < 2e-7, "R {}: {v} {w}", s.big);
    }
}
