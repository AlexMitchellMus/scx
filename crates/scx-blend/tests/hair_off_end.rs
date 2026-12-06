// Written for solidcorex. Apache-2.0.
//! A round ending on a side a hair off its cylinder's tangent plane (the pin's
//! `a_round_ends_on_a_side_a_hair_off_its_cylinders_tangent_plane`, #20421): the tangent end's
//! rib is solved at the side's standoff (`rib_march::Standoff`, PF1598).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, CornerKind, EndKind, InsertError, Size, blend};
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

/// The cylinder of radius 12.5 and height 50 on the origin joined to the box 50 x (25 - d) x
/// 25 from its axis along x, one side in its tangent plane at y = 12.5 and the other `d`
/// inside the tangent plane at y = -12.5 (outside for a negative `d`).
fn tangent_box(d: f64) -> Brep {
    let axis = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cylinder = with_cx(|cx| scx_make::cylinder(&axis, mm(12.5), mm(50.0), cx))
        .unwrap()
        .body;
    let corner = Frame::new(
        Point3::new(0.0, -(12.5 - d), 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let block = with_cx(|cx| scx_make::block(&corner, [mm(50.0), mm(25.0 - d), mm(25.0)], cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&cylinder, &block, BooleanOp::Union, cx))
        .unwrap_or_else(|e| panic!("{d:e}: the join: {e:?}"))
        .body
}

/// The edges between the box's top and the cylinder: arcs of radius 12.5 at z = 25 over x > 0.
fn top_arcs(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let m = curve.point(interval.mid());
                (m.z - 25.0).abs() < 1e-6
                    && m.x > 1.0
                    && (fmath::hypot(m.x, m.y) - 12.5).abs() < 1e-4
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The pin's `tangent_box_round_volume`: the cylinder plus the box, less what they share, plus
/// the round's spandrel over the top, at the radius `rho` from the axis (`R` to `R + r`) its
/// height `r - sqrt(r^2 - (R + r - rho)^2)` over the angles the top holds there, `asin(R / rho)`
/// toward the tangent side and `asin((R - d) / rho)` toward the other; with
/// `rho = R + r - r sin(phi)`, Gauss-Legendre's 5-point rule on 400 panels of `phi`.
fn tangent_box_round_volume(d: f64) -> f64 {
    let (big, r, height, top, length) = (12.5_f64, 2.0_f64, 50.0, 25.0, 50.0);
    let lo = big - d;
    let cylinder = PI * big * big * height;
    let block = length * (2.0 * big - d) * top;
    let segment = if d > 0.0 {
        big * big * fmath::acos(lo / big) - lo * (big * big - lo * lo).sqrt()
    } else {
        0.0
    };
    let shared = (PI * big * big / 2.0 - segment / 2.0) * top;
    let spandrel = |phi: f64| {
        let rho = big + r - r * fmath::sin(phi);
        let angles = fmath::asin(big / rho) + fmath::asin((lo / rho).min(1.0));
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

/// The 2 mm round on the edge between the box's top and the cylinder ends on the side `d` off
/// the tangent plane at a tangent end the side stands `d` off, up to what the join holds as one
/// seam at the touch (the contact rule: 1e-5, and 1.1e-5 outside). Past the march's tolerance
/// (5e-6) the rib is the rib of that standoff; each row builds one valid solid with the
/// closed-form volume within 1e-9 relative (the round's end moves by at most the standoff,
/// 1e-5 over an end face under 15 mm^2: 3e-9 of the volume at most). The pin's rows on
/// scx's own join (9e-6 and 1e-5 since PF1654 bridged the rim's grazing gap to the block's
/// corner), but -1.1e-5, past its contact rule outside, which ends the round otherwise
/// (`End(RunsOut)`, [`the_round_past_the_contact_rule_outside_is_refused`]); the pin's own joins of all twelve are
/// the difftest's `fillets_pin_tests` cases (pt-10898b49, 13e58fe4, 7f6f21ee, ec4d5a98 among
/// them), built at the pin's volume.
#[test]
fn a_round_ends_on_a_side_a_hair_off_its_cylinders_tangent_plane() {
    for d in [
        0.0, 1e-10, 1e-9, 1e-7, 1e-6, 9e-6, 1e-5, -1e-9, -1e-7, -1e-6, -9e-6,
    ] {
        let b = tangent_box(d);
        let edges = top_arcs(&b);
        assert!(!edges.is_empty(), "{d:e}");
        let ask = BlendAsk {
            edges,
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        };
        let got = with_cx(|cx| blend(&b, &[ask], cx))
            .unwrap_or_else(|e| panic!("{d:e}: {e:?}"))
            .done
            .body;
        let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "{d:e}");
        let (v, want) = (vol(&got), tangent_box_round_volume(d));
        assert!(((v - want) / want).abs() < 1e-9, "{d:e}: {v} {want}");
    }
}

/// At -1.1e-5, past the coincidence reach outside (1.00000000354e-5, BO44-1), scx's join keeps
/// the box's x = 0 face as a strip 1.1e-5 wide between the cylinder and the side: the join is
/// right (one valid solid at the closed form, scx-boolean `tangent_block`). The pin's join holds
/// that gap as a touch, one seam (its wider contact, a parity flag of BO44-1's class), and
/// rounds it. Here the round's end vertex has only the strip across its end, and the top's rail
/// leaves onto the side beyond it, so no single end face cuts the round: refused `End(RunsOut)`
/// on purpose (ruled 12-06, PF1654). Building it needs a run-out end over the strip and the side
/// beyond it, beyond the pin: PF1665 (L). When that lands, this row joins the one above.
#[test]
fn the_round_past_the_contact_rule_outside_is_refused() {
    let d = -1.1e-5;
    let b = tangent_box(d);
    let edges = top_arcs(&b);
    assert!(!edges.is_empty());
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    let got = with_cx(|cx| blend(&b, &[ask], cx));
    assert!(
        matches!(
            got,
            Err(InsertError::Corner {
                kind: CornerKind::End(EndKind::RunsOut),
                ..
            })
        ),
        "{got:?}"
    );
}
