// Written for solidcorex. Apache-2.0.
//! The pin's #26154 (#26081): a stepped shaft, a small cylinder standing on a larger one, its
//! inner (concave) shoulder edge rounded first, then its outer (convex) shoulder edge rounded
//! by more than the flat annulus the first round leaves. The second round rolls off the
//! annulus onto the first round's torus. Each case against the pin test's closed form (a
//! Pappus volume of the profile).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::closest_to_point;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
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

/// The edge of `b` nearest `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let edges: Vec<EdgeId> = b.edges().map(scx_brep::Edge::id).collect();
    let at = Point3::new(p[0], p[1], p[2]);
    let near = closest_to_point(b, &[], &edges, at, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .unwrap();
    assert!(near.distance.mm() < 1e-6, "{p:?}: {near:?}");
    match near.member {
        scx_brep::Entity::Edge(e) => e,
        other => panic!("{p:?}: {other:?}"),
    }
}

fn upright(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The cylinder of `r_small` from z = 0 up `h_small` on the cylinder of `r_big` from z =
/// `-h_big` up to 0, both about the z axis.
fn shaft(r_small: f64, h_small: f64, r_big: f64, h_big: f64) -> Brep {
    let small = with_cx(|cx| scx_make::cylinder(&upright(0.0), mm(r_small), mm(h_small), cx))
        .unwrap()
        .body;
    let big = with_cx(|cx| scx_make::cylinder(&upright(-h_big), mm(r_big), mm(h_big), cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&small, &big, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// `body` with the edge at `at` rounded `r`, or the refusal as text.
fn rounded(body: &Brep, at: [f64; 3], r: f64) -> Result<Brep, String> {
    let ask = BlendAsk {
        edges: vec![edge_at(body, at)],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    Ok(with_cx(|cx| blend(body, &[ask], cx))
        .map_err(|e| format!("r {r}: {e:?}"))?
        .done
        .body)
}

/// The pin test's `stepped_shaft_volume`: the shaft with a concave round `r1` at `(r_small,
/// 0)` and then a convex round `r2` at `(r_big, 0)` (radius, height). While `r2` fits on the
/// annulus between them the two rounds' profiles are apart; past it the convex round's arc
/// meets the concave round's arc tangentially, at the height `zt` on the line between their
/// centres. Each piece by Pappus: `pi` times the integral of the profile's radius squared over
/// height.
fn stepped_shaft_volume(
    r_small: f64,
    h_small: f64,
    r_big: f64,
    h_big: f64,
    r1: f64,
    r2: f64,
) -> f64 {
    // the integral of (rc + sgn sqrt(rad^2 - (z - zc)^2))^2 over z in [z0, z1]
    let int_arc = |rc: f64, zc: f64, rad: f64, sgn: f64, z0: f64, z1: f64| -> f64 {
        let eval = |u: f64| {
            let s = (rad * rad - u * u).max(0.0).sqrt();
            (rc * rc + rad * rad) * u - u * u * u / 3.0
                + sgn * rc * (u * s + rad * rad * fmath::asin((u / rad).clamp(-1.0, 1.0)))
        };
        eval(z1 - zc) - eval(z0 - zc)
    };
    let rc1 = r_small + r1;
    let zc1 = r1;
    let rc2 = r_big - r2;
    let dr = rc2 - rc1;
    if dr >= 0.0 {
        let v0 = PI * r_small * r_small * h_small + PI * r_big * r_big * h_big;
        let v_f1 = PI * (int_arc(rc1, zc1, r1, -1.0, 0.0, r1) - r_small * r_small * r1);
        let v_f2 = PI * (r_big * r_big * r2 - int_arc(rc2, -r2, r2, 1.0, -r2, 0.0));
        v0 + v_f1 - v_f2
    } else {
        let dz = -((r1 + r2) * (r1 + r2) - dr * dr).sqrt();
        let zc2 = zc1 + dz;
        let zt = zc1 + (r1 / (r1 + r2)) * dz;
        PI * (r_big * r_big * (zc2 + h_big)
            + int_arc(rc2, zc2, r2, 1.0, zc2, zt)
            + int_arc(rc1, zc1, r1, -1.0, zt, r1)
            + r_small * r_small * (h_small - r1))
    }
}

/// The pin's `closed_circular_shoulder_round_rolls_over_narrow_annulus_onto_torus` (and
/// SolidCraft's `revolved_shaft_shoulder_round_rolls_over_narrow_annulus_onto_torus`, its
/// r 0.6): the annulus left by the inner round is 4.49475 - (2.095 + 1.8) = 0.59975 wide.
/// r 0.59 stays on it; 0.6 rolls off it by 0.00025, where the rail runs 9.8 nm above the
/// annulus's plane; 0.61, 0.7 and 1.0 roll further onto the torus. Each builds one solid at
/// the closed form to 1e-9 (the pin's bound is 1e-6 absolute on about 550).
#[test]
fn a_shoulder_round_past_the_annulus_rolls_onto_the_inner_rounds_torus() {
    let (r_small, h_small, r_big, h_big, r1) = (2.095, 10.0, 4.49475, 6.0, 1.8);
    let body = shaft(r_small, h_small, r_big, h_big);
    let inner = rounded(&body, [0.0, r_small, 0.0], r1).unwrap();
    let failed: Vec<String> = [0.59, 0.6, 0.61, 0.7, 1.0]
        .into_iter()
        .filter_map(|r2| {
            let made = match rounded(&inner, [0.0, r_big, 0.0], r2) {
                Ok(made) => made,
                Err(e) => return Some(e),
            };
            let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Full).unwrap().class);
            let (got, want) = (
                vol(&made),
                stepped_shaft_volume(r_small, h_small, r_big, h_big, r1, r2),
            );
            (class != Class::Solid || (got - want).abs() > 1e-9 * want)
                .then(|| format!("r {r2}: {class:?}, volume {got}, want {want}"))
        })
        .collect();
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
