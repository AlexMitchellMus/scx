// Written for solidcorex. Apache-2.0.
//! The pin's #25389 (#17875, `issue_2489_blend_faces_are_definitions.rs`
//! `a_cylinder_rim_chamfer_is_a_cone_by_its_definition_up_to_its_apex`): a cylinder's rim
//! chamfered keeps its definition, the chord turned about the axis, up to the cone's apex.
//!
//! A cylinder of radius 10 and height 10 has its top rim chamfered `d`. The chamfer is the
//! cone `rho = 20 - d - z` through its rails `rho = 10 - d` on the top and `z = 10 - d` on
//! the side, half-angle 45 degrees about z with its apex at `(0, 0, 20 - d)`: for `d = 5` a
//! band from `z = 5` on the side to `rho = 5` on the top; for `d = 10`, the cylinder's
//! radius (and height), the offsets meet on the axis and the chamfer runs to its apex at the
//! top's centre, down to the base's rim. The body is the cylinder less the ring the cone cuts off,
//! `pi (1000 - 10 d^2 + d^3 / 3)` (the whole cone `pi r^2 h / 3` at `d = 10`).
//!
//! The pin keeps a definition (an exact round of class `Chord`) on a cone surface; scx's
//! closed chamfer face is itself the exact cone (`scx_blend::closed::chord`), so the test
//! asks for the cone, its apex and half-angle, the solid and its volume.
//!
//! PF1937: at `d = 10` the cone's rail on the side is the base's rim itself, so the side is
//! taken whole and the cone meets the base along its old rim (the pin's body: the cone and
//! the base, two faces). A cylinder of height 20 chamfered by 10 keeps a side band, and the
//! rim rounded by the radius is the hemisphere about the base's centre (as the pin builds
//! both); their volumes are closed forms too.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_bodyq::closest_to_point;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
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

/// The cylinder of radius 10 and height `h` on z = 0 with its top rim blended by `size`:
/// the body, or the failure; and the failures of its check and of its volume against `want`
/// to 1e-9 relative.
fn rim_blended(
    h: f64,
    size: Size,
    section: Section,
    want: f64,
) -> Result<(Brep, Vec<String>), String> {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = with_cx(|cx| scx_make::cylinder(&frame, mm(10.0), mm(h), cx))
        .unwrap()
        .body;
    let e = edge_at(&body, [10.0, 0.0, h]);
    let ask = BlendAsk {
        edges: vec![e],
        size,
        section,
    };
    let got = with_cx(|cx| blend(&body, &[ask], cx))
        .map_err(|err| format!("{err:?}"))?
        .done
        .body;
    let mut failed = Vec::new();
    let class = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap().class);
    if class != Class::Solid {
        failed.push(format!("{class:?}"));
    }
    let v = vol(&got);
    if (v - want).abs() > 1e-9 * want {
        failed.push(format!("volume {v}, not {want}"));
    }
    Ok((got, failed))
}

/// The failures of the rim of the cylinder of height `h` chamfered by `d`: one cone face of
/// half-angle 45 degrees about z, its apex at `(0, 0, h + 10 - d)`, and the body a solid of
/// the closed-form volume `pi (100 h - 10 d^2 + d^3 / 3)` to 1e-9 relative.
fn rim_chamfer_of(h: f64, d: f64) -> Vec<String> {
    let apex_z = h + 10.0 - d;
    let want = PI * (100.0 * h - 10.0 * d * d + d * d * d / 3.0);
    let size = Size::Chamfer(Chamfer::Equal(mm(d)));
    let (got, failed) = match rim_blended(h, size, Section::Chord, want) {
        Ok(x) => x,
        Err(err) => return vec![format!("chamfer {d}: {err}")],
    };
    let mut failed: Vec<String> = failed
        .into_iter()
        .map(|f| format!("chamfer {d}: {f}"))
        .collect();
    let cones: Vec<_> = got
        .faces()
        .filter_map(|f| match f.surface() {
            Surface::Cone(c) => Some(*c),
            _ => None,
        })
        .collect();
    let [cone] = cones.as_slice() else {
        failed.push(format!("chamfer {d}: {} cone faces, not one", cones.len()));
        return failed;
    };
    let z: Vec3 = cone.frame().z().into();
    let apex = cone.frame().origin() + z * (-cone.radius().mm() / cone.slope());
    if (apex - Point3::new(0.0, 0.0, apex_z)).length() > 1e-9 {
        failed.push(format!("chamfer {d}: apex {apex:?}, not z = {apex_z}"));
    }
    if (cone.half_angle().abs() - 0.25 * PI).abs() > 1e-12 {
        failed.push(format!(
            "chamfer {d}: half-angle {}, not 45 degrees",
            cone.half_angle()
        ));
    }
    failed
}

/// The rim of the cylinder of height 10 chamfered by `d`.
fn rim_chamfer(d: f64) -> Vec<String> {
    rim_chamfer_of(10.0, d)
}

/// #17875: the rim chamfered by 5 is the cone band.
#[test]
fn a_cylinder_rim_chamfer_is_a_cone() {
    let failed = rim_chamfer(5.0);
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// #17875: the rim chamfered by its radius runs to the cone's apex at the top's centre and
/// down to the base's rim (PF1937: the side's rail is the base's rim, the side taken whole).
/// The body is the cone and the base, as the pin's.
#[test]
fn a_cylinder_rim_chamfer_by_its_radius_is_a_cone_to_its_apex() {
    let mut failed = rim_chamfer(10.0);
    let (got, _) = rim_blended(
        10.0,
        Size::Chamfer(Chamfer::Equal(mm(10.0))),
        Section::Chord,
        PI * 1000.0 / 3.0,
    )
    .unwrap();
    let faces = got.faces().count();
    if faces != 2 {
        failed.push(format!("{faces} faces, not the cone and the base"));
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// PF1937: a cylinder of height 20 chamfered by its radius keeps a side band below the cone
/// (the pin: three faces, `pi (2000 - 1000 + 1000 / 3)`).
#[test]
fn a_taller_cylinder_rim_chamfer_by_its_radius_keeps_its_side() {
    let failed = rim_chamfer_of(20.0, 10.0);
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// The rim rounded by the cylinder's radius: the ball's centre stands still at the base's
/// centre (height 10) or 10 below the top (height 20), and the round is the hemisphere about
/// it, its rail on the side the base's rim or a circle on the side. The pin builds both:
/// `2 pi 1000 / 3` and `pi 1000 + 2 pi 1000 / 3`.
#[test]
fn a_cylinder_rim_round_by_its_radius_is_a_hemisphere() {
    let mut failed = Vec::new();
    for (h, want) in [
        (10.0, 2.0 * PI * 1000.0 / 3.0),
        (20.0, PI * 1000.0 + 2.0 * PI * 1000.0 / 3.0),
    ] {
        match rim_blended(h, Size::Radius(mm(10.0)), Section::Circle, want) {
            Ok((got, f)) => {
                failed.extend(f.into_iter().map(|f| format!("height {h}: {f}")));
                // the pin's body at height 10: the hemisphere and the base
                let faces = got.faces().count();
                if h == 10.0 && faces != 2 {
                    failed.push(format!(
                        "height {h}: {faces} faces, not the ball and the base"
                    ));
                }
            }
            Err(err) => failed.push(format!("height {h}: {err}")),
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
