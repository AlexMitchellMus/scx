// Written for solidcorex. Apache-2.0.
//! A round past a sphere or torus wall about its circular edge's axis (row `PT17`, the pin's
//! cliff overflow: a sphere or torus continues as itself, `continued_surface`).
//!
//! The zone is the ball of radius 10 about the origin between `z = 0` and `z = 2`: its
//! half-section in `(rho, z)` is bounded by the axis, the bottom, the sphere's great circle
//! and the top, turned a whole turn about z. Its top edge, the circle `rho = sqrt(96)` at
//! `z = 2`, rounded at `r` puts the ball `r` below the top and `10 - r` from the origin in
//! every plane through the axis: its centre `(sqrt((10 - r)^2 - (2 - r)^2), 2 - r)`. Past
//! `r = 2` its foot on the sphere lies below the bottom: the round runs on the sphere
//! continued and is cut at its crease with the bottom. The volume lost is Pappus's: `2 pi`
//! times the area moment about the axis of the region between the top, the round, the
//! bottom and the sphere, by Green's theorem (`rho^2 / 2 dz` around it).
//!
//! The ring is the same on a torus: the half-section bounded by `rho = 14`, the bottom, the
//! tube of radius 10 about `(12, 0)` and the top, its top edge at `rho = 12 + sqrt(96)`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_make::{Turn, revolve};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The wall's centre in the half-section: the origin for the zone (`inner` 0), `(12, 0)`
/// for the ring.
fn centre(inner: f64) -> f64 {
    if inner == 0.0 { 0.0 } else { inner - 2.0 }
}

/// The half-section bounded by `rho = inner`, the bottom, the circle of radius 10 about
/// `(centre(inner), 0)` and the top, turned a whole turn about z: a sphere zone for `inner`
/// 0, a torus ring otherwise.
fn zone(inner: f64) -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let o = centre(inner);
    let rim = o + 96.0_f64.sqrt();
    let mut segs = vec![
        Segment::line(p(inner, 0.0), p(o + 10.0, 0.0)),
        Segment::arc(p(o, 0.0), p(o + 10.0, 0.0), p(rim, 2.0), Sense::Forward),
        Segment::line(p(rim, 2.0), p(inner, 2.0)),
    ];
    if inner > 0.0 {
        segs.push(Segment::line(p(inner, 2.0), p(inner, 0.0)));
    } else {
        segs.push(Segment::line(p(0.0, 2.0), p(0.0, 0.0)));
    }
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    let axis = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    revolve(&region, &axis, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The circular edge at radius `rho`, height `z`.
fn edge_at(body: &Brep, rho: f64, z: f64) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let q = curve.point(interval.mid());
                (fmath::hypot(q.x, q.y) - rho).abs() < 1e-6 && (q.z - z).abs() < 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .unwrap()
}

fn run(body: &Brep, e: EdgeId, r: f64) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![e],
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    blend(body, &asks, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut s,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

/// `∫ rho^2 / 2 dz` along the arc about `(cx, ·)` of radius `rad` from angle `t0` to `t1`.
fn arc(cx: f64, rad: f64, t0: f64, t1: f64) -> f64 {
    let s = |t: f64| {
        let (sn, cs) = (fmath::sin(t), fmath::cos(t));
        cx * cx * sn + cx * rad * (t + sn * cs) + rad * rad * (sn - sn * sn * sn / 3.0)
    };
    0.5 * rad * (s(t1) - s(t0))
}

/// The volume of the zone (`inner` 0) or ring once its top edge is rounded `r`, for a round
/// whose foot on the wall lies below the bottom (module docs).
fn rounded(inner: f64, r: f64) -> f64 {
    let o = centre(inner);
    let wall = arc(o, 10.0, 0.0, fmath::asin(0.2));
    // the section's moment: the bottom and top add nothing, the inner side `inner^2 / 2` down
    let whole = wall - 0.5 * inner * inner * 2.0;
    // the ball's centre, `10 - r` from the wall's centre, and where it crosses the bottom
    let zc = 2.0 - r;
    let rc = o + ((10.0 - r) * (10.0 - r) - zc * zc).sqrt();
    let cross = fmath::atan2(-zc, (r * r - zc * zc).sqrt());
    // the region taken: the bottom, the wall up to the edge, the top, the round back down
    let taken = wall + arc(rc, r, PI / 2.0, cross);
    2.0 * PI * (whole - taken)
}

fn rounds_on(inner: f64, what: &str) {
    let body = zone(inner);
    let o = centre(inner);
    let e = edge_at(&body, o + 96.0_f64.sqrt(), 2.0);
    for r in [3.0, 4.0] {
        let got = run(&body, e, r).unwrap_or_else(|e| panic!("{what} {r}: {e:?}"));
        let out = &got.done.body;
        sound(out);
        let (v, want) = (vol(out), rounded(inner, r));
        assert!((v - want).abs() <= 1e-9 * want, "{what} {r}: {v} != {want}");
    }
}

/// The zone's top edge rounded past the sphere: the round runs on the sphere continued and
/// is cut at its crease with the bottom.
#[test]
fn a_round_past_its_sphere_wall_runs_on_the_sphere_continued() {
    rounds_on(0.0, "sphere");
}

/// The same on the torus ring.
#[test]
fn a_round_past_its_torus_wall_runs_on_the_torus_continued() {
    rounds_on(14.0, "torus");
}
