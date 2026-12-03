// Written for solidcorex. Apache-2.0.
//! Chamfers about a circle's axis with no pole (row `BL53`'s truth): a chord between
//! supports of revolution about the edge's axis is a cone, cylinder or plane, its rails
//! circles coaxial with the edge, so the run is closed form (nothing marched) and the
//! body's volume is Pappus's: the section's triangle swept about the axis.
//!
//! The bodies are a half-section turned a whole turn about z. At a corner of the section
//! whose faces run along the unit directions `u1` and `u2` (in the `(rho, z)` half-plane), a
//! chamfer `d1` back along the first and `d2` along the second cuts (or, at a concave
//! corner, fills) the triangle `corner, corner + d1 u1, corner + d2 u2`: its area is
//! `d1 d2 |u1 x u2| / 2` and its centroid's radius `rho + (d1 u1.rho + d2 u2.rho) / 3`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, BlendOptions, Chain, Chamfer, Size, blend_with, trace};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_make::{Turn, revolve};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::{ExactRound, Section};

const TOL: f64 = 1e-4;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The half-section `(rho, z)` turned a whole turn about z.
fn turned(section: &[[f64; 2]]) -> Brep {
    let doc = Document::default();
    let pts: Vec<Point2> = section.iter().map(|p| Point2::new(p[0], p[1])).collect();
    let segs = (0..pts.len())
        .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
        .collect();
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

/// The section's twice-signed area moment about the axis, `2 pi` times which is the volume.
fn moment(section: &[[f64; 2]]) -> f64 {
    let n = section.len();
    (0..n)
        .map(|i| {
            let (a, b) = (section[i], section[(i + 1) % n]);
            (a[0] * b[1] - b[0] * a[1]) * (a[0] + b[0])
        })
        .sum::<f64>()
        / 6.0
}

/// The circular edge at radius `rho`, height `z`.
fn ring(body: &Brep, rho: f64, z: f64) -> EdgeId {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                (fmath::hypot(p.x, p.y) - rho).abs() < 1e-9 && (p.z - z).abs() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "edges at rho {rho}, z {z}");
    found[0]
}

/// The face of `e` that lies in the plane `z = h`.
fn flat_face(body: &Brep, e: EdgeId, h: f64) -> FaceId {
    let edge = body.edge(e).unwrap();
    edge.fins()
        .map(|f| f.face)
        .find(|f| {
            let s = body.face(*f).unwrap().surface();
            [Point2::new(0.1, 0.2), Point2::new(-0.3, 0.7)]
                .iter()
                .all(|uv| (s.point(*uv).z - h).abs() < 1e-9)
        })
        .expect("a flat face")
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

/// The run is closed form: no spans, a bound at rounding, its round the asked kind.
fn closed_run(body: &Brep, e: EdgeId, size: &Size) -> ExactRound {
    let chain = Chain::new(body, &[e]).unwrap();
    let t = trace(
        body,
        &chain,
        size,
        Section::Chord,
        mm(TOL),
        &mut Budget::new(1_000_000),
        &Stop::new(),
    )
    .unwrap();
    let run = &t.runs()[0];
    assert!(run.closed_form() && run.spans().is_empty());
    assert!(run.bound() <= 1e-9, "bound {}", run.bound());
    run.exact().unwrap()
}

/// Blended: a solid that passes the contract.
fn built(body: &Brep, e: EdgeId, size: &Size) -> Brep {
    let asks = [BlendAsk {
        edges: vec![e],
        size: size.clone(),
        section: Section::Chord,
    }];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(body, &asks, &BlendOptions::default(), &mut cx)
        .unwrap()
        .done
        .body;
    let report = scx_check::check(&out, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
    out
}

/// The volume the chamfer's triangle sweeps at `corner`, `d1` along `u1` and `d2` along
/// `u2` (module docs).
fn swept(corner: [f64; 2], u1: [f64; 2], u2: [f64; 2], d1: f64, d2: f64) -> f64 {
    let norm = |u: [f64; 2]| {
        let l = fmath::hypot(u[0], u[1]);
        [u[0] / l, u[1] / l]
    };
    let (u1, u2) = (norm(u1), norm(u2));
    let area = 0.5 * d1 * d2 * (u1[0] * u2[1] - u1[1] * u2[0]).abs();
    let rho = corner[0] + (d1 * u1[0] + d2 * u2[0]) / 3.0;
    2.0 * PI * rho * area
}

fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs(),
        "{got} != {want} ({:e})",
        (got - want).abs() / want.abs()
    );
}

/// A cylinder of radius 10 and height 6.
const DRUM: [[f64; 2]; 4] = [[0.0, 0.0], [10.0, 0.0], [10.0, 6.0], [0.0, 6.0]];

/// A disc of radius 10 and height 2 under a hub of radius 4 to height 6.
const HUB: [[f64; 2]; 6] = [
    [0.0, 0.0],
    [10.0, 0.0],
    [10.0, 2.0],
    [4.0, 2.0],
    [4.0, 6.0],
    [0.0, 6.0],
];

/// As [`HUB`] with the hub a cone from radius 6 at the disc to 4 at the top.
const TAPER: [[f64; 2]; 6] = [
    [0.0, 0.0],
    [10.0, 0.0],
    [10.0, 2.0],
    [6.0, 2.0],
    [4.0, 6.0],
    [0.0, 6.0],
];

#[test]
fn an_equal_chamfer_on_a_drum_rim_is_a_closed_form_cone() {
    let body = turned(&DRUM);
    let e = ring(&body, 10.0, 6.0);
    let size = Size::Chamfer(Chamfer::Equal(mm(1.5)));
    assert!(matches!(closed_run(&body, e, &size), ExactRound::Cone(_)));
    let want = 2.0 * PI * moment(&DRUM) - swept([10.0, 6.0], [-1.0, 0.0], [0.0, -1.0], 1.5, 1.5);
    close(vol(&built(&body, e, &size)), want);
}

#[test]
fn unequal_setbacks_on_a_drum_rim_hold_both_offsets() {
    let body = turned(&DRUM);
    let e = ring(&body, 10.0, 6.0);
    let top = flat_face(&body, e, 6.0);
    let size = Size::Chamfer(Chamfer::Distances {
        first: mm(2.0),
        second: mm(1.0),
        along: top,
    });
    assert!(matches!(closed_run(&body, e, &size), ExactRound::Cone(_)));
    let want = 2.0 * PI * moment(&DRUM) - swept([10.0, 6.0], [-1.0, 0.0], [0.0, -1.0], 2.0, 1.0);
    close(vol(&built(&body, e, &size)), want);
}

#[test]
fn a_chamfer_at_a_hub_foot_fills_the_pappus_volume() {
    let body = turned(&HUB);
    let e = ring(&body, 4.0, 2.0);
    let size = Size::Chamfer(Chamfer::Equal(mm(1.0)));
    assert!(matches!(closed_run(&body, e, &size), ExactRound::Cone(_)));
    let want = 2.0 * PI * moment(&HUB) + swept([4.0, 2.0], [1.0, 0.0], [0.0, 1.0], 1.0, 1.0);
    close(vol(&built(&body, e, &size)), want);
}

#[test]
fn a_chamfer_between_a_disc_and_a_cone_is_closed_form() {
    let body = turned(&TAPER);
    let e = ring(&body, 6.0, 2.0);
    let size = Size::Chamfer(Chamfer::Equal(mm(1.0)));
    assert!(matches!(closed_run(&body, e, &size), ExactRound::Cone(_)));
    let want = 2.0 * PI * moment(&TAPER) + swept([6.0, 2.0], [1.0, 0.0], [-2.0, 4.0], 1.0, 1.0);
    close(vol(&built(&body, e, &size)), want);
}
