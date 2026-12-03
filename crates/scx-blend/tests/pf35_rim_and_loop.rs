// Written for solidcorex. Apache-2.0.
//! PF35: two blends the pin builds that scx refused (research 80, PF21 Open).
//!
//! - Both rims of a half torus's flat face rounded (the pin's
//!   `both_flat_face_rims_of_a_large_half_torus_blend_to_their_closed_forms`, #18270,
//!   #19190): refused `SidesDisagree` before PF35.
//! - The whole concave loop under an overhanging tapered block, mitred at its four crowded
//!   corners: refused `ViaSetback { Turn(Mitre), Crowded }`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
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
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn rel(got: f64, want: f64) -> f64 {
    (got - want).abs() / want.abs()
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.vertices().count(), b.edges().count(), b.faces().count()]
}

/// The edge of `b` through `p`: a sample of its curve within half a step of `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    let n = 4000;
    b.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let at = |i: u32| {
                    curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n))
                };
                let step = (1..=n)
                    .map(|i| (at(i) - at(i - 1)).length())
                    .fold(0.0, f64::max);
                (0..=n).any(|i| (at(i) - p).length() <= 0.51 * step + 1e-9)
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {p:?}"))
        .id()
}

fn round(b: &Brep, picks: &[[f64; 3]], r: f64) -> Brep {
    let edges = picks.iter().map(|&p| edge_at(b, p)).collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .done
        .body
}

// --- (a) the half torus's two rims -------------------------------------------------------

/// The upper half of the torus of ring radius `a` and tube radius `b` about the world z
/// axis: the half disc turned whole. Its flat face is the annulus `a - b <= rho <= a + b`
/// on z = 0, its rims two circles.
fn half_torus(a: f64, b: f64) -> Brep {
    let at = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(at(a - b, 0.0), at(a + b, 0.0)),
        Segment::arc(at(a, 0.0), at(a + b, 0.0), at(a - b, 0.0), Sense::Forward),
    ];
    let doc = Document::default();
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    scx_make::revolve(
        &region,
        &Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        scx_make::Turn::Full,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The volume a round of `r` takes off one rim of the half torus (`side` 1 the outer, -1
/// the inner): Pappus over the region between the tube's circle, the flat face and the
/// round's circle, centre (x, r) with |x - a| = sqrt((b - r)^2 - r^2), its foot on the
/// tube's circle at a + (x - a) b / (b - r). The pin's closed form
/// (`half_torus_rim_blend_takes`), the substitution z = h (1 - cos t) / 2 smoothing the
/// square roots' ends.
fn rim_takes(a: f64, b: f64, r: f64, side: f64) -> f64 {
    let x = a + side * ((b - r) * (b - r) - r * r).sqrt();
    let foot = r * b / (b - r);
    let n = 200_000;
    let mut moment = 0.0;
    for i in 0..n {
        let t = (f64::from(i) + 0.5) * PI / f64::from(n);
        let z = foot * (1.0 - t.cos()) / 2.0;
        let dz = foot * t.sin() / 2.0 * PI / f64::from(n);
        let tube = a + side * (b * b - z * z).sqrt();
        let blend = x + side * (r * r - (z - r) * (z - r)).max(0.0).sqrt();
        moment += (tube * tube - blend * blend).abs() / 2.0 * dz;
    }
    2.0 * PI * moment
}

/// Both rims of the flat face of a half torus, rounded 0.1 x the tube's radius, on the
/// pin's three rings (#18270): each a valid solid of the closed form's volume.
#[test]
fn both_rims_of_a_half_torus_round_to_their_closed_form() {
    for (a, b) in [(150.0, 40.0), (1500.0, 400.0), (500.0, 0.5)] {
        let r = 0.1 * b;
        let body = half_torus(a, b);
        let whole = PI * PI * a * b * b;
        assert!(rel(vol(&body), whole) < 1e-10, "a {a} b {b}");
        let got = round(&body, &[[a + b, 0.0, 0.0], [a - b, 0.0, 0.0]], r);
        assert_eq!(class(&got), Class::Solid, "a {a} b {b}");
        let want = whole - rim_takes(a, b, r, 1.0) - rim_takes(a, b, r, -1.0);
        let v = vol(&got);
        assert!(rel(v, want) < 1e-9, "a {a} b {b}: {v} against {want}");
    }
}

/// The outer rim alone, then the inner alone.
#[test]
fn each_rim_of_a_half_torus_rounds_alone() {
    let (a, b, r) = (500.0, 0.5, 0.05);
    let whole = PI * PI * a * b * b;
    for side in [1.0, -1.0] {
        let got = round(&half_torus(a, b), &[[a + side * b, 0.0, 0.0]], r);
        assert_eq!(class(&got), Class::Solid, "side {side}");
        let want = whole - rim_takes(a, b, r, side);
        let v = vol(&got);
        assert!(rel(v, want) < 1e-9, "side {side}: {v} against {want}");
    }
}

// --- (b) the whole loop under the overhang ------------------------------------------------

const THETA_DEG: f64 = 52.0;

/// The box `[-50, 50] x [-25, 25] x [0, 10]` with the frustum of its top outline drafted
/// 52 degrees outward 10 up on top (as `pf21_e3_overhang.rs`).
fn box_under_overhang() -> Brep {
    let d = 10.0 * THETA_DEG.to_radians().tan();
    let base = scx_make::block(
        &Frame::new(
            Point3::new(-50.0, -25.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [100.0, 50.0, 10.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let corners = [
        Point3::new(-50.0, -25.0, 10.0),
        Point3::new(50.0, -25.0, 10.0),
        Point3::new(50.0, 25.0, 10.0),
        Point3::new(-50.0, 25.0, 10.0),
        Point3::new(-50.0 - d, -25.0 - d, 20.0),
        Point3::new(50.0 + d, -25.0 - d, 20.0),
        Point3::new(50.0 + d, 25.0 + d, 20.0),
        Point3::new(-50.0 - d, 25.0 + d, 20.0),
    ];
    let rings: [[usize; 4]; 6] = [
        [0, 3, 2, 1],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ];
    let top = scx_make::polyhedron(
        &corners,
        &rings,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&base, &top, BooleanOp::Union, cx))
        .unwrap()
        .body
}

fn overhang_volume() -> f64 {
    let d = 10.0 * THETA_DEG.to_radians().tan();
    50000.0
        + 10.0 / 6.0 * (5000.0 + 4.0 * (100.0 + d) * (50.0 + d))
        + 10.0 / 6.0 * (100.0 + 2.0 * d) * (50.0 + 2.0 * d)
}

/// The round's section about its edge E (in E's square plane, `u` out from the box's side,
/// `w` up from E): the kite of side `t = r tan(theta / 2)` less the ball's sector. Returns
/// its area and its first moment about the box's side, `int u dA`, by 400,000 slices.
fn section(r: f64) -> (f64, f64) {
    let th = THETA_DEG.to_radians();
    let t = r * (th / 2.0).tan();
    // (u, w): E, the foot on the box, the centre, the foot on the block
    let poly = [(0.0, 0.0), (0.0, -t), (r, -t), (t * th.sin(), t * th.cos())];
    let c = poly[2];
    let (lo, hi) = (-t, t * th.cos());
    let n = 400_000;
    let dw = (hi - lo) / f64::from(n);
    let (mut area, mut moment) = (0.0, 0.0);
    for i in 0..n {
        let w = lo + (f64::from(i) + 0.5) * dw;
        let mut us = Vec::new();
        for j in 0..4 {
            let ((u1, w1), (u2, w2)) = (poly[j], poly[(j + 1) % 4]);
            if (w1 > w) != (w2 > w) {
                us.push(u1 + (u2 - u1) * (w - w1) / (w2 - w1));
            }
        }
        us.sort_by(f64::total_cmp);
        let dc = w - c.1;
        let hole = (dc.abs() < r).then(|| {
            let h = (r * r - dc * dc).sqrt();
            (c.0 - h, c.0 + h)
        });
        for &[p, q] in us.as_chunks::<2>().0 {
            let spans = match hole {
                None => vec![(p, q)],
                Some((hl, hh)) => vec![(p, q.min(hl)), (p.max(hh), q)],
            };
            for (s, e) in spans {
                if e > s {
                    area += (e - s) * dw;
                    moment += (e * e - s * s) / 2.0 * dw;
                }
            }
        }
    }
    (area, moment)
}

/// The whole concave loop rounded r 2: four cylinders, each mitred at both ends by the
/// vertical plane through the box's upright corner edge and the block's tapered corner
/// edge (the two rounds' axes meet in it), a crease from the one edge to the other each
/// (the pin's `[14, 28, 16]` as faces, edges, vertices). A section point `u` out from the
/// box runs `2 u` past the edge's length, so the loop adds `300 A + 8 M`.
#[test]
fn the_whole_loop_under_an_overhang_mitres_at_its_corners() {
    let loop4 = [
        [0.0, -25.0, 10.0],
        [0.0, 25.0, 10.0],
        [-50.0, 0.0, 10.0],
        [50.0, 0.0, 10.0],
    ];
    for r in [2.0, 1.0] {
        let b = round(&box_under_overhang(), &loop4, r);
        assert_eq!(class(&b), Class::Solid, "r {r}");
        assert_eq!(counts(&b), [16, 28, 14], "r {r}");
        let (area, moment) = section(r);
        let want = overhang_volume() + 300.0 * area + 8.0 * moment;
        let got = vol(&b);
        assert!(rel(got, want) < 1e-10, "r {r}: {got} against {want}");
    }
}
