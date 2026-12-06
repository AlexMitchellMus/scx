// Written for solidcorex. Apache-2.0.
//! PF1595: two torus rounds turning on one plane support, the sharp edge between their side
//! faces curved (a torus and a cylinder, or two cylinders). The pin meets the two rounds
//! whatever they are (`calc_nx2_vert_fillet_x_fillet`, its `FilletXSideFace` end where the
//! side rails leave apart); scx refused them `ViaSetback { Turn(Mitre), NotPlanar }`.
//!
//! The pin's `a_half_torus_s_flat_rim_notched_beside_its_seam_rounds_at_every_gap`: the upper
//! half of the torus of ring 1.8 and tube 0.6, notched on its outer rim by an r0.07 cylinder
//! whose nearer side is `gap` from the seam's plane y = 0, every edge of its flat face rounded
//! 0.084. Each gap builds a valid solid within the corners' bound of the closed form, and
//! all gaps take the same volume (the same solid turned about the axis).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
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

const RING: f64 = 1.8;
const TUBE: f64 = 0.6;
const NOTCH: f64 = 0.07;
const DEPTH: f64 = 0.3;
const R: f64 = 0.084;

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

/// The upper half of the torus of ring `a` and tube `b` about the world z axis, its seam in
/// the plane y = 0 on the +x side.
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

/// The half torus notched on its outer rim: an upright cylinder of radius [`NOTCH`] about
/// the rim's point at azimuth `phi`, up to [`DEPTH`] (from below the flat face, so the cut
/// meets no coplanar face).
fn notched(phi: f64) -> Brep {
    let rim = RING + TUBE;
    let doc = Document::default();
    let cutter = scx_make::cylinder(
        &Frame::new(
            Point3::new(rim * phi.cos(), rim * phi.sin(), -0.1),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        mm(NOTCH),
        mm(DEPTH + 0.1),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&half_torus(RING, TUBE), &cutter, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// Every edge of `b` on the plane z = 0: the flat face's loop.
fn flat_edges(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=16).all(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 16.0;
                curve.point(t).z.abs() <= 1e-9
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The volume a round of `r` takes off one rim of the half torus (`side` 1 the outer, -1 the
/// inner): the pin's closed form (`half_torus_rim_blend_takes`), as `pf35_rim_and_loop`.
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

/// The pin's closed form and its corners' bound: the half torus less the notch, the inner
/// round, the outer round over the rim the notch's chord leaves, and the notch's round.
fn expected() -> (f64, f64) {
    let rim = RING + TUBE;
    let height = |rho: f64| (TUBE * TUBE - (rho - RING).powi(2)).max(0.0).sqrt();
    let notch = {
        let (nt, ns) = (2000, 400);
        let mut v = 0.0;
        for i in 0..nt {
            let t = (f64::from(i) + 0.5) * 2.0 * PI / f64::from(nt);
            for j in 0..ns {
                let s = (f64::from(j) + 0.5) * NOTCH / f64::from(ns);
                let (x, y) = (rim + s * t.cos(), s * t.sin());
                v += height((x * x + y * y).sqrt()).min(DEPTH) * s;
            }
        }
        v * (2.0 * PI / f64::from(nt)) * (NOTCH / f64::from(ns))
    };
    let rim_area = {
        let x = RING + ((TUBE - R).powi(2) - R * R).sqrt();
        let foot_z = R * TUBE / (TUBE - R);
        let n = 20_000;
        let mut area = 0.0;
        for i in 0..n {
            let t = (f64::from(i) + 0.5) * PI / f64::from(n);
            let z = foot_z * (1.0 - t.cos()) / 2.0;
            let dz = foot_z * t.sin() / 2.0 * PI / f64::from(n);
            let outer = RING + (TUBE * TUBE - z * z).sqrt();
            let blend = x + (R * R - (z - R).powi(2)).max(0.0).sqrt();
            area += (outer - blend).abs() * dz;
        }
        area
    };
    let chord = 4.0 * (NOTCH / (2.0 * rim)).asin();
    let notch_arc = 2.0 * (NOTCH / (2.0 * rim)).acos();
    let notch_section = R * R * (1.0 - PI / 4.0);
    let notch_centroid = NOTCH + R * (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let want = PI * PI * RING * TUBE * TUBE
        - notch
        - rim_takes(RING, TUBE, R, -1.0)
        - rim_takes(RING, TUBE, R, 1.0) * (2.0 * PI - chord) / (2.0 * PI)
        - notch_section * notch_centroid * notch_arc;
    let corners = 2.0 * (2.0 * (rim_area + notch_section) * 2.0 * R);
    (want, corners)
}

/// The pin's gaps: hard by the seam, either side of where the notch's corner rails cross
/// it, and far round the rim. Each builds a valid solid within the corners' bound of the
/// closed form; all take one volume.
#[test]
fn a_half_torus_s_flat_rim_notched_beside_its_seam_rounds_at_every_gap() {
    let (want, corners) = expected();
    assert!((want - 6.350_328_2).abs() < 5e-7, "{want}");
    assert!((corners - 2.3157e-3).abs() < 1e-6, "{corners}");
    let gap_star = 0.056_702;
    let mut volumes = Vec::new();
    for gap in [9e-5, gap_star - 1e-3, gap_star + 1e-3, 2.33] {
        let phi = ((gap + NOTCH) / (RING + TUBE)).asin();
        let body = notched(phi);
        let edges = flat_edges(&body);
        assert!(edges.len() >= 3, "gap {gap}: {} flat edges", edges.len());
        let ask = BlendAsk {
            edges,
            size: Size::Radius(mm(R)),
            section: Section::Circle,
        };
        let got = with_cx(|cx| blend(&body, &[ask], cx))
            .unwrap_or_else(|e| panic!("gap {gap}: {e:?}"))
            .done
            .body;
        assert_eq!(class(&got), Class::Solid, "gap {gap}");
        let v = vol(&got);
        assert!(
            (v - want).abs() <= corners,
            "gap {gap}: {v} vs {want} +/- {corners}"
        );
        volumes.push((gap, v));
    }
    let (_, first) = volumes[0];
    for &(gap, v) in &volumes {
        assert!(
            (v - first).abs() / first < 1e-7,
            "gap {gap}: {v} vs {first}"
        );
    }
}
