// Written for solidcorex. Apache-2.0.
//! Truth tests for a loft through parallel sections (TP-sctests-b, research 81 §48; 83 §5): the
//! pin's `skin_parallel_sections`. Six rectangles on the planes `z = 0 .. 10` whose sides
//! step widely sideways for small steps up near the first (a carved top: 0.6 high for 16 in)
//! are lofted; a skin parameterised by chord length overshoots its first plane there. Truth:
//! every point of every wall lies between the first and last planes, and the loft's union with
//! a slab whose top is its first plane's face has the sum of their volumes (they share only
//! that face). No number is read from the pin or from a run of scx.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::Segment;
use scx_surface::Surface;
use scx_testkit::bodies::made::block;

/// (height, half-length, half-width, shift along x) of each section, as a carved top's.
const SECTIONS: [(f64, f64, f64, f64); 6] = [
    (0.0, 200.0, 150.0, 0.0),
    (0.6, 184.0, 132.0, 6.0),
    (3.2, 160.0, 105.0, 23.0),
    (6.4, 120.0, 68.0, 43.0),
    (8.8, 90.0, 45.0, 58.0),
    (10.0, 66.0, 30.0, 68.0),
];

fn level(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn rectangle(a: f64, b: f64, dx: f64) -> Vec<Segment> {
    let p = [
        Point2::new(dx - a, -b),
        Point2::new(dx + a, -b),
        Point2::new(dx + a, b),
        Point2::new(dx - a, b),
    ];
    (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect()
}

fn carved_top() -> (Brep, Vec<scx_brep::FaceId>) {
    let sections: Vec<Section> = SECTIONS
        .iter()
        .map(|&(z, a, b, dx)| Section::new(level(z), rectangle(a, b, dx)))
        .collect();
    let m = loft(
        &sections,
        &Loft::new(),
        &Document::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (m.body, m.faces.walls)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Parallel sections are skinned at their planes' heights, so each wall's height is linear
/// across them (81 §34c).
#[test]
fn a_loft_through_parallel_sections_stays_between_its_end_planes() {
    let (body, walls) = carved_top();
    assert_eq!(format!("{body:?}"), format!("{:?}", carved_top().0));
    assert!(!walls.is_empty());
    let top = SECTIONS[5].0;
    let slack = 64.0 * f64::EPSILON * 300.0;
    for w in walls {
        let face = body.face(w).unwrap();
        let Surface::Nurbs(n) = face.surface() else {
            panic!("a NURBS wall");
        };
        let d = n.domain();
        let (a, b) = (d.min(), d.max());
        for i in 0..=40 {
            for j in 0..=40 {
                let u = a.x + (b.x - a.x) * f64::from(i) / 40.0;
                let v = a.y + (b.y - a.y) * f64::from(j) / 40.0;
                let p = n.point([u, v], [Approach::Above; 2]).unwrap();
                assert!(
                    p[2] >= -slack && p[2] <= top + slack,
                    "{w:?} at ({u}, {v}): height {} leaves [0, {top}]",
                    p[2]
                );
            }
        }
    }
}

/// The slab's top met the overshooting walls below the loft's first plane, where the plane
/// and wall pair was unresolved; with the walls inside their planes (81 §34c) it meets the
/// loft only on its first cap, whose NURBS edges the coplanar contact does not place yet.
#[test]
#[ignore = "limit: the slab's top is coplanar with the loft's first cap, bounded by NURBS edges (the sections' lines in the skin's form); the union answers Unsupported(Nurbs) at the skin's edge 0, step 5 work (81 §34c; the SsiPair refusal of 81 §48 was the wall overshoot, fixed)"]
fn a_loft_united_with_a_slab_under_its_first_section_sums_their_volumes() {
    let (skin, _) = carved_top();
    let v_skin = vol(&skin);
    let frame = Frame::new(
        Point3::new(-260.0, -200.0, -5.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let slab = block(
        &frame,
        [
            Length::from_mm(520.0),
            Length::from_mm(400.0),
            Length::from_mm(5.0),
        ],
        &Document::default(),
    )
    .unwrap()
    .body;
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let joined = boolean(&slab, &skin, BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let want = 520.0 * 400.0 * 5.0 + v_skin;
    let v = vol(&joined);
    assert!(
        (v - want).abs() <= 1e-7 * want,
        "union {v}, slab + loft {want}"
    );
}
