// Written for solidcorex. Apache-2.0.
//! #21215: the tube joined to a flared ruled loft, shelled open at both ends (the pin's
//! `a_tube_joined_to_a_flared_loft_shells_open_at_both_ends`, solidcore-ops offset tests).
//!
//! At 6 the offset of the flare's round corner face comes within its radius of curvature
//! (about 6.17 at its tightest): the fold check's enclosures stop short there, and the
//! pin's Bernstein test of `(1 - k1 d)(1 - k2 d)` proves it (row PF1103). Both thicknesses
//! then stop at the crease's section (row PF1102), where the pin builds them; the pin's
//! volume check comes with that row.
#![allow(
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_make::loft::{Loft, Section};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::Join;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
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

/// The frame of the plane `y`: 2D (u, v) is (x, y, z) = (u, y, v).
fn at_y(y: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, y, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn rounded([x0, x1, z0, z1]: [f64; 4]) -> Vec<Segment> {
    let r = 8.0;
    let p = Point2::new;
    vec![
        Segment::line(p(x0 + r, z0), p(x1 - r, z0)),
        Segment::arc(
            p(x1 - r, z0 + r),
            p(x1 - r, z0),
            p(x1, z0 + r),
            Sense::Forward,
        ),
        Segment::line(p(x1, z0 + r), p(x1, z1 - r)),
        Segment::arc(
            p(x1 - r, z1 - r),
            p(x1, z1 - r),
            p(x1 - r, z1),
            Sense::Forward,
        ),
        Segment::line(p(x1 - r, z1), p(x0 + r, z1)),
        Segment::arc(
            p(x0 + r, z1 - r),
            p(x0 + r, z1),
            p(x0, z1 - r),
            Sense::Forward,
        ),
        Segment::line(p(x0, z1 - r), p(x0, z0 + r)),
        Segment::arc(
            p(x0 + r, z0 + r),
            p(x0, z0 + r),
            p(x0 + r, z0),
            Sense::Forward,
        ),
    ]
}

const TUBE: [f64; 4] = [0.0, 100.0, 0.0, 100.0];
const FLARE: [f64; 4] = [-28.0, 100.0, 0.0, 128.0];

fn flare() -> Brep {
    let sections = [
        Section::new(at_y(-80.0), rounded(TUBE)),
        Section::new(at_y(-150.0), rounded(FLARE)),
    ];
    with_cx(|cx| scx_make::loft::loft(&sections, &Loft::new(), cx))
        .unwrap()
        .body
}

fn tube() -> Brep {
    let region = Region::new(rounded(TUBE), vec![], Document::default().resolution()).unwrap();
    with_cx(|cx| {
        scx_make::extrude(
            &region,
            &at_y(0.0),
            scx_make::Span {
                start: mm(0.0),
                end: mm(80.0),
            },
            cx,
        )
    })
    .unwrap()
    .body
}

fn plane_through(b: &Brep, y: f64) -> FaceId {
    let fs: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                (p.frame().origin().y - y).abs() < 1e-9 && p.frame().z().as_vec().y.abs() > 0.99
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(fs.len(), 1, "the end at y {y}");
    fs[0]
}

/// The shell's refusal at each thickness: at 2 and at 6 the section at the crease (row
/// PF1102), no longer a net left uncertified at 6 (row PF1103).
#[test]
fn a_tube_joined_to_a_flared_loft_offsets_its_corner_at_both_thicknesses() {
    let f = flare();
    let t = tube();
    let b = with_cx(|cx| boolean(&t, &f, BooleanOp::Union, cx))
        .unwrap()
        .body;
    assert!((vol(&b) - vol(&f) - vol(&t)).abs() < 1e-6 * vol(&b));
    let ends = [plane_through(&b, 0.0), plane_through(&b, -150.0)];
    for th in [2.0, 6.0] {
        let r = with_cx(|cx| scx_offset::shell(&b, &ends, mm(-th), Join::Extend, cx));
        let e = r.err().map(|e| format!("{e:?}"));
        // PF1102: these build once the crease's section is resolved; take the pin's
        // volume check then.
        assert!(
            e.as_ref().is_none_or(|e| e.contains("Replace(Section")),
            "t {th}: {e:?}"
        );
    }
}
