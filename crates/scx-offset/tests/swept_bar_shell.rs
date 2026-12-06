// Written for solidcorex. Apache-2.0.
//! The pin's `issue_1476_swept_bar_shell` (#1476, SolidCraft rig case shell/566) on scx's own
//! sweep: an 8 x 5 rectangle swept along a 30 mm line, a quarter arc of r 30 and a 30 mm line,
//! shelled 0.5 inward open at its start cap. scx's sweep gives 12 planes and 2 cylinders; the
//! flat walls of the straight runs and of the bend that lie in one plane share an edge.
//!
//! Expected: one solid, V = 40 L - 28 (L - 0.5) with L = 60 + 15 pi (the pin's closed form,
//! 1299.48668).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_planar::{Region, Segment};

fn with_cx<R>(doc: Document, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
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

/// The bar: the 8 x 5 rectangle (8 across in the bend's plane) at the origin, swept up z 30,
/// round a quarter arc of r 30 about (30, 0, 30), then along x 30.
fn bar(doc: Document) -> Brep {
    let c = [[-4.0, -2.5], [4.0, -2.5], [4.0, 2.5], [-4.0, 2.5]];
    let segments: Vec<Segment> = c
        .iter()
        .zip(c.iter().cycle().skip(1))
        .map(|(&a, &b)| Segment::line(Point2::from(a), Point2::from(b)))
        .collect();
    let profile = Region::new(segments, Vec::new(), doc.resolution()).unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let pieces = [
        Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, 30.0),
        },
        Piece::Arc {
            centre: Point3::new(30.0, 0.0, 30.0),
            axis: Vec3::Y.normalized().unwrap(),
            start: Point3::new(0.0, 0.0, 30.0),
            angle: FRAC_PI_2,
        },
        Piece::Line {
            from: Point3::new(30.0, 0.0, 60.0),
            to: Point3::new(60.0, 0.0, 60.0),
        },
    ];
    let path = Path::new(&pieces, doc.resolution()).unwrap();
    sweep(
        &profile,
        &plane,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The planar cap on z = 0.
fn start_cap(b: &Brep) -> FaceId {
    let caps: Vec<FaceId> = b
        .faces()
        .filter(|f| match f.surface() {
            scx_surface::Surface::Plane(pl) => {
                pl.frame().z().as_vec().z.abs() > 0.999 && pl.frame().origin().z.abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(caps.len(), 1, "one start cap");
    caps[0]
}

#[test]
fn a_swept_bar_shelled_open_at_its_start_is_its_closed_form() {
    let doc = Document::default();
    let part = bar(doc);
    let l = 60.0 + 15.0 * PI;
    assert!((vol(&part) - 40.0 * l).abs() < 1e-6, "bar {}", vol(&part));
    let open = [start_cap(&part)];
    let made = with_cx(doc, |cx| {
        shell(&part, &open, Length::from_mm(-0.5), Join::Extend, cx)
    })
    .unwrap_or_else(|e| panic!("shell: {e:?}"));
    let v = vol(&made.body);
    let want = 40.0 * l - 28.0 * (l - 0.5);
    assert!((v - want).abs() <= 1e-9 * want, "shell {v} want {want}");
    let class = with_cx(doc, |cx| {
        scx_check::check(&made.body, cx, Scope::Import)
            .unwrap()
            .class
    });
    assert_eq!(class, Class::Solid);
}
