// Written for solidcorex. Apache-2.0.
//! `faceface::seams` (PF956): a direction of a face's box keeps its period when the box spans
//! a whole period there and no seam edge of the face (an edge it uses twice) lies along the
//! box's rim in that direction; a seam edge on the rim cuts the curves there as any edge does.
//! The made torus (major 2, minor 0.5) has its two seams at u = 0 (a meridian) and v = 0 (a
//! latitude), in turns; its half kept by the box x > 0 spans u 0.75..1.25 and keeps only the
//! latitude.

use scx_brep::{Brep, Document};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_testkit::bodies::made::torus;

use super::whole::{INTERSECT, checked};
use super::{cuboid, pt};
use crate::faceface::seams;

fn ring(doc: Document) -> Brep {
    let frame = Frame::new(pt([0.0; 3]), Vec3::Z, Vec3::X).unwrap();
    torus(&frame, Length::from_mm(2.0), Length::from_mm(0.5), &doc)
        .unwrap()
        .body
}

/// `seams` of `body`'s one torus face over the box from `lo` to `hi` (turns).
fn of(body: &Brep, lo: [f64; 2], hi: [f64; 2]) -> [Option<f64>; 2] {
    let face = body
        .faces()
        .find(|f| matches!(f.surface().domain().u, ParamDomain::Periodic { .. }))
        .unwrap();
    seams(
        face,
        Extent2d::from_bounds(lo[0], lo[1], hi[0], hi[1]).unwrap(),
    )
}

/// Whole, a seam on the rim cuts there; moved half a turn off a seam, that direction keeps
/// its period although the face still holds the seam (a slit inside the box).
#[test]
fn a_seam_off_the_box_rim_keeps_the_period() {
    let a = ring(Document::default());
    assert_eq!(of(&a, [0.0, 0.0], [1.0, 1.0]), [None, None]);
    assert_eq!(of(&a, [0.5, 0.0], [1.5, 1.0]), [Some(1.0), None]);
    assert_eq!(of(&a, [0.0, 0.5], [1.0, 1.5]), [None, Some(1.0)]);
    assert_eq!(of(&a, [0.5, 0.25], [1.5, 1.25]), [Some(1.0), Some(1.0)]);
    // short of a whole turn there is no period to keep
    assert_eq!(of(&a, [0.5, 0.0], [1.25, 1.0]), [None, None]);
}

/// A face that keeps a seam along only its first direction (the latitude): the other
/// direction has no seam edge at all, so its period stands wherever the box starts.
#[test]
fn a_torus_with_one_seam_keeps_the_other_period() {
    let doc = Document::default();
    let half = checked(
        &ring(doc),
        &cuboid([0.0, -3.0, -1.0], [3.0, 3.0, 1.0], doc),
        INTERSECT,
        doc,
    )
    .body;
    assert_eq!(of(&half, [0.75, 0.0], [1.75, 1.0]), [Some(1.0), None]);
    assert_eq!(of(&half, [0.0, 0.0], [1.0, 1.0]), [Some(1.0), None]);
    assert_eq!(of(&half, [0.75, 0.5], [1.75, 1.5]), [Some(1.0), Some(1.0)]);
    assert_eq!(of(&half, [0.75, 0.0], [1.25, 1.0]), [None, None]);
}
