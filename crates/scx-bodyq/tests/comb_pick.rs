// Written for solidcorex. Apache-2.0.
//! `comb_edge_near` and `edge_middle` (`PT41`) against the closed forms of a cylinder's edges:
//! the distance from a point to a rim circle is `sqrt((rho - r)^2 + dz^2)`.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use crate::along_common;

use along_common::doc;
use scx_bodyq::{BodyqError, BodyqRefusal, comb_edge_near, edge_middle};
use scx_brep::{EdgeId, EdgeShape};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_testkit::bodies::made::cylinder;

const R: f64 = 3.0;
const H: f64 = 7.0;

#[test]
fn the_nearest_rim_and_its_distance_are_the_closed_form() {
    let body = cylinder(
        &Frame::WORLD,
        Length::from_mm(R),
        Length::from_mm(H),
        &doc(),
    )
    .unwrap()
    .body;
    let mut b = Budget::unlimited();
    // Above the top rim (z = H), 1 beyond its radius and 2 above.
    let (d, e) = comb_edge_near(
        &body,
        Point3::new(R + 1.0, 0.0, H + 2.0),
        &mut b,
        &Stop::new(),
    )
    .unwrap()
    .unwrap();
    assert!((d - 5f64.sqrt()).abs() < 1e-9, "{d}");
    let at = edge_middle(&body, e).unwrap();
    assert!(
        (at.z - H).abs() < 1e-9 && ((at.x * at.x + at.y * at.y).sqrt() - R).abs() < 1e-9,
        "{at:?}"
    );
    // Beside the seam line, nearer to it than to either rim: the seam is a periodic face's own
    // edge and is not picked, so the answer is a rim.
    let seam = body
        .edges()
        .find(|e| {
            matches!(
                e.shape(),
                EdgeShape::Curve {
                    curve: Curve::Line(_),
                    ..
                }
            )
        })
        .unwrap()
        .id();
    let (d, e) = comb_edge_near(&body, Point3::new(R + 0.1, 0.0, 3.0), &mut b, &Stop::new())
        .unwrap()
        .unwrap();
    assert_ne!(e, seam);
    assert!((d - (0.1f64 * 0.1 + 3.0 * 3.0).sqrt()).abs() < 1e-9, "{d}");
}

#[test]
fn a_point_that_is_not_a_point_is_refused_and_a_missing_edge_has_no_middle() {
    let body = cylinder(
        &Frame::WORLD,
        Length::from_mm(R),
        Length::from_mm(H),
        &doc(),
    )
    .unwrap()
    .body;
    let mut b = Budget::unlimited();
    assert!(matches!(
        comb_edge_near(&body, Point3::new(f64::NAN, 0.0, 0.0), &mut b, &Stop::new()),
        Err(BodyqError::Refused(BodyqRefusal::NotFinite))
    ));
    assert!(edge_middle(&body, EdgeId::from_raw(999)).is_none());
}
