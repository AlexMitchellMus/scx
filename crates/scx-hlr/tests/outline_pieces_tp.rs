// Written for solidcorex. Apache-2.0.
//! Outline pieces against closed forms (research 81 §29, TP-eval-blend): what the pin's
//! `eval/outline/pieces` tests say about the pieces an outline draws, as truths of
//! [`Outline::images`] and [`drop_coincident`]:
//!
//! - an edge seen edge-on is the line it covers (a half rim of a cylinder seen across its
//!   axis is the diameter, in the screen's own coordinates);
//! - arcs over opposite parts of one circle are both drawn, and the same arc twice, or run
//!   the other way, is drawn once.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::FRAC_1_SQRT_2;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_hlr::{View, drop_coincident, outline};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Curve2 as Image2;
use scx_testkit::bodies::made::cylinder;

/// A quarter arc of the unit circle about the origin, from angle `a` to `a + pi / 2`.
fn quarter(a: f64) -> Image2 {
    let at = |t: f64| Point2::new(fmath::cos(t), fmath::sin(t));
    let h = core::f64::consts::FRAC_PI_2;
    Image2::Conic {
        start: at(a),
        apex: Point2::new(fmath::cos(a) - fmath::sin(a), fmath::sin(a) + fmath::cos(a)),
        end: at(a + h),
        weight: FRAC_1_SQRT_2,
    }
}

/// A cylinder of radius 2 and height 5 seen across its axis: each rim's near half turn is
/// seen edge-on. Its image is the one line it covers, the rim's diameter, at the rim's
/// height: from one silhouette generator to the other, `|x| = 2`.
#[test]
fn a_rim_seen_edge_on_is_the_diameter_it_covers() {
    let doc = Document::default();
    let body = cylinder(
        &Frame::WORLD,
        Length::from_mm(2.0),
        Length::from_mm(5.0),
        &doc,
    )
    .unwrap()
    .body;
    let view = View::new(Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let o = outline(&body, &view, &mut cx).unwrap();
    let images = o.images(&body, &view, Point3::new(0.0, 0.0, 0.0)).unwrap();
    assert!(images.pending.is_empty());
    let curves: Vec<&Image2> = images.images.iter().flat_map(|i| i.curves.iter()).collect();
    assert_eq!(curves.len(), 2, "one half rim at each end: {curves:?}");
    let mut heights = Vec::new();
    for c in curves {
        let Image2::Line { start, end } = c else {
            panic!("an edge-on rim is a line: {c:?}")
        };
        // Along the screen's horizontal the line runs the whole diameter; the other
        // coordinate is the rim's height, the same at both ends.
        assert!((start.y - end.y).abs() < 1e-9, "{start:?} {end:?}");
        assert!(
            ((start.x - end.x).abs() - 4.0).abs() < 1e-9 && start.x.abs() < 2.0 + 1e-9,
            "{start:?} {end:?}"
        );
        heights.push(start.y);
    }
    heights.sort_by(f64::total_cmp);
    assert!(
        heights[0].abs() < 1e-9 && (heights[1] - 5.0).abs() < 1e-9,
        "{heights:?}"
    );
}

/// Two arcs of one circle over opposite parts of it are both drawn; one arc given twice, or
/// run the other way, is drawn once.
#[test]
fn arcs_over_opposite_parts_of_a_circle_are_both_kept() {
    let h = core::f64::consts::FRAC_PI_2;
    let (a, b) = (quarter(0.0), quarter(2.0 * h));
    assert_eq!(drop_coincident(vec![a.clone(), b.clone()], 1e-9).len(), 2);
    assert_eq!(drop_coincident(vec![a.clone(), a.clone()], 1e-9).len(), 1);
    let Image2::Conic {
        start,
        apex,
        end,
        weight,
    } = a.clone()
    else {
        unreachable!()
    };
    let back = Image2::Conic {
        start: end,
        apex,
        end: start,
        weight,
    };
    assert_eq!(drop_coincident(vec![a.clone(), back], 1e-9).len(), 1);
    // The four quarters of the circle are four pieces, none lost.
    let four: Vec<Image2> = (0..4).map(|k| quarter(f64::from(k) * h)).collect();
    assert_eq!(drop_coincident(four, 1e-9).len(), 4);
}
