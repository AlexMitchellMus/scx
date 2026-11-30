// Written for solidcorex. Apache-2.0.
//! A curve against a face's plane within a band (TP-bodyq-a): ports of the pin's
//! `edge_parts` cases (`query/face/p1.rs`), a curved edge that parts from a plane where it
//! bulges between samples (the band is smaller than the pin's 2e-5, see the ignored test). The gap is known in closed form (the bulge's height, or the arc's
//! distance from its chord times the sine of the tilt), set to `0.99` and `1.005` of the band;
//! the answer is `Yes` below and `OffSurface` above, and never `Undecided`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2};
use std::sync::Arc;

use scx_bodyq::{Lies, curve_lies_on_face};
use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_testkit::bodies::made::block;

/// Under the document's resolution (1e-5): a curve this close to the plane can be lifted into
/// the face's uv (`pcurve_of` at the resolution), which the trim proof needs.
const BAND: f64 = 2e-6;

fn lies(body: &Brep, face: FaceId, curve: &Curve, over: Extent1d) -> Lies {
    curve_lies_on_face(
        body,
        face,
        curve,
        over,
        Length::from_mm(BAND),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// What `ratio` of the band says: the curve's largest gap from the plane is `ratio * band`,
/// so it lies on the face within the band below one and is off it above.
fn judge(what: &str, body: &Brep, face: FaceId, curve: &Curve, over: Extent1d, ratio: f64) {
    match (ratio < 1.0, lies(body, face, curve, over)) {
        (true, Lies::Yes) => {}
        (false, Lies::OffSurface { by }) => {
            assert!(
                by.mm() > BAND && by.mm() <= ratio * BAND * (1.0 + 1e-9),
                "{what} {ratio}: refuted by {by:?}, the gap is {}",
                ratio * BAND
            );
        }
        (_, got) => panic!("{what} {ratio}: {got:?}"),
    }
}

#[test]
fn a_bulge_between_samples_parts_from_a_plane_by_its_height() {
    // The top of a block is the plane z = 0: the block's frame sits 5 below it. The curve is
    // the quadratic bump (3, 3, 0) - (4, 3, 2h) - (5, 3, 0), whose largest gap is its middle's
    // `h`, between any two samples.
    let frame = Frame::new(Point3::new(0.0, 0.0, -5.0), Vec3::Z, Vec3::X).unwrap();
    let m = block(
        &frame,
        [
            Length::from_mm(10.0),
            Length::from_mm(6.0),
            Length::from_mm(5.0),
        ],
        &Document::default(),
    )
    .unwrap();
    for ratio in [0.99, 1.005] {
        let h = ratio * BAND;
        let bump = Curve::Nurbs(Arc::new(
            NurbsCurve::<3>::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                vec![[3.0, 3.0, 0.0], [4.0, 3.0, 2.0 * h], [5.0, 3.0, 0.0]],
                None,
            )
            .unwrap(),
        ));
        judge(
            "bulge",
            &m.body,
            m.faces.top,
            &bump,
            Extent1d::new(0.0, 1.0).unwrap(),
            ratio,
        );
    }
}

#[test]
fn a_quarter_circle_parts_from_a_tilted_plane_by_its_distance_from_the_chord() {
    // The quarter circle of radius 50 about the origin in z = 0, from (50, 0) to (0, 50); its
    // chord runs along (-1, 1, 0) / sqrt 2 and its middle is `across = 50 (1 - 1/sqrt 2)` from
    // the chord. A plane through the chord's start and along the chord, tilted by `theta`,
    // holds the arc at `across * sin theta` at the middle and less elsewhere.
    let r = 50.0;
    let w = FRAC_1_SQRT_2;
    let across = r * (1.0 - w);
    let chord = Vec3::new(-w, w, 0.0);
    let side = Vec3::new(-w, -w, 0.0);
    let arc = Curve::Circle(
        Circle::new(
            Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap(),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap(),
    );
    let over = Extent1d::new(0.0, FRAC_PI_2).unwrap();
    for ratio in [0.99, 1.005] {
        let theta = fmath::asin(ratio * BAND / across);
        // the plane's normal, the z axis turned by theta about the chord towards `side`
        let n = Vec3::Z * fmath::cos(theta) + side * fmath::sin(theta);
        let start = Point3::new(r, 0.0, 0.0);
        // a frame whose z axis is `n` and whose origin puts the block's top on the plane
        // through `start`, centred on the chord so the arc is within the face
        let x = chord;
        let y = n.cross(x);
        let mid = start + chord * (0.5 * r * 2.0_f64.sqrt());
        let size = 160.0;
        let height = 5.0;
        let origin = mid - x * (0.5 * size) - y * (0.5 * size) - n * height;
        let frame = Frame::new(origin, n, x).unwrap();
        let m = block(
            &frame,
            [
                Length::from_mm(size),
                Length::from_mm(size),
                Length::from_mm(height),
            ],
            &Document::default(),
        )
        .unwrap();
        judge("arc", &m.body, m.faces.top, &arc, over, ratio);
    }
}

/// A band wider than the resolution: a bump 1.5 resolutions high is within a tolerance of
/// 2e-5 and the answer is `Yes`; the gap proof decides it (its bracket closes), but the trim
/// proof lifts the curve to uv with `pcurve_of` at the resolution, which refuses a curve that
/// far from the plane, so the answer is `Undecided` (research 81 TP-bodyq-a, open).
#[test]
#[ignore = "curve_lies_on_face is Undecided for a curve between the resolution and tol off the plane: the uv lift is at the resolution"]
fn a_bump_off_the_plane_by_more_than_the_resolution_but_within_tol_lies_on_it() {
    let frame = Frame::new(Point3::new(0.0, 0.0, -5.0), Vec3::Z, Vec3::X).unwrap();
    let m = block(
        &frame,
        [
            Length::from_mm(10.0),
            Length::from_mm(6.0),
            Length::from_mm(5.0),
        ],
        &Document::default(),
    )
    .unwrap();
    let h = 1.5e-5;
    let bump = Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![[3.0, 3.0, 0.0], [4.0, 3.0, 2.0 * h], [5.0, 3.0, 0.0]],
            None,
        )
        .unwrap(),
    ));
    let got = curve_lies_on_face(
        &m.body,
        m.faces.top,
        &bump,
        Extent1d::new(0.0, 1.0).unwrap(),
        Length::from_mm(2e-5),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(got, Lies::Yes);
}
