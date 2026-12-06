// Written for solidcorex. Apache-2.0.
//! The scx-make helpers SolidCraft calls directly, outside its kernel router (research 88
//! `DC` rows, work group A): joining a profile's arcs on one circle, whether a screw section
//! holds its axis, the screw's turn cap, and where two segments come nearest.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_make::loft::{SegmentsNearest, segment_nearest};
use scx_make::{
    MakeError, Refusal, Screw, ScrewAxis, ScrewFault, Walls, join_circle_arcs, screw,
    screw_holds_axis,
};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{LoopId, Region, Segment, SegmentRef};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The world `z` axis through the origin.
fn z_axis() -> ScrewAxis {
    ScrewAxis {
        origin: Point3::ORIGIN,
        direction: Vec3::Z,
    }
}

/// The world `XZ` plane: the region's `x` is world `x`, its `y` world `z`.
fn xz() -> Frame {
    Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap()
}

fn rectangle(lo: [f64; 2], hi: [f64; 2]) -> Region {
    let c = [
        [lo[0], lo[1]],
        [hi[0], lo[1]],
        [hi[0], hi[1]],
        [lo[0], hi[1]],
    ];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (c[i], c[(i + 1) % 4]);
            Segment::line(p(a[0], a[1]), p(b[0], b[1]))
        })
        .collect();
    Region::new(segs, vec![], Document::default().resolution()).unwrap()
}

fn disk(c: [f64; 2], r: f64) -> Region {
    Region::new(
        vec![Segment::circle(p(c[0], c[1]), r, Sense::Forward)],
        vec![],
        Document::default().resolution(),
    )
    .unwrap()
}

/// A circle drawn as two half arcs between two lines is one arc run: the arcs join into the
/// arc through both, standing for both, and the lines are kept (the pin's
/// `join_profile_arcs` / `join_circle_runs`, #18538).
#[test]
fn arcs_on_one_circle_join_through_the_public_helper() {
    let c = p(0.0, 0.0);
    let (a, b, d) = (p(1.0, 0.0), p(0.0, 1.0), p(-1.0, 0.0));
    let loop_ = [
        Segment::arc(c, a, b, Sense::Forward),
        Segment::arc(c, b, d, Sense::Forward),
        Segment::line(d, p(-1.0, -2.0)),
        Segment::line(p(-1.0, -2.0), a),
    ];
    let runs = join_circle_arcs(&loop_);
    assert_eq!(runs.len(), 3, "{runs:?}");
    assert_eq!(runs[0].segment, Segment::arc(c, a, d, Sense::Forward));
    assert_eq!(runs[0].members, vec![0, 1]);
    assert_eq!(runs[1].members, vec![2]);
    assert_eq!(runs[2].members, vec![3]);
}

/// Skew segments come nearest inside both; the share and the distance are exact here.
#[test]
fn skew_segments_come_nearest_inside_both() {
    let got = segment_nearest(
        Point3::new(-1.0, 0.0, 0.0),
        Point3::new(3.0, 0.0, 0.0),
        Point3::new(0.0, -1.0, 2.0),
        Point3::new(0.0, 1.0, 2.0),
    );
    assert_eq!(
        got,
        SegmentsNearest {
            along: 0.25,
            distance: 2.0
        }
    );
}

/// Past an end the share is clamped to the end; parallel segments and a point are read too.
#[test]
fn segments_nearest_at_ends_parallel_and_points() {
    let o = Point3::ORIGIN;
    let x = Point3::new(1.0, 0.0, 0.0);
    // the second segment beyond the first's end
    let got = segment_nearest(
        o,
        x,
        Point3::new(3.0, -1.0, 0.0),
        Point3::new(3.0, 1.0, 0.0),
    );
    assert_eq!(got.along, 1.0);
    assert!((got.distance - 2.0).abs() <= 1e-15, "{got:?}");
    // parallel, one above the other: the distance is the gap
    let got = segment_nearest(o, x, Point3::new(0.5, 0.0, 1.0), Point3::new(2.0, 0.0, 1.0));
    assert!((got.distance - 1.0).abs() <= 1e-15, "{got:?}");
    // a point against a segment
    let q = Point3::new(0.5, 2.0, 0.0);
    let got = segment_nearest(o, x, q, q);
    assert_eq!(got.along, 0.5);
    assert!((got.distance - 2.0).abs() <= 1e-15, "{got:?}");
}

/// A section on a plane through the axis, one side of it, holds the axis; one touching it
/// along an edge does too (the pin's `screw_section_holds_axis`).
#[test]
fn a_section_beside_its_axis_holds_it() {
    assert_eq!(
        screw_holds_axis(&rectangle([2.0, 0.0], [3.0, 1.0]), &xz(), z_axis()),
        Ok(true)
    );
    assert_eq!(
        screw_holds_axis(&rectangle([-3.0, 0.0], [-2.0, 1.0]), &xz(), z_axis()),
        Ok(true)
    );
    assert_eq!(
        screw_holds_axis(&rectangle([0.0, 0.0], [1.0, 1.0]), &xz(), z_axis()),
        Ok(true)
    );
    // an axis in the plane but not the frame's own: x = 5 on the XZ plane, direction -z
    let off = ScrewAxis {
        origin: Point3::new(5.0, 0.0, 7.0),
        direction: -Vec3::Z,
    };
    assert_eq!(
        screw_holds_axis(&disk([8.0, 0.0], 1.0), &xz(), off),
        Ok(true)
    );
}

/// An axis out of the section's plane is not held: the screw sweeps such a section across
/// the helix instead.
#[test]
fn an_axis_out_of_the_plane_is_not_held() {
    let xy = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    assert_eq!(
        screw_holds_axis(&rectangle([2.0, 0.0], [3.0, 1.0]), &xy, z_axis()),
        Ok(false)
    );
    // parallel to the plane but off it
    let parallel = ScrewAxis {
        origin: Point3::new(0.0, 1.0, 0.0),
        direction: Vec3::Z,
    };
    assert_eq!(
        screw_holds_axis(&rectangle([2.0, 0.0], [3.0, 1.0]), &xz(), parallel),
        Ok(false)
    );
}

/// A section across the axis in its plane is refused, as the screw refuses it, at the segment
/// reaching the near side; an axis with no direction is refused.
#[test]
fn a_section_across_its_axis_is_refused_as_the_screw_refuses_it() {
    let across = rectangle([-1.0, 0.0], [3.0, 1.0]);
    let got = screw_holds_axis(&across, &xz(), z_axis());
    let Err(MakeError::Refused(Refusal::Screw(ScrewFault::Axis { at }))) = got else {
        panic!("{got:?}");
    };
    let built = screw(
        &across,
        &xz(),
        z_axis(),
        &Screw {
            pitch: 4.0,
            turns: 1.0,
            law: vec![],
            walls: Walls::Pieces,
        },
        &mut PlainCx::new().cx(&Document::default()),
    );
    assert!(
        matches!(
            built,
            Err(MakeError::Refused(Refusal::Screw(ScrewFault::Axis { .. })))
        ),
        "{built:?}"
    );
    // the bottom edge, from (-1, 0) to (3, 0), is the first reaching past the axis
    assert_eq!(
        at,
        SegmentRef {
            in_loop: LoopId::Outer,
            segment: 0
        }
    );
    let none = ScrewAxis {
        origin: Point3::ORIGIN,
        direction: Vec3::ZERO,
    };
    assert_eq!(
        screw_holds_axis(&across, &xz(), none),
        Err(MakeError::Refused(Refusal::Screw(ScrewFault::AxisLine)))
    );
}

/// The pin's `SCREW_MAX_TURNS` (1500): a screw of more turns is refused before anything is
/// placed (pin smlib `sweep_tests` "too many turns").
#[test]
fn a_screw_past_the_turn_cap_is_refused() {
    assert_eq!(Screw::MAX_TURNS, 1500.0);
    let run = |turns: f64| {
        screw(
            &rectangle([2.0, 0.0], [3.0, 1.0]),
            &xz(),
            z_axis(),
            &Screw {
                pitch: 2.0,
                turns,
                law: vec![],
                walls: Walls::Pieces,
            },
            &mut PlainCx::new().cx(&Document::default()),
        )
    };
    let past = Screw::MAX_TURNS + 1.0;
    assert_eq!(
        run(past).err(),
        Some(MakeError::Refused(Refusal::Screw(
            ScrewFault::TooManyTurns { turns: past }
        )))
    );
}
