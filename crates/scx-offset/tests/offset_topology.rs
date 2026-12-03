// Written for solidcorex. Apache-2.0.
//! `offset_faces` where the topology changes (research 80 `OF3b`): bodies of planes whose
//! offset faces cross, vanish or part from a coplanar neighbour, held to closed-form
//! volumes, the check and equal record bytes on a second run; a body that is not convex and
//! is offset past its last solid is `NoSolid`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, Offset, OffsetError, offset_faces};
use scx_planar::{Region, Segment};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn doc() -> Document {
    Document::default()
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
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

fn class(b: &Brep) -> Class {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn off(b: &Brep, asks: &[(FaceId, f64)]) -> Result<Done<Offset>, OffsetError> {
    let asks: Vec<(FaceId, Length)> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    with_cx(|cx| offset_faces(b, &asks, Join::Extend, cx))
}

/// Offsets, then holds the result to its volume, the check and a second run's bytes.
fn offset(b: &Brep, asks: &[(FaceId, f64)], want: f64) -> Brep {
    let done = off(b, asks).unwrap();
    close(vol(&done.body), want);
    assert_eq!(class(&done.body), Class::Solid);
    let again = off(b, asks).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
    done.body
}

fn all(faces: &[FaceId], d: f64) -> Vec<(FaceId, f64)> {
    faces.iter().map(|&f| (f, d)).collect()
}

/// A profile region from its corners, in the frame's (x, y).
fn region(pts: &[[f64; 2]]) -> Region {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p(a[0], a[1]), p(b[0], b[1]))
        })
        .collect();
    Region::new(segs, vec![], doc().resolution()).unwrap()
}

/// The profile (x, z) extruded 20 along y: the body, its two caps, and its walls in the
/// profile's order.
fn side_profile(pts: &[[f64; 2]]) -> (Brep, Vec<FaceId>, Vec<FaceId>) {
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let made = scx_make::extrude(
        &region(pts),
        &frame,
        Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let caps = vec![made.faces.start, made.faces.end];
    (made.body, caps, made.faces.walls[0].clone())
}

#[test]
fn a_split_top_moves_one_half_out_and_in() {
    // 30 x 10 in (x, z), the top split at x = 15; 20 deep.
    let (b, _, w) = side_profile(&[
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 10.0],
        [15.0, 10.0],
        [0.0, 10.0],
    ]);
    offset(&b, &[(w[2], 2.0)], 6000.0 + 15.0 * 2.0 * 20.0);
    offset(&b, &[(w[2], -2.0)], 6000.0 - 15.0 * 2.0 * 20.0);
    offset(&b, &[(w[2], 2.0), (w[3], 2.0)], 6000.0 + 30.0 * 2.0 * 20.0);
    // One half up, the other down: a step face 4 high joins them.
    offset(&b, &[(w[2], 2.0), (w[3], -2.0)], 6000.0);
}

#[test]
fn a_tread_moved_past_its_riser_turns_the_riser_over() {
    // A step: 30 wide, 8 high on the right, 10 high on the left of x = 15; 20 deep.
    let (b, _, w) = side_profile(&[
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 8.0],
        [15.0, 8.0],
        [15.0, 10.0],
        [0.0, 10.0],
    ]);
    // The tread up 3 passes the top by 1: the riser now faces the other way, 1 high.
    offset(&b, &[(w[2], 3.0)], (15.0 * 10.0 + 15.0 * 11.0) * 20.0);
    // Up 2 it meets the top: the riser vanishes and the two faces are one.
    let flush = offset(&b, &[(w[2], 2.0)], 30.0 * 10.0 * 20.0);
    assert_eq!(flush.faces().len(), 6);
}

#[test]
fn a_slot_narrower_than_twice_the_offset_closes() {
    // 30 x 10 in (x, z) with a slot 4 wide and 3 deep at x = 13..17; 20 deep.
    let (b, caps, w) = side_profile(&[
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 10.0],
        [17.0, 10.0],
        [17.0, 7.0],
        [13.0, 7.0],
        [13.0, 10.0],
        [0.0, 10.0],
    ]);
    let mut faces = caps;
    faces.extend(w);
    let closed = offset(&b, &all(&faces, 3.0), 36.0 * 16.0 * 26.0);
    assert_eq!(closed.faces().len(), 6);
    // Out 1 the slot stays open, 2 wide and 3 deep (no change of topology).
    offset(&b, &all(&faces, 1.0), 32.0 * 12.0 * 22.0 - 2.0 * 3.0 * 22.0);
}

#[test]
fn an_l_offset_inward_past_its_short_arm_keeps_the_long_one() {
    // The L of 30 x 20, arms 4 and 10 wide, 8 high: inward past 2 the short arm is gone.
    let made = scx_make::extrude(
        &region(&[
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 4.0],
            [10.0, 4.0],
            [10.0, 20.0],
            [0.0, 20.0],
        ]),
        &plain(),
        Span::new(mm(0.0), mm(8.0)),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    let mut faces = vec![made.faces.start, made.faces.end];
    faces.extend(made.faces.walls[0].iter().copied());
    let left = offset(&made.body, &all(&faces, -3.0), 4.0 * 14.0 * 2.0);
    assert_eq!(left.faces().len(), 6);
    offset(&made.body, &all(&faces, -2.5), 5.0 * 15.0 * 3.0);
    // Past 4 nothing is left, and the L is not convex: no overshoot is measured.
    assert!(matches!(
        off(&made.body, &all(&faces, -5.0)),
        Err(OffsetError::NoSolid)
    ));
}
