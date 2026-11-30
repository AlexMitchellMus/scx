// Written for solidcorex. Apache-2.0.
//! `offset_faces` with `Join::Extend` (research 80 `OF3a`): bodies offset face by face and
//! held to closed-form volumes, the check and equal record bytes on a second run; an inward
//! offset past half the least width is `Collapses` with its overshoot; the unsupported joins
//! and kinds are typed; `outline_touch` reads a clean body as clean.
//!
//! The pin's `offset/tests.rs` volume cases that need no change of topology are ported here
//! as closed forms (its 30 x 20 x 10 block, the top moved out); its step-gap cases need gap
//! closes (research 80 `OF3a` open half).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_local::{LocalCause, LocalError, ReplaceUnsupported};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{
    Join, JoinWhy, Offset, OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported,
    offset_faces, outline_touch,
};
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

fn block(a: f64, b: f64, c: f64) -> scx_make::Made<scx_make::BlockFaces> {
    scx_make::block(&plain(), [mm(a), mm(b), mm(c)], &doc()).unwrap()
}

fn block_faces(m: &scx_make::Made<scx_make::BlockFaces>) -> Vec<FaceId> {
    let mut f = vec![m.faces.bottom, m.faces.top];
    f.extend(m.faces.sides);
    f
}

#[test]
fn the_top_moves_out() {
    // The pin's first case: 30 x 20 x 10, the top out by 2.
    let m = block(30.0, 20.0, 10.0);
    offset(&m.body, &[(m.faces.top, 2.0)], 6000.0 + 1200.0);
}

#[test]
fn a_block_offset_by_d_is_the_block_grown_by_2d() {
    let m = block(30.0, 20.0, 10.0);
    let faces = block_faces(&m);
    for d in [1.0, 2.5, -2.0, -4.5] {
        let want = (30.0 + 2.0 * d) * (20.0 + 2.0 * d) * (10.0 + 2.0 * d);
        offset(&m.body, &all(&faces, d), want);
    }
    // Each face its own distance: the box's sides move independently.
    let mut asks = all(&faces, 0.0);
    for (k, a) in asks.iter_mut().enumerate() {
        a.1 = 0.5 * (k as f64 + 1.0);
    }
    // bottom 0.5, top 1, sides 1.5, 2, 2.5, 3 (y = 0, x = 30, y = 20, x = 0 in the block's order).
    let (x, y, z) = (30.0 + 2.0 + 3.0, 20.0 + 1.5 + 2.5, 10.0 + 0.5 + 1.0);
    let done = off(&m.body, &asks).unwrap();
    close(vol(&done.body), x * y * z);
}

#[test]
fn an_inward_offset_past_half_the_least_width_collapses() {
    let m = block(10.0, 10.0, 10.0);
    let faces = block_faces(&m);
    for (d, short) in [(-6.0, 1.0), (-7.5, 2.5), (-5.0, 0.0)] {
        match off(&m.body, &all(&faces, d)) {
            Err(OffsetError::Collapses { short: s }) => {
                assert!((s - short).abs() <= 1e-9, "{d}: short {s}, want {short}");
            }
            other => panic!("{d}: not a collapse: {:?}", other.map(|r| r.report.work)),
        }
    }
    // A thin slab: the least width decides, not the others.
    let m = block(30.0, 20.0, 4.0);
    match off(&m.body, &all(&block_faces(&m), -3.0)) {
        Err(OffsetError::Collapses { short }) => close(short, 1.0),
        other => panic!("not a collapse: {:?}", other.map(|r| r.report.work)),
    }
}

#[test]
fn a_cylinder_offset_by_d() {
    let m = scx_make::cylinder(&plain(), mm(5.0), mm(10.0), &doc()).unwrap();
    let faces = [m.faces.bottom, m.faces.top, m.faces.wall];
    for d in [1.0, -2.0] {
        offset(
            &m.body,
            &all(&faces, d),
            PI * (5.0 + d) * (5.0 + d) * (10.0 + 2.0 * d),
        );
    }
    // The wall alone, inward past the radius: the surface's collapse, by name.
    match off(&m.body, &[(m.faces.wall, -6.0)]) {
        Err(OffsetError::Faces(OffsetFacesError::Face { .. })) => {}
        other => panic!(
            "not the wall's collapse: {:?}",
            other.map(|r| r.report.work)
        ),
    }
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

#[test]
fn a_non_convex_prism_offset_by_d_extends_every_corner() {
    // The L of 20 x 20 with a 10 x 10 notch: area 300, perimeter 80, five convex corners and
    // one reflex. Mitred (extended) corners add d^2 tan(turn / 2) each: 5 - 1 = 4.
    let pts = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 10.0],
        [10.0, 10.0],
        [10.0, 20.0],
        [0.0, 20.0],
    ];
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(p(a[0], a[1]), p(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc().resolution()).unwrap();
    let made = scx_make::extrude(&region, &plain(), Span::new(mm(0.0), mm(8.0)), &doc()).unwrap();
    let mut faces = vec![made.faces.start, made.faces.end];
    faces.extend(made.faces.walls[0].iter().copied());
    for d in [1.0, -2.0] {
        let area = 300.0 + 80.0 * d + 4.0 * d * d;
        offset(&made.body, &all(&faces, d), area * (8.0 + 2.0 * d));
    }
}

#[test]
fn a_sphere_past_its_radius_collapses_and_its_seam_is_typed() {
    let m = scx_make::sphere(&plain(), mm(10.0), &doc()).unwrap();
    match off(&m.body, &[(m.faces.face, -10.0)]) {
        Err(OffsetError::Faces(OffsetFacesError::Face {
            cause: OffsetSurfaceError::Collapses { .. },
            ..
        })) => {}
        other => panic!(
            "not the sphere's collapse: {:?}",
            other.map(|r| r.report.work)
        ),
    }
    // The replacement does not yet move a sphere's seam and poles (78 LO3): typed, open.
    match off(&m.body, &[(m.faces.face, 2.0)]) {
        Err(OffsetError::Local(LocalError::Unsupported(LocalCause::Replace(
            ReplaceUnsupported::Seam { .. },
        )))) => {}
        other => panic!("not the seam: {:?}", other.map(|r| r.report.work)),
    }
}

#[test]
fn the_unbuilt_joins_and_asks_are_typed() {
    let m = block(10.0, 10.0, 10.0);
    let asks = [(m.faces.top, mm(1.0))];
    let round = with_cx(|cx| offset_faces(&m.body, &asks, Join::Round, cx));
    assert!(matches!(
        round,
        Err(OffsetError::Unsupported(OffsetUnsupported::Join {
            edge: None,
            why: JoinWhy::Round
        }))
    ));
    let none = with_cx(|cx| offset_faces(&m.body, &[], Join::Extend, cx));
    assert!(matches!(none, Err(OffsetError::NoFaces)));
    let twice = off(&m.body, &[(m.faces.top, 1.0), (m.faces.top, 2.0)]);
    assert!(matches!(
        twice,
        Err(OffsetError::Faces(OffsetFacesError::Repeated { .. }))
    ));
}

#[test]
fn a_clean_body_has_no_outline_touch() {
    let m = block(30.0, 20.0, 10.0);
    let done = off(&m.body, &[(m.faces.top, 2.0)]).unwrap();
    for b in [&m.body, &done.body] {
        let found = outline_touch(b, &mut Budget::unlimited(), &Stop::new()).unwrap();
        assert_eq!(found, None);
    }
}
