// Written for solidcorex. Apache-2.0.
//! The bodies of the wound faces' tests: sleeves, rods, cones, balls and rings with grooves
//! swept along a helix, from plain values.
#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    dead_code
)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_make::{LawPoint, Screw, ScrewAxis, Turn, cylinder, revolve, screw, sphere, torus};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The frame whose `x` is the radius and whose `y` is the height along the world's `z`, moved
/// to `at`.
pub fn meridian(at: Point3) -> Frame {
    Frame::new(at, -Vec3::Y, Vec3::X).unwrap()
}

pub fn polygon(points: &[(f64, f64)], doc: &Document) -> Region {
    let n = points.len();
    let at = |k: usize| Point2::new(points[k % n].0, points[k % n].1);
    let sides = (0..n).map(|k| Segment::line(at(k), at(k + 1))).collect();
    Region::new(sides, vec![], doc.resolution()).unwrap()
}

/// `profile` (radius, height) turned whole about the axis.
pub fn turned(profile: &[(f64, f64)], at: Point3, doc: &Document) -> Brep {
    let region = polygon(profile, doc);
    let mut cx = PlainCx::new();
    revolve(&region, &meridian(at), Turn::Full, &mut cx.cx(doc))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body
}

/// A tube, 6 inside and 12 high, whose outside is 10 at its ends and bulges between them on a
/// spline: its wall is a closed net in the file.
pub fn barrel(doc: &Document) -> Brep {
    let p = |x, y| Point2::new(x, y);
    let sides = vec![
        Segment::line(p(6.0, 0.0), p(10.0, 0.0)),
        Segment::cubic(p(10.0, 0.0), p(10.4, 4.0), p(10.4, 8.0), p(10.0, 12.0)),
        Segment::line(p(10.0, 12.0), p(6.0, 12.0)),
        Segment::line(p(6.0, 12.0), p(6.0, 0.0)),
    ];
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let mut cx = PlainCx::new();
    revolve(
        &region,
        &meridian(Point3::ORIGIN),
        Turn::Full,
        &mut cx.cx(doc),
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .body
}

/// `profile` (radius, height) swept along a helix of `pitch` (negative: left-handed) and
/// `turns`, moving out by `widen` a turn.
pub fn coil(
    profile: &[(f64, f64)],
    pitch: f64,
    turns: f64,
    widen: f64,
    at: Point3,
    doc: &Document,
) -> Brep {
    let region = polygon(profile, doc);
    let law = if widen == 0.0 {
        vec![]
    } else {
        [0.0, turns]
            .map(|turn| LawPoint {
                turn,
                offset: widen * turn,
            })
            .to_vec()
    };
    let frame = meridian(at);
    let motion = Screw { pitch, turns, law };
    let mut cx = PlainCx::new();
    let axis = ScrewAxis::of(&frame);
    screw(&region, &frame, axis, &motion, &mut cx.cx(doc))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body
}

pub fn less(a: &Brep, b: &Brep, doc: &Document) -> Brep {
    let mut cx = PlainCx::new();
    boolean(a, b, BooleanOp::Subtract, &mut cx.cx(doc))
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body
}

/// A rod of radius `r` along `axis` from `at`.
pub fn rod(at: Point3, axis: Vec3, x: Vec3, r: f64, h: f64, doc: &Document) -> Brep {
    let frame = Frame::new(at, axis, x).unwrap();
    let mut cx = PlainCx::new();
    let (r, h) = (Length::from_mm(r), Length::from_mm(h));
    cylinder(&frame, r, h, &mut cx.cx(doc)).unwrap().body
}

pub fn ball(r: f64, doc: &Document) -> Brep {
    let mut cx = PlainCx::new();
    sphere(&Frame::WORLD, Length::from_mm(r), &mut cx.cx(doc))
        .unwrap()
        .body
}

/// A ring about `axis`.
pub fn ring(axis: Vec3, x: Vec3, major: f64, minor: f64, doc: &Document) -> Brep {
    let frame = Frame::new(Point3::ORIGIN, axis, x).unwrap();
    let mut cx = PlainCx::new();
    let (a, b) = (Length::from_mm(major), Length::from_mm(minor));
    torus(&frame, a, b, &mut cx.cx(doc)).unwrap().body
}

/// The issue's sleeve, 28.6/31.0 x 8, less its V thread of pitch 0.75.
pub fn sleeve(turns: f64, doc: &Document) -> Brep {
    let o = Point3::ORIGIN;
    let blank = turned(
        &[(28.6, 0.0), (31.0, 0.0), (31.0, 8.0), (28.6, 8.0)],
        o,
        doc,
    );
    let v = [(28.4, 1.0), (29.05, 1.325), (28.4, 1.65)];
    less(&blank, &coil(&v, 0.75, turns, 0.0, o, doc), doc)
}

/// The issue's square groove: a tube 10 to 14, high enough, less a groove `r` 9.5 to 11,
/// `z` 1 to 2, of pitch 2.
pub fn square(turns: f64, doc: &Document) -> Brep {
    let o = Point3::ORIGIN;
    let h = (2.0 * turns + 4.0).max(10.0);
    let blank = turned(&[(10.0, 0.0), (14.0, 0.0), (14.0, h), (10.0, h)], o, doc);
    let p = [(9.5, 1.0), (11.0, 1.0), (11.0, 2.0), (9.5, 2.0)];
    less(&blank, &coil(&p, 2.0, turns, 0.0, o, doc), doc)
}
