// Written for solidcorex. Apache-2.0.
//! `sweep_solid` by a turn of a body bounded by planes at any angle to the axis (BB2, the
//! pin's `swept_volume` prism route): the body united with what each front piece of its faces
//! sweeps.
//!
//! Truth, independent of the build: the swept solid's section by each plane square to the
//! axis is the area the body's section (a convex polygon, from the block's corners) sweeps
//! in that plane, so the volume is the integral over height of `sweep_turn`'s truth integral
//! (`swept_area`: the measure of the lengthened arcs on each circle, a union on the circle,
//! integrated over the radius), taken between the heights of the block's corners. No kernel
//! call; orbits that meet the block twice (a circle past a corner) are counted once.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Motion, Route, SweepSolidError, SweepSolidRefusal, Swept, block, sweep_solid};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use crate::sweep_turn::{integrate, swept_area};

fn doc() -> Document {
    Document::default()
}

fn turn_about(
    body: &Brep,
    origin: Point3,
    axis: Vec3,
    angle: f64,
) -> Result<Swept, SweepSolidError> {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    sweep_solid(
        body,
        &Motion::Turn {
            origin,
            axis,
            angle,
        },
        &mut cx,
    )
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn is_solid(body: &Brep) {
    let doc = doc();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let class = scx_check::check(body, &mut cx, Scope::Import)
        .unwrap()
        .class;
    assert_eq!(class, Class::Solid);
}

/// The block of `size` at `frame` (its corner at the origin, along `x`, `y`, `z`).
fn tilted_block(frame: &Frame, size: [f64; 3]) -> Brep {
    block(
        frame,
        size.map(Length::from_mm),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

/// The block's corners in the frame of the axis (origin `o`, `z` along unit `k`).
fn axis_corners(frame: &Frame, size: [f64; 3], o: Point3, k: Vec3) -> Vec<[f64; 3]> {
    let ex = if k.cross(Vec3::X).length() > 0.5 {
        Vec3::X
    } else {
        Vec3::Y
    };
    let x = (ex - k * ex.dot(k)).normalized().unwrap().as_vec();
    let y = k.cross(x);
    let e = [
        frame.x().as_vec() * size[0],
        frame.y().as_vec() * size[1],
        frame.z().as_vec() * size[2],
    ];
    let mut out = Vec::new();
    for i in 0..8 {
        let mut p = frame.origin();
        for (b, ei) in e.iter().enumerate() {
            if i >> b & 1 == 1 {
                p += *ei;
            }
        }
        let d = p - o;
        out.push([d.dot(x), d.dot(y), d.dot(k)]);
    }
    out
}

/// The block's section at height `h` (corners as [`axis_corners`] gives them, bit `b` of the
/// index along edge `b`): a convex polygon, counter-clockwise.
fn section(c: &[[f64; 3]], h: f64) -> Vec<[f64; 2]> {
    let mut pts: Vec<[f64; 2]> = Vec::new();
    for i in 0..8usize {
        for b in 0..3 {
            let j = i | (1 << b);
            if j == i {
                continue;
            }
            let (Some(&p), Some(&q)) = (c.get(i), c.get(j)) else {
                continue;
            };
            if (p[2] - h) * (q[2] - h) <= 0.0 && p[2] != q[2] {
                let t = (h - p[2]) / (q[2] - p[2]);
                pts.push([p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])]);
            }
        }
    }
    let n = pts.len() as f64;
    let m = pts
        .iter()
        .fold([0.0, 0.0], |a, p| [a[0] + p[0] / n, a[1] + p[1] / n]);
    pts.sort_by(|a, b| {
        fmath::atan2(a[1] - m[1], a[0] - m[0]).total_cmp(&fmath::atan2(b[1] - m[1], b[0] - m[0]))
    });
    pts
}

fn slice_truth(frame: &Frame, size: [f64; 3], o: Point3, k: Vec3, angle: f64) -> f64 {
    let c = axis_corners(frame, size, o, k);
    let mut hs: Vec<f64> = c.iter().map(|p| p[2]).collect();
    hs.sort_by(f64::total_cmp);
    hs.dedup();
    hs.windows(2)
        .map(|w| {
            let f = |h: f64| swept_area(&[section(&c, h)], angle);
            let [lo, hi] = [w.first(), w.last()].map(|x| x.copied().unwrap_or(0.0));
            integrate(&f, lo, hi, 1e-9, 10, 1)
        })
        .sum()
}

#[track_caller]
fn close(got: f64, want: f64) {
    assert!(
        (got - want).abs() <= 1e-7 * want.abs(),
        "volume {got}, truth {want}, off by {:e}",
        (got - want) / want
    );
}

/// A block leaning 20 degrees, 10 out from the `z` axis, turned 0.15 rad about it: four of
/// its faces are cut by their characteristic, and some orbits meet the block twice (the
/// pieces' solids overlap, which the union takes once); the volume is the slice truth.
#[test]
fn leaning_block_turned_is_the_slice_truth() {
    let lean = 20f64.to_radians();
    let frame = Frame::new(
        Point3::new(10.0, -0.5, -1.0),
        Vec3::new(fmath::sin(lean), 0.0, fmath::cos(lean)),
        Vec3::new(fmath::cos(lean), 0.0, -fmath::sin(lean)),
    )
    .unwrap();
    let size = [1.5, 1.0, 2.0];
    let body = tilted_block(&frame, size);
    let (o, k, angle) = (Point3::new(0.0, 0.0, 0.0), Vec3::Z, 0.15);
    let s = turn_about(&body, o, k, angle).unwrap();
    assert_eq!(s.route, Route::TurnFaces);
    is_solid(&s.body);
    close(volume(&s.body), slice_truth(&frame, size, o, k, angle));
}

/// The brep-bench bar facing the axis (3 x 4 x 6, leaning 20 degrees, centred 10 out),
/// turned 280 degrees about `z`: most of a turn, so the turned copies of its front pieces
/// reach round behind the body; the volume is the slice truth (where the bench cuts it with
/// a ring sector, SolidCraft's volume is matched to 2e-15).
#[test]
fn a_leaning_bar_turned_most_of_a_turn_is_the_slice_truth() {
    let lean = 20f64.to_radians();
    let (l, w) = (
        Vec3::new(fmath::sin(lean), 0.0, fmath::cos(lean)),
        Vec3::new(fmath::cos(lean), 0.0, -fmath::sin(lean)),
    );
    let o = Point3::new(10.0, 0.0, 0.0) - Vec3::Y * 2.0 - l * 3.0;
    let frame = Frame::new(o, l, w).unwrap();
    let size = [3.0, 4.0, 6.0];
    let body = tilted_block(&frame, size);
    let (o, k, angle) = (Point3::new(0.0, 0.0, 0.0), Vec3::Z, 280f64.to_radians());
    let s = turn_about(&body, o, k, angle).unwrap();
    assert_eq!(s.route, Route::TurnFaces);
    is_solid(&s.body);
    close(volume(&s.body), slice_truth(&frame, size, o, k, angle));
}

/// A vertex on the axis is refused, as the pin refuses it (`Refusal::OnAxis`).
#[test]
fn a_vertex_on_the_axis_is_refused() {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.2, 0.0, 1.0),
        Vec3::X,
    )
    .unwrap();
    let body = tilted_block(&frame, [1.0; 3]);
    assert!(matches!(
        turn_about(&body, Point3::new(0.0, 0.0, 0.0), Vec3::Z, 0.5),
        Err(SweepSolidError::Refused(SweepSolidRefusal::OnAxis { .. }))
    ));
}

/// A unit frame at `origin` whose `z` is along `z` and `x` the part of `x` square to it.
fn frame_along(origin: Point3, z: Vec3, x: Vec3) -> Frame {
    let z = z.normalized().unwrap().as_vec();
    let x = (x - z * x.dot(z)).normalized().unwrap().as_vec();
    Frame::new(origin, z, x).unwrap()
}

/// A cube askew to the `z` axis, 20 out from it, turned 0.6 rad: every face is wholly front
/// or wholly back (the characteristic planes pass far from it), and the front faces make
/// one patch every orbit meets once, so it sweeps as one piece, walls only on the patch's
/// rim (SD50: the face-by-face pieces stood two on each shared wall, and their union met
/// singular contacts there); the volume is the slice truth.
#[test]
fn a_skew_cube_turned_sweeps_its_front_patch_as_one_piece() {
    let frame = frame_along(
        Point3::new(20.0, 2.0, -1.0),
        Vec3::new(0.3, 0.5, 0.81),
        Vec3::new(1.0, -0.2, 0.1),
    );
    let size = [2.0; 3];
    let body = tilted_block(&frame, size);
    let (o, k, angle) = (Point3::new(0.0, 0.0, 0.0), Vec3::Z, 0.6);
    let s = turn_about(&body, o, k, angle).unwrap();
    assert_eq!(s.route, Route::TurnFaces);
    assert_eq!(s.pieces, 1);
    is_solid(&s.body);
    close(volume(&s.body), slice_truth(&frame, size, o, k, angle));
}
