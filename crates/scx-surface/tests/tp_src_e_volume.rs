// Written for solidcorex. Apache-2.0.
//! The image boxes of the volume maps against their exact closed forms, where the pin's
//! `bounding_boxes` tests (`surface/{bend,unbend,twist}_volume.rs`) read the same shapes:
//! a bend's quarter shell, an unbend's first-quadrant block, a twist's flat and full-turn boxes.
//! Each box must hold every sampled image and stay within a stated slack of the exact box.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::float_cmp)]

use core::f64::consts::FRAC_PI_2;

use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Bend, Twist, VolumeMap};

fn world() -> Frame {
    Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap()
}

fn bend(d: f64) -> VolumeMap {
    VolumeMap::Bend(Bend::new(world(), Length::from_mm(d)).unwrap())
}

fn unbend(d: f64) -> VolumeMap {
    VolumeMap::Unbend(Bend::new(world(), Length::from_mm(d)).unwrap())
}

fn twist(pitch: f64) -> VolumeMap {
    VolumeMap::Twist(Twist::new(world(), Length::from_mm(pitch)).unwrap())
}

fn ext(lo: [f64; 3], hi: [f64; 3]) -> Extent3d {
    Extent3d::from_bounds(lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]).unwrap()
}

/// The box of the images of a grid over `b`.
fn sampled(m: &VolumeMap, b: &Extent3d) -> ([f64; 3], [f64; 3]) {
    let n = 24_u32;
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for i in 0..=n {
        for j in 0..=n {
            for k in 0..=n {
                let t = |a: f64, z: f64, s: u32| a + (z - a) * f64::from(s) / f64::from(n);
                let q = m.map(Point3::new(
                    t(b.x_min(), b.x_max(), i),
                    t(b.y_min(), b.y_max(), j),
                    t(b.z_min(), b.z_max(), k),
                ));
                for (a, c) in [q.x, q.y, q.z].into_iter().enumerate() {
                    lo[a] = lo[a].min(c);
                    hi[a] = hi[a].max(c);
                }
            }
        }
    }
    (lo, hi)
}

/// `out` holds `exact` and is within `slack` of it on every side.
#[track_caller]
fn is_the_box(out: &Extent3d, exact: ([f64; 3], [f64; 3]), slack: f64) {
    let (lo, hi) = exact;
    let got_lo = [out.x_min(), out.y_min(), out.z_min()];
    let got_hi = [out.x_max(), out.y_max(), out.z_max()];
    for a in 0..3 {
        assert!(got_lo[a] <= lo[a] + 1e-12, "{a}: {got_lo:?} vs {lo:?}");
        assert!(got_hi[a] >= hi[a] - 1e-12, "{a}: {got_hi:?} vs {hi:?}");
        assert!(got_lo[a] >= lo[a] - slack, "{a}: {got_lo:?} vs {lo:?}");
        assert!(got_hi[a] <= hi[a] + slack, "{a}: {got_hi:?} vs {hi:?}");
    }
}

/// A bend's quarter shell (radius 1 to 2, a quarter turn, height 1) is the box `[0, 2]^2 x [0, 1]`.
#[test]
fn a_bends_quarter_shell_has_its_exact_box() {
    let m = bend(1.0);
    let b = ext([1.0, 0.0, 0.0], [2.0, FRAC_PI_2, 1.0]);
    let out = m.bound(&b).unwrap();
    is_the_box(&out, ([0.0, 0.0, 0.0], [2.0, 2.0, 1.0]), 1e-9);
    // The sampled box lies inside `[0, 2]^2 x [0, 1]` and reaches the box's far corner's sides.
    let (lo, hi) = sampled(&m, &b);
    assert!(lo[0] > -1e-12 && lo[1] > -1e-12 && hi[0] < 2.0 + 1e-12 && hi[1] < 2.0 + 1e-12);
}

/// An unbend of the first-quadrant block `[1, 2]^2 x [0, 1]` (neutral distance 1) takes radius
/// `r` to its first coordinate and the angle (here `atan(y / x)`) to its second: radius from
/// `sqrt 2` to `sqrt 8`, angle from `atan(1/2)` to `atan 2`.
#[test]
fn an_unbends_quadrant_block_has_its_exact_box() {
    let m = unbend(1.0);
    let b = ext([1.0, 1.0, 0.0], [2.0, 2.0, 1.0]);
    let out = m.bound(&b).unwrap();
    let exact = (
        [2.0_f64.sqrt(), fmath::atan(0.5), 0.0],
        [8.0_f64.sqrt(), fmath::atan(2.0), 1.0],
    );
    is_the_box(&out, exact, 1e-9);
    let (lo, hi) = sampled(&m, &b);
    for a in 0..3 {
        assert!(lo[a] >= exact.0[a] - 1e-12 && hi[a] <= exact.1[a] + 1e-12);
    }
}

/// A twist turns a layer by its height over the pitch, so a box flat at height 0 is its own
/// image; and a box a full turn tall (pitch 4, up to height 5 turns it 1.25 times) holds the
/// circle of its farthest corner, radius `sqrt 2`: the box `[-sqrt 2, sqrt 2]^2`.
#[test]
fn a_twists_flat_box_is_itself_and_its_full_turn_box_is_the_circles() {
    let m = twist(4.0);
    let flat = ext([1.0, 1.0, 0.0], [2.0, 2.0, 0.0]);
    let out = m.bound(&flat).unwrap();
    is_the_box(&out, ([1.0, 1.0, 0.0], [2.0, 2.0, 0.0]), 1e-12);
    let tall = ext([0.0, 0.0, 0.0], [1.0, 1.0, 5.0]);
    let out = m.bound(&tall).unwrap();
    let r = 2.0_f64.sqrt();
    is_the_box(&out, ([-r, -r, 0.0], [r, r, 5.0]), 1e-9);
}
