// Written for solidcorex. Apache-2.0.
//! The stretch bound holds the Jacobian, grows near the unbend's axis and has none on it.

use std::sync::Arc;

use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

use super::super::{Bend, Twist};
use super::*;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A frame leaning off every world axis.
fn skew() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(1.0, 1.0, 2.0),
        Vec3::new(1.0, -1.0, 0.0),
    )
    .unwrap()
}

fn bend(d: f64) -> VolumeMap {
    VolumeMap::Bend(Bend::new(skew(), mm(d)).unwrap())
}

fn unbend(d: f64) -> VolumeMap {
    VolumeMap::Unbend(Bend::new(skew(), mm(d)).unwrap())
}

fn twist(p: f64) -> VolumeMap {
    VolumeMap::Twist(Twist::new(skew(), mm(p)).unwrap())
}

/// The point at the skew frame's local coordinates.
fn at(c: [f64; 3]) -> Point3 {
    to_world(&skew(), c)
}

#[test]
fn stretch_bounds_the_jacobian() {
    let b = Extent3d::from_bounds(0.5, -3.0, -1.0, 4.0, 2.0, 3.0).unwrap();
    let maps = [
        bend(1.5),
        twist(-2.0),
        VolumeMap::Chain(Arc::from([bend(2.0), twist(3.0)])),
    ];
    let dirs = [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 1.0, 1.0) * (1.0 / 3.0_f64.sqrt()),
        Vec3::new(1.0, -2.0, 0.5) * (1.0 / 5.25_f64.sqrt()),
    ];
    for m in &maps {
        let k = m.stretch(&b).unwrap();
        for i in 0..=4 {
            for j in 0..=4 {
                let s = f64::from(i) / 4.0;
                let r = f64::from(j) / 4.0;
                let q = Point3::new(0.5 + 3.5 * s, -3.0 + 5.0 * r, -1.0 + 4.0 * s * r);
                for d in dirs {
                    assert!(m.push(q, d).length() <= k * (1.0 + 1e-12), "{m:?} at {q:?}");
                }
            }
        }
    }
    // The unbend's stretch grows as the box nears its axis, and has none on it.
    let near = Extent3d::from_bounds(-0.1, -0.1, 0.0, 0.1, 0.1, 1.0).unwrap();
    let world = |d: f64| VolumeMap::Unbend(Bend::new(Frame::WORLD, mm(d)).unwrap());
    assert_eq!(world(1.0).stretch(&near), None);
    let on_axis = Extent3d::from_point(at([0.0, 0.0, 0.3])).and_then(|b| b.expanded(0.01));
    assert_eq!(unbend(1.0).stretch(&on_axis.unwrap()), None);
    let off = Extent3d::from_bounds(1.0, 1.0, 1.0, 2.0, 2.0, 2.0).unwrap();
    let k = world(3.0).stretch(&off).unwrap();
    assert!((k - 3.0 / 2.0_f64.sqrt()).abs() <= 1e-12, "{k}");
}
