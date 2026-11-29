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

#[test]
fn a_curves_own_enclosure_is_tighter_than_its_world_box() {
    use scx_curve::{Circle, Line};
    use scx_num::frame::Sense;
    // A line along the frame's z at u = 2, v = -0.3 (the long edge of a thin block), under a
    // bend then unbend of d = 0.4 in a skew frame: its world box turned back reaches the
    // axis, its own enclosure does not.
    let chain = VolumeMap::Chain(Arc::from([bend(0.4), unbend(0.4)]));
    let (a, b) = (at([2.0, -0.3, 0.0]), at([2.0, -0.3, 2.0]));
    let l = Curve::Line(Line::new(a, b - a).unwrap());
    let span = Extent1d::new(0.0, 1.0).unwrap();
    let world = Extent3d::from_bounds(
        a.x.min(b.x),
        a.y.min(b.y),
        a.z.min(b.z),
        a.x.max(b.x),
        a.y.max(b.y),
        a.z.max(b.z),
    )
    .and_then(|e| e.expanded(1e-9))
    .unwrap();
    assert_eq!(chain.stretch(&world), None);
    let own = chain.stretch_curve(&l, span, 1e-9).unwrap();
    // The bend's `u / d` then the unbend's `max(1, d / r)`: 2.0 / 0.4 times 1.
    assert!((5.0..=5.001).contains(&own), "{own}");
    // On the axis, truly: no bound.
    let on = Curve::Line(
        Line::new(
            at([0.0, 0.0, 0.0]),
            at([0.0, 0.0, 1.0]) - at([0.0, 0.0, 0.0]),
        )
        .unwrap(),
    );
    assert_eq!(unbend(0.4).stretch_curve(&on, span, 1e-9), None);
    // An arc about the axis of radius 2 over 1.5 rad has a bound (the interval sine and
    // cosine lose their tie, so it is above the exact 1: at most `d / 0.14`), where a
    // thin world box of it could reach the axis.
    let f = skew();
    let arc_frame = Frame::new(at([0.0, 0.0, 0.5]), *f.z(), *f.x()).unwrap();
    let arc = Curve::Circle(Circle::new(arc_frame, mm(2.0), Sense::Forward).unwrap());
    let k = unbend(0.4)
        .stretch_curve(&arc, Extent1d::new(0.0, 1.5).unwrap(), 1e-9)
        .unwrap();
    assert!((1.0..=3.0).contains(&k), "{k}");
}
