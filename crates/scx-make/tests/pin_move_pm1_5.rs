// Written for solidcorex. Apache-2.0.
//! Truth tests for fixes in the pin move to solidcore 42fdff6544 (research 80 `PM1-5 as
//! built`) that scx already gets right, against closed forms, not the pin's numbers.
//!
//! - #23423 (solidcore#3386): a pointed cone moved far from the origin stays valid.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::cone;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};

fn doc() -> Document {
    Document::default()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = doc();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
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

fn clean_solid(b: &Brep, what: &str) {
    let found = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap());
    assert!(
        found.is_clean(),
        "{what}: {:?} {:?}",
        found.list,
        found.undecided
    );
    assert_eq!(
        found.class,
        Class::Solid,
        "{what}: {:?} vol {}",
        found.class,
        vol(b)
    );
}

/// #23423: a cone of base radius 3 and height 7 to its apex, on or off the axes, at the
/// origin and moved 1e3 to 1e6 away along a skew direction, is a valid solid of volume
/// `pi r^2 h / 3`; so is the apex at the bottom.
#[test]
fn a_pointed_cone_far_from_the_origin_stays_valid() {
    let (r, h) = (3.0, 7.0);
    let want = PI * r * r * h / 3.0;
    for far in [0.0, 1e3, 1e4, 1e5, 1e6] {
        for z in [Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, -2.0, 0.5)] {
            let origin = Point3::new(far * 0.6, -far * 0.48, far * 0.64);
            let frame = Frame::new(origin, z, Vec3::new(0.3, 0.2, -1.0)).unwrap();
            for radii in [[mm(r), mm(0.0)], [mm(0.0), mm(r)]] {
                let what = format!("{far} {z:?} {:?}", radii.map(Length::mm));
                let body = cone(&frame, radii, mm(h), &mut PlainCx::new().cx(&doc()))
                    .unwrap()
                    .body;
                clean_solid(&body, &what);
                let v = vol(&body);
                assert!((v - want).abs() <= 1e-9 * want, "{what}: {v} vs {want}");
            }
        }
    }
}
