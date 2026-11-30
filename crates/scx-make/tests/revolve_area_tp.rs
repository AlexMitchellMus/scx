// Written for solidcorex. Apache-2.0.
//! Truth test for the areas of a swept profile's faces (TP-sctests-a, research 81 §47; 83 §5):
//! the pin's `precise_area_holds_its_accuracy`. A rectangle `r in [5, 5 sqrt 2]`,
//! `h in [0, 5]` turned a quarter about the axis makes two quarter annuli (area
//! `pi (50 - 25) / 4 = 6.25 pi` each), the two cylinder walls (`r theta h`) and the two caps
//! (`5 (5 sqrt 2 - 5)`). Each face's area holds every accuracy from 1e-2 to 1e-10, in a frame
//! on the axes and in one off every axis far from the origin, from a turn that starts at
//! angle 0 and from one that starts across the plane's own axes at 45 degrees (where the pin's
//! iso-u integral ran across the annulus and its inner arc turned in `u` at its middle).
//! No number is read from the pin or from an earlier run of scx.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_brep::op::Scratch;
use scx_brep::{Brep, Document};
use scx_make::{Turn, revolve};
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

fn rectangle() -> Region {
    let r1 = 5.0 * 2f64.sqrt();
    let p = [[5.0, 0.0], [r1, 0.0], [r1, 5.0], [5.0, 5.0]];
    let loop_: Vec<Segment> = (0..4)
        .map(|i| Segment::line(Point2::from(p[i]), Point2::from(p[(i + 1) % 4])))
        .collect();
    Region::new(loop_, vec![], Document::default().resolution()).unwrap()
}

fn swept(frame: &Frame, from: f64) -> Brep {
    revolve(
        &rectangle(),
        frame,
        Turn::Partial {
            from,
            to: from + PI / 2.0,
        },
        &Document::default(),
    )
    .unwrap()
    .body
}

#[test]
fn quarter_annuli_and_their_walls_hold_every_requested_accuracy() {
    let r1 = 5.0 * 2f64.sqrt();
    let mut want = vec![
        // the two caps
        5.0 * (r1 - 5.0),
        5.0 * (r1 - 5.0),
        // the two quarter annuli
        6.25 * PI,
        6.25 * PI,
        // the inner and the outer wall: radius times angle times height
        5.0 * (PI / 2.0) * 5.0,
        r1 * (PI / 2.0) * 5.0,
    ];
    want.sort_by(f64::total_cmp);
    let plain = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let tilted = Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap();
    for (name, frame) in [("plain", plain), ("tilted", tilted)] {
        for from in [0.0, FRAC_PI_4, 2.0] {
            let body = swept(&frame, from);
            for e in 2..=10 {
                let acc = 10f64.powi(-e);
                let mut got: Vec<(f64, f64)> = body
                    .faces()
                    .map(|f| {
                        let a = face_area(
                            f,
                            RelAccuracy::new(acc).unwrap(),
                            &mut Scratch::new(),
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        )
                        .unwrap();
                        (a.value, a.error)
                    })
                    .collect();
                got.sort_by(|a, b| a.0.total_cmp(&b.0));
                assert_eq!(got.len(), want.len(), "{name} from {from}");
                for ((value, error), truth) in got.iter().zip(&want) {
                    let miss = (value - truth).abs();
                    assert!(
                        miss <= acc * truth,
                        "{name} from {from} 1e-{e}: {value} against {truth}"
                    );
                    assert!(
                        miss <= error + 1e-13 * truth,
                        "{name} from {from} 1e-{e}: miss {miss:e} beyond stated {error:e}"
                    );
                }
            }
        }
    }
}
