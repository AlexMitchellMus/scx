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
use scx_brep::op::PlainCx;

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
        &mut PlainCx::new().cx(&Document::default()),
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

fn ring_profile() -> Region {
    let p = [[2.0, 0.0], [5.0, 0.0], [5.0, 4.0], [2.0, 4.0]];
    let loop_: Vec<Segment> = (0..4)
        .map(|i| Segment::line(Point2::from(p[i]), Point2::from(p[(i + 1) % 4])))
        .collect();
    Region::new(loop_, vec![], Document::default().resolution()).unwrap()
}

/// Pin #24043 (a partial revolve's flat ring faces have their exact area at every angle): a
/// rectangle `r in [2, 5]`, `h in [0, 4]` turned by `theta` makes two flat ring sectors of area
/// `theta (25 - 4) / 2`, walls `2 theta 4` and `5 theta 4`, and two caps `3 x 4`, at every
/// angle from 30 to 300 degrees and at 2 and 4 radians, in a frame on the axes and in one far
/// off every axis. No number is read from the pin.
#[test]
fn a_partial_revolves_ring_sectors_have_their_exact_area_at_every_angle() {
    let plain = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let far = Frame::new(
        Point3::new(-3100.0, 870.0, 4400.0),
        Vec3::new(-2.0, 1.0, 0.5),
        Vec3::new(0.25, 1.0, 1.0),
    )
    .unwrap();
    let mut turns: Vec<f64> = (1..=10).map(|k| f64::from(k * 30).to_radians()).collect();
    turns.extend([2.0, 4.0]);
    for (name, frame) in [("plain", &plain), ("far", &far)] {
        for &theta in &turns {
            let body = revolve(
                &ring_profile(),
                frame,
                Turn::Partial {
                    from: 0.0,
                    to: theta,
                },
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap()
            .body;
            let mut want = vec![
                12.0,
                12.0,
                theta * 21.0 / 2.0,
                theta * 21.0 / 2.0,
                2.0 * theta * 4.0,
                5.0 * theta * 4.0,
            ];
            want.sort_by(f64::total_cmp);
            let acc = 1e-9;
            let mut got: Vec<f64> = body
                .faces()
                .map(|f| {
                    face_area(
                        f,
                        RelAccuracy::new(acc).unwrap(),
                        &mut Scratch::new(),
                        &mut Budget::unlimited(),
                        &Stop::new(),
                    )
                    .unwrap()
                    .value
                })
                .collect();
            got.sort_by(f64::total_cmp);
            assert_eq!(got.len(), want.len(), "{name} {theta}");
            for (g, w) in got.iter().zip(&want) {
                assert!(
                    (g - w).abs() <= acc * w,
                    "{name} {theta}: {got:?} vs {want:?}"
                );
            }
        }
    }
}
