// Written for solidcorex. Apache-2.0.
//! A stop that comes while [`super::plans`] is at work, which a caller's thread sets: here the list
//! of picks sets it as it is read.
#![allow(clippy::unwrap_used)]

use super::*;
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::units::Length;

/// Set after the first face's plan, the stop ends the work at the next pick, whether that is
/// another face or the first again; unset, both picks are planned.
#[test]
fn a_stop_during_the_plans_ends_them_at_the_next_pick() {
    let doc = Document::default();
    let mut own = PlainCx::new();
    let z = scx_num::frame::Frame::new(
        Point3::ORIGIN,
        scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0),
        scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let (r, h) = (Length::from_mm(5.0), Length::from_mm(10.0));
    let m = scx_make::cylinder(&z, r, h, &mut own.cx(&doc)).unwrap();
    for next in [m.faces.top, m.faces.wall] {
        for set in [false, true] {
            let stop = Stop::new();
            let mut cx = own.cx_stopping(&doc, &stop);
            let picks = [m.faces.wall, next].into_iter().enumerate().map(|(k, f)| {
                if set && k == 1 {
                    stop.set();
                }
                f
            });
            let got = plans(&m.body, picks, &mut Budget::unlimited(), &mut cx);
            match got {
                Err(e) => assert!(set && e == LocalError::Stopped, "{e}"),
                Ok(plans) => {
                    assert!(!set);
                    assert_eq!(plans.len(), if next == m.faces.wall { 1 } else { 2 });
                }
            }
        }
    }
}
