// Written for solidcorex. Apache-2.0.
//! Every face of a threaded rod moved into it by more than the land between two turns is wide:
//! the flanks pass each other, and the body once built there held 289.387 for the 214.515 its
//! dimensions give, with a clean check (row PF11388). The reading of the flanks' own sweeps
//! (row PF10146) refuses it, and stays where row PF11509 took it from the questions asked of a
//! finished body.
#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::Proofs;
use scx_make::{Screw, ScrewAxis, screw};
use scx_offset::{Join, offset_faces};
use scx_planar::Region;

use crate::blunt_end::with;
use crate::sc_b11::{cylinder, frame, mm, polygon, vol, with_cx};

/// The rod's radius and height, and the thread's pitch.
const ROD: f64 = 6.0;
const HIGH: f64 = 7.0;
const PITCH: f64 = 1.75;

#[test]
fn a_threaded_rod_moved_in_past_its_land_is_no_wrong_body() {
    let root = 3.0_f64.sqrt();
    let (low, top) = (ROD - 5.0 * root / 16.0 * PITCH, ROD + 0.05 * PITCH);
    let half = PITCH / 8.0;
    let wide = half + (top - low) / root;
    let groove = with_cx(|cx| {
        let section = polygon(&[
            [low, -PITCH - half],
            [top, -PITCH - wide],
            [top, -PITCH + wide],
            [low, -PITCH + half],
        ]);
        let region = Region::new(section, vec![], cx.doc.resolution()).unwrap();
        let place = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let motion = Screw {
            pitch: PITCH,
            turns: HIGH / PITCH + 2.3,
            law: vec![],
        };
        screw(&region, &place, ScrewAxis::of(&place), &motion, cx)
            .unwrap()
            .body
    });
    let rod = cylinder([0.0; 3], [0.0, 0.0, 1.0], ROD, HIGH);
    let rod = with(Proofs::Sample, |cx| {
        boolean(&rod, &groove, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    assert!(vol(&rod) < PI * ROD * ROD * HIGH);
    let asks: Vec<_> = rod.faces().map(|f| (f.id(), mm(-1.2))).collect();
    let made = with(Proofs::Sample, |cx| {
        offset_faces(&rod, &asks, Join::Extend, cx)
    });
    if let Ok(made) = made {
        let v = vol(&made.body);
        assert!((v - 214.515).abs() < 1e-3, "{v}");
    }
}
