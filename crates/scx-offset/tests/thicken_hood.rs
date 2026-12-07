// Written for solidcorex. Apache-2.0.
//! The pin's hood corner (`issue_1502_thicken_rim_halves`): two NURBS patches, a conic-to-arc
//! ruled strip and a rational patch, stitched along a crease that is tangent at its ends and
//! sharp between. The pin thickens it by 2 either way into a ten-face solid (rows `PF1951`,
//! `PF1954`).
#![allow(clippy::unwrap_used)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::units::Length;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{Join, Thicken, thicken};
use scx_stitch::{Want, stitch};

type P3 = [f64; 3];
const P20: P3 = [31.680702858445635, 30.0, 23.592012766927596];
const P23: P3 = [94.0, 60.0, 70.0];

fn patch(rows: [[P3; 3]; 2], w: [[f64; 3]; 2], vm: f64) -> Brep {
    let pts: Vec<P3> = rows.iter().flatten().copied().collect();
    let s = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, vm, vm, vm]).unwrap(),
        Net::new(2, 3, pts).unwrap(),
        Some(Net::new(2, 3, w.iter().flatten().copied().collect()).unwrap()),
    )
    .unwrap();
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn hood() -> Brep {
    let a = patch(
        [
            [
                P20,
                [19.834329387008736, 30.0, 39.5],
                [2.4186774283160227E-15, 30.0, 39.5],
            ],
            [P23, [47.0, 60.0, 70.0], [0.0, 60.0, 70.0]],
        ],
        [[1.0, 0.8936627288855027, 1.0], [1.0, 1.0, 1.0]],
        0.5,
    );
    let b = patch(
        [
            [
                [33.260610741372545, 30.0, 21.306848033223808],
                [32.510862160493126, 30.0, 22.47722741846382],
                P20,
            ],
            [
                [100.0, 59.151471862576145, 64.06030303803301],
                [100.0, 60.0, 70.0],
                P23,
            ],
        ],
        [
            [1.0, 1.0, 1.0],
            [1.0, core::f64::consts::FRAC_1_SQRT_2, 1.0],
        ],
        1.0,
    );
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    stitch(&[&a, &b], Want::Sheets, &mut cx).unwrap().done.body
}

fn thickened(how: Thicken) -> Result<usize, scx_offset::OffsetError> {
    let s = hood();
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    thicken(&s, how, Join::Extend, &mut cx).map(|d| d.body.faces().len())
}

#[test]
fn the_hood_corner_is_two_faces_on_seven_edges() {
    let s = hood();
    assert_eq!((s.faces().len(), s.edges().len()), (2, 7));
}

/// Pin: `hood_corner_thickened_out_is_a_checked_solid_of_its_volume` and its `in` twin.
/// Refused today: the strip's swept proof (its u and v tangents 24 degrees apart, and the C1
/// knot of the extension at the crease) needs more pairs than the proof allows (`PF1954`),
/// and outwards the crease meet refuses (`PF1951`).
#[test]
#[ignore = "PF1951, PF1954"]
fn the_hood_corner_thickens_to_ten_faces_either_way() {
    for how in [
        Thicken::Out(Length::from_mm(2.0)),
        Thicken::In(Length::from_mm(2.0)),
    ] {
        assert_eq!(thickened(how).unwrap(), 10, "{how:?}");
    }
}
