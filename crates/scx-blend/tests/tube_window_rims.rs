// Written for solidcorex. Apache-2.0.
//! Row `PF10810`: a window through a tube's wall, its rims alone rounded or chamfered.
//!
//! The tube is a cylinder of radius 10 about z, z -10 to 10, with a bore about its axis: tapered,
//! radius 6 at the top and opening 5 degrees downwards, or straight, radius 7. The window is z -2.5
//! to 2.5 between the half planes through the axis and (+-6, -8). Its convex edges are its rim outside
//! and its rim inside, four edges each; its concave ones are the four through the wall.
//!
//! **Rims alone.** At each of the window's corners two rim blends meet beside a concave edge
//! that stays sharp. On the tapered bore their rails reach that edge 0.0038 mm apart at chamfer 1
//! and 0.022 at radius 1, so one of them runs on past it round its circle on the window's flat.
//!
//! The volumes are integrated outside the kernel over height and radius, the angle solved at each: what is left
//! of the tube once each bevel has taken what lies past it, a chamfer's distances measured
//! along each face's section square to the edge (Brett, D59), a round's surface the envelope
//! of its rolling ball.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{
    circle, cut, edges_at, extrude_in, extrude_xy, frame, mm, polygon, revolve_in, sound, vol,
};

#[derive(Debug, Clone, Copy, PartialEq)]
enum Bore {
    Tapered,
    Straight,
}

impl Bore {
    fn radius(self, z: f64) -> f64 {
        match self {
            Self::Tapered => 6.0 + (10.0 - z) * fmath::tan(PI / 36.0),
            Self::Straight => 7.0,
        }
    }
}

/// The tube with its window, the outer cylinder's seam at `seam` degrees from x.
fn tube(bore: Bore, seam: f64) -> Brep {
    let (s, c) = (fmath::sin(seam.to_radians()), fmath::cos(seam.to_radians()));
    let rod = extrude_in(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [c, s, 0.0]),
        circle([0.0, 0.0], 10.0),
        Vec::new(),
        -10.0,
        10.0,
    );
    let window = extrude_xy(
        polygon(&[[0.0, 0.0], [-12.0, -16.0], [12.0, -16.0]]),
        Vec::new(),
        -2.5,
        2.5,
    );
    // the bore's profile, radius along x and height along the frame's y
    let hole = revolve_in(
        &frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]),
        polygon(&[
            [0.0, -10.0],
            [bore.radius(-10.0), -10.0],
            [bore.radius(10.0), 10.0],
            [0.0, 10.0],
        ]),
    );
    cut(&cut(&rod, &window), &hole)
}

/// The window's rims, outside and inside.
fn rims(b: &Brep, bore: Bore) -> Vec<EdgeId> {
    let mut at = Vec::new();
    for z in [-2.5, 2.5] {
        at.push([0.0, -10.0, z]);
        at.push([0.0, -bore.radius(z), z]);
    }
    for r in [10.0, bore.radius(0.0)] {
        at.extend([-1.0, 1.0].map(|s| [s * 0.6 * r, -0.8 * r, 0.0]));
    }
    edges_at(b, &at)
}

fn blended(b: &Brep, edges: Vec<EdgeId>, size: Size, proofs: Proofs) -> Result<Brep, InsertError> {
    let section = match size {
        Size::Chamfer(_) => Section::Chord,
        _ => Section::Circle,
    };
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    let doc = Document::default();
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], &mut cx).map(|d| d.done.body)
}

fn chamfer(d: f64) -> Size {
    Size::Chamfer(Chamfer::Equal(mm(d)))
}

/// `out` is one clean solid of `faces` faces and volume `truth`, to `within`.
fn is(what: &str, out: &Brep, faces: usize, truth: f64, within: f64) {
    sound(what, out);
    assert_eq!(out.faces().len(), faces, "{what}");
    let v = vol(out);
    assert!((v - truth).abs() < within, "{what}: {v}, not {truth}");
}

/// The rims alone chamfered, at sizes up to the wall's: the volumes to 1e-6 but for the bevel along the
/// slanted edge, a net held to the resolution.
#[test]
fn the_rims_of_a_window_in_a_tapered_tube_are_chamfered() {
    let b = tube(Bore::Tapered, 90.0);
    for (d, truth) in [
        (0.1, 3127.518876),
        (0.5, 3119.586870),
        (1.0, 3093.549997),
        (1.3, 3068.611698),
    ] {
        let out = blended(&b, rims(&b, Bore::Tapered), chamfer(d), Proofs::Sample).unwrap();
        is(&format!("chamfer {d}"), &out, 16, truth, 1e-4);
    }
}

#[test]
fn the_rims_of_a_window_in_a_tapered_tube_are_rounded() {
    let b = tube(Bore::Tapered, 90.0);
    for (r, truth) in [(0.1, 3127.700751), (0.5, 3124.323107), (1.0, 3113.355090)] {
        let size = Size::Radius(mm(r));
        let out = blended(&b, rims(&b, Bore::Tapered), size, Proofs::Sample).unwrap();
        is(&format!("round {r}"), &out, 16, truth, 1e-4);
    }
}

/// Wherever the cylinder's seam lies (clear of the window, across it, on its corner) and in
/// both modes the body is the same.
#[test]
fn the_rims_come_out_the_same_wherever_the_seam_lies() {
    let corner = -fmath::acos(0.6).to_degrees();
    for (seam, proofs) in [
        (-90.0, Proofs::Sample),
        (corner, Proofs::Sample),
        (90.0, Proofs::Prove),
    ] {
        let b = tube(Bore::Tapered, seam);
        let out = blended(&b, rims(&b, Bore::Tapered), chamfer(1.0), proofs).unwrap();
        sound("seam", &out);
        let v = vol(&out);
        assert!((v - 3093.549997).abs() < 1e-4, "{seam} {proofs:?}: {v}");
    }
}

#[test]
fn the_rims_of_a_window_in_a_straight_tube_stay_as_they_were() {
    let b = tube(Bore::Straight, 90.0);
    let edges = || rims(&b, Bore::Straight);
    let out = blended(&b, edges(), chamfer(1.0), Proofs::Sample).unwrap();
    is("chamfer", &out, 16, 3005.860414, 1e-5);
    let out = blended(&b, edges(), Size::Radius(mm(1.0)), Proofs::Sample).unwrap();
    is("round", &out, 16, 3025.884481, 1e-5);
}
