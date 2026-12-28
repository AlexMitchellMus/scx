// Written for solidcorex. Apache-2.0.
//! Rows `PF10810` and `PF10809`: a window through a tube's wall, its rims alone rounded or
//! chamfered, and all its edges chamfered.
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
//! **Every edge.** The three chamfers of a corner run on to one point. The most that fits is
//! where, on the chamfer of the edge through the wall, the outer rim's bevels and the inner
//! rim's meet: 0.99530 at the tapered bore's wide end, 1.01237 for the straight bore, and a third
//! of the wall between two planes.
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
    block, circle, cut, edges_at, extrude_in, extrude_xy, frame, mm, polygon, revolve_in, sound,
    vol,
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

/// The window's four edges through the wall.
fn through(b: &Brep) -> Vec<EdgeId> {
    let mut at = Vec::new();
    for z in [-2.5, 2.5] {
        at.extend([-1.0, 1.0].map(|s| [s * 0.6 * 8.5, -0.8 * 8.5, z]));
    }
    edges_at(b, &at)
}

/// All the window's edges.
fn every(b: &Brep, bore: Bore) -> Vec<EdgeId> {
    let mut edges = rims(b, bore);
    edges.extend(through(b));
    edges
}

/// The largest size a refusal of `size` names, in mm.
fn fits(b: &Brep, edges: Vec<EdgeId>, size: f64) -> f64 {
    match blended(b, edges, chamfer(size), Proofs::Sample) {
        Err(InsertError::TooLarge { fits, .. }) => fits,
        Err(e) => panic!("chamfer {size}: {e:?}"),
        Ok(_) => panic!("chamfer {size} built"),
    }
}

/// Every edge chamfered: the three bevels of each corner run on to one point, 20 faces.
#[test]
fn every_edge_of_a_window_in_a_tapered_tube_is_chamfered() {
    let b = tube(Bore::Tapered, 90.0);
    for (d, truth) in [
        (0.1, 3127.576707),
        (0.5, 3120.565500),
        (0.9, 3101.927145),
        (0.99, 3095.848592),
    ] {
        let out = blended(&b, every(&b, Bore::Tapered), chamfer(d), Proofs::Sample).unwrap();
        is(&format!("chamfer {d}"), &out, 20, truth, 1e-4);
    }
}

/// Past the size at which the ends of a wall edge's bevel meet, the refusal names a size just
/// under it, and that size builds.
#[test]
fn a_chamfer_past_the_wall_is_refused_naming_the_size_that_fits() {
    for (bore, limit, past) in [
        (Bore::Tapered, 0.995304, [1.0, 1.4]),
        (Bore::Straight, 1.012370, [1.0135, 1.1]),
    ] {
        let b = tube(bore, 90.0);
        for size in past {
            let named = fits(&b, every(&b, bore), size);
            assert!(
                named < limit && named > limit - 0.0005,
                "{bore:?} {size}: {named}, not just under {limit}"
            );
            let out = blended(&b, every(&b, bore), chamfer(named), Proofs::Sample).unwrap();
            sound("named", &out);
        }
    }
}

#[test]
fn every_edge_comes_out_the_same_wherever_the_seam_lies() {
    let corner = -fmath::acos(0.6).to_degrees();
    for (seam, proofs) in [
        (-90.0, Proofs::Sample),
        (corner, Proofs::Sample),
        (90.0, Proofs::Prove),
    ] {
        let b = tube(Bore::Tapered, seam);
        let out = blended(&b, every(&b, Bore::Tapered), chamfer(0.9), proofs).unwrap();
        sound("seam", &out);
        let v = vol(&out);
        assert!((v - 3101.927145).abs() < 1e-4, "{seam} {proofs:?}: {v}");
    }
}

/// The straight bore, whose corners were built before.
#[test]
fn every_edge_of_a_window_in_a_straight_tube_stays_as_it_was() {
    let b = tube(Bore::Straight, 90.0);
    for (d, truth) in [(0.5, 3032.952010), (1.0, 3007.191889), (1.01, 3006.452100)] {
        let out = blended(&b, every(&b, Bore::Straight), chamfer(d), Proofs::Sample).unwrap();
        is(&format!("chamfer {d}"), &out, 20, truth, 1e-4);
    }
}

/// A window 12 by 5 through a flat wall 3 thick: a third of the wall fits, and not that itself,
/// where the ends of each bevel through the wall touch in a point.
#[test]
fn a_window_in_a_flat_wall_takes_chamfers_under_a_third_of_it() {
    let b = cut(
        &block([-10.0, 0.0, -10.0], [20.0, 3.0, 20.0]),
        &block([-6.0, -1.0, -2.5], [12.0, 5.0, 5.0]),
    );
    let every = || {
        let mut at = Vec::new();
        for y in [0.0, 3.0] {
            at.extend([[0.0, y, -2.5], [0.0, y, 2.5], [-6.0, y, 0.0], [6.0, y, 0.0]]);
        }
        for x in [-6.0, 6.0] {
            at.extend([[x, 1.5, -2.5], [x, 1.5, 2.5]]);
        }
        edges_at(&b, &at)
    };
    for (d, truth) in [(0.5, 1012.083333), (0.9, 991.974)] {
        let out = blended(&b, every(), chamfer(d), Proofs::Sample).unwrap();
        // the wall's six faces and the window's four, and twelve bevels
        is(&format!("chamfer {d}"), &out, 22, truth, 1e-5);
    }
    for size in [1.0, 1.1] {
        let named = fits(&b, every(), size);
        assert!(named < 1.0 && named > 0.9995, "{size}: {named}");
    }
}

/// The flat wall 3 thick with its window 12 by 5, each edge through the wall in two pieces that
/// meet at depth `at`; and all the window's edges.
fn split_wall(at: f64) -> (Brep, Vec<EdgeId>) {
    let mut b = cut(
        &block([-10.0, 0.0, -10.0], [20.0, 3.0, 20.0]),
        &block([-6.0, -1.0, -2.5], [12.0, 5.0, 5.0]),
    );
    let corners = [[-6.0, -2.5], [-6.0, 2.5], [6.0, -2.5], [6.0, 2.5]];
    for [x, z] in corners {
        let e = edges_at(&b, &[[x, 1.5, z]])[0];
        let edge = b.edge(e).unwrap();
        let scx_brep::EdgeShape::Curve { interval, .. } = edge.shape() else {
            unreachable!()
        };
        // a line's parameter runs evenly
        let [from, to] = [edge.start().point().y, edge.end().point().y];
        let t = interval.min() + (at - from) / (to - from) * interval.length();
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        b = scx_local::split_edge(&b, e, t, &mut cx).unwrap().done.body;
    }
    let mut picks = Vec::new();
    for y in [0.0, 3.0] {
        picks.extend([[0.0, y, -2.5], [0.0, y, 2.5], [-6.0, y, 0.0], [6.0, y, 0.0]]);
    }
    for [x, z] in corners {
        picks.extend([[x, 0.5 * at, z], [x, 0.5 * (at + 3.0), z]]);
    }
    let edges = edges_at(&b, &picks);
    assert_eq!(edges.len(), 16);
    (b, edges)
}

/// The edges through the wall in two pieces each: the same bodies and the same limit as whole.
#[test]
fn a_split_edge_through_a_flat_wall_takes_the_same_chamfers() {
    let (b, edges) = split_wall(1.5);
    for d in [0.9, 0.99999] {
        let out = blended(&b, edges.clone(), chamfer(d), Proofs::Sample).unwrap();
        // the wall less the window, and at each corner what three bevels meeting in a point take
        let truth = 1020.0 - 28.0 * d * d - 22.0 / 3.0 * d * d * d;
        is(&format!("chamfer {d}"), &out, 22, truth, 1e-5);
    }
    for size in [0.999995, 1.0, 1.1] {
        let named = fits(&b, edges.clone(), size);
        assert!(named < 1.0 && named > 0.9995, "{size}: {named}");
    }
}
