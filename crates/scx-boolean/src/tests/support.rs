// Written for solidcorex. Apache-2.0.
//! A shell's sign read off a supporting plane (75 §13.64) against its signed
//! volume: every shell of convex, non-convex, holed and cavity bodies, axis-aligned and
//! tilted, and the curved and tilted cases where no plane is found.

use scx_brep::op::Scratch;

use scx_brep::ShellId;
use scx_mass::{Sign, volume_sign};
use scx_num::units::Length;
use scx_testkit::bodies::made::{cylinder, sphere};

use super::*;
use crate::pinch::supported;

/// Each shell of `body` with the sign its plane gives (`None` where none supports it),
/// after checking the sign against the shell's signed volume.
fn signs(body: &Brep) -> Vec<(ShellId, Option<Sign>)> {
    body.shells()
        .map(|s| {
            let mut budget = Budget::unlimited();
            let got = supported(body, s.id(), &mut budget).unwrap();
            let want = volume_sign(
                body,
                s.id(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
            if let Some(got) = got {
                assert_eq!(got, want, "{:?}", s.id());
            }
            // For each of at most six planes tried, a unit a face, and for each neighbour
            // whose box crosses the plane, a unit an edge and one for each of at most 341
            // uv parts (`reach`, four levels of quarters).
            let reach: u64 = s
                .faces()
                .map(|(f, _)| 1 + 341 + f.loops().map(|l| l.uses().count()).sum::<usize>() as u64)
                .sum();
            assert!(budget.used() <= 6 * reach);
            (s.id(), got)
        })
        .collect()
}

fn found(body: &Brep) -> usize {
    signs(body).iter().filter(|(_, s)| s.is_some()).count()
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        pt(o),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn subtract(a: &Brep, b: &Brep) -> Brep {
    combine(a, b, BooleanOp::Subtract)
}

fn combine(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

#[test]
fn a_block_and_its_outside_are_signed_by_their_planes() {
    let b = unit(Document::default());
    let s = signs(&b);
    assert_eq!(s.len(), 2);
    assert!(s.iter().all(|(_, s)| s.is_some()));
    assert!(s.iter().any(|(_, s)| *s == Some(Sign::Positive)));
    assert!(s.iter().any(|(_, s)| *s == Some(Sign::Negative)));
}

#[test]
fn non_convex_holed_and_cavity_bodies_agree_with_their_volumes() {
    let doc = Document::default();
    let big = cuboid([0.0; 3], [4.0; 3], doc);
    // An L: non-convex, still supported at every extreme.
    let l = subtract(&big, &cuboid([2.0, 2.0, -1.0], [5.0, 5.0, 5.0], doc));
    assert_eq!(found(&l), signs(&l).len());
    // A cavity: the cavity's wall is a negative material shell, its void a positive one.
    let cavity = subtract(&big, &cuboid([1.0; 3], [3.0; 3], doc));
    let s = signs(&cavity);
    assert_eq!(s.len(), 4);
    assert_eq!(found(&cavity), 4);
    // A bore: the hole's wall is curved, but the block's planes still bound the shell.
    let bore = cylinder(
        &frame([2.0, 2.0, -1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(1.0),
        Length::from_mm(6.0),
        &doc,
    )
    .unwrap()
    .body;
    let holed = subtract(&big, &bore);
    assert_eq!(found(&holed), signs(&holed).len());
    // A cylinder: its caps support it.
    assert_eq!(found(&bore), 2);
}

#[test]
fn curved_extremes_and_tilted_blocks_fall_back_or_agree() {
    let doc = Document::default();
    let ball = sphere(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(1.0),
        &doc,
    )
    .unwrap()
    .body;
    assert_eq!(found(&ball), 0);
    // A block tilted off every axis: its neighbours' boxes cross each face's plane, but
    // their edges' ends do not (`reach`).
    let tilted = block(
        &frame([0.0; 3], [1.0, 1.0, 1.0], [1.0, -1.0, 0.0]),
        [Length::from_mm(1.0); 3],
        &doc,
    )
    .unwrap()
    .body;
    assert_eq!(found(&tilted), 2);
    // Turned about z only: the top and bottom still support it.
    let turned = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 1.0, 0.0]),
        [Length::from_mm(1.0); 3],
        &doc,
    )
    .unwrap()
    .body;
    assert_eq!(found(&turned), 2);
}

#[test]
fn sphere_caps_are_signed_by_their_cut_planes() {
    // A sphere less a slab through its middle: each cap's sphere face has a box that
    // crosses its cut plane (its uv box spans latitudes it does not reach), but its
    // circle edge lies in the plane and its partials along the normal keep the parts of
    // its uv box away from a critical point except at the cap's pole, beyond the plane.
    // A slab tilted to the sphere's axis still falls back: the partial enclosures over
    // the parts that straddle the cut circle are too wide to rule out a critical point.
    let doc = Document::default();
    let ball = sphere(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(1.5),
        &doc,
    )
    .unwrap()
    .body;
    let slab = block(
        &frame([-0.5, -4.0, -4.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [
            Length::from_mm(1.0),
            Length::from_mm(8.0),
            Length::from_mm(8.0),
        ],
        &doc,
    )
    .unwrap()
    .body;
    let caps = subtract(&ball, &slab);
    let s = signs(&caps);
    assert_eq!(s.len(), 4);
    assert_eq!(found(&caps), 4);
}
