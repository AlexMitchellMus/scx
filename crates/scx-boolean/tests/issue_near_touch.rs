// Written for solidcorex. Apache-2.0.
//! Cuts and joins of parts that touch or all but touch, reported against another kernel and
//! built here from their sizes. Every volume is worked out by hand.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::BooleanOp;
use scx_brep::{Brep, Document};
use scx_num::fmath::{acos, cos, sin};
use scx_testkit::bodies::made::{cylinder, sphere};

use crate::sc::{clean, cuboid, frame, mm, near, polygon, prism, quad, rod, run, volume};

fn ball(c: [f64; 3], r: f64) -> Brep {
    let f = frame(c, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    sphere(&f, mm(r), &Document::default()).unwrap().body
}

/// One clean solid of volume `want`.
fn one(what: &str, b: &Brep, want: f64, rel: f64) {
    near(volume(b), want, rel, what);
    clean(b, 1, what);
}

/// A rod in a ring's bore of its own radius, its axis a hair off the bore's (#12).
#[test]
fn a_rod_joins_a_ring_of_its_own_bore_a_hair_off_centre() {
    let r = 12.7f64;
    for d in [0.0, 1e-5, 2e-5, 4e-5, 1e-4] {
        let ring = run(
            &rod([0.0; 3], [1.0, 0.0, 0.0], 31.75, r),
            &rod([-1.0, 0.0, 0.0], [1.0, 0.0, 0.0], r, 20.0),
            BooleanOp::Subtract,
        );
        let bar = rod([-9.525, d, 0.0], [1.0, 0.0, 0.0], r, 152.4);
        // the part of the bar's section outside the bore
        let out =
            PI * r * r - 2.0 * r * r * acos(d / (2.0 * r)) + 0.5 * d * (4.0 * r * r - d * d).sqrt();
        let want = PI * (31.75 * 31.75 - r * r) * r + PI * r * r * 152.4 - out * r;
        let b = run(&ring, &bar, BooleanOp::Union);
        // where the walls lie within the resolution, 1e-5, they are one wall, and the sliver
        // between them stays: at an angle a from the shift, measured from the midpoint of the two
        // axes, they are d cos(a) apart
        let near = (1e-5 / d.max(1e-5)).min(1.0);
        let sliver = out * r * (1.0 - (1.0 - near * near).sqrt());
        let (over, by) = (volume(&b) - want, 1e-9 * want);
        assert!(over >= -by && over <= sliver + by, "{d} off: {over} over");
        clean(&b, 1, &format!("{d} off"));
    }
}

/// A cylinder through a ball's centre that touches the ball from inside (Viviani's body), far
/// from the origin and at it, the cylinder's seam at two turns (#50).
#[test]
fn a_cylinder_that_touches_a_ball_from_inside_is_kept_far_from_the_origin() {
    let want = (2.0 * PI / 3.0 - 8.0 / 9.0) * 1e-3;
    for c in [[0.0; 3], [1e5, -2e5, 5e4]] {
        for seam in [0.0, 0.6131] {
            let f = frame(
                [c[0] + 0.05, c[1], c[2] - 0.15],
                [0.0, 0.0, 1.0],
                [cos(seam), sin(seam), 0.0],
            );
            let post = cylinder(&f, mm(0.05), mm(0.3), &Document::default())
                .unwrap()
                .body;
            let b = run(&ball(c, 0.1), &post, BooleanOp::Intersect);
            let what = format!("at {c:?}, seam {seam}");
            let got = volume(&b);
            assert!((got - want).abs() < 1e-9, "{what}: {got}, not {want}");
            clean(&b, 1, &what);
        }
    }
}

/// A blind hole from a ball's middle, its axis a hair off the centre (#57).
#[test]
fn a_blind_hole_is_cut_a_hair_off_a_balls_centre() {
    let (r, a) = (2.5f64, 0.4f64);
    let rest = r * r - a * a;
    let want = 4.0 / 3.0 * PI * r * r * r - 2.0 * PI / 3.0 * (r * r * r - rest * rest.sqrt());
    for d in [0.0, 1.2e-5, 1.9e-5, 2e-5] {
        let hole = rod([0.0, d, 0.0], [0.0, 0.0, 1.0], a, 4.0);
        let b = run(&ball([0.0; 3], r), &hole, BooleanOp::Subtract);
        one(&format!("{d} off"), &b, want, 1e-9);
        assert_eq!(b.faces().count(), 3, "{d} off");
    }
}

/// Two pentagon slabs that meet along an edge at a dodecahedron's angle, one of them moved
/// along that edge by less than the kernel tells apart and by a little more (#70).
#[test]
fn two_slabs_at_an_angle_join_a_hair_out_of_line() {
    let pentagon = [
        [-10.0, 0.0],
        [10.0, 0.0],
        [16.1803398874989, 19.0211303259031],
        [0.0, 30.7768353717525],
        [-16.1803398874989, 19.0211303259031],
    ];
    let turn = 116.56505117707799f64.to_radians();
    for d in [0.0, 1e-5, 2e-5, 1e-4] {
        let up = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let over = frame([d, 0.0, 0.0], [0.0, -sin(turn), cos(turn)], [1.0, 0.0, 0.0]);
        let a = prism(polygon(&pentagon), Vec::new(), &up, 0.0, 2.0);
        let b = prism(polygon(&pentagon), Vec::new(), &over, -2.0, 0.0);
        let r = run(&a, &b, BooleanOp::Union);
        // two slabs of 1376.381920 less the 50.104636 they share
        one(&format!("{d} along"), &r, 2702.659205, 1e-8);
    }
}

/// A block that reaches a hair into the top of a ball (#76).
#[test]
fn a_block_joins_the_top_of_a_ball_it_hardly_enters() {
    for h in [7.8e-6, 1e-5, 3e-5, 1e-4, 1e-3, 1e-2] {
        let block = cuboid([-24.0, -24.0, 8.0 - h], [24.0, 24.0, 24.0 - h]);
        let b = run(&ball([0.0; 3], 8.0), &block, BooleanOp::Union);
        let want = 4.0 / 3.0 * PI * 512.0 + 48.0 * 48.0 * 16.0 - PI * h * h * (8.0 - h / 3.0);
        one(&format!("{h} deep"), &b, want, 1e-11);
    }
}

/// A slot cut up to the side of a closed void, which it opens, through a cross hole whose axis
/// is the slot's ceiling (#78), and the two parts next to it: the void a little short of the
/// slot, and no cross hole.
#[test]
fn a_slot_opens_the_void_it_ends_at() {
    let slot_and_hole = 22.0 * (25.0 + 0.5 * PI * 6.25);
    for (what, x, hole) in [
        ("side in line", -2.5, true),
        ("wall left", -3.0, true),
        ("no hole", -2.5, false),
    ] {
        let mut b = cuboid([-11.0, -11.0, 0.0], [11.0, 11.0, 8.0]);
        if hole {
            let bore = rod([0.0, -20.0, 5.0], [0.0, 1.0, 0.0], 2.5, 40.0);
            b = run(&b, &bore, BooleanOp::Subtract);
        }
        let void = cuboid([-8.8, -8.8, 4.5], [x, 8.8, 5.0]);
        b = run(&b, &void, BooleanOp::Subtract);
        let slot = cuboid([-2.5, -11.0, 0.0], [2.5, 11.0, 5.0]);
        b = run(&b, &slot, BooleanOp::Subtract);
        let taken = if hole { slot_and_hole } else { 22.0 * 25.0 };
        let want = 22.0 * 22.0 * 8.0 - (x + 8.8) * 17.6 * 0.5 - taken;
        one(what, &b, want, 1e-11);
    }
}

/// A post set down across a bore whose top line lies in the pocket's floor, or a little under
/// it (#141).
#[test]
fn a_post_joins_a_block_whose_bore_touches_the_pockets_floor() {
    for (y, z) in [(3.0, 26.0), (3.0, 25.999999), (3.0, 25.9), (0.0, 26.0)] {
        let mut b = cuboid([0.0, -50.0, 0.0], [150.0, 50.0, 40.0]);
        let bore = rod([-5.0, 0.0, z], [1.0, 0.0, 0.0], 4.0, 160.0);
        b = run(&b, &bore, BooleanOp::Subtract);
        let pocket = cuboid([10.0, -45.0, 30.0], [140.0, 45.0, 50.0]);
        b = run(&b, &pocket, BooleanOp::Subtract);
        let start = 600000.0 - 16.0 * PI * 150.0 - 130.0 * 90.0 * 10.0;
        let what = format!("post at y {y}, bore at z {z}");
        near(volume(&b), start, 1e-10, &what);
        let post = rod([70.0, y, 20.0], [0.0, 0.0, 1.0], 10.0, 20.0);
        // the post above the floor, and what it fills of the bore
        let filled = quad(
            |t| 4.0 * (100.0 - (t - y) * (t - y)).sqrt() * (16.0 - t * t).sqrt(),
            &[-4.0, 4.0],
            8,
        );
        let r = run(&b, &post, BooleanOp::Union);
        one(&what, &r, start + 1000.0 * PI + filled, 1e-10);
    }
}

/// A grid of square holes cut at once (#82), 20 by 10.
#[test]
fn a_grid_of_square_holes_is_cut_in_one_go() {
    let (nx, ny) = (20u32, 10u32);
    let holes: Vec<Brep> = (0..nx * ny)
        .map(|i| {
            let (x, y) = (4.0 + 1.2 * f64::from(i % nx), 4.0 + 1.1 * f64::from(i / nx));
            cuboid([x, y, -1.0], [x + 0.6, y + 0.6, 3.0])
        })
        .collect();
    let all: Vec<&Brep> = holes.iter().collect();
    let (tool, _) = scx_brep::compound(&all, &Document::default()).unwrap();
    let plate = cuboid([0.0; 3], [70.0, 120.0, 2.0]);
    let b = run(&plate, &tool, BooleanOp::Subtract);
    one("grid", &b, 16800.0 - 0.72 * f64::from(nx * ny), 1e-11);
    assert_eq!(b.faces().len(), 6 + 4 * (nx * ny) as usize);
}
