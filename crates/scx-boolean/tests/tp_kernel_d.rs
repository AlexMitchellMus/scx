// Written for solidcorex. Apache-2.0.
//! The pin's kernel Boolean cases that are plain volumes (TP-kernel-d, 81 §49), judged against
//! the closed forms the operands define; no number comes from the pin.
//!
//! - a cylinder stood on a block's side, its axis on the side, as union, subtraction and
//!   intersection: a half disc of overlap;
//! - a cylinder through a block with its caps flush with the block's faces, past them, or
//!   short of them: the cut takes the part inside, the union adds the part outside;
//! - a body of two blocks cut by one tool through both: two solid regions, volume less two
//!   tubes;
//! - a ball with a slab wholly inside it: the cut leaves a void and the volume less the slab;
//! - a cylinder and a block with a half-disc in common, at heights below, across and above the
//!   block's, in both operand orders and at two scales: the intersection is the half disc's
//!   prism, and nothing when only a cap touches;
//! - a block with a pocket cut from its top: eleven faces, the volume less the pocket;
//! - two blocks overlapping at a corner: union and intersection by inclusion-exclusion;
//! - a ball centred on a slab's top face: the lower half ball is removed;
//! - a through hole inside a larger blind pocket, cut in either order;
//! - a row of holes in a plate, two touching along a line and two overlapping in a lens;
//! - two equal balls at four distances: overlap with depth `2 r - d`, touching, apart with
//!   gap `d - 2 r`.
#![allow(
    clippy::disallowed_methods, // test fixtures' closed forms; the tested paths use fmath
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, Interference, boolean, interference};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder, sphere};

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let zv = Vec3::new(z[0], z[1], z[2]);
    let x = if z[2].abs() > 0.5 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let x = x - zv * (x.dot(zv) / zv.dot(zv));
    Frame::new(Point3::new(o[0], o[1], o[2]), zv, x).unwrap()
}

fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let size = [0, 1, 2].map(|i| Length::from_mm(hi[i] - lo[i]));
    block(&frame(lo, [0.0, 0.0, 1.0]), size, &Document::default())
        .unwrap()
        .body
}

fn rod(o: [f64; 3], axis: [f64; 3], r: f64, h: f64) -> Brep {
    cylinder(
        &frame(o, axis),
        Length::from_mm(r),
        Length::from_mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

fn try_op(a: &Brep, b: &Brep, op: BooleanOp) -> Result<Brep, BooleanError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).map(|d| d.body)
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    try_op(a, b, o).unwrap_or_else(|e| panic!("{o:?}: {e:?}"))
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solid_regions(b: &Brep) -> usize {
    b.regions().filter(|r| r.is_solid()).count()
}

fn near(got: f64, want: f64, rel: f64, what: &str) {
    assert!(
        (got - want).abs() <= rel * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

#[test]
fn a_cylinder_on_a_blocks_side_overlaps_in_a_half_disc() {
    // A 40 x 40 x 20 block and a radius 12, height 40 cylinder standing on z = 0 with its
    // axis on the side x = 40: half its disc is inside the block, for the block's 20.
    let a = cuboid([0.0; 3], [40.0, 40.0, 20.0]);
    let c = rod([40.0, 20.0, 0.0], [0.0, 0.0, 1.0], 12.0, 40.0);
    let half = PI * 144.0 / 2.0;
    near(
        volume(&op(&a, &c, BooleanOp::Union)),
        32_000.0 + 3.0 * half * 20.0,
        1e-9,
        "union",
    );
    near(
        volume(&op(&a, &c, BooleanOp::Subtract)),
        32_000.0 - half * 20.0,
        1e-9,
        "subtract",
    );
    near(
        volume(&op(&a, &c, BooleanOp::Intersect)),
        half * 20.0,
        1e-9,
        "intersect",
    );
}

#[test]
fn a_cylinder_through_a_block_takes_what_is_inside_and_adds_what_is_outside() {
    // A 40 x 30 x 20 block, a radius 5 cylinder through its middle along z from z0 to z1:
    // the cut takes `inside` mm of height of the disc, the union adds `outside`.
    let b = cuboid([0.0; 3], [40.0, 30.0, 20.0]);
    let disc = PI * 25.0;
    for (z0, z1, inside, outside) in [
        (0.0, 20.0, 20.0, 0.0),
        (-5.0, 20.0, 20.0, 5.0),
        (0.0, 25.0, 20.0, 5.0),
        (-5.0, 25.0, 20.0, 10.0),
        (5.0, 20.0, 15.0, 0.0),
        (5.0, 25.0, 15.0, 5.0),
        (5.0, 15.0, 10.0, 0.0),
    ] {
        let c = rod([20.0, 15.0, z0], [0.0, 0.0, 1.0], 5.0, z1 - z0);
        let cut = op(&b, &c, BooleanOp::Subtract);
        near(
            volume(&cut),
            24_000.0 - disc * inside,
            1e-9,
            &format!("cut z {z0}..{z1}"),
        );
        let union = op(&b, &c, BooleanOp::Union);
        near(
            volume(&union),
            24_000.0 + disc * outside,
            1e-9,
            &format!("union z {z0}..{z1}"),
        );
        assert_eq!(solid_regions(&union), 1, "union z {z0}..{z1}");
    }
}

#[test]
fn a_body_in_two_pieces_is_cut_through_both() {
    let a = cuboid([0.0; 3], [10.0, 10.0, 10.0]);
    let b = cuboid([20.0, 0.0, 0.0], [30.0, 10.0, 10.0]);
    let two = op(&a, &b, BooleanOp::Union);
    assert_eq!(solid_regions(&two), 2);
    near(volume(&two), 2000.0, 1e-12, "two blocks");
    // A radius 2 tool along x through both blocks' middles.
    let tool = rod([-5.0, 5.0, 5.0], [1.0, 0.0, 0.0], 2.0, 40.0);
    let cut = op(&two, &tool, BooleanOp::Subtract);
    assert_eq!(solid_regions(&cut), 2);
    near(
        volume(&cut),
        2000.0 - 2.0 * PI * 4.0 * 10.0,
        1e-9,
        "two tubes",
    );
}

#[test]
fn a_slab_wholly_inside_a_ball_leaves_a_void() {
    let ball = sphere(
        &frame([-2.894, 7.008, 8.081], [0.0, 0.0, 1.0]),
        Length::from_mm(8.869),
        &Document::default(),
    )
    .unwrap()
    .body;
    let slab = cuboid([-5.0, 0.0, 5.0], [-2.5, 5.0, 6.5]);
    let cut = op(&ball, &slab, BooleanOp::Subtract);
    let shells: usize = cut.regions().map(|r| r.shells().count()).sum();
    assert!(shells >= 2, "an outer shell and the void's: {shells}");
    near(
        volume(&cut),
        4.0 / 3.0 * PI * 8.869_f64.powi(3) - 2.5 * 5.0 * 1.5,
        1e-9,
        "ball less slab",
    );
}

#[test]
fn a_cylinder_and_a_block_meet_in_a_half_disc_prism_in_both_orders_at_two_scales() {
    for k in [1.0, 0.05] {
        // The cylinder: radius 2.5, axis through (12.5, 5, .) up the block's x 10..22.5 and
        // y 5..10 side wall: half the disc is inside, for the height the two share.
        for (lo, height, shared) in [
            (7.5, 10.0, Some((7.5, 17.5))),
            (15.0, 10.0, Some((15.0, 22.5))),
            (-5.0, 15.0, Some((5.0, 10.0))),
            (22.5, 10.0, None),
            (25.0, 10.0, None),
        ] {
            let cyl = rod(
                [12.5 * k, 5.0 * k, 5.0 * k],
                [0.0, 0.0, 1.0],
                2.5 * k,
                17.5 * k,
            );
            let blk = cuboid(
                [10.0 * k, 5.0 * k, lo * k],
                [22.5 * k, 10.0 * k, (lo + height) * k],
            );
            for (l, r) in [(&cyl, &blk), (&blk, &cyl)] {
                let out = try_op(l, r, BooleanOp::Intersect);
                match shared {
                    Some((bottom, top)) => {
                        let body = out.unwrap_or_else(|e| panic!("{lo} {height} {k}: {e:?}"));
                        let want = PI * (2.5 * k).powi(2) * (top - bottom) * k / 2.0;
                        near(volume(&body), want, 1e-9, &format!("{lo} {height} {k}"));
                        let bb = body.bounding_box().unwrap();
                        // The box is the faces' own, padded by the resolution.
                        assert!((bb.min().z - bottom * k).abs() < 2e-5);
                        assert!((bb.max().z - top * k).abs() < 2e-5);
                    }
                    None => {
                        // Only a cap touches: no volume in common.
                        if let Ok(body) = out {
                            assert!(
                                volume(&body).abs() < 1e-9 * k.powi(3),
                                "{lo} {height} {k}: {}",
                                volume(&body)
                            );
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn a_pocket_cut_from_a_top_leaves_eleven_faces_and_the_volume_less_the_pocket() {
    let (x, y) = (24.733_174_269_665_96, 21.733_174_269_665_962);
    let blk = cuboid([-30.0, -27.0, 0.0], [30.0, 27.0, 10.0]);
    // The pocket from z = 1 up past the top: floor, four inner walls, the rim at the top.
    let tool = cuboid([-x, -y, 1.0], [x, y, 12.0]);
    let pocket = op(&blk, &tool, BooleanOp::Subtract);
    // Four outer walls, four inner, the rim, the floor, the bottom.
    assert_eq!(pocket.faces().count(), 11);
    assert_eq!(solid_regions(&pocket), 1);
    near(
        volume(&pocket),
        60.0 * 54.0 * 10.0 - 4.0 * x * y * 9.0,
        1e-10,
        "pocket",
    );
}

#[test]
fn two_blocks_overlapping_at_a_corner_are_inclusion_and_exclusion() {
    let a = cuboid([0.0; 3], [10.0, 10.0, 10.0]);
    let b = cuboid([5.0, 5.0, 5.0], [15.0, 15.0, 15.0]);
    near(
        volume(&op(&a, &b, BooleanOp::Union)),
        2000.0 - 125.0,
        1e-12,
        "union",
    );
    near(
        volume(&op(&a, &b, BooleanOp::Intersect)),
        125.0,
        1e-12,
        "intersect",
    );
}

#[test]
fn a_ball_centred_on_a_slabs_top_removes_a_half_ball() {
    let slab = cuboid([-25.0, -25.0, -20.0], [25.0, 25.0, 0.0]);
    let ball = sphere(
        &frame([0.0; 3], [0.0, 0.0, 1.0]),
        Length::from_mm(15.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let cut = op(&slab, &ball, BooleanOp::Subtract);
    near(
        volume(&cut),
        50.0 * 50.0 * 20.0 - 2.0 / 3.0 * PI * 3375.0,
        1e-9,
        "slab less the lower half ball",
    );
}

#[test]
fn a_through_hole_inside_a_larger_blind_pocket_is_cut_in_either_order() {
    let plate = cuboid([-30.0, -28.0, 0.0], [60.0, 22.0, 8.0]);
    let pocket = rod([0.0; 3], [0.0, 0.0, 1.0], 11.0, 6.0);
    let through = rod([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 9.5, 10.0);
    // The pocket is 6 deep and the hole takes the 2 below it.
    let want = 90.0 * 50.0 * 8.0 - PI * 121.0 * 6.0 - PI * 9.5_f64.powi(2) * 2.0;
    for (first, second) in [(&pocket, &through), (&through, &pocket)] {
        let cut = op(
            &op(&plate, first, BooleanOp::Subtract),
            second,
            BooleanOp::Subtract,
        );
        near(volume(&cut), want, 1e-9, "plate");
        assert_eq!(
            cut.faces().count(),
            9,
            "6 plate faces, pocket wall and floor, hole wall"
        );
    }
}

#[test]
fn a_row_of_holes_touching_along_a_line_and_overlapping_in_a_lens_has_their_union_volume() {
    // Holes of radius 5 through a 100 x 40 x 5 plate at x = 15, 25, 30 and their mirrors: 15
    // and 25 touch along x = 20, 25 and 30 overlap in a lens.
    let mut body = cuboid([-50.0, -20.0, 0.0], [50.0, 20.0, 5.0]);
    for x in [15.0, 25.0, 30.0, -15.0, -25.0, -30.0] {
        let hole = rod([x, 0.0, -1.0], [0.0, 0.0, 1.0], 5.0, 7.0);
        body = op(&body, &hole, BooleanOp::Subtract);
    }
    let lens = 2.0 * 25.0 * (0.5_f64).acos() - 2.5 * 75.0_f64.sqrt();
    let holes = 2.0 * (3.0 * 25.0 * PI - lens);
    near(volume(&body), 5.0 * (4000.0 - holes), 1e-9, "plate");
    assert_eq!(solid_regions(&body), 1);
}

#[test]
fn two_equal_balls_overlap_touch_or_stand_apart_by_their_centres_distance() {
    let ball = |x: f64| {
        sphere(
            &frame([x, 0.0, 0.0], [0.0, 0.0, 1.0]),
            Length::from_mm(10.0),
            &Document::default(),
        )
        .unwrap()
        .body
    };
    let a = ball(0.0);
    let run = |x: f64| {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        interference(&a, &ball(x), &mut cx).unwrap()
    };
    for x in [12.0, 4.0] {
        let Interference::Overlap { depth } = run(x) else {
            panic!("{x}: not overlapping")
        };
        let want = 20.0 - x;
        assert!(
            depth.lower() <= want + 1e-9 && want - 1e-9 <= depth.upper(),
            "{x}: [{}, {}] holds {want}",
            depth.lower(),
            depth.upper()
        );
    }
    assert!(
        matches!(run(20.0), Interference::Touch { .. }),
        "tangent balls touch"
    );
    let Interference::Apart { gap } = run(20.5) else {
        panic!("20.5: not apart")
    };
    assert!(gap.lower() <= 0.5 + 1e-9 && 0.5 - 1e-9 <= gap.upper());
}
