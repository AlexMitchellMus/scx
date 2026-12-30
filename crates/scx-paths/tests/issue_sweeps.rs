// Written for solidcorex. Apache-2.0.
//! Sweeps reported against another kernel, built here from their sizes.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

#[path = "../../scx-make/tests/issue_kit/mod.rs"]
mod issue_kit;

use core::f64::consts::{FRAC_PI_2, PI};

use issue_kit::{
    BOTH, Kit, Wrong, X, Y, circle, edge_at, face_at, frame, misses, mm, polygon, short,
};
use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::BooleanOp;
use scx_brep::op::Proofs;
use scx_brep::{Brep, FaceId};
use scx_make::{MakeError, Orientation, PathFrame, Refusal, Shape};
use scx_num::budget::Budget;
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, offset_faces};
use scx_paths::{
    Helix, PathPiece, PathSeg, PathSweepCause, PointPath, SpaceBezier, sweep_helix,
    sweep_point_path,
};
use scx_planar::Segment;

/// `outer` in the plane of `f` swept along `segs`, square to them.
fn swept(
    k: Kit,
    f: &Frame,
    outer: Vec<Segment>,
    segs: Vec<PathSeg>,
) -> Result<Brep, PathSweepCause> {
    let region = k.region(outer);
    let path = PointPath {
        pieces: vec![PathPiece::Segs(segs)],
    };
    let how = PathFrame::Shaped(Shape {
        orientation: Orientation::Perpendicular,
        twist: 0.0,
        end_scale: 1.0,
    });
    k.cx(|cx| {
        sweep_point_path(&region, f, &path, &how, cx, &mut Budget::unlimited()).map(|m| m.body)
    })
}

/// A disc swept along a spline of three spans whose tightest bend has a radius of 18.763 (#31):
/// up to that radius a tube of its section times the path's length, past it a refusal.
#[test]
fn a_disc_is_swept_up_to_the_paths_tightest_bend() {
    let q = [
        [0.0, 0.0],
        [0.0, 40.0],
        [-10.0, 60.0],
        [-40.0, 62.0],
        [-62.0, 45.0],
        [-65.0, 10.0],
    ];
    let mix =
        |a: [f64; 2], b: [f64; 2], t: f64| [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];
    // the spline's spans (knots 0, 0, 0, 0, 1, 2, 3, 3, 3, 3)
    let [_, _, q2, q3, _, _] = q;
    let (a, b) = (mix(q[1], q2, 0.5), mix(q2, q3, 1.0 / 3.0));
    let (c, d) = (mix(q2, q3, 2.0 / 3.0), mix(q3, q[4], 0.5));
    let (m, n) = (mix(a, b, 0.5), mix(c, d, 0.5));
    let spans = [[q[0], q[1], a, m], [m, b, c, n], [n, d, q[4], q[5]]];
    // Simpson's rule on the speed
    let speed = |s: &[[f64; 2]; 4], t: f64| {
        let w = [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t];
        let part = |i: usize| -> f64 {
            s.windows(2)
                .zip(w)
                .map(|(v, w)| 3.0 * w * (v[1][i] - v[0][i]))
                .sum()
        };
        part(0).hypot_of(part(1))
    };
    let steps = 2000;
    let long: f64 = spans
        .iter()
        .map(|s| {
            (0..=steps)
                .map(|i| {
                    let w = if i == 0 || i == steps {
                        1.0
                    } else if i % 2 == 1 {
                        4.0
                    } else {
                        2.0
                    };
                    w * speed(s, f64::from(i) / f64::from(steps)) / (3.0 * f64::from(steps))
                })
                .sum::<f64>()
        })
        .sum();
    let segs: Vec<PathSeg> = spans
        .iter()
        .map(|s| {
            let at = s.map(|v| Point3::new(v[0], v[1], 0.0));
            PathSeg::Bezier(SpaceBezier::cubic(at).unwrap())
        })
        .collect();
    let mut wrong = Wrong::default();
    for k in [Kit(Proofs::Sample)] {
        for (r, built) in [(18.6, true), (19.0, false)] {
            let what = format!("radius {r}");
            let o = swept(k, &frame([0.0; 3], Y, X), circle(r), segs.clone());
            if built {
                // the walls are fitted: 1e-6 over some 16000 of wall
                let o = o.map_err(|e| short(&e));
                wrong.solid((&what, k), o, (PI * r * r * long, 0.02), None);
            } else {
                match o {
                    Ok(_) => wrong.say(&what, k, "built"),
                    Err(PathSweepCause::Make(MakeError::Refused(Refusal::TightArc {
                        radius,
                        ..
                    }))) if !misses(radius, 18.763, 1e-3) => {}
                    Err(e) => wrong.say(&what, k, short(&e)),
                }
            }
        }
    }
    wrong.done();
}

trait Hypot {
    fn hypot_of(self, other: f64) -> f64;
}

impl Hypot for f64 {
    fn hypot_of(self, other: f64) -> f64 {
        (self * self + other * other).sqrt()
    }
}

/// A square swept along three tangent top edges of a box and cut from it, its inner side
/// through the middle of the rounded corner (#48), and one a tenth smaller.
#[test]
fn a_rebate_is_cut_round_a_corner_of_its_own_radius() {
    let g = |x: f64, y: f64| Point3::new(x, y, 20.0);
    let path = vec![
        PathSeg::Line {
            a: g(0.0, 0.0),
            b: g(98.0, 0.0),
        },
        PathSeg::Arc {
            a: g(98.0, 0.0),
            centre: g(98.0, 2.0),
            axis: Vec3::Z,
            angle: FRAC_PI_2,
        },
        PathSeg::Line {
            a: g(100.0, 2.0),
            b: g(100.0, 100.0),
        },
    ];
    let mut wrong = Wrong::default();
    for k in BOTH.map(Kit) {
        let b = k.block([0.0; 3], [100.0, 100.0, 20.0]);
        let ask = BlendAsk {
            edges: vec![edge_at(&b, [100.0, 0.0, 10.0])],
            size: Size::Radius(mm(2.0)),
            section: scx_surface::blend::Section::Circle,
        };
        let b = k.cx(|cx| blend(&b, &[ask], cx).unwrap().done.body);
        for s in [2.0, 1.9] {
            let what = format!("{s} square");
            let outer = polygon(&[[0.0, -s], [s, -s], [s, 0.0], [0.0, 0.0]]);
            match swept(k, &frame([0.0, 0.0, 20.0], X, Y), outer, path.clone()) {
                Ok(t) => {
                    let bend = 0.25 * PI * (4.0 - (2.0 - s) * (2.0 - s)) * s;
                    let want = 200000.0 - (4.0 - PI) * 20.0 - 2.0 * 98.0 * s * s - bend;
                    let r = k.join(&b, &t, BooleanOp::Subtract);
                    wrong.solid((&what, k), r, (want, 1e-5), None);
                }
                Err(e) => wrong.say(&what, k, short(&e)),
            }
        }
    }
    wrong.done();
}

/// A square section between the radii `r` and height `z`, turned up a screw about z that starts
/// at `turn` degrees and `from` high.
fn coil(
    k: Kit,
    [r0, r1, z0, z1]: [f64; 4],
    [turn, from]: [f64; 2],
    pitch: f64,
    turns: f64,
) -> Brep {
    let a = turn.to_radians();
    let out = [cos(a), sin(a), 0.0];
    let f = frame([0.0, 0.0, from], [out[1], -out[0], 0.0], out);
    let region = k.region(polygon(&[[r0, z0], [r1, z0], [r1, z1], [r0, z1]]));
    let helix = Helix {
        pitch,
        turns,
        law: &[],
    };
    k.cx(|cx| {
        sweep_helix(&region, &f, f.origin(), f.y().as_vec(), &helix, cx)
            .unwrap()
            .body
    })
}

/// A spring's outer wall moved out (#62): the spring of the wider section. One turn here, four
/// in the issue.
#[test]
fn a_springs_outer_wall_moves_out() {
    let mut wrong = Wrong::default();
    let k = Kit(Proofs::Sample);
    let turns = 1.0;
    let b = coil(k, [8.0, 12.0, 0.0, 4.0], [0.0, 0.0], 6.0, turns);
    wrong.solid(
        ("spring", k),
        Ok(b.clone()),
        (320.0 * PI * turns, 1e-4),
        None,
    );
    let mut outer: Vec<FaceId> = (0..36)
        .map(|i| {
            let a = (10.0 * f64::from(i) + 5.0) * turns;
            let t = a.to_radians();
            face_at(&b, [12.0 * cos(t), 12.0 * sin(t), 2.0 + a / 60.0])
        })
        .collect();
    outer.sort_unstable();
    outer.dedup();
    let moves: Vec<_> = outer.into_iter().map(|f| (f, mm(1.0))).collect();
    let r = k.cx(|cx| {
        offset_faces(&b, &moves, Join::Extend, cx)
            .map(|d| d.body)
            .map_err(|e| short(&e))
    });
    wrong.solid(("moved out", k), r, (420.0 * PI * turns, 1e-4), None);
    wrong.done();
}

/// A coil made whole and made in two parts, their common part and their difference (#73): one
/// turn from the x axis, and three that start at 200 degrees.
#[test]
fn a_coil_in_two_parts_is_the_whole_coil() {
    coil_in_two_parts(0.0, 0.4, 1.0);
}

/// As [`a_coil_in_two_parts_is_the_whole_coil`].
#[test]
fn a_coil_of_three_turns_in_two_parts_is_the_whole_coil() {
    coil_in_two_parts(200.0, 1.4, 3.0);
}

/// `turns` turns from `start` degrees on, the first part of them `first` long.
fn coil_in_two_parts(start: f64, first: f64, turns: f64) {
    let mut wrong = Wrong::default();
    let k = Kit(Proofs::Sample);
    let s = [46.0, 54.0, -4.0, 4.0];
    let whole = coil(k, s, [start, 0.0], 20.0, turns);
    let parts = k.union(
        &coil(k, s, [start, 0.0], 20.0, first),
        &coil(
            k,
            s,
            [start + 360.0 * first, 20.0 * first],
            20.0,
            turns - first,
        ),
    );
    let want = 2.0 * PI * 50.0 * 64.0 * turns;
    let both = k.join(&whole, &parts, BooleanOp::Intersect);
    wrong.solid(("common part", k), both, (want, 1e-4), Some(6));
    match k.join(&whole, &parts, BooleanOp::Subtract) {
        Ok(b) if b.faces().count() == 0 => {}
        Ok(b) => wrong.say("difference", k, format!("{} faces left", b.faces().count())),
        Err(e) => wrong.say("difference", k, e),
    }
    wrong.done();
}
