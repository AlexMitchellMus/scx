// Written for solidcorex. Apache-2.0.
//! Lofts along one rail of a section that is moved and turned but keeps its size (PF11294): the
//! volume is the section's area times its middle's way, whether the rail is drawn finer or coarser
//! than the loft's tolerance, and where it turns a true corner.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_brep::Document;
use scx_brep::op::{PlainCx, Scratch};
use scx_make::loft::{Loft, LoftFaces, Section, loft_rails};
use scx_make::{Made, RailFit};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::Segment;

/// The line through `points`.
fn chords(points: &[[f64; 3]]) -> NurbsCurve<3> {
    let n = points.len() - 1;
    let mut knots = vec![0.0; 2];
    knots.extend((1..n).map(|i| i as f64 / n as f64));
    knots.extend([1.0; 2]);
    NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points.to_vec(), None).unwrap()
}

/// `segments` about the point `(x, y, 0)`, their x axis at the angle `a` in the plane z = 0 and
/// their y axis along z.
fn standing(x: f64, y: f64, a: f64, segments: Vec<Segment>) -> Section {
    let (s, c) = (fmath::sin(a), fmath::cos(a));
    let frame = Frame::new(
        Point3::new(x, y, 0.0),
        Vec3::new(s, -c, 0.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    Section::new(frame, segments)
}

/// `n` chords of the arc of radius `r` about `centre` from the angle `from` to `to`.
fn arc(centre: [f64; 2], r: f64, from: f64, to: f64, n: u32) -> Vec<[f64; 3]> {
    (0..=n)
        .map(|i| {
            let a = from + (to - from) * f64::from(i) / f64::from(n);
            [
                centre[0] + r * fmath::cos(a),
                centre[1] + r * fmath::sin(a),
                0.0,
            ]
        })
        .collect()
}

fn lofted(sections: &[Section], rail: &NurbsCurve<3>, tol: f64) -> Made<LoftFaces> {
    loft_rails(
        sections,
        &Loft::new(),
        core::slice::from_ref(rail),
        RailFit::Scale,
        Accuracy::new(Length::from_mm(tol)).unwrap(),
        &mut PlainCx::new().cx(&Document::with_resolution(
            Resolution::new(Length::from_mm(1e-5)).unwrap(),
        )),
    )
    .unwrap()
}

fn volume(m: &Made<LoftFaces>) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap()).with_about(Point3::ORIGIN);
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    mass(&m.body, &spec, &mut Scratch::new(), budget, stop)
        .unwrap()
        .volume
}

/// A pipe of radius 6 round a quarter bend of radius 40, and the same at other sizes: circles at 0,
/// 30, 60 and 90 degrees and one rail round the outside or the inside, drawn in chords 2 and 1.1 times
/// as far off the arc as the loft's tolerance, 0.9 times and a quarter. A joint of the chords lies at
/// every section.
///
/// Pappus: the volume is `36 pi * 20 pi`. The loft's own middle is a cubic through the four, `R h^4 /
/// 24 = 0.125` off the bend at most, `h` a sixth of pi, and a station is sized by the rail's distance
/// from it, 6: its area is out by at most `2 * 0.125 / 6`, 4.2 %. The chords are no corners: the
/// pipe is one wall. Taken for corners, they gave 31 to 34 % too much outside and 27 % too little
/// inside.
#[test]
fn a_pipe_round_a_bend_keeps_its_size_however_its_rail_is_drawn() {
    let quarter = PI / 2.0;
    for k in [0.1, 0.5, 1.0, 1.5] {
        let (bend, r, tol) = (40.0 * k, 6.0 * k, 6e-3 * k);
        let sections: Vec<Section> = (0..4)
            .map(|i| {
                let a = quarter * f64::from(i) / 3.0;
                let ring = Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward);
                standing(bend * fmath::cos(a), bend * fmath::sin(a), a, vec![ring])
            })
            .collect();
        let right = PI * r * r * bend * quarter;
        let mut sizes = Vec::new();
        for out in [bend + r, bend - r] {
            for off in [2.0, 1.1, 0.9, 0.25] {
                // A chord of the angle a stands `out a^2 / 8` off its arc; three to a section's step.
                let n = 3 * (quarter / (3.0 * (8.0 * off * tol / out).sqrt())).ceil() as u32;
                let rail = chords(&arc([0.0; 2], out, 0.0, quarter, n));
                let made = lofted(&sections, &rail, tol);
                let what = format!("size {k}, rail {out}, {n} chords");
                assert_eq!(made.faces.walls.len(), 1, "{what}");
                let v = volume(&made);
                assert!((v - right).abs() < 0.042 * right, "{what}: {v} for {right}");
                sizes.push(v / right);
            }
        }
        // The chords' length moves the size by no more than the rail: a tolerance or two of 6 across.
        for side in sizes.chunks(4) {
            let (lo, hi) = side
                .iter()
                .fold((f64::INFINITY, 0.0_f64), |(l, h), &x| (l.min(x), h.max(x)));
            assert!(hi - lo < 0.01, "size {k}: {sizes:?}");
        }
    }
}

/// The pipe of radius 6 round a quarter bend of radius 40, along one rail outside or inside whose
/// chords are of uneven lengths, the lengths changing at a section too: one wall, of its size.
/// Its rail's chords stand up to 1.9 tolerances off the bend. Taken for corners, such changes
/// cut the pipe into more walls.
#[test]
fn a_pipe_round_a_bend_keeps_its_size_with_uneven_chords() {
    let quarter = PI / 2.0;
    let sections: Vec<Section> = (0..4)
        .map(|i| {
            let a = quarter * f64::from(i) / 3.0;
            let ring = Segment::circle(Point2::new(0.0, 0.0), 6.0, Sense::Forward);
            standing(40.0 * fmath::cos(a), 40.0 * fmath::sin(a), a, vec![ring])
        })
        .collect();
    // Where the run from a section to the next is cut, as shares of it.
    let mixed: Vec<f64> = (1..=3)
        .map(|i| 0.025 * f64::from(i))
        .chain((1..13).map(|i| 0.075 + 0.925 * f64::from(i) / 13.0))
        .collect();
    let even = |n: u32| -> Vec<f64> { (1..n).map(|i| f64::from(i) / f64::from(n)).collect() };
    let mut halved = vec![0.04];
    halved.extend((1..8).flat_map(|i| [f64::from(i) / 8.0, f64::from(i) / 8.0 + 0.04]));
    let right = 720.0 * PI * PI;
    for (name, cuts) in [
        ("fine after coarse", [&even(14), &even(30), &even(14)]),
        ("short at each section", [&mixed, &mixed, &mixed]),
        ("long and short in turn", [&halved, &even(12), &halved]),
    ] {
        for r in [46.0, 34.0] {
            let mut angles = Vec::new();
            for (i, cuts) in (0_u32..).zip(cuts) {
                let at = |c: f64| quarter * (f64::from(i) + c) / 3.0;
                angles.push(at(0.0));
                angles.extend(cuts.iter().map(|&c| at(c)));
            }
            angles.push(quarter);
            let points: Vec<[f64; 3]> = angles
                .iter()
                .map(|&a| [r * fmath::cos(a), r * fmath::sin(a), 0.0])
                .collect();
            let made = lofted(&sections, &chords(&points), 6e-3);
            assert_eq!(made.faces.walls.len(), 1, "{name}, rail {r}");
            let v = volume(&made);
            assert!((v - right).abs() < 0.02 * right, "{name}, rail {r}: {v}");
        }
    }
}

/// A bar 10 wide that turns 10 degrees at a section across its mitre and turns back 0.45 along its
/// rail farther on, where no section stands: the corner at the section still cuts each wall in two.
#[test]
fn a_kink_beside_a_short_leg_is_a_corner() {
    let h = 5.0;
    let turn = PI / 18.0;
    let (s, c) = (fmath::sin(turn), fmath::cos(turn));
    let t = h * fmath::sin(turn / 2.0) / fmath::cos(turn / 2.0);
    let bar = |x: f64, y: f64, a: f64, wide: f64| {
        let p = [[-wide, -h], [wide, -h], [wide, h], [-wide, h]].map(|[x, y]| Point2::new(x, y));
        let sides = (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect();
        standing(x, y, a, sides)
    };
    let past = [h - 0.45 * s, t + 0.45 * c];
    let end = past[1] + 10.0;
    let rail = [
        [h, t - 10.0, 0.0],
        [h, t, 0.0],
        [past[0], past[1], 0.0],
        [past[0], end, 0.0],
    ];
    let sections = [
        bar(0.0, t - 10.0, 0.0, h),
        bar(0.0, 0.0, turn / 2.0, h / fmath::cos(turn / 2.0)),
        bar(past[0] - h, end, 0.0, h),
    ];
    let made = lofted(&sections, &chords(&rail), 6e-3);
    assert_eq!(made.faces.walls.len(), 8);
}

/// A bar 10 wide that runs 30 up y, turns a true corner at a section across its mitre, and runs on:
/// straight for 30 more, or round a bend of radius 40 by 60 degrees through four sections, along one
/// rail up the middle of its outer or its inner side, the bend's part of it in 300 chords.
///
/// The area, 100, times the middle's way: a mitre takes from one leg what it gives the other. Straight
/// on, the loft is ruled and exact. Round the bend the sections are 15 degrees apart, and the middle's
/// cubic `40 h^4 / 24 = 0.0078` off, of 5 from the rail: 0.31 % of the area; the piece past the corner
/// has its end free there, for which the bound is taken twice. The corner cuts each wall in two. Run
/// through smooth, the bend at 10 degrees had 12 % too much inside.
#[test]
fn a_bar_round_a_true_corner_keeps_its_size() {
    let h = 5.0;
    let bar = |x: f64, y: f64, a: f64, wide: f64| {
        let p = [[-wide, -h], [wide, -h], [wide, h], [-wide, h]].map(|[x, y]| Point2::new(x, y));
        let sides = (0..4)
            .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
            .collect();
        standing(x, y, a, sides)
    };
    for degrees in [2.0, 10.0, 30.0, 60.0] {
        let turn = PI * degrees / 180.0;
        let (s, c) = (fmath::sin(turn), fmath::cos(turn));
        let (half_s, half_c) = (fmath::sin(turn / 2.0), fmath::cos(turn / 2.0));
        let start = [
            bar(0.0, -30.0, 0.0, h),
            bar(0.0, 0.0, turn / 2.0, h / half_c),
        ];
        for d in [h, -h] {
            let corner = [d, d * half_s / half_c, 0.0];
            let up = [[d, -30.0, 0.0], corner];
            let mut sections = start.to_vec();
            sections.push(bar(-30.0 * s, 30.0 * c, turn, h));
            let mut rail = up.to_vec();
            rail.push([-30.0 * s + d * c, 30.0 * c + d * s, 0.0]);
            let made = lofted(&sections, &chords(&rail), 4e-3);
            let v = volume(&made);
            assert_eq!(made.faces.walls.len(), 8, "{degrees} {d}");
            assert!((v - 6000.0).abs() < 1e-6, "{degrees} {d}: {v}");

            let centre = [-40.0 * c, -40.0 * s];
            let mut sections = start.to_vec();
            for i in 1..=4 {
                let a = turn + PI / 12.0 * f64::from(i);
                let (s, c) = (fmath::sin(a), fmath::cos(a));
                sections.push(bar(centre[0] + 40.0 * c, centre[1] + 40.0 * s, a, h));
            }
            // The rail meets the mitre before the bend's start outside, past it inside, and runs
            // from there straight onto the bend's side, where it touches it.
            let mut rail = up.to_vec();
            let past = 2.0 * fmath::atan2(h * half_s / half_c, 40.0 - h);
            let from = if d > 0.0 { turn } else { turn + past };
            rail.extend(arc(centre, 40.0 + d, from, turn + PI / 3.0, 300));
            let made = lofted(&sections, &chords(&rail), 4e-3);
            let (v, right) = (volume(&made), 100.0 * (30.0 + 40.0 * PI / 3.0));
            assert_eq!(made.faces.walls.len(), 8, "{degrees} {d}, bend");
            assert!(
                (v - right).abs() < 0.0062 * right,
                "{degrees} {d}, bend: {v} for {right}"
            );
        }
    }
}
