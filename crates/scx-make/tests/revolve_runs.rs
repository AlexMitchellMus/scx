// Written for solidcorex. Apache-2.0.
//! `revolve_joined` (swap-seg1 slice 2, PF1041/PF1274): a run of segments drawn as one curve
//! (the pieces of a spline, or a profile NURBS curve cut by `scx_planar::nurbs_segments`)
//! turns as one wall, the exact procedural revolution of the one B-spline the pieces are: the
//! pin's `ops::sweep::join_profile_pieces`, which SolidCraft's revolve joins its runs with.
//!
//! Truths: the kernel's check passes; the volume is Pappus's `pi |∮ rho^2 dh|` times the
//! turned fraction, the integral taken here by Gauss quadrature over each Bezier on its own
//! (homogeneous de Casteljau), not the kernel's curve; one face per run (less the axis);
//! the run's segments name one wall, as given to `Region::new`; with no joins the walls and
//! volume are `revolve`'s; an inner control point on the axis is refused.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::Document;
use scx_brep::op::{PlainCx, Scratch};
use scx_make::{
    Made, MakeError, RevolveFaces, RevolveOptions, Turn, Unsupported, Wall, revolve, revolve_joined,
};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Region, Segment, nurbs_segments};
use scx_testkit::bodies::check::{Tolerance, violations};

type Q = [f64; 2];

fn frames() -> [Frame; 2] {
    [
        Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        Frame::new(
            Point3::new(1250.0, -2125.0, 600.0),
            Vec3::new(1.0, 2.0, 3.0),
            Vec3::new(-3.0, 0.5, 1.0),
        )
        .unwrap(),
    ]
}

fn p(a: Q) -> Point2 {
    Point2::from(a)
}

fn region(loop_: Vec<Segment>) -> Region {
    Region::new(loop_, vec![], Document::default().resolution()).unwrap_or_else(|e| panic!("{e:?}"))
}

/// The point at `t` of the rational Bezier of `pts` and `w`, by de Casteljau on the
/// homogeneous points.
fn eval(pts: &[Q], w: &[f64], t: f64) -> Q {
    let mut h: Vec<[f64; 3]> = pts
        .iter()
        .zip(w)
        .map(|(q, &k)| [q[0] * k, q[1] * k, k])
        .collect();
    while h.len() > 1 {
        h = h
            .windows(2)
            .map(|a| core::array::from_fn(|i| (1.0 - t) * a[0][i] + t * a[1][i]))
            .collect();
    }
    [h[0][0] / h[0][2], h[0][1] / h[0][2]]
}

/// `∫ rho^2 dh` along the rational Bezier, by a 5-point Gauss rule on 400 panels with the
/// derivative by central differences of step 1e-6.
fn rho2_dh(pts: &[Q], w: &[f64]) -> f64 {
    let x = [
        0.0,
        -0.538_469_310_105_683,
        0.538_469_310_105_683,
        -0.906_179_845_938_664,
        0.906_179_845_938_664,
    ];
    let g = [
        0.568_888_888_888_889,
        0.478_628_670_499_366,
        0.478_628_670_499_366,
        0.236_926_885_056_189,
        0.236_926_885_056_189,
    ];
    let panels: i32 = 400;
    let mut sum = 0.0;
    for k in 0..panels {
        let k = f64::from(k);
        let (a, b) = (k / f64::from(panels), (k + 1.0) / f64::from(panels));
        for (xi, gi) in x.iter().zip(g) {
            let t = 0.5 * (a + b) + 0.5 * (b - a) * xi;
            let e = 1e-6;
            let dh = (eval(pts, w, t + e)[1] - eval(pts, w, t - e)[1]) / (2.0 * e);
            let r = eval(pts, w, t)[0];
            sum += 0.5 * (b - a) * gi * r * r * dh;
        }
    }
    sum
}

fn volume(body: &scx_brep::Brep, frame: &Frame) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(frame.origin());
    mass(
        body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn made(r: &Region, joins: &[Vec<bool>], frame: &Frame, turn: Turn) -> Made<RevolveFaces> {
    revolve_joined(
        r,
        joins,
        frame,
        turn,
        RevolveOptions::default(),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
}

/// Every truth for `r` with `joins`: check, faces (`faces` for a whole turn, two more for a
/// quarter), volume `want` per whole turn, and the run `run` of loop 0 naming one wall.
fn truths(r: &Region, joins: &[Vec<bool>], faces: usize, want: f64, run: &[usize]) {
    for frame in frames() {
        for (turn, f, extra) in [
            (Turn::Full, 1.0, 0),
            (
                Turn::Partial {
                    from: 0.25,
                    to: 0.25 + FRAC_PI_2,
                },
                0.25,
                2,
            ),
        ] {
            let m = made(r, joins, &frame, turn);
            let bad = violations(&m.body.edit(), Tolerance::default());
            assert!(bad.is_empty(), "{bad:?}");
            assert_eq!(m.body.faces().len(), faces + extra);
            let got = volume(&m.body, &frame);
            let w = want * f;
            assert!((got - w).abs() <= 1e-8 * w, "{got} vs {w}");
            let walls = &m.faces.walls[0];
            let Wall::Face(one) = walls[run[0]] else {
                panic!("{walls:?}")
            };
            for (i, w) in walls.iter().enumerate() {
                assert_eq!(*w == Wall::Face(one), run.contains(&i), "segment {i}");
            }
        }
    }
}

/// A spline of two cubics from `(4, 0)` out and up to `(4, 6)`, closed by the line back
/// down at `rho = 4`, and Pappus's whole-turn volume.
fn two_cubics() -> (Vec<Segment>, f64) {
    let a = [[4.0, 0.0], [7.0, 0.5], [8.5, 2.0], [8.5, 3.0]];
    let b = [[8.5, 3.0], [8.5, 4.0], [7.0, 5.5], [4.0, 6.0]];
    let w = [1.0; 4];
    let segs = vec![
        Segment::cubic(p(a[0]), p(a[1]), p(a[2]), p(a[3])),
        Segment::cubic(p(b[0]), p(b[1]), p(b[2]), p(b[3])),
        Segment::line(p([4.0, 6.0]), p([4.0, 0.0])),
    ];
    let v = PI * (rho2_dh(&a, &w) + rho2_dh(&b, &w) - 16.0 * 6.0).abs();
    (segs, v)
}

#[test]
fn a_spline_of_two_cubics_turns_as_one_wall() {
    let (segs, v) = two_cubics();
    let r = region(segs);
    truths(&r, &[vec![false, true, false]], 2, v, &[0, 1]);
}

#[test]
fn no_joins_is_revolve() {
    let (segs, _) = two_cubics();
    let r = region(segs);
    let frame = frames()[1];
    let plain = revolve(
        &r,
        &frame,
        Turn::Full,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let none = made(&r, &[], &frame, Turn::Full);
    // A procedural wall compares by address (`same_content`), so the two are compared by
    // their faces, walls and volume, to the bit.
    assert_eq!(plain.faces.walls, none.faces.walls);
    assert_eq!(volume(&plain.body, &frame), volume(&none.body, &frame));
    assert_eq!(none.body.faces().len(), 3);
    assert_eq!(plain.body.faces().len(), 3);
}

/// Half an ellipse of semi-axes `a` across and `b` along the axis, as the profile NURBS
/// curve a rig traces (two rational quadratic quarters, knots of multiplicity 2) cut by
/// `nurbs_segments`, closed along the axis: a spheroid of one wall, poles at both ends.
#[test]
fn half_an_ellipse_traced_as_nurbs_turns_to_one_spheroid_wall() {
    let (a, b) = (3.0, 5.0);
    let h = core::f64::consts::FRAC_1_SQRT_2;
    let c = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
        vec![[0.0, -b], [a, -b], [a, 0.0], [a, b], [0.0, b]],
        Some(vec![1.0, h, 1.0, h, 1.0]),
    )
    .unwrap();
    let mut segs = nurbs_segments(&c).unwrap();
    assert_eq!(segs.len(), 2);
    segs.push(Segment::line(p([0.0, b]), p([0.0, -b])));
    let r = region(segs);
    truths(
        &r,
        &[vec![false, true, false]],
        1,
        4.0 / 3.0 * PI * a * a * b,
        &[0, 1],
    );
}

#[test]
fn an_inner_control_point_on_the_axis_is_refused() {
    // The joined run's middle control point, the cubics' shared end, lies on the axis. The
    // cubics meet along the axis (G1), so the run stays one wall; they met at a corner, which
    // now parts the walls (PF1680, changed on purpose).
    let segs = vec![
        Segment::cubic(p([4.0, 0.0]), p([3.0, 1.0]), p([0.0, 2.0]), p([0.0, 3.0])),
        Segment::cubic(p([0.0, 3.0]), p([0.0, 4.0]), p([3.0, 5.0]), p([4.0, 6.0])),
        Segment::line(p([4.0, 6.0]), p([4.0, 0.0])),
    ];
    let r = region(segs);
    let e = revolve_joined(
        &r,
        &[vec![false, true, false]],
        &frames()[0],
        Turn::Full,
        RevolveOptions::default(),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap_err();
    assert!(
        matches!(e, MakeError::Unsupported(Unsupported::Segment(_))),
        "{e:?}"
    );
}
