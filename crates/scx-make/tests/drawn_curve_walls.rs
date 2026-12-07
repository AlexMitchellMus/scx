// Written for solidcorex. Apache-2.0.
//! Where a drawn curve's walls part (PF1680, make-rev1 slice 2): the pin's
//! `p3::sweeps::joined_free_form` (#26596) and its tests in `solidcore-sweep`
//! `sweep/api_brep.rs`. A profile NURBS curve is cut into its spans
//! (`scx_planar::nurbs_segments`) and its spans are marked as one curve; the sweep keeps one
//! wall across a joint only where `scx_planar::one_wall_across` says so: smooth joints
//! between free-form pieces, and joints where the curvature goes on too. A corner, or a
//! joint next to a line or an arc where the curvature jumps, parts the walls.
//!
//! Truth: the pin's face counts, each its own test's.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::BTreeSet;

use scx_brep::op::PlainCx;
use scx_brep::{Document, FaceId};
use scx_make::{Span, extrude_joined, extrude_sheet_joined};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{Polycurve, Region, nurbs_segments};

fn doc() -> Document {
    Document::default()
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn span() -> Span {
    Span::new(Length::from_mm(0.0), Length::from_mm(10.0))
}

/// The clamped curve of `degree` with `points` on the unique `knots` repeated as
/// `multiplicities`.
fn curve(
    degree: usize,
    points: &[[f64; 2]],
    knots: &[f64],
    multiplicities: &[usize],
    weights: Option<Vec<f64>>,
) -> NurbsCurve<2> {
    let full: Vec<f64> = knots
        .iter()
        .zip(multiplicities)
        .flat_map(|(&k, &m)| std::iter::repeat_n(k, m))
        .collect();
    NurbsCurve::new(
        KnotVector::new(degree, full).unwrap(),
        points.to_vec(),
        weights,
    )
    .unwrap()
}

/// How many walls the open sweep of `c` makes, its spans marked as one curve.
fn open_walls(c: &NurbsCurve<2>) -> usize {
    let segs = nurbs_segments(c).unwrap();
    let joins: Vec<bool> = (0..segs.len()).map(|i| i > 0).collect();
    let chain = Polycurve::new(segs, doc().resolution()).unwrap();
    let m = extrude_sheet_joined(
        &chain,
        &joins,
        &plain(),
        span(),
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap();
    m.faces
        .walls
        .iter()
        .copied()
        .collect::<BTreeSet<FaceId>>()
        .len()
}

/// Hermite pieces of the circle of radius 1 about (70, 20) between the angles `at`, as
/// Béziers joined at triple knots spaced by angle (C1, as a sketch reads a fillet's rail).
fn hermite_arc(at: &[f64]) -> NurbsCurve<2> {
    let on = |t: f64| [70.0 + fmath::cos(t), 20.0 + fmath::sin(t)];
    let tangent = |t: f64| [-fmath::sin(t), fmath::cos(t)];
    let mut points = vec![on(at[0])];
    let mut knots = vec![0.0];
    let mut multiplicities = vec![4];
    let mut s = 0.0;
    for w in at.windows(2) {
        let h = w[1] - w[0];
        let (a, b) = (on(w[0]), on(w[1]));
        let (ta, tb) = (tangent(w[0]), tangent(w[1]));
        points.push([a[0] + ta[0] * h / 3.0, a[1] + ta[1] * h / 3.0]);
        points.push([b[0] - tb[0] * h / 3.0, b[1] - tb[1] * h / 3.0]);
        points.push(b);
        s += h;
        knots.push(s);
        multiplicities.push(3);
    }
    *multiplicities.last_mut().unwrap() = 4;
    curve(3, &points, &knots, &multiplicities, None)
}

/// The pin's `a_profile_smooth_across_its_joints_sweeps_one_wall`: two quadratic spans
/// bending opposite ways, meeting C1: one wall.
#[test]
fn a_profile_smooth_across_its_joints_sweeps_one_wall() {
    let c = curve(
        2,
        &[[0.0, 1.0], [1.0, 2.0], [2.0, 1.0], [3.0, 2.0]],
        &[0.0, 1.0, 2.0],
        &[3, 1, 3],
        None,
    );
    assert_eq!(open_walls(&c), 1);
}

/// The pin's `a_profile_with_a_piece_shorter_than_its_bend_shows_sweeps_one_wall` (#26596,
/// T-4536): a Hermite piece 1.5e-4 long between pieces of 0.5 lies 2.8e-9 off its chord,
/// yet bends as its neighbours do: one wall.
#[test]
fn a_profile_with_a_piece_shorter_than_its_bend_shows_sweeps_one_wall() {
    let c = hermite_arc(&[0.0, 0.5, 0.5 + 1.5e-4, 1.0 + 1.5e-4]);
    assert_eq!(open_walls(&c), 1);
}

/// The pin's `a_straight_piece_between_curved_ones_still_sweeps_its_own_plane`: a straight
/// cubic span between two curved ones, tangent to both: a wall, a plane and a wall.
#[test]
fn a_straight_piece_between_curved_ones_still_sweeps_its_own_plane() {
    let c = curve(
        3,
        &[
            [-3.0, -3.0],
            [-2.0, -1.0],
            [-1.0, 0.0],
            [0.0, 0.0],
            [1.0, 0.0],
            [2.0, 0.0],
            [3.0, 0.0],
            [4.0, 0.0],
            [5.0, 1.0],
            [5.0, 3.0],
        ],
        &[0.0, 1.0, 2.0, 3.0],
        &[4, 3, 3, 4],
        None,
    );
    assert_eq!(open_walls(&c), 3);
}

/// The pin's `a_profile_whose_speed_jumps_at_a_tangent_joint_sweeps_one_wall`: two cubic
/// pieces along one tangent, the second three times as fast there (G1, not C1): one wall.
#[test]
fn a_profile_whose_speed_jumps_at_a_tangent_joint_sweeps_one_wall() {
    let c = curve(
        3,
        &[
            [0.0, 0.0],
            [1.0, 1.0],
            [2.0, 1.0],
            [3.0, 1.0],
            [6.0, 1.0],
            [7.0, 0.0],
            [8.0, -1.0],
        ],
        &[0.0, 1.0, 2.0],
        &[4, 3, 4],
        None,
    );
    assert_eq!(open_walls(&c), 1);
}

/// The pin's `a_line_and_a_tangent_arc_in_one_spline_still_sweep_a_plane_and_a_cylinder`: a
/// straight span then a tangent quarter circle of radius 5, one rational quadratic: two walls.
#[test]
fn a_line_and_a_tangent_arc_in_one_spline_still_sweep_a_plane_and_a_cylinder() {
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let c = curve(
        2,
        &[[0.0, 0.0], [2.5, 0.0], [5.0, 0.0], [10.0, 0.0], [10.0, 5.0]],
        &[0.0, 1.0, 2.0],
        &[3, 2, 3],
        Some(vec![1.0, 1.0, 1.0, w, 1.0]),
    );
    assert_eq!(open_walls(&c), 2);
}

/// The pin's `a_profile_with_corners_still_sweeps_a_wall_per_side`: a triangle of three
/// straight cubic pieces, turning at each joint: three walls (and two caps).
#[test]
fn a_profile_with_corners_still_sweeps_a_wall_per_side() {
    let corners = [[0.0, 0.0], [9.0, 0.0], [0.0, 9.0]];
    let mut points = vec![corners[0]];
    for i in 0..3 {
        let (a, b) = (corners[i], corners[(i + 1) % 3]);
        let at = |f: f64| [a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f];
        points.extend([at(1.0 / 3.0), at(2.0 / 3.0), b]);
    }
    let c = curve(3, &points, &[0.0, 1.0, 2.0, 3.0], &[4, 3, 3, 4], None);
    let segs = nurbs_segments(&c).unwrap();
    let joins = vec![(0..segs.len()).map(|_| true).collect::<Vec<bool>>()];
    let r = Region::new(segs, vec![], doc().resolution()).unwrap();
    let m = extrude_joined(&r, &joins, &plain(), span(), &mut PlainCx::new().cx(&doc())).unwrap();
    let walls: BTreeSet<FaceId> = m.faces.walls[0].iter().copied().collect();
    assert_eq!(walls.len(), 3);
    assert_eq!(m.body.faces().count(), 5);
}
