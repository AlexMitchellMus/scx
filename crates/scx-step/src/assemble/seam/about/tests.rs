// Written for solidcorex. Apache-2.0.
//! The pin's seam-angle unit tests (`topology_tests.rs`): `a_ruling_is_not_certified_one_way_by_its_rounding`,
//! `blocked_arcs_keep_a_seam_off_by_the_tolerance`, `a_piece_half_way_round_the_axis_is_halved_for_its_arcs`
//! and `an_arc_of_points_not_finite_is_none`.
use super::*;
use scx_nurbs::KnotVector;

/// Angles about the z axis from x.
fn about_z() -> Perpendicular {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    );
    Perpendicular::from_frame(&frame.unwrap_or_else(|| panic!("frame")), Arcs::turn(TAU))
}

fn curve(
    degree: usize,
    knots: Vec<f64>,
    points: Vec<[f64; 3]>,
    weights: Option<Vec<f64>>,
) -> NurbsCurve<3> {
    let knots = KnotVector::new(degree, knots).unwrap_or_else(|e| panic!("{e:?}"));
    NurbsCurve::new(knots, points, weights).unwrap_or_else(|e| panic!("{e:?}"))
}

/// A seam's angle test: a ruling's angular speed is 0, and rounding leaves its one
/// coefficient a few 1e-17 either way; that is not one way. An arc's is.
#[test]
fn a_ruling_is_not_certified_one_way_by_its_rounding() {
    let ruling = [[0.1, 0.7], [0.3, 2.1]];
    let raw =
        ruling[0][0] * (ruling[1][1] - ruling[0][1]) - ruling[0][1] * (ruling[1][0] - ruling[0][0]);
    assert_ne!(raw, 0.0, "the case needs a rounded coefficient");
    assert_eq!(angular_sign(&ruling), None);
    // A quarter circle's rational quadratic, homogeneous: counterclockwise.
    let w = core::f64::consts::FRAC_1_SQRT_2;
    assert_eq!(angular_sign(&[[1.0, 0.0], [w, w], [0.0, 1.0]]), Some(1));
    assert_eq!(angular_sign(&[[0.0, 1.0], [w, w], [1.0, 0.0]]), Some(-1));
}

/// The arcs a seam must keep clear of are widened by their rounding and by the tolerance at
/// their radius: a vertex a rounding past a ruling's angle, or a loop within the tolerance of
/// the seam, is not clear.
#[test]
fn blocked_arcs_keep_a_seam_off_by_the_tolerance() {
    let frame = about_z();
    let tol = 1e-3;
    // A ruling at angle 0, radius 1.
    let ruling = curve(
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![[1.0, 0.0, 0.0], [1.0, 0.0, 1.0]],
        None,
    );
    let blocked = Blocked {
        arcs: frame
            .pieces(Some(&ruling), tol)
            .iter()
            .map(Piece::blocked)
            .collect(),
    };
    assert!(!blocked.clear(1e-12), "a rounding off the ruling");
    assert!(
        !blocked.clear(0.5 * tol),
        "within the tolerance of the ruling"
    );
    assert!(blocked.clear(2.0 * tol));
    // A hole's arc of radius 2 from 0.1 to 0.3 rad round the axis: clear only beyond tol / 2.
    let h = 0.1f64;
    let at = |a: f64, r: f64| [r * fmath::cos(a), r * fmath::sin(a), 0.0];
    let arc = curve(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![at(0.1, 2.0), at(0.2, 2.0 / fmath::cos(h)), at(0.3, 2.0)],
        Some(vec![1.0, fmath::cos(h), 1.0]),
    );
    let blocked = Blocked {
        arcs: frame
            .pieces(Some(&arc), tol)
            .iter()
            .map(Piece::blocked)
            .collect(),
    };
    assert!(!blocked.clear(0.3 + 0.25 * tol));
    assert!(blocked.clear(0.3 + 0.75 * tol / 2.0 + 0.5 * tol));
}

/// A closed rational cubic spline of two pieces, each an exact half circle of radius 1 about
/// the axis (a cylinder's rim as some exporters write it): a piece reaching half a turn has no
/// arc of its own, and its whole edge was taken to reach every angle, so a band between two
/// such rims had no angle left for its seam. Halved, each part has its arc.
#[test]
fn a_piece_half_way_round_the_axis_is_halved_for_its_arcs() {
    let frame = about_z();
    // (1, 0), (1, 2), (-1, 2), (-1, 0) with weights 1, 1/3, 1/3, 1, and the same turned half way.
    let w = 1.0 / 3.0;
    let half = |s: f64| {
        [
            [s, 0.0, 0.0],
            [s, s * 2.0, 0.0],
            [-s, s * 2.0, 0.0],
            [-s, 0.0, 0.0],
        ]
    };
    let (upper, lower) = (half(1.0), half(-1.0));
    let points: Vec<[f64; 3]> = upper.iter().chain(&lower[1..]).copied().collect();
    let weights = vec![1.0, w, w, 1.0, w, w, 1.0];
    let rim = curve(
        3,
        vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0],
        points,
        Some(weights),
    );
    let pieces = frame.pieces(Some(&rim), 1e-6);
    assert_eq!(pieces.len(), 4, "each half halved once");
    let mut turn = 0.0;
    for p in &pieces {
        let [a, b] = p.blocked();
        assert!(b - a < PI, "an arc of {} rad", b - a);
        turn += b - a;
    }
    // The four arcs cover the turn between them (each a little wider than its quarter).
    assert!((TAU..TAU + 0.1).contains(&turn), "{turn}");
}

/// A control point that is not a number gives no arc (the whole turn is blocked), never one
/// that leaves it out.
#[test]
fn an_arc_of_points_not_finite_is_none() {
    let frame = about_z();
    let points = [
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(f64::NAN, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    assert!(frame.span(&points, 0.0).is_none());
    assert!(
        frame
            .span(
                &[Point3::new(1.0, 0.0, 0.0), Point3::new(0.0, 1.0, 0.0)],
                0.0
            )
            .is_some()
    );
}

/// Arcs that meet across the turn's end, and a piece turning back over its neighbour, are
/// found as pairs; two arcs share the angles they both reach.
#[test]
fn overlapping_arcs_are_paired_round_the_turn() {
    let piece = |a: f64, b: f64| Piece {
        arc: [a, b],
        pad: 0.0,
        runs: Some(1),
        on: [0.0, 1.0],
    };
    let pieces = [piece(6.0, 6.5), piece(1.0, 2.0), piece(0.1, 0.3)];
    assert_eq!(overlapping_pairs(&pieces), vec![(0, 2)]);
    assert_eq!(overlap([6.0, 6.5], [0.1, 0.3]), vec![[0.1 + TAU, 6.5]]);
    assert!(overlap([1.0, 2.0], [0.1, 0.3]).is_empty());
}
