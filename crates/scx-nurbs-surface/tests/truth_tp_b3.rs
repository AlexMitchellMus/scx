// Written for solidcorex. Apache-2.0.
//! Absurd degrees and counts are typed refusals (TP-surface-b, chunk B3; research 81 §6, 83 §5).
//!
//! The pin's fuzzers found that a degree or a count near `i64::MAX` overflowed index
//! arithmetic or sized a scratch array past memory (`srf_fit`, `srf_tool` p1). Here a degree is
//! bounded where a knot vector is made ([`scx_nurbs::MAX_DEGREE`]), so a surface of an absurd
//! degree cannot exist; what remains to check is that each entry that takes a degree or a
//! count from the caller refuses a huge one by name, before it allocates, and leaves its input
//! as it was. The truth is the refusal itself (no result, no abort), not any pin message.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use scx_nurbs::{CompatibleCurves, KnotVector, MAX_DEGREE, NurbsError};
use scx_nurbs_surface::fit::{self, Edge, SurfaceFitError};
use scx_nurbs_surface::skin::{self, Skin};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

const HUGE: usize = i64::MAX as usize;

fn linear() -> KnotVector {
    KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap()
}

/// The bilinear patch `(u, v, 0)` on the unit square.
fn flat() -> NurbsSurface<3> {
    let net = Net::new(
        2,
        2,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ],
    )
    .unwrap();
    NurbsSurface::new(linear(), linear(), net, None).unwrap()
}

#[test]
fn a_knot_vector_refuses_a_degree_past_the_cap() {
    for degree in [MAX_DEGREE + 1, 1 << 40, HUGE, usize::MAX] {
        let e = KnotVector::new(degree, vec![0.0, 0.0, 1.0, 1.0]).unwrap_err();
        assert!(matches!(e, NurbsError::Degree { .. }), "{degree}: {e:?}");
    }
    assert!(KnotVector::new(0, vec![0.0, 1.0]).is_err());
}

#[test]
fn a_fit_at_a_huge_degree_is_refused_along_the_axis_that_asked() {
    let grid = Net::new(2, 2, vec![[0.0; 3]; 4]).unwrap();
    let (u, v) = ([0.0, 1.0], [0.0, 1.0]);
    for (degrees, axis) in [
        ((HUGE, 1), ParamAxis::U),
        ((1, HUGE), ParamAxis::V),
        ((usize::MAX, 1), ParamAxis::U),
        ((1, usize::MAX), ParamAxis::V),
    ] {
        match fit::interpolate(&grid, &u, &v, degrees) {
            Err(SurfaceFitError::Fit { axis: a, .. }) => assert_eq!(a, axis, "{degrees:?}"),
            other => panic!("{degrees:?}: {other:?}"),
        }
    }
    // Both at once is refused too, and the grid is untouched.
    assert!(fit::interpolate(&grid, &u, &v, (usize::MAX, usize::MAX)).is_err());
    assert_eq!(grid, Net::new(2, 2, vec![[0.0; 3]; 4]).unwrap());
    // A degree within the cap is the fit.
    assert!(fit::interpolate(&grid, &u, &v, (1, 1)).is_ok());
}

#[test]
fn a_least_squares_fit_at_a_huge_degree_is_refused() {
    let t = [0.0, 0.3, 0.7, 1.0];
    let grid = Net::new(4, 4, vec![[0.0; 3]; 16]).unwrap();
    for degrees in [(HUGE, 1), (1, HUGE), (usize::MAX, usize::MAX)] {
        assert!(
            fit::least_squares(&grid, &t, &t, degrees, (3, 3)).is_err(),
            "{degrees:?}"
        );
    }
    assert!(fit::least_squares(&grid, &t, &t, (1, 1), (3, 3)).is_ok());
}

#[test]
fn a_skin_at_a_huge_degree_is_refused() {
    let rows = CompatibleCurves::new(
        linear(),
        3,
        (0..3)
            .flat_map(|k| [[0.0, 0.0, f64::from(k)], [1.0, 0.0, f64::from(k)]])
            .collect(),
        None,
    )
    .unwrap();
    let v = [0.0, 0.5, 1.0];
    let open = Skin::Open {
        start: Edge::Point,
        end: Edge::Point,
    };
    for degree in [HUGE, usize::MAX] {
        assert!(skin::skin(&rows, &v, degree, &open).is_err(), "{degree}");
    }
    assert!(skin::skin(&rows, &v, 2, &open).is_ok());
}

#[test]
fn an_insertion_or_elevation_by_a_huge_count_is_refused_and_changes_nothing() {
    let s = flat();
    let before = s.clone();
    for axis in [ParamAxis::U, ParamAxis::V] {
        for times in [usize::MAX >> 1, HUGE, usize::MAX] {
            assert!(s.insert_knot(axis, 0.5, times).is_err(), "{axis} {times}");
            assert!(s.elevate(axis, times).is_err(), "{axis} {times}");
        }
    }
    assert_eq!(s, before);
}
