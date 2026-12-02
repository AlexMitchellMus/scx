// Written for solidcorex. Apache-2.0.
//! `scx_weld_features` weld symbol marks (research 86 WE3). Every expectation is a closed form: the
//! mark's ends, the arc's radius and sagitta, the groove's equilateral triangle.
//!
//! The pin's 8 `weld_symbol/tests.rs` rows as outcomes here:
//! - `flush_mark_is_the_chord_centred_off_the_face`: [`flush_mark_is_the_chord_centred_off_the_face`];
//! - `arcs_end_where_the_flush_line_ends`: [`arcs_end_where_the_flush_line_ends`];
//! - `arc_radius_is_one_and_a_half_times_the_size_and_sweep_sixty_degrees`: [`arc_radius_and_sweep`];
//! - `convex_bulges_outward_and_concave_inward`: [`convex_bulges_outward_and_concave_inward`];
//! - `tilt_comes_from_the_tangent`: [`tilt_comes_from_the_tangent`];
//! - `a_direction_of_any_length_is_its_own_direction`: [`a_direction_of_any_length_is_its_own_direction`];
//! - `v_groove_height_of_an_equilateral_groove`: [`v_groove_height_of_an_equilateral_groove`];
//! - `hostile_input_is_refused`: [`hostile_input_is_refused`] (the perpendicularity rows are
//!   [`not_perpendicular_is_unstatable_but_checked_on_the_way_in`]).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use core::f64::consts::{FRAC_PI_3, FRAC_PI_4};

use scx_num::fmath::{cos, powi, sin};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, UnitVec2, Vec2};
use scx_planar::Seg2;
use scx_weld_features::{
    Facing, Input, Side, SymbolError, WeldContour, contour_mark, v_groove_height,
};

const G: f64 = 4.0;
const CONTOURS: [WeldContour; 3] = [
    WeldContour::Flush,
    WeldContour::Convex,
    WeldContour::Concave,
];

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn unit(angle: f64) -> UnitVec2 {
    Vec2::new(cos(angle), sin(angle)).normalized().unwrap()
}

/// Faces at assorted tilts and on both sides, the face point and its facing.
fn faces() -> Vec<(Point2, Facing)> {
    let mut all = Vec::new();
    for k in 0..16 {
        let angle = f64::from(k) * core::f64::consts::TAU / 16.0 + 0.1;
        for side in [Side::Left, Side::Right] {
            all.push((
                Point2::new(1.0 + f64::from(k), -2.0),
                Facing::new(unit(angle), side),
            ));
        }
    }
    all
}

fn line(face: Point2, facing: Facing) -> (Point2, Point2) {
    match contour_mark(face, facing, mm(G), WeldContour::Flush).unwrap() {
        Seg2::Line { a, b } => (a, b),
        other => panic!("expected a line, got {other:?}"),
    }
}

fn arc(face: Point2, facing: Facing, contour: WeldContour) -> (Point2, f64, f64, f64) {
    match contour_mark(face, facing, mm(G), contour).unwrap() {
        Seg2::Arc {
            centre,
            radius,
            start,
            sweep,
        } => (centre, radius, start, sweep),
        other => panic!("expected an arc, got {other:?}"),
    }
}

fn point_at(centre: Point2, radius: f64, angle: f64) -> Point2 {
    Point2::new(
        centre.x + radius * cos(angle),
        centre.y + radius * sin(angle),
    )
}

fn near(p: Point2, q: Point2, tol: f64) -> bool {
    (p - q).length() < tol
}

#[test]
fn flush_mark_is_the_chord_centred_off_the_face() {
    let h = 0.5 * G + 1.5 * G * (1.0 - 3.0_f64.sqrt() / 2.0);
    for (face, facing) in faces() {
        let (a, b) = line(face, facing);
        assert!(((b - a).length() - 1.5 * G).abs() < 1e-12);
        // The ends in the face's own frame: along the tangent by +-0.75 g, off it by h.
        let t = facing.tangent().as_vec();
        let n = facing.outward();
        for (p, s) in [(a, -1.0), (b, 1.0)] {
            let d = p - face;
            assert!((d.dot(t) - s * 0.75 * G).abs() < 1e-12);
            assert!((d.dot(n) - h).abs() < 1e-12);
        }
    }
}

#[test]
fn arcs_end_where_the_flush_line_ends() {
    for (face, facing) in faces() {
        let (a, b) = line(face, facing);
        for contour in [WeldContour::Convex, WeldContour::Concave] {
            let (c, r, start, sweep) = arc(face, facing, contour);
            let first = point_at(c, r, start);
            let last = point_at(c, r, start + sweep);
            let (near_end, far_end) = if (first - a).length() < (first - b).length() {
                (a, b)
            } else {
                (b, a)
            };
            assert!(near(first, near_end, 1e-9), "{contour:?}");
            assert!(near(last, far_end, 1e-9), "{contour:?}");
        }
    }
}

#[test]
fn arc_radius_and_sweep() {
    for (face, facing) in faces() {
        for contour in [WeldContour::Convex, WeldContour::Concave] {
            let (c, r, start, sweep) = arc(face, facing, contour);
            assert_eq!(r, 1.5 * G);
            assert!((sweep.abs() - FRAC_PI_3).abs() < 1e-15);
            // Sixty degrees: the chord equals the radius.
            let chord = (point_at(c, r, start + sweep) - point_at(c, r, start)).length();
            assert!((chord - r).abs() < 1e-9);
        }
    }
}

#[test]
fn convex_bulges_outward_and_concave_inward() {
    for (face, facing) in faces() {
        let (a, b) = line(face, facing);
        let mid = a.midpoint(b);
        for (contour, side) in [(WeldContour::Convex, 1.0), (WeldContour::Concave, -1.0)] {
            let (c, r, start, sweep) = arc(face, facing, contour);
            let crown = point_at(c, r, start + sweep / 2.0);
            let bulge = (crown - mid).dot(facing.outward());
            assert!(side * bulge > 0.0, "{contour:?} bulge {bulge}");
            // The sagitta of a sixty-degree arc is r (1 - cos 30 degrees).
            assert!((bulge.abs() - r * (1.0 - cos(FRAC_PI_3 / 2.0))).abs() < 1e-9);
            // The crown lies on the line through the chord's middle along the outward normal.
            assert!((crown - mid).dot(facing.tangent().as_vec()).abs() < 1e-9);
        }
    }
}

#[test]
fn tilt_comes_from_the_tangent() {
    let d = 1.0 / 2.0_f64.sqrt();
    let facing = Facing::from_directions(Vec2::new(d, -d), Vec2::new(d, d)).unwrap();
    assert_eq!(facing.side(), Side::Left);
    let (_, _, start, _) = arc(Point2::ORIGIN, facing, WeldContour::Convex);
    assert!(
        (start - (2.0 * FRAC_PI_3 - FRAC_PI_4)).abs() < 1e-15,
        "{start}"
    );
    let flat = Facing::new(UnitVec2::X, Side::Left);
    let (_, _, start, _) = arc(Point2::ORIGIN, flat, WeldContour::Convex);
    assert_eq!(start, 2.0 * FRAC_PI_3);
    // The other hand turns the other way.
    let right = Facing::new(UnitVec2::X, Side::Right);
    let (_, _, start, sweep) = arc(Point2::ORIGIN, right, WeldContour::Convex);
    assert_eq!(start, -2.0 * FRAC_PI_3);
    assert_eq!(sweep, FRAC_PI_3);
}

#[test]
fn a_direction_of_any_length_is_its_own_direction() {
    let d = 1.0 / 2.0_f64.sqrt();
    let close = |a: Seg2, b: Seg2| match (a, b) {
        (Seg2::Line { a: a0, b: b0 }, Seg2::Line { a: a1, b: b1 }) => {
            near(a0, a1, 1e-12) && near(b0, b1, 1e-12)
        }
        (
            Seg2::Arc {
                centre: c0,
                radius: r0,
                start: s0,
                sweep: w0,
            },
            Seg2::Arc {
                centre: c1,
                radius: r1,
                start: s1,
                sweep: w1,
            },
        ) => {
            near(c0, c1, 1e-12)
                && (r0 - r1).abs() < 1e-12
                && (s0 - s1).abs() < 1e-12
                && (w0 - w1).abs() < 1e-12
        }
        _ => false,
    };
    let make = |t: Vec2, o: Vec2, contour| {
        contour_mark(
            Point2::ORIGIN,
            Facing::from_directions(t, o).unwrap(),
            mm(G),
            contour,
        )
        .unwrap()
    };
    for contour in CONTOURS {
        let unit_diag = make(Vec2::new(d, -d), Vec2::new(d, d), contour);
        let long_diag = make(Vec2::new(1.0, -1.0), Vec2::new(1.0, 1.0), contour);
        assert!(close(unit_diag, long_diag), "{contour:?}");
        let scaled = make(Vec2::new(2.0, 0.0), Vec2::new(0.0, 3.0), contour);
        let plain = make(Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0), contour);
        assert_eq!(scaled, plain, "{contour:?}");
        // Huge and tiny lengths too.
        let huge = make(Vec2::new(1e200, 0.0), Vec2::new(0.0, -1e200), contour);
        let right = make(Vec2::new(1.0, 0.0), Vec2::new(0.0, -1.0), contour);
        assert!(close(huge, right), "{contour:?}");
    }
}

#[test]
fn v_groove_height_of_an_equilateral_groove() {
    for width in [1e-6, 1.0, 5.0, 123.4] {
        let h = v_groove_height(mm(width)).unwrap().mm();
        // Two sides of length `w` and an opening `w` make an equilateral triangle.
        let side = (h * h + powi(width / 2.0, 2)).sqrt();
        assert!((side - width).abs() < 1e-9 * width.max(1.0));
    }
}

#[test]
fn hostile_input_is_refused() {
    let facing = Facing::new(UnitVec2::X, Side::Left);
    for size in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for contour in CONTOURS {
            let e = contour_mark(Point2::ORIGIN, facing, mm(size), contour).unwrap_err();
            assert!(matches!(e, SymbolError::Size { .. }), "{e}");
        }
        assert!(matches!(
            v_groove_height(mm(size)),
            Err(SymbolError::Size { .. })
        ));
    }
    for face in [Point2::new(f64::NAN, 0.0), Point2::new(0.0, f64::INFINITY)] {
        assert_eq!(
            contour_mark(face, facing, mm(G), WeldContour::Flush),
            Err(SymbolError::NotFinite { input: Input::Face })
        );
    }
    let (t, n) = (Vec2::new(1.0, 0.0), Vec2::new(0.0, 1.0));
    assert_eq!(
        Facing::from_directions(Vec2::new(f64::NAN, 0.0), n),
        Err(SymbolError::NotFinite {
            input: Input::Tangent
        })
    );
    assert_eq!(
        Facing::from_directions(t, Vec2::new(0.0, f64::INFINITY)),
        Err(SymbolError::NotFinite {
            input: Input::Outward
        })
    );
    assert_eq!(
        Facing::from_directions(Vec2::ZERO, n),
        Err(SymbolError::ZeroDirection {
            input: Input::Tangent
        })
    );
    assert_eq!(
        Facing::from_directions(t, Vec2::ZERO),
        Err(SymbolError::ZeroDirection {
            input: Input::Outward
        })
    );
    assert_eq!(SymbolError::Size { value: mm(0.0) }.name(), "size");
}

#[test]
fn not_perpendicular_is_unstatable_but_checked_on_the_way_in() {
    let t = Vec2::new(1.0, 0.0);
    let e = Facing::from_directions(t, t).unwrap_err();
    assert_eq!(e, SymbolError::NotPerpendicular { dot: 1.0 });
    let e = Facing::from_directions(t, Vec2::new(0.6, 0.8)).unwrap_err();
    assert!(matches!(e, SymbolError::NotPerpendicular { dot } if (dot - 0.6).abs() < 1e-15));
    // Within 1e-9 of a right angle is accepted and decided by handedness.
    let f = Facing::from_directions(t, Vec2::new(1e-10, -1.0)).unwrap();
    assert_eq!(f.side(), Side::Right);
    // A made facing is perpendicular exactly, on either side.
    for (_, f) in faces() {
        assert!(f.tangent().dot(f.outward()).abs() < 1e-15);
        assert!((f.outward().length() - 1.0).abs() < 1e-15);
    }
}
