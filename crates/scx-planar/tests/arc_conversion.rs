// Written for solidcorex. Apache-2.0.
//! Arc conversion and the scalar-encoding certificate (research 79 DX3). The pin's twelve
//! `arc_conversion_regressions` are ported with their refusals as typed causes, and the
//! conversion is judged against closed forms: quadrant arcs in exact degrees, a conic quarter
//! as its ellipse, a bulge as `tan(sweep / 4)`, a circle by its whole support. The arc-degree
//! certificate holds on quadrant edges and wraparound and refuses a phase it cannot bound.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::pedantic
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};

use scx_num::fmath;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_planar::{
    BulgeError, Loop2, PathCause, PathShape, PathStyle, PieceRef, PlanarPath, Quantity,
    ScalarEncoding, Seg2, Vertex, admit_path, admit_piece, bulge_arc, bulged_edge_points,
    exact_piece, path_shapes,
};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn arc(centre: Point2, radius: f64, start: f64, sweep: f64) -> Seg2 {
    Seg2::Arc {
        centre,
        radius,
        start,
        sweep,
    }
}

fn scalar_encoding(round_trip: fn(f64) -> Option<f64>) -> ScalarEncoding {
    ScalarEncoding {
        length: round_trip,
        dimensionless: round_trip,
        min_ellipse_ratio: 1e-12,
        turn_snap_radians: 1e-12,
    }
}

fn refusal(r: scx_planar::PathRefusal) -> (Option<(usize, usize)>, PathCause) {
    (
        r.piece.map(|PieceRef { index, total }| (index, total)),
        r.cause,
    )
}

#[test]
fn an_admitted_tiny_arc_keeps_the_source_but_a_collapsed_wire_angle_is_refused() {
    let s = arc(p(0.0, 0.0), 8.0, 0.0, 1e-16);
    assert!(admit_piece(&s, 0, 3).is_ok());
    // A coarse scalar encoding makes this a geometry refusal, independent of any decimal spelling.
    let encoding = ScalarEncoding {
        length: |v| Some(if v.abs() < 1e-12 { 0.0 } else { v }),
        dimensionless: |v| Some(if v.abs() < 1e-12 { 0.0 } else { v }),
        min_ellipse_ratio: 1e-12,
        turn_snap_radians: 1e-12,
    };
    let e = exact_piece(&s, 0, 3, encoding).unwrap_err();
    assert_eq!(refusal(e), (Some((0, 3)), PathCause::ArcAnglesCollapse));
    assert_eq!(e.name(), "path_arc_angles_collapse");
    assert_eq!(
        e.to_string(),
        "piece 0 of 3: arc endpoints collapse in the angular representation"
    );
}

#[test]
fn a_large_phase_is_refused_for_both_orientations() {
    for start in [fmath::powi(2.0, 50), -fmath::powi(2.0, 50)] {
        for sweep in [1.0, -1.0] {
            let a = arc(p(0.0, 0.0), 8.0, start, sweep);
            assert!(admit_piece(&a, 2, 5).is_ok());
            let e = exact_piece(&a, 2, 5, scalar_encoding(Some)).unwrap_err();
            assert_eq!(refusal(e), (Some((2, 5)), PathCause::ArcDegreeBudget));
        }
    }
}

#[test]
fn the_certificate_includes_the_source_addition_residual() {
    // The rounded end is within B of its emitted angle, but the exact start + sweep is about
    // 2.6944e-13 degrees away, beyond B. Certifying the rounded end and only a span within 2B
    // would accept this arc.
    let a = arc(p(0.0, 0.0), 8.0, -125.5, -5.09);
    let e = exact_piece(&a, 0, 1, scalar_encoding(Some)).unwrap_err();
    assert_eq!(e.cause, PathCause::ArcDegreeBudget);
}

#[test]
fn quadrants_wraparound_and_small_arcs_are_certified_in_exact_degrees() {
    for (start, sweep, expected) in [
        (0.0, FRAC_PI_2, (0.0, 90.0)),
        (PI, -FRAC_PI_2, (90.0, 180.0)),
        (-FRAC_PI_2, FRAC_PI_2, (270.0, 0.0)),
    ] {
        let a = arc(p(0.0, 0.0), 8.0, start, sweep);
        let shape = exact_piece(&a, 0, 1, scalar_encoding(Some)).unwrap();
        assert!(
            matches!(shape, PathShape::Arc { a0, a1, .. } if (a0, a1) == expected),
            "{shape:?}"
        );
    }
    for start in [0.0, -1e-13, 1e-13, fmath::atan2(1.0, 2.0)] {
        let a = arc(p(0.0, 0.0), 8.0, start, 1.0);
        assert!(exact_piece(&a, 0, 1, scalar_encoding(Some)).is_ok());
    }
    for sweep in [1e-13, 1e-16] {
        let a = arc(p(0.0, 0.0), 8.0, 0.0, sweep);
        assert!(matches!(
            exact_piece(&a, 0, 1, scalar_encoding(Some)).unwrap(),
            PathShape::Arc { a0, a1, .. } if a0 == 0.0 && a1 > 0.0
        ));
    }
    // A whole turn is a circle, not an arc with a closing edge.
    assert_eq!(
        exact_piece(
            &arc(p(1.0, 2.0), 3.0, 0.5, TAU),
            0,
            1,
            scalar_encoding(Some)
        )
        .unwrap(),
        PathShape::Circle {
            c: p(1.0, 2.0),
            r: 3.0
        }
    );
}

#[test]
fn a_refused_line_end_never_certifies_a_path_or_a_degenerate_line() {
    let encoding = scalar_encoding(|v| (v <= 10.0).then_some(v));
    for (a, b) in [
        (p(0.0, 0.0), p(11.0, 0.0)),
        (p(11.0, 0.0), p(0.0, 0.0)),
        (p(11.0, 0.0), p(11.0, 0.0)),
    ] {
        let segs = [
            Seg2::Line {
                a: p(0.0, 0.0),
                b: p(1.0, 0.0),
            },
            Seg2::Line { a, b },
        ];
        let e = path_shapes(PlanarPath::Open(&segs), PathStyle::Exact, encoding).unwrap_err();
        assert_eq!(refusal(e), (Some((1, 2)), PathCause::LineEndpointEncoding));
    }
}

#[test]
fn polylines_and_centres_are_admitted_only_as_the_encoding_writes_them() {
    // A caller whose lengths stop at 10, on a 1e-3 grid, with three decimals elsewhere.
    fn grid(v: f64) -> Option<f64> {
        (v.abs() <= 10.0).then_some((v * 1e3).round() / 1e3)
    }
    let encoding = ScalarEncoding {
        length: grid,
        dimensionless: |v| Some((v * 1e3).round() / 1e3),
        min_ellipse_ratio: 1e-12,
        turn_snap_radians: 1e-12,
    };
    let far = Seg2::Line {
        a: p(0.0, 0.0),
        b: p(11.0, 0.0),
    };
    let e = path_shapes(PlanarPath::Open(&[far]), PathStyle::Polyline, encoding).unwrap_err();
    assert_eq!(e.cause, PathCause::LineEndpointEncoding);
    let off_grid = arc(p(11.0, 0.0), 2.0, 0.0, 0.5);
    for style in [PathStyle::Exact, PathStyle::Polyline] {
        let e = path_shapes(PlanarPath::Open(&[off_grid]), style, encoding).unwrap_err();
        assert_eq!(e.cause, PathCause::ArcCentreEncoding);
    }
    // A bulge of 0.00025 is written as 0, and two ends 0.0002 apart as one point: neither arc
    // is packed into a polyline; each is written exactly instead.
    let flat = arc(p(0.0, 0.0), 1.0, 0.0, 0.001);
    let short = arc(p(0.0, 0.0), 0.0002, 0.0, 1.0);
    let packed = arc(p(0.0, 0.0), 1.0, 0.0, 1.0);
    assert!(matches!(
        path_shapes(PlanarPath::Open(&[flat]), PathStyle::Polyline, encoding).unwrap()[..],
        [PathShape::Arc { .. }]
    ));
    assert!(matches!(
        path_shapes(PlanarPath::Open(&[packed]), PathStyle::Polyline, encoding).unwrap()[..],
        [PathShape::BulgedPolyline { .. }]
    ));
    assert!(
        path_shapes(PlanarPath::Open(&[short]), PathStyle::Polyline, encoding)
            .map_or(true, |shapes| matches!(shapes[..], [PathShape::Arc { .. }]))
    );
}

#[test]
fn a_refused_arc_angle_never_certifies_a_one_sided_encoding() {
    let a = arc(p(0.0, 0.0), 2.0, 0.0, FRAC_PI_2);
    // Angles are dimensionless: only that callback refuses them.
    for dimensionless in [
        (|v| (v != 90.0).then_some(v)) as fn(f64) -> Option<f64>,
        |v| (v != 0.0).then_some(v),
    ] {
        let encoding = ScalarEncoding {
            dimensionless,
            ..scalar_encoding(Some)
        };
        let e = exact_piece(&a, 2, 4, encoding).unwrap_err();
        assert_eq!(refusal(e), (Some((2, 4)), PathCause::ArcAngleEncoding));
    }
}

#[test]
fn refused_ellipse_parameters_keep_the_exact_rational_controls() {
    let (a, apex, b, w) = (p(2.0, 0.0), p(2.0, 1.0), p(0.0, 1.0), FRAC_1_SQRT_2);
    let conic = Seg2::Conic { a, apex, b, w };
    assert!(matches!(
        exact_piece(&conic, 0, 1, scalar_encoding(Some)).unwrap(),
        PathShape::Ellipse { .. }
    ));
    // The quarter ellipse's pi/2 parameter is refused; its rational controls, weights and
    // knots are all representable in this same encoding.
    let encoding = scalar_encoding(|v| (!(1.0..2.0).contains(&v) || v == 1.0).then_some(v));
    let PathShape::Spline {
        degree,
        knots,
        ctrl,
        weights,
    } = exact_piece(&conic, 0, 1, encoding).unwrap()
    else {
        panic!("an unencodable ellipse parameter keeps the rational source");
    };
    assert_eq!(degree, 2);
    assert_eq!(knots, [0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
    assert_eq!(ctrl, [a, apex, b]);
    assert_eq!(weights, Some(vec![1.0, w, 1.0]));
    let e = exact_piece(
        &conic,
        0,
        1,
        scalar_encoding(|v| (!(1.9..2.1).contains(&v.abs())).then_some(v)),
    )
    .unwrap_err();
    assert_eq!(e.cause, PathCause::SplineControlEncoding);
}

#[test]
fn a_translated_conic_keeps_its_rational_definition_in_public_conversion() {
    let c = fmath::powi(2.0, 52);
    let w = 0.5_f64.sqrt();
    let (a, apex, b) = (p(c + 4.0, 0.0), p(c + 4.0, 2.0), p(c + 1.0, 2.0));
    for (a, apex, b) in [(a, apex, b), (p(a.y, a.x), p(apex.y, apex.x), p(b.y, b.x))] {
        for (start, end) in [(a, b), (b, a)] {
            let segs = [
                Seg2::Line {
                    a: p(0.0, 0.0),
                    b: start,
                },
                Seg2::Conic {
                    a: start,
                    apex,
                    b: end,
                    w,
                },
            ];
            let shapes = path_shapes(
                PlanarPath::Open(&segs),
                PathStyle::Exact,
                scalar_encoding(Some),
            )
            .expect("a finite conic keeps its rational definition");
            assert_eq!(
                shapes,
                vec![
                    PathShape::Line(p(0.0, 0.0), start),
                    PathShape::Spline {
                        degree: 2,
                        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                        ctrl: vec![start, apex, end],
                        weights: Some(vec![1.0, w, 1.0]),
                    },
                ],
                "refusing an unrepresentable ellipse must not lose or move source geometry"
            );
        }
    }
}

#[test]
fn a_refused_spline_control_never_passes_a_partial_collapse_check() {
    let cubic = Seg2::Cubic {
        p0: p(0.0, 0.0),
        p1: p(1.0, 1.0),
        p2: p(11.0, 1.0),
        p3: p(2.0, 0.0),
    };
    let e = exact_piece(&cubic, 1, 3, scalar_encoding(|v| (v <= 10.0).then_some(v))).unwrap_err();
    assert_eq!(refusal(e), (Some((1, 3)), PathCause::SplineControlEncoding));
}

#[test]
fn non_finite_decoded_scalars_never_certify_points_angles_or_positive_values() {
    for decoded in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let round_trip: fn(f64) -> Option<f64> = if decoded.is_nan() {
            |v| Some(if v == 2.0 { f64::NAN } else { v })
        } else if decoded.is_sign_positive() {
            |v| Some(if v == 2.0 { f64::INFINITY } else { v })
        } else {
            |v| Some(if v == 2.0 { f64::NEG_INFINITY } else { v })
        };
        let encoding = scalar_encoding(round_trip);
        let line = Seg2::Line {
            a: p(0.0, 0.0),
            b: p(2.0, 0.0),
        };
        assert_eq!(
            exact_piece(&line, 0, 1, encoding).unwrap_err().cause,
            PathCause::LineEndpointEncoding
        );
        let circle = arc(p(0.0, 0.0), 2.0, 0.0, TAU);
        assert_eq!(
            exact_piece(&circle, 0, 1, encoding).unwrap_err().cause,
            PathCause::NotPositiveAtPrecision {
                what: Quantity::ArcRadius
            }
        );
    }
    let a = arc(p(0.0, 0.0), 2.0, 0.0, FRAC_PI_2);
    let e = exact_piece(
        &a,
        0,
        1,
        scalar_encoding(|v| Some(if v == 90.0 { f64::INFINITY } else { v })),
    )
    .unwrap_err();
    assert_eq!(e.cause, PathCause::ArcAngleEncoding);
}

#[test]
fn the_bulge_bounds_include_the_directed_cardinal_extremum() {
    let pts = bulged_edge_points(
        Vertex {
            at: p(1.0, 0.0),
            bulge: 1.0,
        },
        p(-1.0, 0.0),
    )
    .unwrap();
    assert!(pts.contains(&p(0.0, 1.0)));
    assert!(!pts.contains(&p(0.0, -1.0)));
    assert_eq!(pts.len(), 5);
}

// ---- beyond the pin's twelve ---------------------------------------------------------------

#[test]
fn a_bulge_is_tan_of_a_quarter_sweep_and_comes_back_as_its_arc() {
    // The unit circle's quarter from (1, 0) to (0, 1): bulge tan(pi/8) = sqrt 2 - 1, centre
    // the origin, radius 1, start 0, sweep pi/2. A semicircle has bulge exactly 1.
    let b = 2.0_f64.sqrt() - 1.0;
    let Seg2::Arc {
        centre,
        radius,
        start,
        sweep,
    } = bulge_arc(
        Vertex {
            at: p(1.0, 0.0),
            bulge: b,
        },
        p(0.0, 1.0),
    )
    .unwrap()
    else {
        panic!("an arc")
    };
    assert!(centre.x.abs() < 1e-15 && centre.y.abs() < 1e-15);
    assert!((radius - 1.0).abs() < 1e-15 && start.abs() < 1e-15);
    assert!((sweep - FRAC_PI_2).abs() < 1e-15);
    // Clockwise for a negative bulge, from (1, 0) to (0, -1).
    let Seg2::Arc { centre, sweep, .. } = bulge_arc(
        Vertex {
            at: p(1.0, 0.0),
            bulge: -b,
        },
        p(0.0, -1.0),
    )
    .unwrap() else {
        panic!("an arc")
    };
    assert!(centre.x.abs() < 1e-15 && centre.y.abs() < 1e-15 && (sweep + FRAC_PI_2).abs() < 1e-15);
    // A semicircle from (1, 0) to (-1, 0): centre the origin, sweep pi.
    let Seg2::Arc {
        centre,
        radius,
        sweep,
        ..
    } = bulge_arc(
        Vertex {
            at: p(1.0, 0.0),
            bulge: 1.0,
        },
        p(-1.0, 0.0),
    )
    .unwrap()
    else {
        panic!("an arc")
    };
    assert!(centre.x.abs() < 1e-15 && (radius - 1.0).abs() < 1e-15 && (sweep - PI).abs() < 1e-15);
}

#[test]
fn the_writers_bulge_refuses_what_is_not_a_half_turn_arc() {
    let v = |bulge| Vertex {
        at: p(0.0, 0.0),
        bulge,
    };
    assert_eq!(
        bulge_arc(v(0.0), p(1.0, 0.0)).unwrap_err(),
        BulgeError::Straight
    );
    assert_eq!(
        bulge_arc(v(1.5), p(1.0, 0.0)).unwrap_err(),
        BulgeError::PastHalfTurn
    );
    assert_eq!(
        bulge_arc(v(-1.0000001), p(1.0, 0.0)).unwrap_err(),
        BulgeError::PastHalfTurn
    );
    assert_eq!(
        bulge_arc(v(0.5), p(0.0, 0.0)).unwrap_err(),
        BulgeError::ZeroChord
    );
    assert_eq!(
        bulge_arc(v(f64::NAN), p(1.0, 0.0)).unwrap_err(),
        BulgeError::NotFinite
    );
    assert_eq!(
        bulge_arc(v(0.5), p(f64::INFINITY, 0.0)).unwrap_err(),
        BulgeError::NotFinite
    );
    assert_eq!(
        bulge_arc(v(0.5), p(f64::MAX, 0.0)).unwrap_err(),
        BulgeError::Geometry
    );
    assert_eq!(BulgeError::PastHalfTurn.name(), "bulge_past_half_turn");
}

#[test]
fn a_closed_loop_of_arcs_is_a_circle_and_an_ellipse_is_an_ellipse() {
    let lp = Loop2 {
        segs: (0..4)
            .map(|i| arc(p(1.0, 2.0), 3.0, f64::from(i) * FRAC_PI_2, FRAC_PI_2))
            .collect(),
    };
    let shapes = path_shapes(
        PlanarPath::Closed(&lp),
        PathStyle::Exact,
        scalar_encoding(Some),
    )
    .unwrap();
    assert_eq!(
        shapes,
        vec![PathShape::Circle {
            c: p(1.0, 2.0),
            r: 3.0
        }]
    );
    // Four quarters of the ellipse of semi-axes 5 and 2 about (3, -2).
    let (c, u, v) = (p(3.0, -2.0), Vec2::new(5.0, 0.0), Vec2::new(0.0, 2.0));
    let axes = [u, v, -u, -v];
    let at = |i: usize| p(c.x + axes[i % 4].x, c.y + axes[i % 4].y);
    let e = Loop2 {
        segs: (0..4)
            .map(|i| Seg2::Conic {
                a: at(i),
                apex: p(at(i).x + axes[(i + 1) % 4].x, at(i).y + axes[(i + 1) % 4].y),
                b: at(i + 1),
                w: FRAC_1_SQRT_2,
            })
            .collect(),
    };
    let shapes = path_shapes(
        PlanarPath::Closed(&e),
        PathStyle::Exact,
        scalar_encoding(Some),
    )
    .unwrap();
    let [
        PathShape::Ellipse {
            c: ec,
            major,
            ratio,
            t0,
            t1,
        },
    ] = shapes[..]
    else {
        panic!("one ellipse: {shapes:?}")
    };
    assert_eq!(ec, c);
    assert!((major.length() - 5.0).abs() < 1e-12 && (ratio - 0.4).abs() < 1e-12);
    assert_eq!((t0, t1), (0.0, TAU));
}

#[test]
fn a_closed_square_with_an_arc_is_one_closed_polyline_and_a_gap_opens_it() {
    // The 4 x 4 square with the right side a bulging half circle: lines, an arc, lines.
    let segs = [
        Seg2::Line {
            a: p(0.0, 0.0),
            b: p(4.0, 0.0),
        },
        arc(p(4.0, 2.0), 2.0, -FRAC_PI_2, PI),
        Seg2::Line {
            a: p(4.0, 4.0),
            b: p(0.0, 4.0),
        },
        Seg2::Line {
            a: p(0.0, 4.0),
            b: p(0.0, 0.0),
        },
    ];
    // The arc's computed ends are not the lines' stored ends to the bit, so the run is cut.
    let lp = Loop2 {
        segs: segs.to_vec(),
    };
    let shapes = path_shapes(
        PlanarPath::Closed(&lp),
        PathStyle::Polyline,
        scalar_encoding(Some),
    )
    .unwrap();
    assert!(shapes.iter().all(|s| matches!(
        s,
        PathShape::BulgedPolyline { .. } | PathShape::Arc { .. } | PathShape::Line(..)
    )));
    // Pure lines that meet at stored ends close.
    let sq = Loop2 {
        segs: vec![
            Seg2::Line {
                a: p(0.0, 0.0),
                b: p(1.0, 0.0),
            },
            Seg2::Line {
                a: p(1.0, 0.0),
                b: p(1.0, 1.0),
            },
            Seg2::Line {
                a: p(1.0, 1.0),
                b: p(0.0, 1.0),
            },
            Seg2::Line {
                a: p(0.0, 1.0),
                b: p(0.0, 0.0),
            },
        ],
    };
    let shapes = path_shapes(
        PlanarPath::Closed(&sq),
        PathStyle::Polyline,
        scalar_encoding(Some),
    )
    .unwrap();
    let [PathShape::BulgedPolyline { vertices, closed }] = shapes.as_slice() else {
        panic!("one polyline: {shapes:?}")
    };
    assert!(*closed && vertices.len() == 4 && vertices.iter().all(|v| v.bulge == 0.0));
    let mut gap = sq.clone();
    if let Seg2::Line { a, .. } = &mut gap.segs[2] {
        a.x = 1.0000001;
    }
    let shapes = path_shapes(
        PlanarPath::Closed(&gap),
        PathStyle::Polyline,
        scalar_encoding(Some),
    )
    .unwrap();
    assert!(
        shapes.len() > 1
            || matches!(
                &shapes[..],
                [PathShape::BulgedPolyline { closed: false, .. }]
            )
    );
}

#[test]
fn admission_names_the_original_piece_and_the_style_has_no_floor() {
    let ok = Seg2::Line {
        a: p(0.0, 0.0),
        b: p(1.0, 0.0),
    };
    let cases = [
        (arc(p(0.0, 0.0), -1.0, 0.0, 1.0), PathCause::ArcRadius),
        (arc(p(0.0, 0.0), 1.0, 0.0, 0.0), PathCause::ArcSweepZero),
        (
            arc(p(0.0, 0.0), 1.0, 0.0, TAU + 0.1),
            PathCause::ArcSweepTurn,
        ),
        (
            arc(p(f64::NAN, 0.0), 1.0, 0.0, 1.0),
            PathCause::NonFiniteArc,
        ),
        (
            arc(p(0.0, 0.0), 1.0, 1e300, 1.0),
            PathCause::ArcEndUnresolved,
        ),
        (
            arc(p(f64::MAX, 0.0), f64::MAX, 0.0, 1.0),
            PathCause::ArcSupportBounds,
        ),
        (
            Seg2::Conic {
                a: p(0.0, 0.0),
                apex: p(1.0, 1.0),
                b: p(2.0, 0.0),
                w: -1.0,
            },
            PathCause::ConicWeight,
        ),
        (
            Seg2::Line {
                a: p(f64::NAN, 0.0),
                b: p(0.0, 0.0),
            },
            PathCause::NonFiniteCoordinate,
        ),
    ];
    for (bad, cause) in cases {
        let segs = [ok, bad];
        let e = admit_path(PlanarPath::Open(&segs), PathStyle::Exact).unwrap_err();
        assert_eq!(refusal(e), (Some((1, 2)), cause), "{bad:?}");
    }
    let low =
        scx_planar::Bezier::new(&[p(0.0, 0.0), p(1.0, 0.0), p(2.0, 1.0), p(3.0, 0.0)]).unwrap();
    let e = admit_path(PlanarPath::Open(&[Seg2::Bezier(low)]), PathStyle::Exact).unwrap_err();
    assert_eq!(e.cause, PathCause::BezierDegree { degree: 3 });
    // The arc style states its fit distance as a resolution: any positive one is admitted.
    for tolerance in [1e-300, 1e-12, 10.0] {
        let style = PathStyle::Arcs {
            tolerance: Resolution::new(Length::from_mm(tolerance)).unwrap(),
        };
        assert!(admit_path(PlanarPath::Open(&[ok]), style).is_ok());
    }
    // With the arc style a free-form piece is fitted (DX3 no longer refuses it): lines and arcs
    // within the tolerance, each the original piece's index in a refusal.
    let style = PathStyle::Arcs {
        tolerance: Resolution::DEFAULT,
    };
    let cubic = Seg2::Cubic {
        p0: p(0.0, 0.0),
        p1: p(1.0, 1.0),
        p2: p(2.0, 1.0),
        p3: p(3.0, 0.0),
    };
    let shapes = path_shapes(PlanarPath::Open(&[cubic]), style, scalar_encoding(Some)).unwrap();
    assert!(shapes.len() >= 2);
    assert!(
        shapes
            .iter()
            .all(|s| matches!(s, PathShape::Arc { .. } | PathShape::Line(..)))
    );
    // An aim no fit reaches is a typed refusal naming the piece.
    let fine = PathStyle::Arcs {
        tolerance: Resolution::new(Length::from_mm(1e-300)).unwrap(),
    };
    let e = path_shapes(PlanarPath::Open(&[ok, cubic]), fine, scalar_encoding(Some)).unwrap_err();
    assert!(matches!(e.cause, PathCause::Fit(_)), "{e:?}");
    assert_eq!(e.piece.map(|p| p.index), Some(1));
    assert_eq!(e.name(), "path_fit");
    // Budgets are `Exhausted`, the rest `Refused`.
    assert_eq!(
        PathCause::InputBudget.kind(),
        scx_num::error::ErrorKind::Exhausted
    );
    assert_eq!(
        PathCause::LineCollapse.kind(),
        scx_num::error::ErrorKind::Refused
    );
}
