// Written for solidcorex. Apache-2.0.
//! #939: compare against the original polynomials, before surface recognition.

use super::*;

/// A biquadratic Bezier patch with its lower-left function truncated.
/// (1-u)^2 splits at 1/4 with coefficients 1, 3/4. For (1-v)^2 the
/// double knot at 1/2 gives 1, 1/2, 1/4. Keep five of the six products
/// at the old point and raise the fine corner alone by 2 mm. All eight
/// other functions remain coarse across the two lines.
fn corner(scale: f64) -> String {
    let (kind, weights) = if scale == 0.0 {
        ("", String::new())
    } else {
        let w = [1., 1., 1., 1., 1., 1., 1.5, 2., 1.5, 2.25, 3., 2., 3., 4.];
        let scaled = w.map(|x| format!("{:?}", x * scale)).join(",");
        ("RATIONAL_", format!(",({scaled})"))
    };
    format!(
        "#901=LOCAL_B_SPLINE('',2,(1,3),(3,1));
#902=LOCAL_B_SPLINE('',2,(1,3),(2,2));
#903=LOCAL_B_SPLINE('',2,(1,3),(1,3));
#904=LOCAL_B_SPLINE('',2,(1,2),(3,1));
#905=LOCAL_B_SPLINE('',2,(1,2,3),(2,1,1));
#906=LOCAL_B_SPLINE('',2,(1,2),(2,2));
#907=LOCAL_B_SPLINE('',2,(1,2,3),(1,2,1));
#910=CARTESIAN_POINT('',(0.,0.,2.));
#911=CARTESIAN_POINT('',(0.,0.,0.));
#912=CARTESIAN_POINT('',(4.,0.,0.));
#913=CARTESIAN_POINT('',(10.,0.,0.));
#914=CARTESIAN_POINT('',(0.,4.,0.));
#915=CARTESIAN_POINT('',(4.,4.,4.));
#916=CARTESIAN_POINT('',(10.,4.,0.));
#917=CARTESIAN_POINT('',(0.,8.,0.));
#918=CARTESIAN_POINT('',(4.,8.,0.));
#919=CARTESIAN_POINT('',(10.,8.,0.));
#920={kind}LOCALLY_REFINED_SPLINE_SURFACE('',
(#904,#905,#904,#905,#904,#905,#902,#903,#901,#902,#903,#901,#902,#903),
(#904,#904,#906,#906,#907,#907,#901,#901,#902,#902,#902,#903,#903,#903),
(0.,0.25,1.),(0.,0.5,1.),
(#910,#911,#911,#911,#911,#911,#912,#913,#914,#915,#916,#917,#918,#919),
(1.,0.75,0.5,0.375,0.25,0.1875,1.,1.,1.,1.,1.,1.,1.,1.),
.INDEPENDENT.,.HIERARCHICAL_B_SPLINE.,.F.,.F.,.F.,((0.,1.),(0.,1.)){weights});"
    )
}

/// Value and first derivatives in the file's parameters. The rational
/// denominator is (1+u)(1+v) up to a common factor. Only the corner
/// contributes the compactly supported polynomial 2 a² b².
fn expected(u: f64, v: f64, rational: bool) -> [P3; 3] {
    let (k, m, end) = if rational {
        (1.0, 1.5, 2.0)
    } else {
        (0.0, 1.0, 1.0)
    };
    let (wu, wv) = (1.0 + k * u, 1.0 + k * v);
    let (a, b) = ((1.0 - 4.0 * u).max(0.0), (1.0 - 2.0 * v).max(0.0));
    let (s, t) = (u * (1.0 - u), v * (1.0 - v));
    let x = (8.0 * m * s + 10.0 * end * u * u) / wu;
    let y = (8.0 * m * t + 8.0 * end * v * v) / wv;
    let z = (16.0 * m * m * s * t + 2.0 * a * a * b * b) / (wu * wv);
    let dx = (8.0 * m * (1.0 - 2.0 * u) + 20.0 * end * u - k * x) / wu;
    let dy = (8.0 * m * (1.0 - 2.0 * v) + 16.0 * end * v - k * y) / wv;
    let zu = (16.0 * m * m * (1.0 - 2.0 * u) * t - 16.0 * a * b * b - k * wv * z) / (wu * wv);
    let zv = (16.0 * m * m * s * (1.0 - 2.0 * v) - 8.0 * a * a * b - k * wu * z) / (wu * wv);
    [[x, y, z], [dx, 0.0, zu], [0.0, dy, zv]]
}

#[test]
fn the_local_edit_and_both_slopes_survive_simple_and_double_insertion() {
    for (edition, scale) in [(3, 0.0), (4, 1.0), (7, 3.0)] {
        let mut data = corner(scale);
        if scale == 3.0 {
            data = data.replace(".HIERARCHICAL_B_SPLINE.", ".LR_B_SPLINE.");
        }
        let ex = file(&data, edition);
        let mut reader = Reader::new(&ex, Units::default());
        let mut rec = Recognize {
            accuracy: Accuracy::new(Length::from_mm(1e-9)).unwrap(),
            hull: None,
            budget: &mut Budget::new(280),
            stop: &Stop::new(),
        };
        let (surface, loss) = on_face(&ex, &mut reader, 42, 920, &mut rec).unwrap();
        assert_eq!(rec.budget.used(), 14 * 4 * 5);
        assert!(matches!(loss, Some(Note::LocalRefinementLost {
            face: 42, surface: 920, grid: [4, 5], moved
        }) if moved <= 1e-9 && (scale == 0.0 || moved > 0.0)));
        let Surface::BSpline(b) = &*surface else {
            panic!()
        };
        assert_eq!((b.u_degree, b.v_degree), (2, 2));
        assert_eq!(b.u_multiplicities, [3, 1, 3]);
        assert_eq!(b.v_multiplicities, [3, 2, 3]);
        assert_eq!(b.u_knots, [0.0, 0.25, 1.0]);
        assert_eq!(b.v_knots, [0.0, 0.5, 1.0]);
        if scale == 0.0 {
            assert!(b.weights.is_none());
        } else {
            for (row, wu) in b
                .weights
                .as_ref()
                .unwrap()
                .iter()
                .zip([1., 1.125, 1.625, 2.])
            {
                assert_eq!(*row, [1., 1.25, 1.5, 1.75, 2.].map(|wv| scale * wu * wv));
            }
        }
        let n = crate::geom::nurbs(b).unwrap();
        for u in [0.0, 0.125, 0.25, 1.0 / 3.0, 0.5, 0.91, 1.0] {
            for v in [0.0, 0.2, 0.5, 0.75, 1.0] {
                let jet = n.jet::<1>([u, v], [Approach::Above; 2]).unwrap();
                for ((i, j), want) in
                    [(0, 0), (1, 0), (0, 1)]
                        .into_iter()
                        .zip(expected(u, v, scale != 0.0))
                {
                    for (a, b) in jet.get(i, j).unwrap().iter().zip(want) {
                        close(*a, b);
                    }
                }
            }
        }
    }
}

/// One basis function on [1, 3, 7, 11], with four distinct knots.
/// At the middle pair (4, 5) both paths contribute: 3/4 times 4/6
/// and 1/4 times 6/8. The first span also needs a non-dyadic 1/6.
#[test]
fn an_interior_function_on_an_uneven_grid_has_exact_coefficients() {
    let ex = file("#901=LOCAL_B_SPLINE('',2,(1,3,6,8),(1,1,1,1));", 3);
    let term = ex.get(901).unwrap();
    let knots = [1., 2., 3., 4., 5., 7., 9., 11.];
    let mut plan = crate::geom::refined::quadratic::Plan::new(knots.len());
    plan.include(term, knots.len()).unwrap();
    let got = plan.axis(&knots).coefficients(term, &knots).unwrap();
    let ratio = |a, b| Q::from_u128(a).try_div(&Q::from_u128(b)).unwrap();
    assert_eq!(
        got,
        [
            Q::zero(),
            Q::zero(),
            ratio(1, 6),
            ratio(1, 2),
            ratio(11, 16),
            ratio(3, 4),
            ratio(1, 4),
            Q::zero(),
            Q::zero(),
        ]
    );
}

#[test]
fn the_expanded_grid_is_bounded_before_allocating_or_reading_points() {
    let data = corner(1.0).replace("#910=CARTESIAN_POINT", "#910=BAD_POINT");
    let ex = file(&data, 7);
    let mut reader = Reader::new(&ex, Units::default());
    let mut rec = Recognize {
        accuracy: Accuracy::ZERO,
        hull: None,
        budget: &mut Budget::new(279),
        stop: &Stop::new(),
    };
    assert!(matches!(
        on_face(&ex, &mut reader, 42, 920, &mut rec),
        Err(BuildError::Exhausted(_))
    ));
    assert_eq!(rec.budget.used(), 280);
    // 64 x 64 distinct knots fit, but the control net would be 65 x 66.
    // Even the deliberately unsorted knot values must not be read yet.
    let many = format!("({}1.)", "0.,".repeat(63));
    let large = data
        .replace("(0.,0.25,1.)", &many)
        .replace("(0.,0.5,1.)", &many)
        .replace("(1,3),", "(1,64),")
        .replace("(1,2,3),", "(1,2,64),");
    assert!(matches!(
        read(&file(&large, 7), 1e-7),
        Err(BuildError::LocalSpline {
            face: 42,
            surface: 920,
            cause: Fault::Size,
            ..
        })
    ));
}

#[test]
fn refuse_an_unproved_quadratic_by_form_and_face() {
    let data = corner(1.0);
    for (bad, tol, why) in [
        (
            data.replace("(1,2,3),(2,1,1)", "(1,2,2),(2,1,1)"),
            1e-7,
            Fault::Support,
        ),
        (
            data.replace("(1,2),(2,2)", "(1,2),(1,3)"),
            1e-7,
            Fault::Support,
        ),
        (data.replace("(1,2,1)", "(1,1,1)"), 1e-7, Fault::Support),
        (
            data.replace("#902=LOCAL_B_SPLINE('',2", "#902=LOCAL_B_SPLINE('',3"),
            1e-7,
            Fault::Unsupported,
        ),
        // A valid linear function in v cannot share this quadratic grid.
        (
            data.replace(
                "#906=LOCAL_B_SPLINE('',2,(1,2),(2,2)",
                "#906=LOCAL_B_SPLINE('',1,(1,2),(2,1)",
            ),
            1e-7,
            Fault::Unsupported,
        ),
        (data.replace("0.1875", "0.125"), 1e-7, Fault::Scaling),
        (data.replace("1.5,2.0,", "0.0,2.0,"), 1e-7, Fault::Weight),
        // The first insertion would give 1 + 2^-54, not a binary64 weight.
        (
            data.replacen("1.5,2.0,", "1.0000000000000002,2.0,", 1),
            1e-7,
            Fault::Rounding,
        ),
        (data.clone(), 0.0, Fault::Rounding),
    ] {
        assert!(
            matches!(read(&file(&bad, 7), tol), Err(BuildError::LocalSpline {
            face: 42, surface: 920, entity_name: RATIONAL, form, cause
        }) if form == "HIERARCHICAL_B_SPLINE" && cause == why),
            "{why:?}: {bad}"
        );
    }
}
