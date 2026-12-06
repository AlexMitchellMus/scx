// Written for solidcorex. Apache-2.0.
//! Exact projections of native edge curves onto a sketch plane (research 88 ops slice 14;
//! the pin's `curve::spline_projection` tests
//! `cylinder_support_recovers_marched_minor_and_major_arcs_without_extra_turns`,
//! `parallel_projection_eligibility_follows_the_selected_spline_interval`,
//! `closed_circle_projects_as_one_circle_while_outline_keeps_two_halves`,
//! `analytic_ellipse_keeps_its_shifted_nurbs_interval_and_projected_image` and
//! `projected_ellipse_respects_the_sketch_ceiling_and_storage_precision`), with tilted
//! circles and rational arcs checked against their closed-form images.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};
use std::sync::Arc;

use scx_curve::{Circle, Curve, Ellipse};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_planar::{
    Seg2, SketchImage, SketchPiece, SketchProjectionError, cylinder_projection,
    project_full_ellipse,
};

// The budgeted reads under an unlimited budget and a clear stop (the budget's own tests are in
// `projection_budget.rs`).

fn read_in_plane(c: &Curve, e: Extent1d, t: &Frame, tol: f64) -> Option<Vec<SketchPiece>> {
    scx_planar::read_in_plane(c, e, t, tol, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn has_parallel_projection(c: &Curve, e: Extent1d, t: &Frame, tol: f64) -> bool {
    scx_planar::has_parallel_projection(c, e, t, tol, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

fn circle_edge(
    c: &Curve,
    e: Extent1d,
    t: &Frame,
    tol: f64,
    max: f64,
) -> Result<Option<Vec<SketchImage>>, SketchProjectionError> {
    scx_planar::circle_edge(c, e, t, tol, max, &mut Budget::unlimited(), &Stop::new())
}

fn project_edge_curve(
    c: &Curve,
    e: Extent1d,
    t: &Frame,
    tol: f64,
    limit: usize,
    max: f64,
) -> Result<Option<Vec<SketchImage>>, SketchProjectionError> {
    let (mut b, s) = (Budget::unlimited(), Stop::new());
    scx_planar::project_edge_curve(c, e, t, tol, limit, max, &mut b, &s)
}

const MAX: f64 = 1e6;

fn xy(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The xy plane turned by `a` about x.
fn tilted(a: f64) -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -fmath::sin(a), fmath::cos(a)),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn circle(r: f64, sense: Sense) -> Curve {
    Curve::Circle(Circle::new(Frame::WORLD, Length::from_mm(r), sense).unwrap())
}

fn nurbs(degree: usize, knots: Vec<f64>, points: Vec<[f64; 3]>, w: Option<Vec<f64>>) -> Curve {
    let k = KnotVector::new(degree, knots).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(k, points, w).unwrap()))
}

/// The circle of radius 2 about the origin as eight rational quadratic pieces of a quarter
/// turn each: knots at the quarters, weight `1/sqrt 2` at the corners.
fn rational_circle(z: f64) -> Curve {
    let pts = [
        [2., 0.],
        [2., 2.],
        [0., 2.],
        [-2., 2.],
        [-2., 0.],
        [-2., -2.],
        [0., -2.],
        [2., -2.],
        [2., 0.],
    ];
    let w = (0..9)
        .map(|i| if i % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 })
        .collect();
    nurbs(
        2,
        vec![0., 0., 0., 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1., 1., 1.],
        pts.iter().map(|&[x, y]| [x, y, z]).collect(),
        Some(w),
    )
}

#[test]
fn cylinder_support_recovers_marched_minor_and_major_arcs_without_extra_turns() {
    // The unit quarter-circle cubic is within 0.000273 of the circle but no exact arc: only
    // its cylinder supplies that circle.
    let k = 4.0 / 3.0 * (2.0_f64.sqrt() - 1.0);
    for quarters in [1u32, 3, 5] {
        let mut points = Vec::new();
        let mut knots = vec![0.0; 4];
        for quarter in 0..quarters {
            if quarter > 0 {
                knots.extend([f64::from(quarter); 3]);
            }
            for (i, [x, y]) in [[1.0, 0.0], [1.0, k], [k, 1.0], [0.0, 1.0]]
                .into_iter()
                .enumerate()
            {
                if quarter > 0 && i == 0 {
                    continue;
                }
                let [x, y] = match quarter % 4 {
                    0 => [x, y],
                    1 => [-y, x],
                    2 => [-x, -y],
                    _ => [y, -x],
                };
                points.push([x, y, 0.0]);
            }
        }
        knots.extend([f64::from(quarters); 4]);
        let curve = nurbs(3, knots, points, None);
        let extent = ext(0.0, f64::from(quarters));
        let image =
            |radius| cylinder_projection(&curve, extent, (&Frame::WORLD, radius), &xy(3.0), 0.001);
        assert!(image(1.1).is_none(), "a different support is not this rim");
        if quarters == 5 {
            assert!(
                image(1.0).is_none(),
                "a turn and a quarter is not a quarter arc"
            );
            continue;
        }
        let pieces = image(1.0).unwrap();
        let [
            Seg2::Arc {
                centre,
                radius,
                sweep,
                ..
            },
        ] = pieces.as_slice()
        else {
            panic!("{pieces:?}")
        };
        assert!(centre.x.abs() < 1e-12 && centre.y.abs() < 1e-12);
        assert_eq!(*radius, 1.0);
        assert!((*sweep - f64::from(quarters) * FRAC_PI_2).abs() < 1e-12);
    }
    // A tilted view is not the support's circle; a line has none.
    let line = nurbs(
        1,
        vec![0., 0., 1., 1.],
        vec![[1., 0., 0.], [1., 0., 1.]],
        None,
    );
    let quarter = nurbs(
        3,
        vec![0., 0., 0., 0., 1., 1., 1., 1.],
        vec![[1., 0., 0.], [1., k, 0.], [k, 1., 0.], [0., 1., 0.]],
        None,
    );
    let s = (&Frame::WORLD, 1.0);
    assert!(cylinder_projection(&quarter, ext(0., 1.), s, &tilted(0.1), 0.001).is_none());
    assert!(cylinder_projection(&line, ext(0., 1.), s, &xy(0.0), 0.001).is_none());
}

#[test]
fn parallel_projection_eligibility_follows_the_selected_spline_interval() {
    let knots = vec![0., 0., 0., 0.5, 0.5, 1., 1., 1.];
    let points = vec![
        [0., 0., 0.],
        [1., 1., 0.],
        [2., 0., 0.],
        [3., -1., 1.],
        [4., 0., 1.],
    ];
    let curve = nurbs(2, knots.clone(), points.clone(), None);
    let parallel = |c: &Curve, e: Extent1d| has_parallel_projection(c, e, &xy(0.0), 1e-6);
    assert!(
        parallel(&curve, ext(0., 0.5)),
        "the selected first span is parallel"
    );
    assert!(
        !parallel(&curve, ext(0., 1.)),
        "the later span leaves the plane"
    );
    assert!(
        read_in_plane(&curve, ext(0., 1.), &xy(0.0), 1e-6).is_some(),
        "general projection still keeps a nonplanar curve"
    );
    let planar = nurbs(
        2,
        knots,
        points.into_iter().map(|[x, y, _]| [x, y, 7.]).collect(),
        None,
    );
    assert!(
        parallel(&planar, ext(0., 1.)),
        "a shifted multi-span curve is parallel"
    );
    // A circle is parallel to its own plane only.
    assert!(parallel(&circle(2.0, Sense::Forward), ext(0., TAU)));
    assert!(!has_parallel_projection(
        &circle(2.0, Sense::Forward),
        ext(0., TAU),
        &tilted(0.1),
        1e-6
    ));
}

#[test]
fn closed_circle_projects_as_one_circle_and_a_half_as_its_arc() {
    let whole = |c: &Curve, e: Extent1d, turn: f64| {
        let pieces = read_in_plane(c, e, &xy(5.0), 1e-6).unwrap();
        let [
            SketchPiece::Seg(Seg2::Arc {
                sweep,
                radius,
                centre,
                ..
            }),
        ] = pieces.as_slice()
        else {
            panic!("{pieces:?}")
        };
        assert!((*sweep - turn).abs() < 1e-12, "{sweep}");
        assert!((*radius - 2.).abs() < 1e-12);
        assert!(centre.x.abs() < 1e-12 && centre.y.abs() < 1e-12);
    };
    whole(&circle(2.0, Sense::Forward), ext(0., TAU), TAU);
    whole(&circle(2.0, Sense::Reversed), ext(0., TAU), -TAU);
    // The rational circle is proved on the circle through its samples, a whole turn.
    whole(&rational_circle(0.0), ext(0., 1.), TAU);
    let half = read_in_plane(&circle(2.0, Sense::Forward), ext(0., PI), &xy(0.0), 1e-6).unwrap();
    assert!(matches!(
        half.as_slice(),
        [SketchPiece::Seg(Seg2::Arc { sweep, .. })] if (*sweep - PI).abs() < 1e-12
    ));
    // Seen from below the turn reverses.
    let below = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let flipped = read_in_plane(
        &circle(2.0, Sense::Forward),
        ext(0., FRAC_PI_2),
        &below,
        1e-6,
    )
    .unwrap();
    let [SketchPiece::Seg(Seg2::Arc { start, sweep, .. })] = flipped.as_slice() else {
        panic!("{flipped:?}")
    };
    assert!((*sweep + FRAC_PI_2).abs() < 1e-12 && start.abs() < 1e-12);
}

#[test]
fn a_tilted_circle_projects_to_its_ellipse_and_a_half_to_conics() {
    let a: f64 = 0.6;
    let target = tilted(a);
    for c in [circle(2.0, Sense::Forward), rational_circle(0.0)] {
        let e = if matches!(c, Curve::Circle(_)) {
            ext(0., TAU)
        } else {
            ext(0., 1.)
        };
        let images = project_edge_curve(&c, e, &target, 1e-6, 64, MAX)
            .unwrap()
            .unwrap();
        let [
            SketchImage::Ellipse {
                centre,
                major,
                minor,
            },
        ] = images.as_slice()
        else {
            panic!("{images:?}")
        };
        assert!(centre.x.abs() < 1e-12 && centre.y.abs() < 1e-12);
        assert!((major.distance(*centre) - 2.0).abs() < 1e-9);
        assert!((*minor - 2.0 * fmath::cos(a)).abs() < 1e-9, "{minor}");
    }
    let images = project_edge_curve(
        &circle(2.0, Sense::Forward),
        ext(0., PI),
        &target,
        1e-6,
        64,
        MAX,
    )
    .unwrap()
    .unwrap();
    assert_eq!(images.len(), 2, "{images:?}");
    for img in &images {
        let SketchImage::Segment(Seg2::Conic { a: p, b: q, .. }) = img else {
            panic!("{img:?}")
        };
        // Each end on the image ellipse x^2/4 + y^2/(4 cos^2 a) = 1.
        for e in [p, q] {
            let v = e.x * e.x / 4.0 + e.y * e.y / (4.0 * fmath::cos(a) * fmath::cos(a));
            assert!((v - 1.0).abs() < 1e-12, "{v}");
        }
    }
}

#[test]
fn only_a_rational_curve_proved_on_a_circle_takes_the_circle_route() {
    let k = 4.0 / 3.0 * (2.0_f64.sqrt() - 1.0);
    let cubic = nurbs(
        3,
        vec![0., 0., 0., 0., 1., 1., 1., 1.],
        vec![
            [2., 0., 0.],
            [2., 2. * k, 0.],
            [2. * k, 2., 0.],
            [0., 2., 0.],
        ],
        None,
    );
    assert_eq!(
        circle_edge(&cubic, ext(0., 1.), &tilted(0.3), 1e-3, MAX).unwrap(),
        None
    );
    // A rational circle lifted off its plane at one control is no arc.
    let Curve::Nurbs(n) = rational_circle(0.0) else {
        panic!()
    };
    let mut pts = n.points().to_vec();
    pts[3][2] = 0.01;
    let bent = Curve::Nurbs(Arc::new(
        NurbsCurve::new(
            n.knot_vector().clone(),
            pts,
            n.weights().map(<[f64]>::to_vec),
        )
        .unwrap(),
    ));
    assert_eq!(
        circle_edge(&bent, ext(0., 1.), &tilted(0.3), 1e-6, MAX).unwrap(),
        None
    );
    // A line is no circle; its image is its line.
    let line = Curve::Line(scx_curve::Line::new(Point3::ORIGIN, Vec3::new(1.0, 1.0, 1.0)).unwrap());
    let images = project_edge_curve(&line, ext(0., 2.), &tilted(0.3), 1e-6, 64, MAX)
        .unwrap()
        .unwrap();
    assert!(
        matches!(images.as_slice(), [SketchImage::Line(..)]),
        "{images:?}"
    );
}

#[test]
fn a_whole_ellipse_keeps_its_image_and_a_partial_one_its_spline() {
    let e = Ellipse::new(
        Frame::new(
            Point3::new(1.0, 2.0, 3.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 1.0, 0.0),
        )
        .unwrap(),
        Length::from_mm(3.0),
        Length::from_mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let curve = Curve::Ellipse(e);
    let whole = project_edge_curve(&curve, ext(0., TAU), &xy(0.0), 1e-6, 64, MAX)
        .unwrap()
        .unwrap();
    let [
        SketchImage::Ellipse {
            centre,
            major,
            minor,
        },
    ] = whole.as_slice()
    else {
        panic!("{whole:?}")
    };
    assert_eq!(*centre, Point2::new(1.0, 2.0));
    assert!((major.distance(*centre) - 3.0).abs() < 1e-12 && (*minor - 1.0).abs() < 1e-12);
    assert_eq!(
        project_full_ellipse(&e, ext(0.5, 0.5 + PI), &xy(0.0), MAX).unwrap(),
        None
    );
    let part = project_edge_curve(&curve, ext(0.5, 2.0), &xy(0.0), 1e-6, 64, MAX)
        .unwrap()
        .unwrap();
    assert!(
        !part
            .iter()
            .any(|i| matches!(i, SketchImage::Ellipse { .. })),
        "{part:?}"
    );
    // The sketch's ceiling refuses an image reaching past it.
    assert_eq!(
        project_full_ellipse(&e, ext(0., TAU), &xy(0.0), 3.5),
        Err(SketchProjectionError::OutOfRange)
    );
}
