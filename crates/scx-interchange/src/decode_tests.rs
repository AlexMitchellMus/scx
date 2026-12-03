// Written for solidcorex. Apache-2.0.
//! The pin's `decode_geometry` tests, truths checked by hand, and the refusals this port adds.

use super::*;
use crate::geometry::bounds_of;
use core::f64::consts::{FRAC_PI_2, TAU};

#[test]
fn a_spatial_arc_keeps_its_plane_and_chooses_the_side_through_the_middle_point() {
    // a, b, c lie on the circle of radius 2 about (7, 1, 1) in the plane x = 7; b is the top.
    let (a, b, c) = (
        Point3::new(7., 3., 1.),
        Point3::new(7., 1., 3.),
        Point3::new(7., -1., 1.),
    );
    let points = spatial_arc_through(a, b, c, 20).unwrap();
    assert_eq!((points.first(), points.last()), (Some(&a), Some(&c)));
    // Half a turn in sides of a twentieth: ten sides, eleven points, b in the middle.
    assert_eq!(points.len(), 11);
    assert!((points[5] - b).length() < 1e-12);
    for p in points {
        assert!((p.x - 7.).abs() < 1e-12);
        assert!((fmath::hypot(p.y - 1., p.z - 1.) - 2.).abs() < 1e-12 && p.z >= 1. - 1e-12);
    }
    let line = [
        Point3::new(1., 2., 3.),
        Point3::new(2., 4., 6.),
        Point3::new(3., 6., 9.),
    ];
    assert_eq!(
        spatial_arc_through(line[0], line[1], line[2], 20).unwrap(),
        line
    );
}

#[test]
fn nested_frames_keep_mirrored_sweep_points_and_refuse_shear() {
    let inner = Placement {
        origin: Point3::new(4., -1., 5.),
        ..Placement::default()
    };
    let outer = Placement {
        origin: Point3::new(8., 0., 3.),
        x_axis: Vec3::Y,
        ..Placement::default()
    };
    let map = mapped_axes(None, None, None, [2., -3., 5.]).unwrap();
    let frame = Frame::mapped(
        outer.clone(),
        Some((map, Point3::new(1., 2., 0.))),
        inner.clone(),
    );
    assert!(frame.as_placement().is_none());
    let image = frame.sweep(&Placement::default(), Vec3::Z, 4.).unwrap();
    // Depth 4 stretched by the map's Z scale 5.
    assert_eq!(image.depth, 20.);
    let profile = image.ring(vec![[3., 2.]]);
    let [x, y] = profile[0];
    // By hand: inner (4, -1, 5) + (3, 2, 4) = (7, 1, 9); mapped (14, -3, 45) + (1, 2, 0) =
    // (15, -1, 45); the outer turns X to +Y and Y to -X: (8 + 1, 15, 48).
    let mapped = frame.point(Point3::new(3., 2., 4.));
    assert_eq!(mapped, Point3::new(9., 15., 48.));
    assert_eq!(
        image
            .placement
            .transform_point(Point3::new(x, y, image.depth)),
        mapped
    );
    let shear = [Vec3::X, Vec3::new(0.2, 1., 0.), Vec3::Z];
    let sheared = Frame::mapped(outer, Some((shear, Point3::ORIGIN)), inner);
    assert_eq!(
        sheared
            .sweep(&Placement::default(), Vec3::Z, 4.)
            .unwrap_err(),
        DecodeRefusal::Sheared
    );
    assert_eq!(
        frame
            .sweep(&Placement::default(), Vec3::ZERO, 4.)
            .unwrap_err(),
        DecodeRefusal::NoDirection
    );
}

#[test]
fn a_triangle_prism_needs_two_planar_ends_and_matching_volume() {
    let points = [
        [0., 0., 0.],
        [2., 0., 0.],
        [0., 3., 0.],
        [0., 0., 4.],
        [2., 0., 4.],
        [0., 3., 4.],
    ]
    .map(Point3::from);
    let faces = [
        [0, 2, 1],
        [3, 4, 5],
        [0, 1, 4],
        [0, 4, 3],
        [1, 2, 5],
        [1, 5, 4],
        [2, 0, 3],
        [2, 3, 5],
    ];
    // Truth: the right triangle 2 by 3 (area 3) swept 4 encloses 12.
    let prism = prism_from_faces(&points, &faces, 12.).unwrap();
    assert_eq!(prism.depth, 4.);
    assert_eq!(prism.section.len(), 3);
    assert!(prism_from_faces(&points, &faces, 8.).is_none());
    let mut malformed = faces;
    malformed[0][1] = 15;
    assert!(prism_from_faces(&points, &malformed, 12.).is_none());
}

#[test]
fn a_bounded_half_space_uses_the_plane_to_trim_the_prism_end() {
    let plane = Placement {
        origin: Point3::new(0., 0., 7.),
        ..Placement::default()
    };
    let boundary = rectangle_ring(2., 6., 0.);
    let bounds = bounds_of([Point3::new(0., 0., 5.), Point3::new(1., 1., 9.)]).unwrap();
    // Inward is -Z below z = 7: the box's z in [5, 9] padded by 1 is [4, 10], trimmed to
    // [4, 7].
    let (p, end) = HalfSpacePlane::from_plane(&plane, Sense::Reversed)
        .unwrap()
        .bounded_prism(&Placement::default(), &boundary, &bounds, 1.)
        .unwrap();
    assert_eq!(end, PrismEnd::Trimmed);
    assert_eq!(p.placement.origin, Point3::new(0., 0., 4.));
    assert_eq!(p.depth, 3.);
    let unit_box = bounds_of([Point3::ORIGIN, Point3::new(1., 1., 1.)]).unwrap();
    assert!(
        HalfSpacePlane::from_plane(&plane, Sense::Forward)
            .unwrap()
            .slab(&unit_box, Sense::Forward, 1.)
            .is_none()
    );
}

#[test]
fn a_box_is_found_from_its_eight_corners() {
    let corners = [0u32, 1, 2, 3, 4, 5, 6, 7].map(|m| {
        Point3::new(
            f64::from(m & 1) * 3.,
            f64::from(m >> 1 & 1) * 2.,
            f64::from(m >> 2 & 1) * 5.,
        )
    });
    let prism = box_from_corners(&corners).unwrap();
    let mut sides = [prism.section[2][0], prism.section[2][1], prism.depth];
    sides.sort_by(f64::total_cmp);
    assert_eq!(sides, [2., 3., 5.]);
    assert!(box_from_corners(&corners[..7]).is_none());
}

#[test]
fn bad_directions_and_too_few_sides_are_refused_not_defaulted() {
    let o = Point3::ORIGIN;
    assert_eq!(
        rigid_placement(o, Some(Vec3::ZERO), None),
        Err(DecodeRefusal::NoDirection)
    );
    assert_eq!(
        rigid_placement(o, Some(Vec3::Z), Some(Vec3::new(0., 0., 3.))),
        Err(DecodeRefusal::ReferenceAlongAxis)
    );
    let placed =
        rigid_placement(o, Some(Vec3::new(0., 0., 2.)), Some(Vec3::new(1., 1., 5.))).unwrap();
    assert!((placed.x_axis - Vec3::new(1., 1., 0.) / 2f64.sqrt()).length() < 1e-15);
    assert_eq!(
        rigid_placement(o, None, None).unwrap(),
        Placement::default()
    );
    assert_eq!(
        CurvePlane::planar([0.; 2], [0.; 2]).unwrap_err(),
        DecodeRefusal::NoDirection
    );
    let plane = CurvePlane::planar([0.; 2], [1., 0.]).unwrap();
    assert_eq!(plane.circle(1., 2), Err(DecodeRefusal::TooFewSides));
    assert_eq!(
        plane.arc(1., f64::NAN, 1., Sense::Forward, 8),
        Err(DecodeRefusal::NotFinite)
    );
    assert_eq!(circle_ring(1., 2), Err(DecodeRefusal::TooFewSides));
    assert_eq!(
        mapped_axes(Some(Vec3::ZERO), None, None, [1.; 3]),
        Err(DecodeRefusal::NoDirection)
    );
    // A quarter circle forward and back: the backward arc runs the other three quarters.
    assert_eq!(
        plane
            .arc(1., 0., FRAC_PI_2, Sense::Forward, 8)
            .unwrap()
            .len(),
        3
    );
    assert_eq!(
        plane
            .arc(1., 0., FRAC_PI_2, Sense::Reversed, 8)
            .unwrap()
            .len(),
        7
    );
    assert_eq!(
        arc_through([0., 0.], [1., 1.], [2., 2.], 8),
        Ok(vec![[0., 0.], [1., 1.], [2., 2.]])
    );
}

#[test]
fn turned_samples_stay_within_a_few_ulps_of_the_exact_angle() {
    // Truth: each sample against fmath::sin_cos at its own exact angle, across starts, spans
    // and side counts (including far from zero, where the reduction matters most).
    let mut worst = 0.0f64;
    for &from in &[0.0, 0.3, -2.0, 1e3, -7.5e4] {
        for &span in &[TAU, -TAU, 1.0, -0.01, 3.0] {
            for steps in [2u16, 3, 7, 16, 17, 33, 100, 1000] {
                let samples: Vec<_> = even_turns(from, span, steps, true).collect();
                assert_eq!(samples.len(), usize::from(steps) + 1);
                for (k, (s, c)) in samples.into_iter().enumerate() {
                    // By angle addition, so a large start is not rounded with its offset.
                    let (sf, cf) = fmath::sin_cos(from);
                    let (so, co) = fmath::sin_cos(span * k as f64 / f64::from(steps));
                    let (es, ec) = (sf * co + cf * so, cf * co - sf * so);
                    worst = worst.max((s - es).abs().max((c - ec).abs()));
                }
            }
        }
    }
    assert!(
        worst <= 8.0 * f64::EPSILON,
        "worst {:e} ulps",
        worst / f64::EPSILON
    );
    assert_eq!(even_turns(0.0, TAU, 5, false).count(), 5);
}
