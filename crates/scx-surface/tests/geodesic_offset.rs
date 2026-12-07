// Written for solidcorex. Apache-2.0.
//! Truth tests for [`geodesic_offset`] (research 86 IN3; the pin's `curve::geodesic_offset`
//! tests, against closed forms): a line on a plane offsets to the parallel lines either side,
//! a circle round a cylinder to the circles above and below, the equator of a sphere to the
//! latitudes `d / r` from it (its geodesics are meridians); an offset past the curve's radius
//! folds and is refused, while a helix offset to the far side of a cylinder does not fold
//! though its direction in space runs against the source's (PF1641); a geodesic leaving the
//! seam reads the pieces across it; one winding too often round a cylinder, an offset leaving
//! the surface and bad inputs are refused; every result is Sampled, owing `GeodesicOffset`.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods,
    clippy::assign_op_pattern
)]

use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, interpolate};
use scx_surface::{
    Cylinder, GeodesicOffset, GeodesicOffsetError, Plane, Side, Sphere, Surface, geodesic_offset,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn at_height(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn offset(
    s: &Surface,
    dom: &Extent2d,
    c: &Curve,
    over: Extent1d,
    d: f64,
    side: Side,
    tol: f64,
) -> Result<GeodesicOffset, GeodesicOffsetError> {
    geodesic_offset(
        s,
        dom,
        c,
        over,
        mm(d),
        side,
        mm(tol),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// 201 points of the offset over `over`.
fn along(o: &GeodesicOffset, over: Extent1d) -> Vec<Point3> {
    (0..=200)
        .map(|i| o.curve.point(over.evaluate(f64::from(i) / 200.0)))
        .collect()
}

fn sampled(o: &GeodesicOffset) {
    assert_eq!(
        o.basis,
        Basis::Sampled {
            owed: Owed::GeodesicOffset
        }
    );
}

fn sheet() -> (Surface, Extent2d) {
    (
        Surface::Plane(Plane::new(world())),
        Extent2d::from_bounds(0.0, 0.0, 20.0, 10.0).unwrap(),
    )
}

#[test]
fn a_line_on_a_plane_offsets_to_the_parallel_line() {
    let (s, dom) = sheet();
    let line =
        Curve::Line(Line::new(Point3::new(2.0, 5.0, 0.0), Vec3::new(16.0, 0.0, 0.0)).unwrap());
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let mut ys = Vec::new();
    for side in [Side::Left, Side::Right] {
        let o = offset(&s, &dom, &line, over, 3.0, side, 1e-6).unwrap();
        sampled(&o);
        assert!(o.worst.mm() <= 1e-6, "{o:?}");
        let pts = along(&o, over);
        for p in &pts {
            assert!(
                ((p.y - 5.0).abs() - 3.0).abs() <= 1e-6 && p.z.abs() <= 1e-9,
                "{p:?}"
            );
        }
        assert!((pts[0].x - 2.0).abs() <= 1e-6 && (pts[200].x - 18.0).abs() <= 1e-6);
        ys.push(pts[100].y);
    }
    // The two sides lie either side of the line, and Left is n x t: +y for +x on the xy plane.
    assert!(
        (ys[0] - 8.0).abs() <= 1e-6 && (ys[1] - 2.0).abs() <= 1e-6,
        "{ys:?}"
    );
}

#[test]
fn a_circle_round_a_cylinder_offsets_to_the_circles_above_and_below() {
    let cyl = Cylinder::new(world(), mm(5.0), Sense::Forward).unwrap();
    let period = cyl.domain().u.period().unwrap();
    let s = Surface::Cylinder(cyl);
    let dom = Extent2d::from_bounds(0.0, 0.0, period, 10.0).unwrap();
    let round = Curve::Circle(Circle::new(at_height(5.0), mm(5.0), Sense::Forward).unwrap());
    let over = Extent1d::new(0.0, std::f64::consts::TAU).unwrap();
    let mut zs = Vec::new();
    for side in [Side::Left, Side::Right] {
        let o = offset(&s, &dom, &round, over, 2.0, side, 1e-5).unwrap();
        sampled(&o);
        for p in along(&o, over) {
            assert!((p.x.hypot(p.y) - 5.0).abs() <= 1e-5, "{p:?}");
            assert!(((p.z - 5.0).abs() - 2.0).abs() <= 1e-5, "{p:?}");
        }
        zs.push(o.curve.point(1.0).z);
    }
    zs.sort_by(f64::total_cmp);
    assert!(
        (zs[0] - 3.0).abs() <= 1e-5 && (zs[1] - 7.0).abs() <= 1e-5,
        "{zs:?}"
    );
}

/// On a sphere of radius 10 the equator offset 3 along the surface is the latitude 0.3 rad
/// north or south: the geodesics are meridians, so the offset bends with the sphere.
#[test]
fn the_equator_of_a_sphere_offsets_to_the_latitudes_d_over_r_from_it() {
    let s = Surface::Sphere(Sphere::new(world(), mm(10.0), Sense::Forward).unwrap());
    let dom = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let equator = Curve::Circle(Circle::new(world(), mm(10.0), Sense::Forward).unwrap());
    let over = Extent1d::new(0.0, std::f64::consts::TAU).unwrap();
    let (z, r) = (10.0 * 0.3_f64.sin(), 10.0 * 0.3_f64.cos());
    for side in [Side::Left, Side::Right] {
        let o = offset(&s, &dom, &equator, over, 3.0, side, 1e-5).unwrap();
        sampled(&o);
        for p in along(&o, over) {
            assert!((p.z.abs() - z).abs() <= 1e-5, "{p:?}: z {z}");
            assert!((p.x.hypot(p.y) - r).abs() <= 1e-5, "{p:?}: r {r}");
        }
    }
}

#[test]
fn an_offset_off_the_surface_and_bad_inputs_are_refused() {
    let (s, dom) = sheet();
    // 1 from the sheet's edge at y = 10: the left side leaves it at 3.
    let near_edge =
        Curve::Line(Line::new(Point3::new(2.0, 9.0, 0.0), Vec3::new(16.0, 0.0, 0.0)).unwrap());
    let over = Extent1d::new(0.0, 1.0).unwrap();
    assert_eq!(
        offset(&s, &dom, &near_edge, over, 3.0, Side::Left, 1e-6).unwrap_err(),
        GeodesicOffsetError::LeavesSurface
    );
    assert!(offset(&s, &dom, &near_edge, over, 3.0, Side::Right, 1e-6).is_ok());
    let line =
        Curve::Line(Line::new(Point3::new(2.0, 5.0, 0.0), Vec3::new(16.0, 0.0, 0.0)).unwrap());
    for (d, tol, want) in [
        (0.0, 1e-6, GeodesicOffsetError::Distance),
        (-1.0, 1e-6, GeodesicOffsetError::Distance),
        (f64::NAN, 1e-6, GeodesicOffsetError::Distance),
        (1.0, 0.0, GeodesicOffsetError::Tolerance),
        (1.0, f64::INFINITY, GeodesicOffsetError::Tolerance),
    ] {
        assert_eq!(
            offset(&s, &dom, &line, over, d, Side::Left, tol).unwrap_err(),
            want
        );
    }
    let point = Extent1d::new(0.5, 0.5).unwrap();
    assert_eq!(
        offset(&s, &dom, &line, point, 1.0, Side::Left, 1e-6).unwrap_err(),
        GeodesicOffsetError::Interval
    );
    // A curve off the sheet has no foot inside it.
    let off =
        Curve::Line(Line::new(Point3::new(30.0, 5.0, 0.0), Vec3::new(16.0, 0.0, 0.0)).unwrap());
    assert_eq!(
        offset(&s, &dom, &off, over, 1.0, Side::Left, 1e-6).unwrap_err(),
        GeodesicOffsetError::NoFoot
    );
}

/// The cubic interpolating `n` points `p(i / (n - 1))` at uniform parameters on [0, 1] (the
/// pin test's `through`).
fn through(n: usize, p: impl Fn(f64) -> Point3) -> Curve {
    let params: Vec<f64> = (0..n).map(|i| i as f64 / (n - 1) as f64).collect();
    let points: Vec<[f64; 3]> = params.iter().map(|&t| p(t).to_array()).collect();
    let fit = interpolate(&points, &params, 3, &End::Point, &End::Point)
        .unwrap()
        .into_curve()
        .unwrap();
    Curve::Nurbs(std::sync::Arc::new(fit))
}

/// Pin `an_offset_past_the_curves_radius_folds_and_is_refused`: a circle of radius 4 about
/// (10, 5) offset inward by 3 is the circle of radius 1; by 6 the geodesics cross the centre
/// and the ends run back (the circle of radius 2, the other way), so the offset is refused.
#[test]
fn an_offset_past_the_curves_radius_folds_and_is_refused() {
    let (s, dom) = sheet();
    let tau = std::f64::consts::TAU;
    let circle = through(65, |t| {
        Point3::new(
            10.0 + 4.0 * (tau * t).cos(),
            5.0 + 4.0 * (tau * t).sin(),
            0.0,
        )
    });
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let inward = [Side::Left, Side::Right]
        .into_iter()
        .find(|side| {
            offset(&s, &dom, &circle, over, 3.0, *side, 1e-5).is_ok_and(|o| {
                along(&o, over)
                    .iter()
                    .all(|p| ((p.x - 10.0).hypot(p.y - 5.0) - 1.0).abs() < 1e-4)
            })
        })
        .expect("one side runs inward");
    assert_eq!(
        offset(&s, &dom, &circle, over, 6.0, inward, 1e-5).unwrap_err(),
        GeodesicOffsetError::Folds
    );
}

/// Pin `a_helix_round_a_cylinder_offsets_to_the_far_side_without_folding`: on a cylinder of
/// radius 1 the helix `(cos θ, sin θ, θ/2 - 1)`, θ in [π + 0.2, 3π/2 + 0.2], offset `π√5`
/// along the wall: unrolled, the helix runs along (1, 1/2) in (θ, z) and the offset moves it
/// by (-π, 2π) square to that, so the offset is the helix `(-cos θ, -sin θ, θ/2 - 1 + 2π)` on
/// the far side. It does not fold, though its direction in space there runs against the
/// source's: the fold test reads the tangent carried along the geodesics.
#[test]
fn a_helix_round_a_cylinder_offsets_to_the_far_side_without_folding() {
    let cyl = Cylinder::new(world(), mm(1.0), Sense::Forward).unwrap();
    let period = cyl.domain().u.period().unwrap();
    let s = Surface::Cylinder(cyl);
    let dom = Extent2d::from_bounds(0.0, 0.0, period, 10.0).unwrap();
    let (pi, quarter, tau) = (
        std::f64::consts::PI,
        std::f64::consts::FRAC_PI_2,
        std::f64::consts::TAU,
    );
    let lo = pi + 0.2;
    let helix = through(65, |t| {
        let th = lo + quarter * t;
        Point3::new(th.cos(), th.sin(), th / 2.0 - 1.0)
    });
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let d = pi * 5f64.sqrt();
    // The side going down leaves the wall below z = 0; the side going up is the closed form.
    let both: Vec<_> = [Side::Left, Side::Right]
        .into_iter()
        .map(|side| offset(&s, &dom, &helix, over, d, side, 1e-5))
        .collect();
    let up: Vec<&GeodesicOffset> = both.iter().filter_map(|r| r.as_ref().ok()).collect();
    assert_eq!(up.len(), 1, "{both:?}");
    assert!(
        both.iter()
            .any(|r| r.as_ref().err() == Some(&GeodesicOffsetError::LeavesSurface)),
        "{both:?}"
    );
    for p in along(up[0], over) {
        assert!((p.x.hypot(p.y) - 1.0).abs() <= 1e-5, "{p:?}");
        // the offset point's own angle θ' = θ - π, so z = (θ' + π)/2 - 1 + 2π
        let th = p.y.atan2(p.x);
        assert!((0.2 - 1e-5..=quarter + 0.2 + 1e-5).contains(&th), "{p:?}");
        assert!((p.z - ((th + pi) / 2.0 - 1.0 + tau)).abs() <= 1e-5, "{p:?}");
    }
}

/// Pin `a_geodesic_from_the_seam_reads_the_spans_across_it`: the helix
/// `(cos θ, sin θ, θ/2 - 2)`, θ in [2π - 0.5, 2π], offset `0.2√5` toward smaller θ is the same
/// helix moved by (-0.2, 0.4) in (θ, z); toward larger θ it crosses the seam, moved by
/// (0.2, -0.4). Its last station lies on the seam and one side's geodesic runs back across it.
#[test]
fn a_geodesic_from_the_seam_reads_the_pieces_across_it() {
    let cyl = Cylinder::new(world(), mm(1.0), Sense::Forward).unwrap();
    let period = cyl.domain().u.period().unwrap();
    let s = Surface::Cylinder(cyl);
    let dom = Extent2d::from_bounds(0.0, 0.0, period, 10.0).unwrap();
    let tau = std::f64::consts::TAU;
    let helix = through(65, |t| {
        let th = tau - 0.5 + 0.5 * t;
        Point3::new(th.cos(), th.sin(), th / 2.0 - 2.0)
    });
    let over = Extent1d::new(0.0, 1.0).unwrap();
    // back: θ' = θ - 0.2 in [2π - 0.7, 2π - 0.2], z = θ'/2 - 1.5; on: θ' = θ + 0.2 in
    // [2π - 0.3, 2π + 0.2] (across the seam), z = θ'/2 - 2.5
    let fits = |o: &GeodesicOffset, lo: f64, rise: f64| {
        along(o, over).iter().all(|p| {
            // the angle taken within half a turn of the range's middle
            let mid = lo + 0.25;
            let th = mid + (p.y.atan2(p.x) - mid + 0.5 * tau).rem_euclid(tau) - 0.5 * tau;
            (p.x.hypot(p.y) - 1.0).abs() <= 1e-5
                && (lo - 1e-5..=lo + 0.5 + 1e-5).contains(&th)
                && (p.z - (th / 2.0 + rise)).abs() <= 1e-5
        })
    };
    let offsets: Vec<GeodesicOffset> = [Side::Left, Side::Right]
        .into_iter()
        .map(|side| offset(&s, &dom, &helix, over, 0.2 * 5f64.sqrt(), side, 1e-5).unwrap())
        .collect();
    let back = offsets.iter().filter(|o| fits(o, tau - 0.7, -1.5)).count();
    let on = offsets.iter().filter(|o| fits(o, tau - 0.3, -2.5)).count();
    assert_eq!((back, on), (1, 1));
    for o in &offsets {
        assert!(o.worst.mm() <= 1e-5, "{o:?}");
    }
}

/// Pin `an_offset_winding_too_often_round_a_cylinder_is_refused`: a line up a cylinder of
/// radius 5 offset 2 along it turns 0.4 rad round; offset 1e20 its stages run round far more
/// often than the breaks are listed for, and it is refused rather than never returning.
#[test]
fn an_offset_winding_too_often_round_a_cylinder_is_refused() {
    let cyl = Cylinder::new(world(), mm(5.0), Sense::Forward).unwrap();
    let period = cyl.domain().u.period().unwrap();
    let s = Surface::Cylinder(cyl);
    let dom = Extent2d::from_bounds(0.0, 0.0, period, 10.0).unwrap();
    let up = through(5, |t| Point3::new(0.0, 5.0, 2.0 + 6.0 * t));
    let over = Extent1d::new(0.0, 1.0).unwrap();
    let o = offset(&s, &dom, &up, over, 2.0, Side::Left, 1e-5).unwrap();
    for p in along(&o, over) {
        let turn = (p.y.atan2(p.x) - std::f64::consts::FRAC_PI_2).abs();
        assert!(
            (p.x.hypot(p.y) - 5.0).abs() <= 1e-5 && (turn - 0.4).abs() <= 1e-5,
            "{p:?}"
        );
    }
    assert_eq!(
        offset(&s, &dom, &up, over, 1e20, Side::Left, 1e-5).unwrap_err(),
        GeodesicOffsetError::Winds
    );
}
