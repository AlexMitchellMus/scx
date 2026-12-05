// Written for solidcorex. Apache-2.0.
//! The route of a NURBS net's offset is decided before any fit, never retried: a net read as
//! a revolution (Piegl and Tiller §8.5's ball) takes the revolution of its offset meridian,
//! over any box; a net that is no revolution takes the definition clear of its poles and is
//! refused by name at a pole.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_1_SQRT_2;

use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_offset::{OffsetSurfaceError, Route, SurfaceOffset, offset_surface};
use scx_surface::Surface;

const AIM: f64 = 1.0e-4;

/// The ball of radius `r` as one 9 x 5 net; `bulge` moves the middle row's points off the
/// axis by that fraction at one quarter of the circle, so the net is no revolution.
fn ball(r: f64, bulge: f64) -> Surface {
    let h = FRAC_1_SQRT_2;
    let circle = [
        (1.0, 0.0, 1.0),
        (1.0, 1.0, h),
        (0.0, 1.0, 1.0),
        (-1.0, 1.0, h),
        (-1.0, 0.0, 1.0),
        (-1.0, -1.0, h),
        (0.0, -1.0, 1.0),
        (1.0, -1.0, h),
        (1.0, 0.0, 1.0),
    ];
    let meridian = [
        (0.0, -1.0, 1.0),
        (1.0, -1.0, h),
        (1.0, 0.0, 1.0),
        (1.0, 1.0, h),
        (0.0, 1.0, 1.0),
    ];
    let (mut pts, mut ws) = (vec![], vec![]);
    for (i, (cx, cy, cw)) in circle.into_iter().enumerate() {
        for (j, (mx, mz, mw)) in meridian.into_iter().enumerate() {
            let k = if i == 2 && j == 2 { 1.0 + bulge } else { 1.0 };
            pts.push([r * k * mx * cx, r * k * mx * cy, r * mz]);
            ws.push(cw * mw);
        }
    }
    let u = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    let v = vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0];
    let s = NurbsSurface::new(
        KnotVector::new(2, u).unwrap(),
        KnotVector::new(2, v).unwrap(),
        Net::new(9, 5, pts).unwrap(),
        Some(Net::new(9, 5, ws).unwrap()),
    )
    .unwrap();
    Surface::Nurbs(std::sync::Arc::new(s))
}

fn boxed(v0: f64, v1: f64) -> Extent2d {
    Extent2d::from_corners(Point2::new(0.0, v0), Point2::new(1.0, v1)).unwrap()
}

fn offset(s: &Surface, d: f64, over: Extent2d) -> Result<SurfaceOffset, OffsetSurfaceError> {
    offset_surface(
        s,
        Length::from_mm(d),
        Some(over),
        AIM,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// The offset's point at `(u, v)` is at radius `want` from the centre.
fn on_ball(off: &SurfaceOffset, want: f64) {
    for (u, v) in [(0.1, 0.3), (0.4, 0.5), (0.7, 0.62), (0.9, 0.45)] {
        let q = off.surface.point(off.map.apply(Point2::new(u, v)));
        let r = (q.x * q.x + q.y * q.y + q.z * q.z).sqrt();
        assert!((r - want).abs() <= 1e-3, "{u} {v}: {r}");
    }
}

/// Clear of its poles too, a net read as a revolution takes the revolution route: the route
/// is decided by what the net is, not by the face's box.
#[test]
fn a_nurbs_ball_band_clear_of_its_poles_takes_the_revolution_route() {
    let s = ball(5.0, 0.0);
    let off = offset(&s, 2.0, boxed(0.3, 0.7)).unwrap();
    assert_eq!(off.route, Route::Revolved);
    on_ball(&off, 7.0);
}

#[test]
fn a_nurbs_ball_over_a_pole_takes_the_revolution_route() {
    let s = ball(5.0, 0.0);
    let off = offset(&s, -1.5, boxed(0.0, 0.6)).unwrap();
    assert_eq!(off.route, Route::Revolved);
    on_ball(&off, 3.5);
}

#[test]
fn a_net_that_is_no_revolution_is_refused_at_its_pole() {
    let s = ball(5.0, 0.01);
    let got = offset(&s, 0.5, boxed(0.0, 0.1));
    assert!(
        matches!(got, Err(OffsetSurfaceError::Surface(_))),
        "{got:?}"
    );
}
