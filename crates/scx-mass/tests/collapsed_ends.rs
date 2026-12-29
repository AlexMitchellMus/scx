// Written for solidcorex. Apache-2.0.
//! The area of a sheet whose ends are collapsed edges: a net that comes to a point at one end and under
//! the resolution at the other, and a piece of a ball too narrow at its end to count, far from the pole.
//! Each end stays at its own parameter (#2456, PF11784, review 1389J): read as the nearest pole's, the
//! net's second end lay on the first, and the area was zero, stated as exact.
#![allow(clippy::pedantic, clippy::unwrap_used, clippy::disallowed_methods)] // the closed forms

use std::sync::Arc;

use scx_brep::Document;
use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::op::Scratch;
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Sphere, Surface};

/// The area of the one face on `surface` over `over`, and the error it states.
fn sheet_area(surface: &Surface, net: &NurbsSurface<3>, over: &Extent2d) -> (f64, f64) {
    let (loops, doc) = (box_loops(over).unwrap(), Document::default());
    let made = iso_sheet(surface, net, loops, true, &mut Budget::unlimited(), doc);
    let body = made.unwrap().0;
    let asked = RelAccuracy::new(1e-9).unwrap();
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let got = area(&body, asked, &mut scratch, &mut budget, &Stop::new()).unwrap();
    (got.value, got.error)
}

fn assert_area((got, stated): (f64, f64), want: f64, name: &str) {
    let off = (got - want).abs();
    assert!(
        off <= 2e-9 * want && off <= stated + 1e-13 * want && stated <= 1e-7 * want,
        "{name}: {got} (states {stated:e}) for {want}"
    );
}

/// Straight across, bowed up by `b` along its height of 2, `4 v (1 - v) + 2 d v^2` wide at the height `2 v`:
/// a point at one end, `2 d` wide at the other. `back` runs `v` from the wide end.
fn tapered(d: f64, b: f64, back: bool) -> NurbsSurface<3> {
    let mut points = Vec::new();
    for i in [-1.0, 1.0] {
        let mut row = [[0.0, 0.0, 0.0], [i, b, 1.0], [i * d, 0.0, 2.0]];
        if back {
            row.reverse();
        }
        points.extend(row);
    }
    let across = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let along = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(across, along, Net::new(2, 3, points).unwrap(), None).unwrap()
}

/// The width times `hypot(2, 2 b (1 - 2 v))` over `v`, by Simpson's rule on 2,000 parts.
fn tapered_area(d: f64, b: f64) -> f64 {
    let at =
        |v: f64| (4.0 * v * (1.0 - v) + 2.0 * d * v * v) * 2.0_f64.hypot(2.0 * b * (1.0 - 2.0 * v));
    let n = 2000;
    let sum: f64 = (0..=n)
        .map(|k| {
            let part = match k {
                0 => 1.0,
                k if k == n => 1.0,
                k if k % 2 == 1 => 4.0,
                _ => 2.0,
            };
            part * at(f64::from(k) / f64::from(n))
        })
        .sum();
    sum / (3.0 * f64::from(n))
}

#[test]
fn a_net_narrow_at_both_ends_has_its_area() {
    assert!((tapered_area(1e-6, 0.0) - 4.0 * (1.0 + 1e-6) / 3.0).abs() < 1e-14);
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    for d in [0.0, 1e-7, 1e-6, 5e-5] {
        for b in [0.0, 0.25] {
            for back in [false, true] {
                let net = tapered(d, b, back);
                let on = Surface::Nurbs(Arc::new(net.clone()));
                let got = sheet_area(&on, &net, &whole);
                assert_area(
                    got,
                    tapered_area(d, b),
                    &format!("d {d:e} b {b} back {back}"),
                );
            }
        }
    }
}

/// A narrow strip of a ball of 1 from the equator to where it is under the resolution wide, more than a
/// thousand times the resolution from the pole. Its area is its angle times its height (Archimedes), both
/// read off its corners. Taken on to the pole it would have `6e-5` of that more.
#[test]
fn a_strip_of_a_ball_under_the_resolution_at_its_end_stops_short_of_the_pole() {
    let ball = Sphere::new(Frame::WORLD, Length::from_mm(1.0), Sense::Forward).unwrap();
    let on = Surface::Sphere(ball);
    let wide = 1e-4;
    for [lo, hi] in [[0.004, 0.5], [0.5, 0.996]] {
        let over = Extent2d::from_bounds(0.1, lo, 0.1 + wide, hi).unwrap();
        let net = on.to_nurbs(&over).unwrap();
        let [a, b, c] =
            [(0.1, lo), (0.1 + wide, lo), (0.1, hi)].map(|(u, v)| on.point(Point2::new(u, v)));
        let turn = (a.x * b.y - a.y * b.x).atan2(a.x * b.x + a.y * b.y);
        let want = turn * (c.z - a.z);
        let end = if lo < 0.1 { a } else { c };
        let out = end.x.hypot(end.y);
        assert!(
            turn * out < 1e-5 && out > 1e-2,
            "{} wide, {out} out",
            turn * out
        );
        assert_area(sheet_area(&on, &net, &over), want, &format!("{lo} to {hi}"));
    }
}
