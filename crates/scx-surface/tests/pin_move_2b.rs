// Written for solidcorex. Apache-2.0.
//! The pin's trim-gap regressions moved in at 3f041184c1 (PM1-2b), as truth tests: a
//! rational circle trim on a bilinear cap (#22122) and an axial trim on a full-turn cylinder
//! away from its seam (#21512). Each bracket must hold the dense-sampled gap and stay tight.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic
)]

use std::f64::consts::{FRAC_1_SQRT_2, PI};
use std::sync::Arc;

use scx_curve::{Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Aim, Cylinder, Surface, pcurve_edge_gap};

fn over(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// The sampled gap `|S(p(t)) - C(t)|` at 1001 points of `[a, b]`.
fn sampled(s: &Surface, p: &Curve2, c: &Curve, a: f64, b: f64) -> f64 {
    (0..=1000)
        .map(|i| {
            let t = a + (b - a) * f64::from(i) / 1000.0;
            (s.point(p.point(t)) - c.point(t)).length()
        })
        .fold(0.0, f64::max)
}

/// #22122 (pin `uv_derivs_over`): a full circle r5 trimming a bilinear cap
/// `S(u, v) = (0, -u, v + 5)`, its 3-D curve and UV trim rational quadratics on the same
/// knots. The pin's bound over the whole range and each quarter was loose before its fix
/// (a rational UV curve's derivatives enclosed from the piece's ends); here every bracket
/// holds the sampled gap and is at most 2e-7 wide of it.
#[test]
fn a_circle_trim_on_a_bilinear_cap_has_a_tight_gap_bound() {
    let u = KnotVector::new(1, vec![-4.999999999999999, -4.999999999999999, 5.0, 5.0]).unwrap();
    let v = KnotVector::new(1, vec![-10.0, -10.0, 0.0, 0.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![
            [0.0, 4.999999999999999, -5.0],
            [0.0, 4.999999999999999, 5.0],
            [0.0, -5.000000000000001, -5.0],
            [0.0, -5.000000000000001, 5.0],
        ],
    )
    .unwrap();
    let s = Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()));
    let q = 7.653668647301794;
    let knots = vec![
        0.0,
        0.0,
        0.0,
        q,
        q,
        15.30733729460359,
        15.30733729460359,
        22.96100594190538,
        22.96100594190538,
        30.61467458920718,
        30.61467458920718,
        30.61467458920718,
    ];
    let h = 0.7071067811865475;
    let w = vec![1.0, FRAC_1_SQRT_2, 1.0, h, 1.0, h, 1.0, h, 1.0];
    let c3 = vec![
        [0.0, 0.0, 5.0],
        [0.0, -3.5355339059327373, 3.5355339059327378],
        [0.0, -5.0, 1.4e-15],
        [0.0, -3.5355339059327373, -3.535533905932736],
        [0.0, -8e-16, -4.999999999999998],
        [0.0, 3.535533905932737, -3.535533905932737],
        [0.0, 4.999999999999999, 6e-16],
        [0.0, 3.535533905932737, 3.535533905932737],
        [0.0, 0.0, 5.0],
    ];
    let c2 = vec![
        [0.0, 0.0],
        [3.5355339059327373, 0.0],
        [5.0, -4.999999999999998],
        [3.5355339059327373, -7.071067811865474],
        [8e-16, -9.999999999999998],
        [-3.535533905932737, -7.071067811865475],
        [-4.999999999999999, -4.999999999999999],
        [-3.535533905932737, -6e-16],
        [0.0, 0.0],
    ];
    let kv = || KnotVector::new(2, knots.clone()).unwrap();
    let c = Curve::Nurbs(Arc::new(
        NurbsCurve::from_homogeneous(kv(), c3, w.clone()).unwrap(),
    ));
    let p = Curve2::Nurbs(Arc::new(NurbsCurve::from_homogeneous(kv(), c2, w).unwrap()));
    let end = 30.61467458920718;
    let mut ranges = vec![(0.0, end)];
    ranges.extend((0..4).map(|i| (end * f64::from(i) / 4.0, end * f64::from(i + 1) / 4.0)));
    for (a, b) in ranges {
        let truth = sampled(&s, &p, &c, a, b);
        let mut budget = Budget::new(1_000_000);
        let got = pcurve_edge_gap(
            &s,
            &p,
            &c,
            &over(a, b),
            Aim::Width(1e-7),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(
            got.lower() <= truth + 1e-12,
            "[{a}, {b}]: {got:?} under sampled {truth:e}"
        );
        assert!(
            got.upper() >= truth,
            "[{a}, {b}]: {got:?} under sampled {truth:e}"
        );
        assert!(
            got.upper() <= truth.max(1e-7) + 2e-7,
            "[{a}, {b}]: {got:?} against {truth:e}"
        );
    }
}

/// #21512 (pin `cone_net_offset`): an axial line on a full-turn cylinder r12.5 halfway round
/// from its seam, its edge stood off radially by `e`. A cylinder here is its closed form, not
/// a net (its `u` runs over `[0, 2 pi r]`), so the bracket holds `e` with no seam tear or net residual added.
#[test]
fn an_axial_trim_away_from_the_seam_on_a_cylinder_holds_its_offset() {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cyl = Cylinder::new(f, Length::from_mm(12.5), Sense::Forward).unwrap();
    let s = Surface::Cylinder(cyl);
    for (angle, e) in [(PI, 0.0), (PI, 1e-6), (PI, 3e-4), (2.0 * PI - 1e-3, 1e-6)] {
        let p =
            Curve2::Line(Line2::new(Point2::new(12.5 * angle, 0.0), Vec2::new(0.0, 1.0)).unwrap());
        // The surface's own point (its `u` runs over rational arcs, so `12.5 * angle` is
        // at `angle` only at the arcs' breaks), stood off radially by `e`.
        let q = cyl.point(Point2::new(12.5 * angle, 0.0));
        let k = 1.0 + e / (q.x * q.x + q.y * q.y).sqrt();
        let c = Curve::Line(
            Line::new(Point3::new(q.x * k, q.y * k, 0.0), Vec3::new(0.0, 0.0, 1.0)).unwrap(),
        );
        let mut budget = Budget::new(1_000_000);
        let got = pcurve_edge_gap(
            &s,
            &p,
            &c,
            &over(0.0, 40.0),
            Aim::Width(1e-9),
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(
            got.lower() <= e + 1e-12 && got.upper() >= e - 1e-12,
            "{angle} {e}: {got:?}"
        );
        assert!(got.upper() <= e + 2e-9, "{angle} {e}: {got:?}");
    }
}
