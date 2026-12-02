// Written for solidcorex. Apache-2.0.
//! `loft_rails_space` (the pin's #23617, guide rails through sections in space), judged
//! against closed forms: a non-planar curve carried along a straight rail sweeps the
//! translational sheet; the same curve doubled at the far end, between two line rails, the
//! ruled sheet that scales it; a quarter-circle rail stays on the sheet within the
//! tolerance at its exact points. Then the pin's application case (one, two and three rails
//! through two spline sections in space, and a planar section with one in space), and the
//! refusals: a rail off a section, a rail turning back, a closed section.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp
)]

use std::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2};
use std::sync::Arc;

use scx_brep::Document;
use scx_make::loft::{CurveSection, LoftError, LoftRefusal, RailSheet, loft_rails_space};
use scx_make::{Made, MakeError, RailFit};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::fit::{End, Param, interpolate, parameters};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;
use scx_surface::certificate::SpanBound;

/// A document of resolution 1e-7.
fn fine() -> Document {
    Document::with_resolution(Resolution::new(Length::from_mm(1e-7)).unwrap())
}

/// The Bezier curve on `points`.
fn bezier(points: Vec<[f64; 3]>) -> NurbsCurve<3> {
    let d = points.len() - 1;
    let mut knots = vec![0.0; d + 1];
    knots.extend(vec![1.0; d + 1]);
    NurbsCurve::new(KnotVector::new(d, knots).unwrap(), points, None).unwrap()
}

/// The polyline through `points`, its knots at their counts.
fn polyline(points: Vec<[f64; 3]>) -> NurbsCurve<3> {
    let n = points.len();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(|i| i as f64));
    knots.push((n - 1) as f64);
    NurbsCurve::new(KnotVector::new(1, knots).unwrap(), points, None).unwrap()
}

/// The cubic through `fit`, at chord-length parameters, free ends.
fn spline(fit: &[[f64; 3]]) -> NurbsCurve<3> {
    let t = parameters(fit, Param::ChordLength).unwrap();
    interpolate(fit, &t, 3, &End::Point, &End::Point)
        .unwrap()
        .into_curve()
        .unwrap()
}

/// A section in space.
fn space(curve: NurbsCurve<3>) -> CurveSection {
    CurveSection { curve, plane: None }
}

/// The non-planar cubic of the closed-form cases: it rises to z = 3.75 and swings across y.
const BOW: [[f64; 3]; 4] = [
    [-10.0, 0.0, 0.0],
    [-3.0, 2.0, 5.0],
    [3.0, -2.0, 5.0],
    [10.0, 0.0, 0.0],
];

/// `BOW` at the Bezier parameter `u`.
fn bow_at(u: f64) -> Point3 {
    let b = [
        fmath::powi(1.0 - u, 3),
        3.0 * u * (1.0 - u) * (1.0 - u),
        3.0 * u * u * (1.0 - u),
        fmath::powi(u, 3),
    ];
    let mut q = Vec3::ZERO;
    for (w, c) in b.iter().zip(BOW) {
        q += Vec3::from_array(c) * *w;
    }
    q.to_point()
}

/// `BOW` moved by `by` and scaled about the origin by `k`.
fn bow(k: f64, by: [f64; 3]) -> NurbsCurve<3> {
    bezier(
        BOW.iter()
            .map(|p| [k * p[0] + by[0], k * p[1] + by[1], k * p[2] + by[2]])
            .collect(),
    )
}

fn lofted(
    sections: &[CurveSection],
    rails: &[NurbsCurve<3>],
    fit: RailFit,
    tolerance: f64,
) -> Result<Made<RailSheet>, LoftError> {
    match loft_rails_space(
        sections,
        rails,
        fit,
        Accuracy::new(Length::from_mm(tolerance)).unwrap(),
        &fine(),
        &mut Budget::unlimited(),
        &Stop::new(),
    ) {
        Ok(m) => Ok(m),
        Err(MakeError::Loft(e)) => Err(e),
        Err(other) => panic!("not a loft error: {other:?}"),
    }
}

fn sheet(m: &Made<RailSheet>) -> Arc<NurbsSurface<3>> {
    let Surface::Nurbs(s) = m.body.face(m.faces.face).unwrap().surface() else {
        panic!("not a NURBS sheet");
    };
    s.clone()
}

fn at(s: &NurbsSurface<3>, u: f64, v: f64) -> Point3 {
    Point3::from_array(s.point([u, v], [Approach::Above; 2]).unwrap())
}

/// Every span proved within `tol`, and nothing raised.
fn assert_certified(m: &Made<RailSheet>, rails: usize, tol: f64) {
    let cert = &m.faces.certificate;
    assert_eq!(cert.spans.len(), rails * (cert.wires - 1));
    for s in &cert.spans {
        let SpanBound::Bounded(b) = s.bound else {
            panic!("unbounded span {:?}", s.wires);
        };
        assert!(
            b.mm() <= tol,
            "rail {} span {:?}: {}",
            s.rail,
            s.wires,
            b.mm()
        );
    }
    assert!(cert.raised.is_empty(), "{:?}", cert.raised);
}

/// The distance from `q` to the sheet of `m`.
fn off(m: &Made<RailSheet>, q: Point3) -> f64 {
    let s = m.body.face(m.faces.face).unwrap().surface();
    s.invert(q, None, None, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
        .foot()
        .distance
}

#[test]
fn a_bow_along_a_straight_rail_sweeps_the_translational_sheet() {
    // The bow and its copy 20 along y, the rail the line through their starts: every
    // station is the bow moved along y, so the sheet is bow(u) + (0, y, 0).
    let sections = [space(bow(1.0, [0.0; 3])), space(bow(1.0, [0.0, 20.0, 0.0]))];
    let rail = bezier(vec![[-10.0, 0.0, 0.0], [-10.0, 20.0, 0.0]]);
    for fit in [RailFit::Scale, RailFit::Stretch] {
        let m = lofted(&sections, core::slice::from_ref(&rail), fit, 1e-6).unwrap();
        assert_certified(&m, 1, 1e-6);
        let s = sheet(&m);
        for i in 0..=10 {
            for j in 0..=10 {
                let (u, v) = (f64::from(i) / 10.0, f64::from(j) / 10.0);
                let p = at(&s, u, v);
                let want = bow_at(u) + Vec3::new(0.0, 20.0 * v, 0.0);
                assert!(
                    p.distance(want) <= 1e-9,
                    "{fit:?} {u} {v}: {p:?} vs {want:?}"
                );
            }
        }
    }
}

#[test]
fn a_bow_doubled_between_line_rails_is_the_ruled_sheet_that_scales_it() {
    // The far section is the bow doubled about the origin and moved 20 along y; the rails
    // join the ends. At the share f along, the section is (1 + f) bow(u) + (0, 20 f, 0).
    let sections = [space(bow(1.0, [0.0; 3])), space(bow(2.0, [0.0, 20.0, 0.0]))];
    let rails = [
        bezier(vec![[-10.0, 0.0, 0.0], [-20.0, 20.0, 0.0]]),
        bezier(vec![[10.0, 0.0, 0.0], [20.0, 20.0, 0.0]]),
    ];
    let m = lofted(&sections, &rails, RailFit::Scale, 1e-6).unwrap();
    assert_certified(&m, 2, 1e-6);
    let s = sheet(&m);
    for i in 0..=10 {
        for j in 0..=10 {
            let (u, v) = (f64::from(i) / 10.0, f64::from(j) / 10.0);
            let p = at(&s, u, v);
            let want = (bow_at(u).to_vec() * (1.0 + v)).to_point() + Vec3::new(0.0, 20.0 * v, 0.0);
            assert!(p.distance(want) <= 1e-9, "{u} {v}: {p:?} vs {want:?}");
        }
    }
}

#[test]
fn a_quarter_circle_rail_stays_on_the_sheet_at_its_exact_points() {
    // The rail is the quarter of the circle about (0, 10, 0) of radius 10 sqrt 2 from the
    // bow's start to its copy's: a rational quadratic, checked at the circle's own points.
    let sections = [space(bow(1.0, [0.0; 3])), space(bow(1.0, [0.0, 20.0, 0.0]))];
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let rail = NurbsCurve::new(
        kv,
        vec![[-10.0, 0.0, 0.0], [-20.0, 10.0, 0.0], [-10.0, 20.0, 0.0]],
        Some(vec![1.0, FRAC_1_SQRT_2, 1.0]),
    )
    .unwrap();
    let tol = 1e-4;
    let m = lofted(&sections, core::slice::from_ref(&rail), RailFit::Scale, tol).unwrap();
    assert_certified(&m, 1, tol);
    assert!(
        m.faces.certificate.wires >= 3,
        "{}",
        m.faces.certificate.wires
    );
    for i in 0..=32 {
        let a = 1.25 * PI - 0.5 * PI * f64::from(i) / 32.0;
        let q = Point3::new(
            10.0 * SQRT_2 * fmath::cos(a),
            10.0 + 10.0 * SQRT_2 * fmath::sin(a),
            0.0,
        );
        let d = off(&m, q);
        assert!(d <= tol, "{a}: {d}");
    }
    // The sheet's ends are the sections.
    let s = sheet(&m);
    for i in 0..=10 {
        let u = f64::from(i) / 10.0;
        assert!(at(&s, u, 0.0).distance(bow_at(u)) <= 1e-9);
        let far = bow_at(u) + Vec3::new(0.0, 20.0, 0.0);
        assert!(at(&s, u, 1.0).distance(far) <= 1e-9);
    }
}

/// The pin's rail: 41 points at t = i / 40, b = sin(pi t), from (x0, 0, z0) out to `x_mid`,
/// `z_mid` at y = 20 and back to (x0, 40, z0).
fn rail_pts(x0: f64, x_mid: f64, z0: f64, z_mid: f64) -> Vec<[f64; 3]> {
    (0..=40)
        .map(|i| {
            let t = f64::from(i) / 40.0;
            let b = fmath::sin(PI * t);
            [x0 + (x_mid - x0) * b, 40.0 * t, z0 + (z_mid - z0) * b]
        })
        .collect()
}

/// The pin's sections: splines through five points, at y = 0 and y = 40.
fn pin_section(y: f64) -> CurveSection {
    space(spline(&[
        [-40.0, y, -4.0],
        [-20.0, y, -1.0],
        [0.0, y, 0.0],
        [20.0, y, -1.0],
        [40.0, y, -4.0],
    ]))
}

/// The largest distance from `points` to the sheet of `m`.
fn worst(m: &Made<RailSheet>, points: &[[f64; 3]]) -> f64 {
    points
        .iter()
        .map(|&p| off(m, Point3::from_array(p)))
        .fold(0.0, f64::max)
}

// The pin's `loft_sheet_space_follows_one_two_and_three_rails` (application
// `loft_rails_tests.rs`), its bounds kept: the rails' points within 0.05 of the sheet. Here the
// sheet is certified within the tolerance too.
#[test]
fn pin_space_sheet_follows_one_two_and_three_rails() {
    let (s1, s2) = (pin_section(0.0), pin_section(40.0));
    let sections = [s1, s2.clone()];
    let (right, left, mid) = (
        rail_pts(40.0, 55.0, -4.0, -4.0),
        rail_pts(-40.0, -50.0, -4.0, -4.0),
        rail_pts(0.0, 0.0, 0.0, 6.0),
    );
    let (r_right, r_left, r_mid) = (
        polyline(right.clone()),
        polyline(left.clone()),
        polyline(mid.clone()),
    );
    let tol = 1e-3;
    for fit in [RailFit::Scale, RailFit::Stretch] {
        let m = lofted(&sections, core::slice::from_ref(&r_right), fit, tol).unwrap();
        assert_certified(&m, 1, tol);
        let w = worst(&m, &right);
        assert!(w < 0.05, "1 rail {fit:?}: worst {w}");
        assert!(off(&m, Point3::new(0.0, 0.0, 0.0)) < 1e-4);
        assert!(off(&m, Point3::new(0.0, 40.0, 0.0)) < 1e-4);
    }
    for fit in [RailFit::Scale, RailFit::Stretch] {
        let m = lofted(&sections, &[r_left.clone(), r_right.clone()], fit, tol).unwrap();
        assert_certified(&m, 2, tol);
        for (k, r) in [&left, &right].into_iter().enumerate() {
            let w = worst(&m, r);
            assert!(w < 0.05, "2 rails {fit:?} rail {k}: worst {w}");
        }
    }
    let m = lofted(
        &sections,
        &[r_left.clone(), r_mid, r_right.clone()],
        RailFit::Scale,
        tol,
    )
    .unwrap();
    assert_certified(&m, 3, tol);
    for (k, r) in [&left, &mid, &right].into_iter().enumerate() {
        let w = worst(&m, r);
        assert!(w < 0.05, "3 rails rail {k}: worst {w}");
    }
    // A planar section (a line in the xz plane at z = -4) with the one in space.
    let flat = CurveSection {
        curve: bezier(vec![[-40.0, 0.0, -4.0], [40.0, 0.0, -4.0]]),
        plane: Some((Point3::ORIGIN, UnitVec3::Y)),
    };
    let m = lofted(&[flat, s2], &[r_left, r_right], RailFit::Scale, tol).unwrap();
    assert_certified(&m, 2, tol);
    for (k, r) in [&left, &right].into_iter().enumerate() {
        let w = worst(&m, r);
        assert!(w < 0.05, "mixed rail {k}: worst {w}");
    }
}

#[test]
fn a_rail_off_a_section_turning_back_or_a_closed_section_is_refused() {
    let sections = [space(bow(1.0, [0.0; 3])), space(bow(1.0, [0.0, 20.0, 0.0]))];
    // A rail that passes 5 off the far section.
    let off_rail = bezier(vec![[-10.0, 0.0, 0.0], [-15.0, 20.0, 0.0]]);
    assert_eq!(
        lofted(&sections, &[off_rail], RailFit::Scale, 1e-6).unwrap_err(),
        LoftError::Refused(LoftRefusal::OffSection {
            rail: 0,
            section: 1
        })
    );
    // Sections at y = 0, 20 and 10 on one straight rail: its parameters run 0, 1, 0.5.
    let back = [
        space(bow(1.0, [0.0; 3])),
        space(bow(1.0, [0.0, 20.0, 0.0])),
        space(bow(1.0, [0.0, 10.0, 0.0])),
    ];
    let rail = bezier(vec![[-10.0, 0.0, 0.0], [-10.0, 20.0, 0.0]]);
    assert_eq!(
        lofted(&back, core::slice::from_ref(&rail), RailFit::Scale, 1e-6).unwrap_err(),
        LoftError::Refused(LoftRefusal::RailTurnsBack { rail: 0 })
    );
    // A closed section.
    let closed = space(bezier(vec![
        [-10.0, 0.0, 0.0],
        [0.0, 0.0, 10.0],
        [10.0, 0.0, 0.0],
        [-10.0, 0.0, 0.0],
    ]));
    assert_eq!(
        lofted(
            &[closed, sections[1].clone()],
            &[rail],
            RailFit::Scale,
            1e-6
        )
        .unwrap_err(),
        LoftError::Refused(LoftRefusal::SectionClosed { section: 0 })
    );
}
