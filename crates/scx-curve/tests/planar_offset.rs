// Written for solidcorex. Apache-2.0.
//! A curve offset in a plane (research 88, area curve slice 2): every offset against the exact
//! offset `C + d (C' x n) / |C' x n|` at the mapped parameter. Ports the pin's
//! `simple_offset_and_join` (its offset half), `wr32_circle_offset_antiparallel_shrinks_positive_radius`
//! and `wr37_bspline_simple_offset_matches_parameterization`.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use scx_curve::{Circle, Curve, CurveError, Ellipse, Hyperbola, Line, OffsetError, Parabola};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};

fn z() -> UnitVec3 {
    Vec3::new(0.0, 0.0, 1.0).normalized().unwrap()
}

fn ext(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// The exact offset of `c` at `t`.
fn exact(c: &Curve, t: f64, n: Vec3, d: f64) -> Point3 {
    let p = c.point(t);
    let tan = c.jet::<1>(t, Approach::Above).d[0];
    p + tan.cross(n).normalized().unwrap().as_vec() * d
}

/// Every offset point within `bound` of the exact one at the mapped parameter.
fn check(c: &Curve, over: Extent1d, n: UnitVec3, d: f64, within: f64) -> scx_curve::PlanarOffset {
    let off = c
        .planar_offset(over, n, d, within, &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    assert!(off.bound <= within, "{} > {within}", off.bound);
    for i in 0..=200 {
        let t = over.min() + (over.max() - over.min()) * f64::from(i) / 200.0;
        let s = off.map.to_form(t);
        let got = off.curve.point(s);
        let want = exact(c, t, n.as_vec(), d);
        assert!(
            (got - want).length() <= off.bound * (1.0 + 1e-9) + 1e-15,
            "t {t}: {} > {}",
            (got - want).length(),
            off.bound
        );
    }
    off
}

fn circle(r: f64, sense: Sense) -> Curve {
    let f = Frame::new(
        Point3::new(1.0, 2.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Circle::new(f, Length::from_mm(r), sense).unwrap().into()
}

/// The pin's circle offsets: outward with the axis, inward against it, the radius exact.
#[test]
fn a_circle_on_its_axis_moves_its_radius_exactly() {
    let c = circle(1.0, Sense::Forward);
    let quarter = ext(0.0, FRAC_PI_2);
    let up = check(&c, quarter, z(), 0.5, 1e-6);
    let Curve::Circle(o) = &up.curve else {
        panic!("not a circle")
    };
    assert_eq!(o.radius().mm(), 1.5);
    let down = Vec3::new(0.0, 0.0, -1.0).normalized().unwrap();
    for (d, r) in [(0.4, 0.6), (-0.4, 1.4)] {
        let off = check(&c, quarter, down, d, 1e-6);
        let Curve::Circle(o) = &off.curve else {
            panic!("not a circle")
        };
        assert!((o.radius().mm() - r).abs() < 1e-12);
    }
    // a reversed circle runs the other way: its right is inward
    let rev = check(&circle(1.0, Sense::Reversed), quarter, z(), 0.25, 1e-6);
    let Curve::Circle(o) = &rev.curve else {
        panic!("not a circle")
    };
    assert_eq!(o.radius().mm(), 0.75);
    // past the centre: the circle of the other radius, turned half a turn
    let past = check(&c, ext(0.0, PI), down, 1.5, 1e-6);
    let Curve::Circle(o) = &past.curve else {
        panic!("not a circle")
    };
    assert_eq!(o.radius().mm(), 0.5);
}

/// A circle whose axis is off the normal: the circle while the turn fits the accuracy, a
/// fitted curve past it.
#[test]
fn a_tilted_circle_is_a_circle_only_within_the_accuracy() {
    let c = circle(2.0, Sense::Forward);
    let n = Vec3::new(1e-9, 0.0, 1.0).normalized().unwrap();
    let near = check(&c, ext(0.0, 1.0), n, 0.5, 1e-6);
    assert!(matches!(near.curve, Curve::Circle(_)));
    let n = Vec3::new(0.05, 0.0, 1.0).normalized().unwrap();
    let far = check(&c, ext(0.0, 1.0), n, 0.5, 1e-6);
    assert!(matches!(far.curve, Curve::Nurbs(_)));
}

#[test]
fn a_line_moves_to_its_right() {
    let l: Curve = Line::new(Point3::new(1.0, 1.0, 3.0), Vec3::new(2.0, 0.0, 0.0))
        .unwrap()
        .into();
    let off = check(&l, ext(-1.0, 4.0), z(), 0.75, 1e-9);
    // right of +x seen from +z is -y
    assert!((off.curve.point(0.0) - Point3::new(1.0, 0.25, 3.0)).length() < 1e-15);
    let along = Vec3::new(0.0, 0.0, 1.0).normalized().unwrap();
    let up: Curve = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0))
        .unwrap()
        .into();
    assert!(matches!(
        up.planar_offset(
            ext(0.0, 1.0),
            along,
            1.0,
            1e-6,
            &mut Budget::unlimited(),
            &Stop::new()
        ),
        Err(CurveError::Offset(OffsetError::Direction { .. }))
    ));
}

/// The other conics are fitted on their forms.
#[test]
fn conics_are_fitted_within_the_accuracy() {
    let f = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let e: Curve = Ellipse::new(
        f,
        Length::from_mm(3.0),
        Length::from_mm(1.0),
        Sense::Forward,
    )
    .unwrap()
    .into();
    check(&e, ext(0.0, 2.5), z(), 0.4, 1e-6);
    check(&e, ext(-1.0, 1.0), z(), -0.2, 1e-5);
    let p: Curve = Parabola::new(f, Length::from_mm(0.5), Sense::Forward)
        .unwrap()
        .into();
    check(&p, ext(-1.0, 2.0), z(), 0.3, 1e-6);
    let h: Curve = Hyperbola::new(
        f,
        Length::from_mm(1.0),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap()
    .into();
    check(&h, ext(-0.8, 0.6), z(), 0.25, 1e-6);
}

/// The pin's WR-37 cubic: non-uniform knots, its offset at matching parameters within the
/// accuracy.
#[test]
fn the_pin_s_nonuniform_cubic_is_offset_at_its_parameters() {
    let c = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.1, 0.6, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            [0.0, 0.0, 0.0],
            [1.2, 0.0, 0.0],
            [6.5, 0.0, 0.0],
            [7.2, 0.0, 0.0],
            [8.0, 0.0, 0.0],
            [10.0, 2.0, 0.0],
        ],
        None,
    )
    .unwrap();
    let c = Curve::Nurbs(Arc::new(c));
    let off = check(&c, ext(0.0, 1.0), z(), 0.5, 1e-4);
    assert!(off.map.to_form(0.25) == 0.25);
}

/// A corner the offset opens is refused; one it does not (no distance) passes.
#[test]
fn a_corner_that_opens_the_offset_is_refused() {
    let c = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
        vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
        None,
    )
    .unwrap();
    let c = Curve::Nurbs(Arc::new(c));
    assert!(matches!(
        c.planar_offset(ext(0.0, 2.0), z(), 0.1, 1e-6, &mut Budget::unlimited(), &Stop::new()),
        Err(CurveError::Offset(OffsetError::Kink { at, .. })) if at == 1.0
    ));
    assert!(matches!(
        c.planar_offset(
            ext(0.0, 2.0),
            z(),
            f64::NAN,
            1e-6,
            &mut Budget::unlimited(),
            &Stop::new()
        ),
        Err(CurveError::Offset(OffsetError::Distance { .. }))
    ));
    assert!(matches!(
        c.planar_offset(
            ext(0.0, 2.0),
            z(),
            0.1,
            0.0,
            &mut Budget::unlimited(),
            &Stop::new()
        ),
        Err(CurveError::Offset(OffsetError::Accuracy { .. }))
    ));
}

/// The pin's compact quintic (#27558, `OffsetMethod::Hermite`) of a two-span cubic lying in
/// a tilted plane: within its bound of the exact offset at the same parameter, on the
/// curve's own parameter with each of its knots among the fit's, and with fewer control
/// points than the default cubic fit within the same accuracy. Both sides, and the pin's
/// refusal past a radius of curvature by name.
#[test]
fn the_hermite_method_is_one_compact_quintic_on_the_curves_parameter() {
    use scx_curve::OffsetMethod;
    let n = Vec3::new(0.3, -0.2, 1.0).normalized().unwrap();
    let nv = n.as_vec();
    let ex = nv
        .cross(Vec3::new(1.0, 0.0, 0.0))
        .cross(nv)
        .normalized()
        .unwrap()
        .as_vec();
    let ey = nv.cross(ex);
    let o = Point3::new(5.0, -3.0, 2.0);
    let flat = [
        [0.0, 0.0],
        [10.0, 0.0],
        [20.0, 10.0],
        [30.0, 10.0],
        [40.0, 0.0],
    ];
    let pts: Vec<[f64; 3]> = flat
        .iter()
        .map(|&[x, y]| (o + ex * x + ey * y).to_array())
        .collect();
    let kv = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let c = Curve::Nurbs(Arc::new(NurbsCurve::new(kv, pts, None).unwrap()));
    let over = ext(0.0, 1.0);
    for d in [2.0, -2.0] {
        let off = c
            .planar_offset_by(
                over,
                n,
                d,
                1e-6,
                OffsetMethod::Hermite,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap();
        assert!(off.bound <= 1e-6, "{}", off.bound);
        let Curve::Nurbs(q) = &off.curve else {
            panic!("a NURBS curve")
        };
        assert_eq!(q.degree(), 5);
        assert!(q.knots().contains(&0.5));
        for i in 0..=400 {
            let t = f64::from(i) / 400.0;
            let got = off.curve.point(off.map.to_form(t));
            let want = exact(&c, t, nv, d);
            assert!(
                (got - want).length() <= off.bound,
                "t {t}: {}",
                (got - want).length()
            );
        }
        let fit = check(&c, over, n, d, 1e-6);
        let Curve::Nurbs(f) = &fit.curve else {
            panic!("a NURBS curve")
        };
        assert!(
            q.points().len() < f.points().len(),
            "{} vs {}",
            q.points().len(),
            f.points().len()
        );
    }
    let folds = c.planar_offset_by(
        over,
        n,
        50.0,
        1e-6,
        OffsetMethod::Hermite,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    assert!(
        matches!(folds, Err(CurveError::Offset(OffsetError::Hermite(_)))),
        "{folds:?}"
    );
}
