// Written for solidcorex. Apache-2.0.
//! Projection along a direction (research 74 §47, HL5) against closed forms: curves
//! projected onto a plane checked point by point against `p - ((p - q) · n / (d · n)) d`,
//! crossings seen along a direction at the points a hand computation gives, and a sweep
//! tool's rim and face leans on the primitives. Never against the pin's output.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::similar_names,
    clippy::many_single_char_names
)]

use std::f64::consts::{FRAC_PI_4, FRAC_PI_6, PI, TAU};

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_curve::{Circle, Curve, Ellipse, Hyperbola, Line, Parabola};
use scx_hlr::{
    AlongCrossings, BadView, HlrError, Lean, OnFace, Projected, SilhouetteCurve, SweepRim, View,
    crossings_along, plane_projection, sweep_rim,
};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::Which;
use scx_surface::Plane;
use scx_testkit::bodies::made::{block, cylinder, sphere};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn v(x: f64, y: f64, z: f64) -> Vec3 {
    Vec3::new(x, y, z)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn unit(x: f64, y: f64, z: f64) -> UnitVec3 {
    v(x, y, z).normalized().unwrap()
}

fn span(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// The closed form: `p` moved along `d` onto the plane through `q` of normal `n`.
fn projected(pt: Point3, d: Vec3, q: Point3, n: Vec3) -> Point3 {
    pt - d * ((pt - q).dot(n) / d.dot(n))
}

fn plane(q: Point3, n: Vec3) -> Plane {
    Plane::new(Frame::new(q, n, v(1.0, 0.3, -0.2)).unwrap())
}

/// Every point of `c` over `[t0, t1]` lands where the closed form puts it.
fn agrees(c: &Curve, t0: f64, t1: f64, d: UnitVec3, q: Point3, n: Vec3) -> Curve {
    let Projected::Curve { curve, shift } = plane_projection(c, d, &plane(q, n)).unwrap() else {
        panic!("a curve")
    };
    for k in 0..=64 {
        let t = t0 + (t1 - t0) * f64::from(k) / 64.0;
        let want = projected(c.point(t), *d, q, n);
        let got = curve.point(shift.apply(t));
        let scale = 1.0 + want.to_vec().length();
        assert!(
            got.distance(want) < 1e-12 * scale,
            "{c:?} at {t}: {got:?} {want:?}"
        );
        assert!((got - q).dot(n).abs() < 1e-12 * scale, "off the plane");
    }
    curve
}

// ---- plane_projection ----------------------------------------------------------------------

#[test]
fn a_tilted_circle_projects_to_the_ellipse_of_semi_axes_r_and_r_cos_theta() {
    for theta in [0.3_f64, 1.0, 1.4] {
        // A circle of radius 2 about (1, 2, 3) in a plane turned `theta` about x from z = 0,
        // projected straight down onto z = -1.
        let n = v(0.0, -fmath::sin(theta), fmath::cos(theta));
        let f = Frame::new(p(1.0, 2.0, 3.0), n, v(1.0, 0.0, 0.0)).unwrap();
        let c = Curve::Circle(Circle::new(f, mm(2.0), Sense::Forward).unwrap());
        let image = agrees(
            &c,
            0.0,
            TAU,
            unit(0.0, 0.0, 1.0),
            p(0.0, 0.0, -1.0),
            v(0.0, 0.0, 1.0),
        );
        let Curve::Ellipse(e) = image else {
            panic!("an ellipse: {image:?}")
        };
        let (a, b) = (e.semi_x().mm(), e.semi_y().mm());
        let (big, small) = (a.max(b), a.min(b));
        assert!((big - 2.0).abs() < 1e-12, "{big}");
        assert!((small - 2.0 * fmath::cos(theta)).abs() < 1e-12, "{small}");
        assert!(e.frame().origin().distance(p(1.0, 2.0, -1.0)) < 1e-12);
    }
}

#[test]
fn a_circle_square_to_the_direction_projects_to_a_circle() {
    let f = Frame::new(p(0.0, 0.0, 5.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap();
    let c = Curve::Circle(Circle::new(f, mm(1.5), Sense::Reversed).unwrap());
    let image = agrees(
        &c,
        0.0,
        TAU,
        unit(0.0, 0.0, -1.0),
        p(0.0, 0.0, 0.0),
        v(0.0, 0.0, 1.0),
    );
    assert!(matches!(image, Curve::Circle(ref k) if (k.radius().mm() - 1.5).abs() < 1e-12));
}

#[test]
fn every_kind_projects_obliquely_onto_the_closed_form() {
    let d = unit(0.4, -1.0, 2.0);
    let (q, n) = (p(0.5, -1.0, 2.0), v(0.2, 0.3, 1.0));
    let f = Frame::new(p(1.0, -2.0, 0.5), v(0.3, 1.0, 0.2), v(1.0, 0.0, -0.4)).unwrap();
    let curves = [
        Curve::Line(Line::new(p(1.0, 2.0, 3.0), v(-0.5, 2.0, 1.0)).unwrap()),
        Curve::Circle(Circle::new(f, mm(2.0), Sense::Forward).unwrap()),
        Curve::Ellipse(Ellipse::new(f, mm(3.0), mm(1.0), Sense::Reversed).unwrap()),
        Curve::Parabola(Parabola::new(f, mm(0.8), Sense::Forward).unwrap()),
        Curve::Hyperbola(Hyperbola::new(f, mm(1.2), mm(0.7), Sense::Reversed).unwrap()),
    ];
    for c in &curves {
        let (t0, t1) = match c {
            Curve::Circle(_) | Curve::Ellipse(_) => (0.0, TAU),
            _ => (-2.0, 2.5),
        };
        let image = agrees(c, t0, t1, d, q, n);
        // The kind is kept (a circle at a slant becomes an ellipse).
        assert_eq!(
            core::mem::discriminant(&image) == core::mem::discriminant(c),
            !matches!(c, Curve::Circle(_)),
            "{image:?}"
        );
    }
}

#[test]
fn a_line_along_the_direction_is_a_point_and_an_edge_on_conic_a_line() {
    let d = unit(1.0, 1.0, 0.0);
    let onto = plane(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0));
    let l = Curve::Line(Line::new(p(3.0, 1.0, 2.0), v(2.0, 2.0, 0.0)).unwrap());
    let Projected::Point(at) = plane_projection(&l, d, &onto).unwrap() else {
        panic!("a point")
    };
    assert!(at.distance(p(0.0, -2.0, 2.0)) < 1e-12, "{at:?}");
    // A circle in the plane z = 1 holds no... a circle in the vertical plane holding d.
    let f = Frame::new(p(2.0, 0.0, 1.0), v(1.0, -1.0, 0.0), v(1.0, 1.0, 0.0)).unwrap();
    let c = Curve::Circle(Circle::new(f, mm(1.0), Sense::Forward).unwrap());
    let Projected::Flat(line) = plane_projection(&c, d, &onto).unwrap() else {
        panic!("a line")
    };
    // Every image point lies on the line.
    for k in 0..16 {
        let t = TAU * f64::from(k) / 16.0;
        let want = projected(c.point(t), *d, p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0));
        let dir = line.direction();
        let off = want - line.origin();
        let across = off - dir * (off.dot(dir) / dir.length_squared());
        assert!(across.length() < 1e-12, "{t}: {across:?}");
    }
}

#[test]
fn a_direction_in_the_plane_is_refused() {
    let l = Curve::Line(Line::new(p(0.0, 0.0, 0.0), v(0.0, 1.0, 0.0)).unwrap());
    let onto = plane(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0));
    assert_eq!(
        plane_projection(&l, unit(1.0, 0.0, 0.0), &onto),
        Err(HlrError::BadView(BadView::InPlane))
    );
}

// ---- crossings_along -----------------------------------------------------------------------

fn cross(a: &Curve, ia: Extent1d, b: &Curve, ib: Extent1d, d: UnitVec3) -> AlongCrossings {
    try_cross(a, ia, b, ib, d).unwrap()
}

fn try_cross(
    a: &Curve,
    ia: Extent1d,
    b: &Curve,
    ib: Extent1d,
    d: UnitVec3,
) -> Result<AlongCrossings, HlrError> {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    crossings_along(a, ia, b, ib, d, Resolution::DEFAULT, &mut cx)
}

/// The certified range `x` holds the closed form `t` (to rounding) and spans a few of the
/// default resolution's zones (1e-5 mm; these curves run about 1 mm per unit of parameter).
fn holds(x: [f64; 2], t: f64) -> bool {
    let pad = 1e-12 * (1.0 + t.abs());
    x[0] - pad <= t && t <= x[1] + pad && x[1] - x[0] < 1e-4
}

#[test]
fn lines_in_different_planes_cross_as_seen_from_above() {
    // The pin's case: the x axis from 0 to 10 and the line x = 5 at z = 3 meet nowhere in
    // space; seen along -z they cross half way along each.
    let a = Curve::Line(Line::new(p(0.0, 0.0, 0.0), v(10.0, 0.0, 0.0)).unwrap());
    let b = Curve::Line(Line::new(p(5.0, -5.0, 3.0), v(0.0, 10.0, 0.0)).unwrap());
    let found = cross(&a, span(0.0, 1.0), &b, span(0.0, 1.0), unit(0.0, 0.0, -2.0));
    assert_eq!(found.meets.len(), 1, "{found:?}");
    let m = found.meets[0];
    assert!(holds(m.a, 0.5) && holds(m.b, 0.5), "{m:?}");
    assert!(m.on_a.distance(p(5.0, 0.0, 0.0)) < 1e-8);
    assert!(m.on_b.distance(p(5.0, 0.0, 3.0)) < 1e-8);
    assert_eq!(m.multiplicity, 1);
}

#[test]
fn skew_lines_cross_where_the_direction_joins_them() {
    // b is a's crossing partner moved by 2.5 d: seen along d they meet where a is at
    // (2, 1, 0) and b at (2, 1, 0) + 2.5 d.
    let d = v(0.3, -0.4, 1.0);
    let at = p(2.0, 1.0, 0.0);
    let a = Curve::Line(Line::new(at - v(1.0, 2.0, 0.5) * 0.25, v(1.0, 2.0, 0.5)).unwrap());
    let shifted = at + d * 2.5;
    let b = Curve::Line(Line::new(shifted - v(-1.0, 0.5, 0.2) * 0.75, v(-1.0, 0.5, 0.2)).unwrap());
    let found = cross(
        &a,
        span(0.0, 1.0),
        &b,
        span(0.0, 1.0),
        d.normalized().unwrap(),
    );
    assert_eq!(found.meets.len(), 1, "{found:?}");
    let m = found.meets[0];
    assert!(holds(m.a, 0.25), "{m:?}");
    assert!(holds(m.b, 0.75), "{m:?}");
    assert!(m.on_b.distance(shifted) < 1e-8);
}

#[test]
fn a_circle_meets_a_line_above_it_at_thirty_degrees_from_its_axis() {
    // The circle of radius 2 in z = 0 and the line y = 1 lifted along d by 4: seen along d
    // the line is y = 1 in z = 0, which meets the circle at angles pi/6 and 5 pi/6.
    for d in [v(0.0, 0.0, 1.0), v(0.5, 0.2, 1.0), v(-1.0, 0.0, 0.3)] {
        let c = Curve::Circle(Circle::new(Frame::WORLD, mm(2.0), Sense::Forward).unwrap());
        let l = Curve::Line(Line::new(p(0.0, 1.0, 0.0) + d * 4.0, v(1.0, 0.0, 0.0)).unwrap());
        let found = cross(
            &c,
            span(0.0, TAU),
            &l,
            span(-5.0, 5.0),
            d.normalized().unwrap(),
        );
        assert_eq!(found.meets.len(), 2, "{found:?}");
        let r3 = 3.0_f64.sqrt();
        let (m0, m1) = (found.meets[0], found.meets[1]);
        assert!(holds(m0.a, FRAC_PI_6), "{m0:?}");
        assert!(holds(m1.a, 5.0 * FRAC_PI_6), "{m1:?}");
        assert!(holds(m0.b, r3) && holds(m1.b, -r3));
    }
}

#[test]
fn a_crossing_at_a_circles_seam_is_given_once() {
    // y = 0 meets the circle at angle 0 (= 2 pi, the seam) and at pi: two meets, not three.
    let c = Curve::Circle(Circle::new(Frame::WORLD, mm(2.0), Sense::Forward).unwrap());
    let l = Curve::Line(Line::new(p(-5.0, 0.0, 7.0), v(1.0, 0.0, 0.0)).unwrap());
    let found = cross(&c, span(0.0, TAU), &l, span(0.0, 10.0), unit(0.0, 0.0, 1.0));
    assert_eq!(found.meets.len(), 2, "{found:?}");
    assert!(
        holds(found.meets[0].a, 0.0) || holds(found.meets[0].a, TAU),
        "{found:?}"
    );
    assert!(holds(found.meets[1].a, PI), "{found:?}");
    assert!(holds(found.meets[1].b, 3.0));
}

#[test]
fn a_line_seen_end_on_is_met_where_the_other_passes_through_its_point() {
    // a: the vertical line through (1, 1); b: the circle of radius sqrt 2 in z = 4, through
    // (1, 1, 4) at pi/4; c: the line y = 1 in z = -3, through (1, 1, -3) at x = 1.
    let a = Curve::Line(Line::new(p(1.0, 1.0, 0.0), v(0.0, 0.0, 1.0)).unwrap());
    let f = Frame::new(p(0.0, 0.0, 4.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap();
    let b = Curve::Circle(Circle::new(f, mm(2.0_f64.sqrt()), Sense::Forward).unwrap());
    let d = unit(0.0, 0.0, 1.0);
    let found = cross(&a, span(-1.0, 2.0), &b, span(0.0, TAU), d);
    assert_eq!(found.meets.len(), 1, "{found:?}");
    let m = found.meets[0];
    assert_eq!(m.a, [-1.0, 2.0]);
    assert!(holds(m.b, FRAC_PI_4), "{m:?}");
    assert!(
        m.on_a.distance(p(1.0, 1.0, 2.0)) < 1e-12,
        "clamped to the range"
    );
    // The same with the curves swapped.
    let back = cross(&b, span(0.0, TAU), &a, span(-1.0, 2.0), d);
    assert_eq!(back.meets.len(), 1);
    assert!(holds(back.meets[0].a, FRAC_PI_4));
    assert_eq!(back.meets[0].b, [-1.0, 2.0]);
    let c = Curve::Line(Line::new(p(-4.0, 1.0, -3.0), v(1.0, 0.0, 0.0)).unwrap());
    let found = cross(&a, span(-1.0, 2.0), &c, span(0.0, 10.0), d);
    assert_eq!(found.meets.len(), 1, "{found:?}");
    assert!(holds(found.meets[0].b, 5.0));
    // Two lines along the direction over one point share it; over two, nothing.
    let e = Curve::Line(Line::new(p(1.0, 1.0, 9.0), v(0.0, 0.0, -2.0)).unwrap());
    assert_eq!(
        cross(&a, span(0.0, 1.0), &e, span(0.0, 1.0), d)
            .overlaps
            .len(),
        1
    );
    let g = Curve::Line(Line::new(p(1.0, 1.5, 9.0), v(0.0, 0.0, -2.0)).unwrap());
    assert_eq!(
        cross(&a, span(0.0, 1.0), &g, span(0.0, 1.0), d),
        AlongCrossings::default()
    );
}

#[test]
fn lines_whose_images_coincide_overlap() {
    let a = Curve::Line(Line::new(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0)).unwrap());
    let b = Curve::Line(Line::new(p(0.5, 0.0, 3.0), v(1.0, 0.0, 0.0)).unwrap());
    let found = cross(&a, span(0.0, 2.0), &b, span(0.0, 2.0), unit(0.0, 0.0, 1.0));
    assert!(found.meets.is_empty(), "{found:?}");
    assert_eq!(found.overlaps.len(), 1, "{found:?}");
    let o = found.overlaps[0];
    assert!(
        (o.a[0] - 0.5).abs() < 1e-9 && (o.a[1] - 2.0).abs() < 1e-9,
        "{o:?}"
    );
    assert!(o.b[0].abs() < 1e-9 && (o.b[1] - 1.5).abs() < 1e-9, "{o:?}");
}

#[test]
fn a_parabola_crosses_a_line_at_its_closed_form_roots() {
    // vertex + F t^2 x + 2 F t y, F = 1/4: (t^2 / 4, t / 2). The line x = 1 meets it at
    // t = +-2, seen along z.
    let f = Frame::WORLD;
    let par = Curve::Parabola(Parabola::new(f, mm(0.25), Sense::Forward).unwrap());
    let l = Curve::Line(Line::new(p(1.0, -5.0, 2.0), v(0.0, 1.0, 0.0)).unwrap());
    let found = cross(
        &par,
        span(-3.0, 3.0),
        &l,
        span(0.0, 10.0),
        unit(0.0, 0.0, 1.0),
    );
    assert_eq!(found.meets.len(), 2, "{found:?}");
    assert!(holds(found.meets[0].a, -2.0));
    assert!(holds(found.meets[1].a, 2.0));
    // cosh t = 2 on the hyperbola (cosh t, sinh t): t = +-acosh 2.
    let hyp = Curve::Hyperbola(Hyperbola::new(f, mm(1.0), mm(1.0), Sense::Forward).unwrap());
    let l = Curve::Line(Line::new(p(2.0, -5.0, 2.0), v(0.0, 1.0, 0.0)).unwrap());
    let found = cross(
        &hyp,
        span(-3.0, 3.0),
        &l,
        span(0.0, 10.0),
        unit(0.0, 0.0, 1.0),
    );
    assert_eq!(found.meets.len(), 2, "{found:?}");
    let t = fmath::ln(2.0 + 3.0_f64.sqrt());
    assert!(holds(found.meets[0].a, -t), "{found:?}");
    assert!(holds(found.meets[1].a, t), "{found:?}");
}

#[test]
fn a_curve_with_no_image_yet_is_named() {
    // A parabola whose plane holds the direction: seen edge-on.
    let par = Curve::Parabola(Parabola::new(Frame::WORLD, mm(1.0), Sense::Forward).unwrap());
    let l = Curve::Line(Line::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0)).unwrap());
    assert_eq!(
        try_cross(
            &l,
            span(0.0, 1.0),
            &par,
            span(-1.0, 1.0),
            unit(1.0, 0.0, 0.0)
        ),
        Err(HlrError::ImagePending { curve: Which::B })
    );
}

// ---- sweep_rim -----------------------------------------------------------------------------

fn rim(body: &Brep, d: Vec3) -> SweepRim {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    sweep_rim(body, d.normalized().unwrap(), &mut cx).unwrap()
}

fn lean_of(r: &SweepRim, face: scx_brep::FaceId) -> Lean {
    r.faces.iter().find(|f| f.face == face).unwrap().lean
}

#[test]
fn a_cube_swept_up_leads_with_its_top_and_slides_its_sides() {
    let made = block(&Frame::WORLD, [mm(1.0); 3], &Document::default()).unwrap();
    let r = rim(&made.body, v(0.0, 0.0, 1.0));
    assert_eq!(lean_of(&r, made.faces.top), Lean::Leading);
    assert_eq!(lean_of(&r, made.faces.bottom), Lean::Trailing);
    for s in made.faces.sides {
        assert_eq!(lean_of(&r, s), Lean::Along);
    }
    assert!(r.silhouettes.curves.is_empty());
    // The outline runs between the trailing bottom and the sides: its four edges.
    assert_eq!(r.outline.stretches.len(), 4, "{:?}", r.outline);
    assert!(
        r.outline
            .stretches
            .iter()
            .all(|s| s.whole && s.ends.iter().all(|e| e.z == 0.0))
    );
    // Swept down, the roles swap.
    let down = rim(&made.body, v(0.0, 0.0, -1.0));
    assert_eq!(lean_of(&down, made.faces.top), Lean::Trailing);
    assert_eq!(lean_of(&down, made.faces.bottom), Lean::Leading);
}

#[test]
fn a_cube_swept_along_its_diagonal_leads_with_three_faces() {
    let made = block(&Frame::WORLD, [mm(1.0); 3], &Document::default()).unwrap();
    let r = rim(&made.body, v(1.0, 1.0, 1.0));
    let f = made.faces;
    // Sides: -y, +x, +y, -x.
    for (face, lean) in [
        (f.top, Lean::Leading),
        (f.bottom, Lean::Trailing),
        (f.sides[0], Lean::Trailing),
        (f.sides[1], Lean::Leading),
        (f.sides[2], Lean::Leading),
        (f.sides[3], Lean::Trailing),
    ] {
        assert_eq!(lean_of(&r, face), lean);
    }
    assert_eq!(r.outline.stretches.len(), 6);
}

#[test]
fn a_cylinder_swept_across_its_axis_splits_its_wall_at_two_generators() {
    let made = cylinder(&Frame::WORLD, mm(2.0), mm(5.0), &Document::default()).unwrap();
    let r = rim(&made.body, v(1.0, 0.0, 0.0));
    assert_eq!(lean_of(&r, made.faces.wall), Lean::Split);
    assert_eq!(lean_of(&r, made.faces.top), Lean::Along);
    assert_eq!(lean_of(&r, made.faces.bottom), Lean::Along);
    // The generators at y = +-2, each over the wall's height.
    let mut ys: Vec<f64> = r
        .silhouettes
        .curves
        .iter()
        .map(|s| {
            let SilhouetteCurve::Line(l) = &s.curve else {
                panic!("a generator")
            };
            assert!(l.direction().cross(v(0.0, 0.0, 1.0)).length() < 1e-12);
            let OnFace::Proved(on) = &s.on_face else {
                panic!("proved")
            };
            let len: f64 = on.iter().map(Extent1d::length).sum::<f64>() * l.direction().length();
            assert!((len - 5.0).abs() < 1e-9, "{len}");
            assert!(l.origin().x.abs() < 1e-12);
            l.origin().y
        })
        .collect();
    ys.sort_by(f64::total_cmp);
    assert_eq!(ys.len(), 2);
    assert!(
        (ys[0] + 2.0).abs() < 1e-12 && (ys[1] - 2.0).abs() < 1e-12,
        "{ys:?}"
    );
    // Swept along its axis, nothing splits: the wall slides along itself.
    let up = rim(&made.body, v(0.0, 0.0, 1.0));
    assert!(up.silhouettes.curves.is_empty());
    assert_eq!(lean_of(&up, made.faces.wall), Lean::Along);
    assert_eq!(lean_of(&up, made.faces.top), Lean::Leading);
    assert_eq!(lean_of(&up, made.faces.bottom), Lean::Trailing);
}

#[test]
fn a_sphere_swept_any_way_splits_at_the_great_circle_square_to_the_motion() {
    let made = sphere(&Frame::WORLD, mm(3.0), &Document::default()).unwrap();
    for d in [v(0.0, 0.0, 1.0), v(1.0, -2.0, 0.5), v(0.3, 0.9, -0.1)] {
        let r = rim(&made.body, d);
        assert_eq!(lean_of(&r, made.faces.face), Lean::Split);
        assert_eq!(r.silhouettes.curves.len(), 1);
        let SilhouetteCurve::Circle(c) = &r.silhouettes.curves[0].curve else {
            panic!("a great circle")
        };
        assert!((c.radius().mm() - 3.0).abs() < 1e-12);
        assert!(c.frame().origin().to_vec().length() < 1e-12);
        let dn = d.normalized().unwrap();
        assert!(
            c.frame().z().cross(*dn).length() < 1e-12,
            "square to the motion"
        );
    }
}

#[test]
fn a_view_along_a_direction_is_fixed_by_it_alone() {
    let d = v(0.2, -3.0, 1.0);
    let a = View::along(d).unwrap();
    let b = View::along(d * 7.0).unwrap();
    for (p, q) in [(a.x(), b.x()), (a.y(), b.y()), (a.d(), b.d())] {
        assert!((*p - *q).length() < 1e-15, "{a:?} {b:?}");
    }
    assert!((a.d().dot(*d.normalized().unwrap()) - 1.0).abs() < 1e-15);
    assert!(a.x().dot(*a.d()).abs() < 1e-15 && a.y().dot(*a.d()).abs() < 1e-15);
    assert_eq!(
        View::along(v(0.0, 0.0, 0.0)),
        Err(HlrError::BadView(BadView::Direction))
    );
}

#[test]
fn two_balls_swept_any_way_split_both_spheres() {
    // The union of two balls of radius 2 with centres 2.5 apart: each sphere's face is the
    // ball less a cap, its rim the circle where the spheres meet (in the plane x = 1.25).
    // Swept along z, the silhouette (the equator) runs through each face, its middle in the
    // other ball, and the rim's lean changes sign where the equator meets it; judged at one
    // rim point (the rim's middle, on the equator) the face read `Along` (BO-tilt, 81 §34).
    let doc = Document::default();
    let a = sphere(&Frame::WORLD, mm(2.0), &doc).unwrap().body;
    let b = sphere(
        &Frame::new(p(2.5, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)).unwrap(),
        mm(2.0),
        &doc,
    )
    .unwrap()
    .body;
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let both = scx_boolean::boolean(&a, &b, scx_boolean::BooleanOp::Union, &mut cx)
        .unwrap()
        .body;
    let spheres: Vec<_> = both
        .faces()
        .filter(|f| matches!(f.surface(), scx_surface::Surface::Sphere(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(spheres.len(), 2);
    for d in [
        v(0.0, 0.0, 1.0),
        v(0.0, 0.0, -1.0),
        v(0.0, 1.0, 0.0),
        v(1.0, 0.0, 0.0),
        v(0.3, -0.4, 1.0),
    ] {
        let r = rim(&both, d);
        for &f in &spheres {
            assert_eq!(lean_of(&r, f), Lean::Split, "face {f:?} along {d:?}");
        }
    }
}
