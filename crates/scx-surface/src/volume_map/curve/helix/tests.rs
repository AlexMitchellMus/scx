// Written for solidcorex. Apache-2.0.
//! The bend's helix against closed forms: the helix formula point by point, the bend's own
//! map, the cylinder, the pitch, the neutral layer's length, the reversed sense, the
//! refusals, and the certified fit's bound against the exact helix.

use std::f64::consts::PI;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};

use super::*;
use crate::VolumeMap;
use crate::volume_map::CurveImage;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// A frame off every world axis: origin, z (the bend's axis), x (its mid direction).
fn skew() -> Frame {
    Frame::new(
        p(1.0, -2.0, 0.5),
        Vec3::new(1.0, 1.0, 2.0),
        Vec3::new(1.0, -1.0, 0.0),
    )
    .unwrap()
}

/// The world point at the frame's local `(u, v, w)`.
fn world(f: &Frame, u: f64, v: f64, w: f64) -> Point3 {
    f.origin() + *f.x() * u + *f.y() * v + *f.z() * w
}

/// The line through local `(u0, v0, w0)` with local velocity `(0, a, b)`.
fn slanted(f: &Frame, u0: f64, v0: f64, w0: f64, a: f64, b: f64) -> Line {
    let o = world(f, u0, v0, w0);
    Line::new(o, *f.y() * a + *f.z() * b).unwrap()
}

fn span(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

fn dist(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

/// The closed-form helix: radius `u0`, angle `(v0 + a s) / d`, height `w0 + b s`.
fn helix_at(f: &Frame, d: f64, (u0, v0, w0, a, b): (f64, f64, f64, f64, f64), s: f64) -> Point3 {
    let th = (v0 + a * s) / d;
    world(f, u0 * fmath::cos(th), u0 * fmath::sin(th), w0 + b * s)
}

const CASES: [(f64, f64, f64, f64, f64); 5] = [
    // On the neutral layer (the wrap of a tangent sketch), climbing.
    (5.0, 0.0, 0.0, 1.0, 1.0),
    // Off the neutral layer (an emboss cap), running round the other way, falling.
    (6.5, 2.0, -1.0, -0.7, 0.4),
    // Sunk inside it (a bore's cap), steep.
    (3.5, -4.0, 2.0, 0.05, -3.0),
    // Shallow: a long run round, a small rise.
    (5.0, -7.5, 0.0, 3.0, 0.01),
    // A velocity that is not a unit vector.
    (5.0, 1.0, 1.0, 2.5, -4.0),
];

#[test]
fn the_helix_is_the_closed_form_and_the_bend_of_every_point() {
    let f = skew();
    let d = 5.0;
    let bend = Bend::new(f, Length::from_mm(d)).unwrap();
    let map = VolumeMap::Bend(bend);
    for case in CASES {
        let (u0, v0, w0, a, b) = case;
        let line = slanted(&f, u0, v0, w0, a, b);
        // Keep |v| within pi d over the span.
        let smax = (PI * d - v0.abs()) / a.abs() * 0.99;
        let over = span(-smax.min(4.0), smax.min(4.0));
        let h = bend
            .helix_image(&line, over, Sense::Forward)
            .unwrap()
            .unwrap();
        for i in 0..=64 {
            let s = over.min() + (over.max() - over.min()) * f64::from(i) / 64.0;
            let want = helix_at(&f, d, case, s);
            let got = h.at_source(s);
            assert!(
                dist(got, want) < 1e-12 * (1.0 + want.to_vec().length()),
                "{case:?} at {s}"
            );
            let mapped = map.map(line.point(s));
            assert!(dist(got, mapped) < 1e-12 * (1.0 + want.to_vec().length()));
            // On the cylinder of radius u0 about the axis.
            let rel = got - f.origin();
            let radial = rel - *f.z() * rel.dot(*f.z());
            assert!((radial.length() - u0).abs() < 1e-12 * u0);
        }
        // The span maps to the span.
        let (k, c) = h.param.parts();
        let ends = [k * over.min() + c, k * over.max() + c];
        assert!((h.over.min() - ends[0].min(ends[1])).abs() < 1e-15 * (1.0 + ends[0].abs()));
        assert!((h.over.max() - ends[0].max(ends[1])).abs() < 1e-15 * (1.0 + ends[1].abs()));
    }
}

#[test]
fn a_turn_rises_by_the_pitch_and_the_neutral_layer_keeps_length() {
    let f = skew();
    let d = 5.0;
    let bend = Bend::new(f, Length::from_mm(d)).unwrap();
    for case in CASES {
        let (u0, v0, w0, a, b) = case;
        let line = slanted(&f, u0, v0, w0, a, b);
        let h = bend
            .helix_image(&line, span(-0.1, 0.1), Sense::Forward)
            .unwrap()
            .unwrap();
        // Pitch: 2 pi d b / a along the axis.
        let want = 2.0 * PI * d * b / a;
        assert!(
            (h.pitch() - want).abs() < 1e-12 * want.abs().max(1.0),
            "{case:?}"
        );
        let c = h.curve();
        let (p0, p1) = (c.point(0.3), c.point(0.3 + 2.0 * PI));
        let rise = p1 - p0;
        assert!(
            dist(p1, p0 + *f.z() * want) < 1e-11 * (1.0 + want.abs()),
            "{rise:?}"
        );
        // Speed in the line's parameter: sqrt((u0 a / d)^2 + b^2); on the neutral layer
        // (u0 = d) the line's own speed, so the wrap keeps length.
        let (k, _) = h.param.parts();
        let jet = c.jet::<1>(0.3, scx_nurbs::Approach::Above);
        let speed = jet.d[0].length() * k.abs();
        let want_speed = (fmath::powi(u0 * a / d, 2) + b * b).sqrt();
        assert!((speed - want_speed).abs() < 1e-12 * want_speed);
        if u0 == d {
            assert!((speed - (a * a + b * b).sqrt()).abs() < 1e-12 * want_speed);
        }
    }
}

#[test]
fn the_reversed_cylinder_holds_the_same_helix_and_its_uv_is_the_face_pcurve() {
    let f = skew();
    let d = 5.0;
    let bend = Bend::new(f, Length::from_mm(d)).unwrap();
    let map = VolumeMap::Bend(bend);
    let case = (6.5, 2.0, -1.0, -0.7, 0.4);
    let line = slanted(&f, case.0, case.1, case.2, case.3, case.4);
    let over = span(-2.0, 3.0);
    let fwd = bend
        .helix_image(&line, over, Sense::Forward)
        .unwrap()
        .unwrap();
    let rev = bend
        .helix_image(&line, over, Sense::Reversed)
        .unwrap()
        .unwrap();
    assert_eq!(fwd.param, rev.param);
    for i in 0..=16 {
        let s = -2.0 + 5.0 * f64::from(i) / 16.0;
        assert!(dist(fwd.at_source(s), rev.at_source(s)) < 1e-12 * 10.0);
    }
    // The bend's image of the plane u = u0 through the line, facing out, is the same cylinder
    // the helix is on, so its uv line is the face's pcurve as it stands.
    let plane = crate::Plane::new(Frame::new(world(&f, case.0, 0.0, 0.0), *f.x(), *f.y()).unwrap());
    let crate::Image::Exact { surface, .. } = map.image(&Surface::Plane(plane), f.origin()) else {
        panic!("plane u = u0 bends to a cylinder");
    };
    assert_eq!(surface, Surface::Cylinder(fwd.cylinder));
}

#[test]
fn other_lines_and_broken_spans_are_refused_by_name() {
    let f = skew();
    let d = 5.0;
    let bend = Bend::new(f, Length::from_mm(d)).unwrap();
    let fw = Sense::Forward;
    let over = span(-1.0, 1.0);
    // Along the axis, round it, and with a radial part: other rules or no rule.
    for line in [
        slanted(&f, 5.0, 0.0, 0.0, 0.0, 1.0),
        slanted(&f, 5.0, 0.0, 0.0, 1.0, 0.0),
        Line::new(world(&f, 5.0, 0.0, 0.0), *f.x() + *f.y() + *f.z()).unwrap(),
    ] {
        assert_eq!(bend.helix_image(&line, over, fw), Ok(None));
    }
    // On or across the axis.
    let on_axis = slanted(&f, 0.0, 0.0, 0.0, 1.0, 1.0);
    assert_eq!(
        bend.helix_image(&on_axis, over, fw),
        Err(CurveNot::MeetsAxis)
    );
    let behind = slanted(&f, -2.0, 0.0, 0.0, 1.0, 1.0);
    assert_eq!(
        bend.helix_image(&behind, over, fw),
        Err(CurveNot::MeetsAxis)
    );
    // Past half a turn either way.
    let long = slanted(&f, 5.0, 0.0, 0.0, 1.0, 1.0);
    assert_eq!(
        bend.helix_image(&long, span(-1.0, PI * d + 0.01), fw),
        Err(CurveNot::OutsideDomain)
    );
    assert!(
        bend.helix_image(&long, span(-1.0, PI * d - 0.01), fw)
            .unwrap()
            .is_some()
    );
}

#[test]
fn the_certified_fit_holds_its_bound_against_the_exact_helix() {
    let f = skew();
    let d = 5.0;
    let bend = Bend::new(f, Length::from_mm(d)).unwrap();
    let map = VolumeMap::Bend(bend);
    let case = (5.0, 0.0, 0.0, 1.0, 1.0);
    let line = slanted(&f, case.0, case.1, case.2, case.3, case.4);
    let over = span(-3.0, 3.0);
    let h = bend
        .helix_image(&line, over, Sense::Forward)
        .unwrap()
        .unwrap();
    let mut budget = Budget::unlimited();
    let img = map
        .image_curve(&Curve::Line(line), over, 1e-6, &mut budget, &Stop::new())
        .unwrap();
    let CurveImage::Fitted(fit) = img else {
        panic!("a slanted line in a plane u = u0 has no free-curve rule");
    };
    assert!(fit.bound <= 1e-6);
    for i in 0..=400 {
        let s = -3.0 + 6.0 * f64::from(i) / 400.0;
        assert!(dist(fit.curve.point(s), h.at_source(s)) <= fit.bound * (1.0 + 1e-9) + 1e-14);
    }
}
