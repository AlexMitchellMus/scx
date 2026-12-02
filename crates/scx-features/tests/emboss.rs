// Written for solidcorex. Apache-2.0.
//! The emboss (`scx_features::emboss`, research 88 PT38) against closed-form volumes: a
//! raised and a sunk rectangle on a block's top, a rectangle on a cylinder's wall (the
//! prism's strip between the wall and the raised radius), and the pin's refusals typed.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines,
    clippy::float_cmp,
    clippy::disallowed_methods
)]

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_features::emboss::{
    DEPTH, Emboss, EmbossCause, emboss, emboss_anchor, emboss_cylinder_exact,
};
use scx_features::{FeatureError, Stage};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made::{block, cylinder};

fn doc() -> Document {
    Document::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        p(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn rect(w: f64, h: f64) -> Region {
    let (a, b) = (0.5 * w, 0.5 * h);
    let c = [(-a, -b), (a, -b), (a, b), (-a, b)];
    let segs = (0..4)
        .map(|i| {
            Segment::line(
                Point2::new(c[i].0, c[i].1),
                Point2::new(c[(i + 1) % 4].0, c[(i + 1) % 4].1),
            )
        })
        .collect();
    Region::new(segs, Vec::new(), doc().resolution()).unwrap()
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

fn near(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} against {b} (tolerance {tol})");
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = doc();
    let settings = Settings::default();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// A 40 x 30 x 10 block and its top face.
fn slab() -> (Brep, FaceId) {
    let m = block(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        [40.0, 30.0, 10.0].map(Length::from_mm),
        &doc(),
    )
    .unwrap();
    (m.body, m.faces.top)
}

fn cause<T: core::fmt::Debug>(r: Result<T, FeatureError<EmbossCause>>) -> EmbossCause {
    match r.unwrap_err() {
        FeatureError::Op { cause, .. } => cause,
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_raised_rectangle_adds_its_prism_over_the_face() {
    let (body, top) = slab();
    let r = rect(6.0, 4.0);
    // the sketch lies above the face: the prism reaches down onto it
    for z in [10.0, 25.0] {
        let e = Emboss {
            regions: std::slice::from_ref(&r),
            plane: frame([20.0, 15.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            face: top,
            at: p(20.0, 15.0, 10.0),
            depth: 2.0,
        };
        let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
        near(
            volume(out.body.body()),
            40.0 * 30.0 * 10.0 + 6.0 * 4.0 * 2.0,
            1e-7,
        );
    }
}

#[test]
fn a_sunk_rectangle_removes_its_prism_from_the_face() {
    let (body, top) = slab();
    let r = rect(6.0, 4.0);
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        face: top,
        at: p(20.0, 15.0, 10.0),
        depth: -3.0,
    };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    near(
        volume(out.body.body()),
        40.0 * 30.0 * 10.0 - 6.0 * 4.0 * 3.0,
        1e-7,
    );
}

#[test]
fn two_profiles_are_applied_together() {
    let (body, top) = slab();
    let at = |cx: f64, w: f64, h: f64| {
        let (a, b) = (0.5 * w, 0.5 * h);
        let c = [(cx - a, -b), (cx + a, -b), (cx + a, b), (cx - a, b)];
        let segs = (0..4)
            .map(|i| {
                Segment::line(
                    Point2::new(c[i].0, c[i].1),
                    Point2::new(c[(i + 1) % 4].0, c[(i + 1) % 4].1),
                )
            })
            .collect();
        Region::new(segs, Vec::new(), doc().resolution()).unwrap()
    };
    let regions = [at(-8.0, 6.0, 4.0), at(8.0, 5.0, 5.0)];
    let e = Emboss {
        regions: &regions,
        plane: frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        face: top,
        at: p(20.0, 15.0, 10.0),
        depth: 1.0,
    };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    near(volume(out.body.body()), 12_000.0 + 24.0 + 25.0, 1e-7);
    // one of them off the face names it
    let off = [at(-8.0, 6.0, 4.0), at(40.0, 5.0, 5.0)];
    let e = Emboss { regions: &off, ..e };
    assert_eq!(
        cause(with_cx(|cx| emboss(&body, &e, cx))),
        EmbossCause::NotFitting { profiles: vec![2] }
    );
}

/// The area of the annular strip `|y| <= w` between circles of radii `r1 < r2` (on one side).
fn strip(r1: f64, r2: f64, w: f64) -> f64 {
    let f = |r: f64| w * (r * r - w * w).sqrt() + r * r * (w / r).asin();
    f(r2) - f(r1)
}

#[test]
fn a_rectangle_on_a_cylinder_wall_is_the_prism_between_the_wall_and_the_raised_radius() {
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap();
    let body = m.body;
    let r = rect(2.0, 3.0);
    // tangent plane at x = 10: its x runs round the wall (+y), its y along the axis
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([10.0, 0.0, 10.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        face: m.faces.wall,
        at: p(10.0, 0.0, 10.0),
        depth: 1.0,
    };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    let base = std::f64::consts::PI * 100.0 * 20.0;
    // the straight prism of width 2 through the ring, 3 high, outside the wall
    near(
        volume(out.body.body()),
        base + 3.0 * strip(10.0, 11.0, 1.0),
        1e-6,
    );
    // sunk by the same depth removes the strip between radii 9 and 10
    let e = Emboss { depth: -1.0, ..e };
    let out = with_cx(|cx| emboss(&body, &e, cx)).unwrap();
    near(
        volume(out.body.body()),
        base - 3.0 * strip(9.0, 10.0, 1.0),
        1e-6,
    );
}

#[test]
fn profiles_that_miss_the_face_are_named() {
    let (body, top) = slab();
    let r = rect(6.0, 4.0);
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([100.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        face: top,
        at: p(20.0, 15.0, 10.0),
        depth: 2.0,
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&body, &e, cx))),
        EmbossCause::NotFitting { profiles: vec![1] }
    );
    // and a rectangle beyond the end of a cylinder's wall
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap();
    let e = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([10.0, 0.0, 19.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        face: m.faces.wall,
        at: p(10.0, 0.0, 10.0),
        depth: 1.0,
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&m.body, &e, cx))),
        EmbossCause::NotFitting { profiles: vec![1] }
    );
}

#[test]
fn bad_parameters_are_refused_by_cause() {
    let (body, top) = slab();
    let r = rect(6.0, 4.0);
    let base = Emboss {
        regions: std::slice::from_ref(&r),
        plane: frame([20.0, 15.0, 10.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        face: top,
        at: p(20.0, 15.0, 10.0),
        depth: 2.0,
    };
    for depth in [0.0, f64::NAN, 1e-9, 2e6] {
        assert!(!DEPTH.contains(&depth.abs()) || depth.is_nan());
        let e = Emboss { depth, ..base };
        assert_eq!(
            cause(with_cx(|cx| emboss(&body, &e, cx))),
            EmbossCause::Params
        );
    }
    let none = Emboss {
        regions: &[],
        ..base
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&body, &none, cx))),
        EmbossCause::Params
    );
    let far = Emboss {
        at: p(f64::NAN, 0.0, 0.0),
        ..base
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&body, &far, cx))),
        EmbossCause::Frame
    );
    // a wall deeper than its radius
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap();
    let deep = Emboss {
        face: m.faces.wall,
        depth: 9.9,
        ..base
    };
    assert_eq!(
        cause(with_cx(|cx| emboss(&m.body, &deep, cx))),
        EmbossCause::DepthPastRadius
    );
    assert!(matches!(
        emboss_cylinder_exact(&body, &base).unwrap_err(),
        FeatureError::Op { step, cause: EmbossCause::ExactWrap } if step.stage == Stage::Make
    ));
}

#[test]
fn a_pick_is_put_on_its_surface() {
    let (body, top) = slab();
    let q = emboss_anchor(&body, top, p(20.0, 15.0, 10.0004)).unwrap();
    near(q.z, 10.0, 1e-12);
    assert!(matches!(
        emboss_anchor(&body, top, p(20.0, 15.0, 11.0)),
        Err(FeatureError::Op {
            cause: EmbossCause::Pick,
            ..
        })
    ));
    let m = cylinder(
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(10.0),
        Length::from_mm(20.0),
        &doc(),
    )
    .unwrap();
    let q = emboss_anchor(&m.body, m.faces.wall, p(10.02, 0.0, 5.0)).unwrap();
    near(q.x, 10.0, 1e-12);
    assert!(emboss_anchor(&m.body, m.faces.wall, p(0.0, 0.0, 5.0)).is_err());
}
