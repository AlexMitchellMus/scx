// Written for solidcorex. Apache-2.0.
//! The reading of the strip left, and the last check of what is built with one.
#![allow(clippy::unwrap_used)]
use super::super::{Brep, FaceId, Motion, OffsetError, Surface, as_faces, hair_clear};
use super::{Reach, read};
use scx_blend::{BlendAsk, Size};
use scx_brep::{
    Document, Face,
    op::{Cx, PlainCx},
};
use scx_num::{
    budget::Budget,
    frame::Frame,
    math::Affine,
    units::Length,
    vector2d::Point2,
    vector3d::{Point3, Vec3},
};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use std::collections::BTreeSet;

const MM: fn(f64) -> Length = Length::from_mm;

fn frame(at: Point3) -> Frame {
    Frame::new(at, Vec3::Z, Vec3::X).unwrap()
}

/// The upper edge of `b` at y = -10, z = 10 rounded by `r`, then the whole moved out by `k` along Y.
fn rounded(b: &Brep, r: f64, k: f64, cx: &mut Cx<'_>) -> Brep {
    let on = |p: Point3| (p.y + 10.).abs() < 1e-8 && (p.z - 10.).abs() < 1e-8;
    let e = b
        .edges()
        .find(|e| on(e.start().point()) && on(e.end().point()));
    let ask = BlendAsk {
        edges: vec![e.unwrap().id()],
        size: Size::Radius(MM(r)),
        section: Section::Circle,
    };
    let b = scx_blend::blend(b, &[ask], cx).unwrap().done.body;
    let mut out = b.edit();
    out.transform(&Affine::translation(Vec3::Y * k), cx.doc)
        .unwrap();
    out.finish(cx.doc).unwrap().0
}

fn cube(cx: &mut Cx<'_>) -> Brep {
    let at = frame(Point3::new(-10., -10., -10.));
    scx_make::block(&at, [MM(20.); 3], cx).unwrap().body
}

/// The lid, the round and the wall of a [`rounded`] body.
fn parts(b: &Brep, k: f64) -> [FaceId; 3] {
    let flat = |f: Face<'_>, at: f64, of: fn(Vec3) -> f64| {
        let Surface::Plane(p) = f.surface() else {
            return false;
        };
        let to = of(p.frame().origin().to_vec());
        of(p.frame().z().as_vec()).abs() > 0.99 && (to - at).abs() < 1e-5
    };
    let one = |is: &dyn Fn(Face<'_>) -> bool| b.faces().find(|&f| is(f)).unwrap().id();
    [
        one(&|f| flat(f, 10., |v| v.z)),
        one(&|f| matches!(f.surface(), Surface::Cylinder(_))),
        one(&|f| flat(f, k - 10., |v| v.y)),
    ]
}

fn surfaces(b: &Brep, faces: [FaceId; 2], by: Motion) -> [(FaceId, Surface); 2] {
    let map = by.rigid().unwrap();
    faces.map(|f| {
        let to = b.face(f).unwrap().surface().transformed(&map);
        (f, to.unwrap().0)
    })
}

#[derive(Debug, PartialEq)]
enum Says {
    Trim,
    Spent,
    Untold,
}

fn says(b: &Brep, k: f64, by: Motion, told: bool) -> Says {
    let [lid, round, wall] = parts(b, k);
    let with = surfaces(b, [lid, round], by);
    let Surface::Cylinder(c) = &with[1].1 else {
        unreachable!()
    };
    let supports = BTreeSet::from([lid, wall]);
    match read(b, round, &supports, c, (&with, told.then_some(by))).unwrap() {
        Reach::Trim(_) => Says::Trim,
        Reach::Spent(..) => Says::Spent,
        Reach::Untold => Says::Untold,
    }
}

#[test]
fn a_motion_is_read_as_it_was_given_however_far_out() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = cube(cx);
    let far = [0., 1e5, 33_554_532., 4_294_967_396., 8_589_934_692.];
    for k in far {
        let b = rounded(&b, 2., k, cx);
        for (left, stays) in [
            (9.9e-6, false),
            (1e-5, true),
            (1.001e-5, true),
            (1.06e-5, true),
        ] {
            let shift = Vec3::new(0., left - 2., 0.5);
            let near = Motion::TurnThenShift {
                point: Point3::new(0., k - 8., 10.),
                axis: Vec3::X.normalized().unwrap(),
                angle: 0.,
                shift,
            };
            let want = if stays { Says::Trim } else { Says::Spent };
            for by in [Motion::Translate(shift), near] {
                assert_eq!(says(&b, k, by, true), want, "{k} {left} {by:?}");
            }
            // As surfaces the same is what was stored: a coordinate step out there is 1e-6 and 2e-6,
            // and 10 or 5 of them are 9.54e-6.
            let stored = stays && (k < 1e9 || left > 1.05e-5);
            let want = if stored { Says::Trim } else { Says::Spent };
            assert_eq!(
                says(&b, k, Motion::Translate(shift), false),
                want,
                "{k} {left}"
            );
        }
    }
}

/// A turn about a point so far off that the motion is not known to the resolution takes no round away and
/// leaves none the surfaces do not have.
#[test]
fn a_turn_about_a_point_far_off_is_not_told() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let b = cube(cx);
    let b = rounded(&b, 2., 0., cx);
    let by = |left: f64| Motion::TurnThenShift {
        point: Point3::new(0., 1e12, 10.),
        axis: Vec3::X.normalized().unwrap(),
        angle: 0.,
        shift: Vec3::new(0., left - 2., 0.5),
    };
    assert_eq!(says(&b, 0., by(1.), true), Says::Trim);
    assert_eq!(says(&b, 0., by(5e-6), true), Says::Untold);
    assert_eq!(says(&b, 0., by(-1.), true), Says::Spent);
}

/// The last check of the body that `by` makes of `b`, by the grant, and what a full one takes of it.
fn last(
    b: &Brep,
    k: f64,
    by: Motion,
    cx: &mut Cx<'_>,
) -> (impl Fn(u64) -> Result<(), OffsetError>, u64) {
    let [lid, round, _] = parts(b, k);
    let with = surfaces(b, [lid, round], by);
    let request = super::super::Request::Supports(&with);
    let made = as_faces(b, &[lid, round], request, &mut Vec::new(), cx).unwrap();
    let ask = move |grant| {
        let doc = Document::default();
        let (mut pc, mut budget) = (PlainCx::new(), Budget::new(grant));
        hair_clear(round, &[lid, round], &made, &mut budget, &mut pc.cx(&doc))
            .map(|()| budget.used())
    };
    let whole = ask(u64::MAX).unwrap_or(0);
    (move |grant| ask(grant).map(drop), whole)
}

#[test]
fn a_last_check_short_of_its_grant_gives_no_body() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    // The wall at y = 0, where a strip is stored to its last digits.
    let b = cube(cx);
    let b = rounded(&b, 5., 10., cx);
    // A strip of 2e-5 all along stands. A wedge from 1e-5 at one end to nothing 0.01 on lies on
    // its own other edge.
    let turn = 0.001_f64;
    let wedge = Motion::TurnThenShift {
        point: Point3::new(0., 5., 10.),
        axis: Vec3::Z.normalized().unwrap(),
        angle: turn,
        shift: Vec3::new(0., 1e-5 - 10. * scx_num::fmath::tan(turn) - 5., 0.),
    };
    let strip = Motion::Translate(Vec3::new(0., 2e-5 - 5., 0.));
    for (by, stands) in [(strip, true), (wedge, false)] {
        let (ask, _) = last(&b, 10., by, cx);
        let full = ask(u64::MAX);
        assert_eq!(full.is_ok(), stands, "{full:?}");
        assert!(!matches!(full, Err(OffsetError::Exhausted)));
        let mut told = None;
        let grants = (0..4000).chain((12..40).map(|p| 1 << p));
        for grant in grants {
            match ask(grant) {
                Err(OffsetError::Exhausted) => {}
                other => {
                    assert_eq!(other.is_ok(), stands, "{grant} {other:?}");
                    told = told.or(Some(grant));
                }
            }
        }
        // Short grants are said to be short.
        assert!(told.unwrap() > 0);
    }
}

#[test]
fn a_last_check_pays_for_the_faces_beside_the_round_alone() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    // A plate with square holes in a row along Y: four edges a hole on the lid, all of one range of x.
    let mut work = |n: u32| {
        let square = |x: f64, y: f64, a: f64, b: f64| {
            let p = [(x, y), (x + a, y), (x + a, y + b), (x, y + b)];
            let at = |i: usize| Point2::new(p[i % 4].0, p[i % 4].1);
            (0..4)
                .map(|i| Segment::line(at(i), at(i + 1)))
                .collect::<Vec<_>>()
        };
        let holes = (0..n).map(|i| square(-1., -6. + 0.1 * f64::from(i), 2., 0.05));
        let region = Region::new(
            square(-10., -10., 20., 20.),
            holes.collect(),
            cx.doc.resolution(),
        );
        let span = scx_make::Span::new(MM(-10.), MM(10.));
        let b = scx_make::extrude(&region.unwrap(), &frame(Point3::ORIGIN), span, cx).unwrap();
        let b = rounded(&b.body, 2., 0., cx);
        last(&b, 0., Motion::Translate(Vec3::new(0., 2e-5 - 2., 0.5)), cx).1
    };
    let [plain, some, more] = [0, 40, 80].map(&mut work);
    assert!(plain > 0);
    // Twice the holes, twice the work past the plain plate's: no pairs among edges of the holes.
    assert!(more - plain <= 2 * (some - plain) + 16);
}
