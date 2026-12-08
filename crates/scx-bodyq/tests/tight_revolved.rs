// Written for solidcorex. Apache-2.0.
//! `tight_box` of faces on revolutions and screw sweeps about a world axis (PF1689): the
//! sides come from the generator in closed form, judged against the exact extremes of the
//! turned profile; a face that holds the generator's farthest point searches no cell of its
//! own, and one that does not (half a turn, a skew generator) is still boxed to the truth.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_bodyq::{TightBox, tight_body_boxes, tight_box_charged, tight_boxes};
use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Entity};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_surface::{Procedural, Revolution, Screw, Surface, Sweep};

fn pt(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn v3(p: [f64; 3]) -> Vec3 {
    Vec3::new(p[0], p[1], p[2])
}

/// One face on the revolution of `g` over `range` about the line through `origin` along
/// `axis`, over the turn `u0..u1` (whole turns `0..1`) and the generator's whole range.
fn revolved_sheet(
    g: &Curve,
    range: (f64, f64),
    origin: [f64; 3],
    axis: [f64; 3],
    u: (f64, f64),
) -> Brep {
    let r = Revolution::new(
        g,
        Extent1d::new(range.0, range.1).unwrap(),
        pt(origin),
        v3(axis),
    )
    .unwrap();
    let v = r.range();
    let s = Surface::Procedural(Arc::new(Procedural::new(r).unwrap()));
    let over = Extent2d::from_bounds(u.0, v.min(), u.1, v.max()).unwrap();
    let net = s.to_nurbs(&over).unwrap();
    iso_sheet(
        &s,
        &net,
        box_loops(&over).unwrap(),
        true,
        Document::default(),
    )
    .unwrap()
    .0
}

fn corners(b: &Extent3d) -> [f64; 6] {
    let (l, h) = (b.min(), b.max());
    [l.x, l.y, l.z, h.x, h.y, h.z]
}

fn zone(body: &Brep) -> f64 {
    body.resolution().zone().mm()
}

/// The body's tight boxes and its faces' own work: the work of boxing the body less that of
/// boxing its edges alone (each on a fresh scratch).
fn boxes_and_face_work(body: &Brep) -> (TightBox, u64) {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let got = {
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        tight_body_boxes(body, &mut cx).unwrap()
    };
    let work = |es: Vec<Entity>| {
        let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
        for e in es {
            tight_box_charged(body, e, &mut scratch, &mut budget, &stop).unwrap();
        }
        budget.used()
    };
    let faces = work(body.faces().map(|f| Entity::Face(f.id())).collect());
    let edges = work(body.edges().map(|e| Entity::Edge(e.id())).collect());
    (got, faces - edges)
}

/// `got.outer` holds `truth` and passes it by at most `slack` on every side; `got.inner` is
/// within `truth` (up to rounding) and short of it by at most `inner_slack`.
fn assert_box(what: &str, got: &TightBox, truth: [f64; 6], slack: f64, inner_slack: f64) {
    let (o, i) = (corners(&got.outer), corners(&got.inner));
    for k in 0..6 {
        let (past, short) = if k < 3 {
            (truth[k] - o[k], i[k] - truth[k])
        } else {
            (o[k] - truth[k], truth[k] - i[k])
        };
        assert!(
            (-1e-12..=slack).contains(&past),
            "{what}: outer side {k} is {} against the true {} ({past:e}, slack {slack:e})",
            o[k],
            truth[k]
        );
        let round = 1e-12 * (1.0 + truth[k].abs());
        assert!(
            short >= -round && short <= inner_slack,
            "{what}: inner side {k} is {} against the true {} ({short:e})",
            i[k],
            truth[k]
        );
    }
}

/// The barrel's generator: the arc of radius 25 about `(-10, 0, 15)` in the plane `y = 0`
/// from `(10, 0, 0)` to `(10, 0, 30)`, as `probe` revolves it in mass-perf4.
fn barrel_arc(c: [f64; 3], normal: [f64; 3], x: [f64; 3]) -> (Curve, (f64, f64)) {
    let f = Frame::new(pt(c), v3(normal), v3(x)).unwrap();
    let a = fmath::atan2(15.0, 20.0);
    let circle = Circle::new(f, Length::from_mm(25.0), Sense::Forward).unwrap();
    (Curve::Circle(circle), (-a, a))
}

/// A whole barrel about z: the largest distance from the axis, 15 at mid-height, is reached
/// inside the face on all four sides across the axis, and the heights are the boundary's.
/// The face adds no cell to its edges' work.
#[test]
fn a_barrel_about_z_is_boxed_in_closed_form() {
    let (g, range) = barrel_arc([-10.0, 0.0, 15.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let body = revolved_sheet(&g, range, [0.0; 3], [0.0, 0.0, 1.0], (0.0, 1.0));
    let (got, work) = boxes_and_face_work(&body);
    let truth = [-15.0, -15.0, 0.0, 15.0, 15.0, 30.0];
    let tol = 1e-3 * zone(&body);
    assert_box("barrel z", &got, truth, zone(&body) + 1e-9, tol);
    assert_eq!(work, 0, "the face searches no cell");
}

/// The same barrel about the line through `(1, 2, 3)` along `-y`, its generator in the plane
/// `z = 3`: the axis's sense and an origin off the world's do not change the closed form.
#[test]
fn a_barrel_about_minus_y_off_the_origin_is_boxed_in_closed_form() {
    let (g, range) = barrel_arc([-9.0, 17.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let body = revolved_sheet(&g, range, [1.0, 2.0, 3.0], [0.0, -1.0, 0.0], (0.0, 1.0));
    let (got, work) = boxes_and_face_work(&body);
    let truth = [-14.0, 2.0, -12.0, 16.0, 32.0, 18.0];
    let tol = 1e-3 * zone(&body);
    assert_box("barrel -y", &got, truth, zone(&body) + 1e-9, tol);
    assert_eq!(work, 0, "the face searches no cell");
}

/// The cubic `(10, 0, 0), (14, 0, 5), (14, 0, 10), (10, 0, 15)` (symmetric: its largest
/// distance from z is 13 at its middle) over half a turn about z: `+y` is reached inside at
/// the quarter turn, `+x` and `-x` are the boundary's generator lines, and `-y` lies outside
/// the turn (the search, capped by the closed form, finds the boundary's 0).
#[test]
fn a_half_turn_of_a_cubic_is_boxed_to_its_turn() {
    let g = Curve::Nurbs(Arc::new(
        NurbsCurve::<3>::new(
            KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![
                [10.0, 0.0, 0.0],
                [14.0, 0.0, 5.0],
                [14.0, 0.0, 10.0],
                [10.0, 0.0, 15.0],
            ],
            None,
        )
        .unwrap(),
    ));
    let body = revolved_sheet(&g, (0.0, 1.0), [0.0; 3], [0.0, 0.0, 1.0], (0.0, 0.5));
    let got = boxes(&body);
    let truth = [-13.0, 0.0, 0.0, 13.0, 13.0, 15.0];
    let tol = 1e-3 * zone(&body);
    assert_box("half cubic", &got, truth, zone(&body) + 1e-9, tol);
}

/// A skew line generator `(6, 0, 0)` to `(0, 6, 10)` about z (a hyperboloid's band): its
/// largest `|x|` and `|y|` are at opposite ends, so the closed form's `hypot` (8.49) is not
/// reached and the face is searched under it; the truth is the end circles' radius 6.
#[test]
fn a_skew_generator_falls_back_to_the_search() {
    let g = Curve::Line(Line::through(pt([6.0, 0.0, 0.0]), pt([0.0, 6.0, 10.0])).unwrap());
    let body = revolved_sheet(&g, (0.0, 1.0), [0.0; 3], [0.0, 0.0, 1.0], (0.0, 1.0));
    let got = boxes(&body);
    let truth = [-6.0, -6.0, 0.0, 6.0, 6.0, 10.0];
    let tol = 1e-3 * zone(&body);
    assert_box("skew line", &got, truth, zone(&body) + 1e-9, tol);
}

fn boxes(body: &Brep) -> TightBox {
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let f = body.faces().next().unwrap();
    tight_boxes(body, Entity::Face(f.id()), &mut cx).unwrap()
}

/// One face on the screw sweep of `g` over `range` about the line through `origin` along
/// `axis`, of `pitch` per turn, over the turn `turn` (radians), no radial law.
fn screwed_sheet(
    g: &Curve,
    range: (f64, f64),
    origin: [f64; 3],
    axis: [f64; 3],
    pitch: f64,
    turn: (f64, f64),
) -> Brep {
    let doc = Document::default();
    let m = Screw::new(
        pt(origin),
        v3(axis),
        pitch,
        Extent1d::new(turn.0, turn.1).unwrap(),
        None,
        doc.resolution(),
    )
    .unwrap();
    let sw = Sweep::new(g, Extent1d::new(range.0, range.1).unwrap(), m).unwrap();
    let v = sw.range();
    let p = Procedural::new(sw).unwrap();
    let over = Extent2d::from_bounds(turn.0, v.min(), turn.1, v.max()).unwrap();
    // The screw's own net (within its bound of the definition: no exact NURBS image).
    let net = p.net_over(&over).unwrap().0.clone();
    let s = Surface::Procedural(Arc::new(p));
    iso_sheet(&s, &net, box_loops(&over).unwrap(), true, doc)
        .unwrap()
        .0
}

/// A coil: the circle of radius 2 about `(20, 0, 0)` in `y = 0` screwed three turns about z
/// at pitch 8. Its farthest points from the axis (22) are reached inside on the four sides
/// across the axis; its heights are its end circles' (`-2` at the start, `24 + 2` at the
/// end). The face adds no cell to its edges' work.
#[test]
fn a_coil_about_z_is_boxed_in_closed_form() {
    let f = Frame::new(
        pt([20.0, 0.0, 0.0]),
        v3([0.0, -1.0, 0.0]),
        v3([1.0, 0.0, 0.0]),
    )
    .unwrap();
    let g = Curve::Circle(Circle::new(f, Length::from_mm(2.0), Sense::Forward).unwrap());
    let body = screwed_sheet(
        &g,
        (0.0, TAU),
        [0.0; 3],
        [0.0, 0.0, 1.0],
        8.0,
        (0.0, 3.0 * TAU),
    );
    let (got, work) = boxes_and_face_work(&body);
    let truth = [-22.0, -22.0, -2.0, 22.0, 22.0, 26.0];
    let tol = 1e-3 * zone(&body);
    assert_box("coil", &got, truth, zone(&body) + 1e-9, tol);
    assert_eq!(work, 0, "the face searches no cell");
}

/// A helical strip: the segment `(11, 2, 0)` to `(11, 2, 3)` screwed a turn and a half about
/// the line through `(1, 2, 0)` along `-z` at pitch 4, so it sinks 6 as it turns: radius 10
/// reached on all four sides across the axis, heights `-6` to `3`.
#[test]
fn a_strip_screwed_down_minus_z_is_boxed_in_closed_form() {
    let g = Curve::Line(Line::through(pt([11.0, 2.0, 0.0]), pt([11.0, 2.0, 3.0])).unwrap());
    let body = screwed_sheet(
        &g,
        (0.0, 1.0),
        [1.0, 2.0, 0.0],
        [0.0, 0.0, -1.0],
        4.0,
        (0.0, 3.0 * PI),
    );
    let (got, work) = boxes_and_face_work(&body);
    let truth = [-9.0, -8.0, -6.0, 11.0, 12.0, 3.0];
    let tol = 1e-3 * zone(&body);
    assert_box("strip", &got, truth, zone(&body) + 1e-9, tol);
    assert_eq!(work, 0, "the face searches no cell");
}

/// A quarter turn of the same strip about z through the origin from `(10, 0, 0)`: `+x` is
/// the start line's, `+y` the end line's, `-x` and `-y` the axis side's (the generator's
/// farthest point turned there lies outside the turn: searched, capped by the closed form).
#[test]
fn a_quarter_turn_screw_is_boxed_to_its_turn() {
    let g = Curve::Line(Line::through(pt([10.0, 0.0, 0.0]), pt([10.0, 0.0, 3.0])).unwrap());
    let body = screwed_sheet(
        &g,
        (0.0, 1.0),
        [0.0; 3],
        [0.0, 0.0, 1.0],
        4.0,
        (0.0, 0.5 * PI),
    );
    let got = boxes(&body);
    let truth = [0.0, 0.0, 0.0, 10.0, 10.0, 4.0];
    let tol = 1e-3 * zone(&body);
    assert_box("quarter screw", &got, truth, zone(&body) + 1e-9, tol);
}
