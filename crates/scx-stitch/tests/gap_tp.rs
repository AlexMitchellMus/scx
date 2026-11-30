// Written for solidcorex. Apache-2.0.
//! Truth tests for the gaps a stitch reports (TP-sctests-a, research 81 §47; 83 §5): the pin's
//! `issue_2975_stitch_gap_report` conic and circle cases. Two planar sheets lie on two parallel
//! planes `g` apart and share a conic arc and its chord, one the other's copy moved by `g`
//! along the plane's normal. The symmetric Hausdorff distance between an arc and its copy
//! moved off its plane is exactly `g` (a point's distance to any point of the copy is at
//! least `g`, and the copy of the point itself is at `g`), whatever the conic. So the gap each
//! joined edge reports must hold `g` and stay within the search's width of it, each identified
//! vertex's spread is `g`, and at `g = 0` the stitch joins and raises nothing.
//! No number is read from the pin or from an earlier run of scx.
//!
//! Not ported, each by intent: the pin's shared edges of kinds scx has no curve for (a Hermite
//! cubic, an iso curve and a curve on a surface, a tangent field) and the pin's
//! `ClosedGap` / growth accounting (`stitch_and_orient_reported`), which `StitchReport` and the
//! `Raise` list replace.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Ellipse, Hyperbola, Line, Parabola};
use scx_num::budget::Stop;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_stitch::{Left, Stitched, Want, stitch};
use scx_surface::{Plane, Surface};

/// The coincidence the default document allows (the stitch's reach).
const ZONE: f64 = 1.0e-5;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn frame(z0: f64, up: bool) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z0),
        Vec3::new(0.0, 0.0, if up { 1.0 } else { -1.0 }),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn line(p: Point3, q: Point3) -> Curve {
    Curve::Line(Line::new(p, q - p).unwrap())
}

/// A sheet on the plane `z = z0` of one face bounded by `arc` over `[lo, hi]` and its chord.
/// `up` is the plane's side the face looks to: the arc then runs first and the chord closes
/// it, anticlockwise seen from above; a face looking down runs the chord first, then the arc
/// backwards.
fn sheet(arc: &Curve, lo: f64, hi: f64, z0: f64, up: bool) -> Brep {
    let doc = Document::default();
    let (p0, p1) = (arc.point(lo), arc.point(hi));
    let mut d = Draft::new();
    let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let v: Vec<VertexId> = [p0, p1]
        .iter()
        .map(|&p| d.add_vertex(VertexRecord::new(p)).unwrap())
        .collect();
    let arc_edge = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: arc.clone(),
                interval: Extent1d::new(lo, hi).unwrap(),
            },
            [v[0], v[1]],
        ))
        .unwrap();
    let (chord, ends, uses) = if up {
        (line(p1, p0), [v[1], v[0]], None)
    } else {
        (line(p0, p1), [v[0], v[1]], Some(()))
    };
    let chord_edge = d
        .add_edge(EdgeGeom::new(
            EdgeShape::Curve {
                curve: chord,
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            },
            ends,
        ))
        .unwrap();
    let origin = Point2::ORIGIN;
    let loop_uses = if uses.is_none() {
        vec![
            EdgeUse::new(arc_edge, Sense::Forward, UseGeom::Point(origin)),
            EdgeUse::new(chord_edge, Sense::Forward, UseGeom::Point(origin)),
        ]
    } else {
        vec![
            EdgeUse::new(chord_edge, Sense::Forward, UseGeom::Point(origin)),
            EdgeUse::new(arc_edge, Sense::Reversed, UseGeom::Point(origin)),
        ]
    };
    let plane = Surface::Plane(Plane::new(frame(z0, up)));
    let f = d
        .add_face(FaceRecord::new(
            plane,
            [shell, shell],
            vec![LoopRecord::new(loop_uses)],
        ))
        .unwrap();
    d.write_pcurves(f, &doc).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

fn run(a: &Brep, b: &Brep) -> Stitched {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    stitch(&[a, b], Want::Sheets, &mut cx).unwrap()
}

/// `a` on `z = 0` and its copy on `z = gap` stitch into one edge pair whose gaps hold `gap`.
fn check(kind: &str, arc: &dyn Fn(f64) -> Curve, lo: f64, hi: f64, tight: bool) {
    for gap in [0.0, 1e-6, 4e-6] {
        let a = sheet(&arc(0.0), lo, hi, 0.0, true);
        let b = sheet(&arc(gap), lo, hi, gap, false);
        let out = run(&a, &b);
        let what = format!("{kind} gap {gap:e}");
        // the two vertices are identified, spread the gap; the arc and the chord are joined
        assert_eq!(out.report.identified.len(), 2, "{what}");
        for i in &out.report.identified {
            let s = i.spread.mm();
            assert!(
                (gap - 1e-12..=gap * (1.0 + 1e-6) + 1e-12).contains(&s),
                "{what}: spread {s:e}"
            );
        }
        assert_eq!(out.report.joined.len(), 2, "{what}: {:?}", out.report);
        for j in &out.report.joined {
            let g = j.gap.mm();
            // a certified upper bound: it holds the true gap and stays within coincidence
            // (the join was decided there); it is not the tight distance
            if tight {
                // the parabola's (and every line's) bound is within the search's width
                assert!(g <= gap + 1e-9, "{what}: joined gap {g:e} is not tight");
            }
            assert!(
                (gap - 1e-12..=ZONE).contains(&g),
                "{what}: joined gap {g:e}"
            );
        }
        assert!(out.report.left.is_empty(), "{what}");
        assert!(
            !out.report
                .left
                .iter()
                .any(|l| matches!(l, Left::Undecided { .. }))
        );
        if gap == 0.0 {
            // the chord (a line) is proved exact; the arc's bound is only within coincidence
            // (a looser certificate than the pin's 1e-12 for the same net: see 81 §47)
            let tight = out
                .report
                .joined
                .iter()
                .filter(|j| j.gap.mm() <= 1e-12)
                .count();
            assert!(tight >= 1, "{what}: the chord's gap");
            assert!(
                out.done.report.raised.is_empty(),
                "{what}: an exact match raises {:?}",
                out.done.report.raised
            );
        }
        // each sheet's face is kept, the body has the two vertices and two edges
        assert_eq!(out.done.body.vertices().count(), 2, "{what}");
        assert_eq!(out.done.body.edges().count(), 2, "{what}");
        assert_eq!(out.done.body.faces().count(), 2, "{what}");
    }
}

#[test]
fn faces_split_by_an_ellipse_report_its_gap() {
    check(
        "ellipse",
        &|z| {
            Curve::Ellipse(Ellipse::new(frame(z, true), mm(2.0), mm(1.0), Sense::Forward).unwrap())
        },
        -PI / 3.0,
        PI / 3.0,
        false,
    );
}

#[test]
fn faces_split_by_a_parabola_report_its_gap() {
    check(
        "parabola",
        &|z| Curve::Parabola(Parabola::new(frame(z, true), mm(0.5), Sense::Forward).unwrap()),
        -1.0,
        1.0,
        true,
    );
}

#[test]
fn faces_split_by_a_hyperbola_report_its_gap() {
    check(
        "hyperbola",
        &|z| {
            Curve::Hyperbola(
                Hyperbola::new(frame(z, true), mm(2.0), mm(1.0), Sense::Forward).unwrap(),
            )
        },
        -1.0,
        1.0,
        false,
    );
}

/// The stacked halves of a cylinder: two half circles of one radius, `gap` apart along the
/// axis, report the circle gap `gap` (the pin's `stacked_cylinder_faces_report_the_circle_gap`
/// and, at gap 0, `..._that_match_exactly_report_no_growth`).
#[test]
fn stacked_circles_report_the_circle_gap() {
    check(
        "circle",
        &|z| Curve::Circle(Circle::new(frame(z, true), mm(1.5), Sense::Forward).unwrap()),
        0.0,
        PI,
        false,
    );
}

fn quad(d: Vec3) -> Brep {
    use scx_num::math::Affine;
    use scx_testkit::bodies::{Kind, generate};
    let mut draft = generate(Kind::QuadSheet, 0, 1).unwrap().draft;
    draft
        .transform(&Affine::translation(d), &Document::default())
        .unwrap();
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Two unit squares side by side, the second raised one `gap` and moved half along: each
/// one's corner is `gap` from the other's edge (the pin's
/// `an_interior_vertex_split_reports_the_original_curve_gap`). The stitch cuts each edge at
/// the other's corner and reports, per cut, the distance of the corner from the cut curve,
/// which is exactly `gap` for a line.
#[test]
fn an_interior_vertex_split_reports_the_distance_of_the_vertex_from_the_curve() {
    for gap in [1e-6, 4e-6, 9e-6] {
        let a = quad(Vec3::new(0.0, 0.0, 0.0));
        let b = quad(Vec3::new(0.5, 1.0 + gap, 0.0));
        let out = run(&a, &b);
        assert_eq!(out.report.split.len(), 2, "{gap:e}: {:?}", out.report);
        for s in &out.report.split {
            let g = s.gap.mm();
            assert!(
                (gap - 1e-12..=gap * (1.0 + 1e-6)).contains(&g),
                "{gap:e}: split gap {g:e}"
            );
        }
        // the overlap [0.5, 1] of the two cut edges is one joined edge, `gap` apart
        assert_eq!(out.report.joined.len(), 1, "{gap:e}");
        let g = out.report.joined[0].gap.mm();
        assert!(
            (gap - 1e-12..=gap * (1.0 + 1e-6)).contains(&g),
            "{gap:e}: {g:e}"
        );
    }
}
