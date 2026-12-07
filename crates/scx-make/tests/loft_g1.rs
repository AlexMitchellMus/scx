// Written for solidcorex. Apache-2.0.
// After solidcore at commit 303f928276: `solidcore-ops/tests/sweep.rs`
// (`planar_g1_circle_to_slot_keeps_the_original_caps`,
// `planar_g1_keeps_caps_when_their_supporting_planes_cross`).
// Changes: the pin sews each sheet with its sections' plane faces and checks the solid; here the
// sheet is checked as a sheet, its rims counted as the free edges the caps would close, and its
// faces' sources and sides asserted.
//! `loft::loft_sheet_planar_g1` (PF1636): the sheet through two closed planar sections tangent at
//! one end along the step between their centres.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::loft::{
    End, LoftError, LoftRefusal, Section, SectionCurve, SheetFace, loft_sheet_planar_g1,
};
use scx_make::{Made, MakeError};
use scx_num::domain::Clamp;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::Segment;
use scx_surface::Surface;

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn frame(origin: Point3, y: Vec3) -> Frame {
    Frame::toward_y(origin, Vec3::X.cross(y), y).unwrap()
}

fn level(y: f64, z: f64) -> Frame {
    frame(Point3::new(0.0, y, z), Vec3::Y)
}

fn circle(r: f64) -> Vec<Segment> {
    vec![Segment::circle(pt(0.0, 0.0), r, Sense::Forward)]
}

/// The slot of the pin's test: two lines and two half circles of radius 8 about (+-10, 0).
fn slot() -> Vec<Segment> {
    vec![
        Segment::line(pt(-10.0, -8.0), pt(10.0, -8.0)),
        Segment::arc(pt(10.0, 0.0), pt(10.0, -8.0), pt(10.0, 8.0), Sense::Forward),
        Segment::line(pt(10.0, 8.0), pt(-10.0, 8.0)),
        Segment::arc(
            pt(-10.0, 0.0),
            pt(-10.0, 8.0),
            pt(-10.0, -8.0),
            Sense::Forward,
        ),
    ]
}

fn rect(h: f64, w: f64) -> Vec<Segment> {
    let p = [pt(-h, -w), pt(h, -w), pt(h, w), pt(-h, w)];
    (0..4)
        .map(|i| Segment::line(p[i], p[(i + 1) % 4]))
        .collect()
}

fn g1(
    a: &Section,
    b: &Section,
    at: End,
    crown: f64,
    faced: bool,
) -> Result<Made<Vec<SheetFace>>, MakeError> {
    loft_sheet_planar_g1(
        a,
        b,
        at,
        crown,
        faced,
        &mut PlainCx::new().cx(&Document::default()),
    )
}

#[track_caller]
fn clean(b: &Brep) {
    let found =
        scx_check::check(b, &mut PlainCx::new().cx(&Document::default()), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert_eq!(found.class, Class::Sheet);
}

/// The edges only one face uses: the two rims the sections' plane faces would close.
fn free(b: &Brep) -> usize {
    b.edges()
        .filter(|e| !matches!(e.shape(), EdgeShape::Collapsed) && e.uses().len() == 1)
        .count()
}

/// The face's natural normal at the middle of its surface's domain, and the point there.
fn middle(b: &Brep, f: &SheetFace) -> (Point3, Vec3) {
    let s = b.face(f.face).unwrap().surface();
    let uv = s.domain().working(Clamp::Sample, Clamp::Sample).mid();
    let n = s.normal(uv, [Approach::Above, Approach::Above]).unwrap();
    (s.point(uv), *n)
}

/// Whether every face faces away from the line through `a` and `b` (out of the region the
/// sections bound, for these convex sections).
fn faces_out(m: &Made<Vec<SheetFace>>, a: Point3, b: Point3) -> bool {
    m.faces.iter().all(|f| {
        let (p, n) = middle(&m.body, f);
        let axis = (b - a).normalized().map(|u| *u).unwrap();
        let foot = a + axis * (p - a).dot(axis);
        (p - foot).dot(n) > 0.0
    })
}

/// A circle-to-slot sheet: the match splits the circle over the slot's four segments, one face
/// for each, each traced to the circle and its slot segment; tangent at either end, faced out.
#[test]
fn planar_g1_circle_to_slot_keeps_the_original_segments() {
    let a = Section::new(level(0.0, 0.0), circle(10.0));
    let b = Section::new(level(6.0, 30.0), slot());
    for (end, first, last) in [(End::Start, &a, &b), (End::End, &b, &a)] {
        let m = g1(first, last, end, 0.0, true).unwrap();
        clean(&m.body);
        assert_eq!(m.faces.len(), 4);
        assert_eq!(m.body.faces().len(), 4);
        assert_eq!(free(&m.body), 8);
        let mut seen = [false; 4];
        for f in &m.faces {
            // The circle is section 0 at the start and 1 at the end.
            let (circle_at, slot_at) = if end == End::Start { (0, 1) } else { (1, 0) };
            let on = |section: usize| -> Vec<usize> {
                let s = f.sources.iter().filter(|s| s.section == section);
                s.map(|s| s.curve).collect()
            };
            assert_eq!(on(circle_at), vec![0], "{:?}", f.sources);
            let slot = on(slot_at);
            assert_eq!(slot.len(), 1, "{:?}", f.sources);
            assert!(!std::mem::replace(&mut seen[slot[0]], true));
        }
        let centres = [Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 6.0, 30.0)];
        assert!(faces_out(&m, centres[0], centres[1]), "{end:?}");
    }
}

/// The sections' planes may cross the other rim though their caps are apart (the pin's
/// `planar_g1_keeps_caps_when_their_supporting_planes_cross`); either crown.
#[test]
fn planar_g1_builds_when_the_section_planes_cross() {
    let a = Section::new(level(0.0, 0.0), rect(2.0, 2.0));
    for z in [18.749, 18.751] {
        let tilted = frame(Point3::new(0.0, 25.0, z), Vec3::new(0.0, 0.8, 0.6));
        let b = Section::new(tilted, rect(2.0, 2.5));
        for crown in [0.0, 3.0] {
            let m = g1(&a, &b, End::Start, crown, true).unwrap();
            clean(&m.body);
            assert_eq!(m.faces.len(), 4);
            assert_eq!(free(&m.body), 8);
        }
    }
}

/// Without `faced` the side follows the first section's segments as given: drawn the other way
/// round, every face turns over.
#[test]
fn unfaced_sides_follow_the_first_section_as_given() {
    let mut turned = rect(5.0, 3.0);
    turned.reverse();
    let turned: Vec<Segment> = turned.iter().map(Segment::reversed).collect();
    let b = Section::new(level(0.0, 20.0), rect(4.0, 4.0));
    let ccw = g1(
        &Section::new(level(0.0, 0.0), rect(5.0, 3.0)),
        &b,
        End::Start,
        1.0,
        false,
    )
    .unwrap();
    let cw = g1(
        &Section::new(level(0.0, 0.0), turned),
        &b,
        End::Start,
        1.0,
        false,
    )
    .unwrap();
    let (c0, c1) = (Point3::ORIGIN, Point3::new(0.0, 0.0, 20.0));
    assert_ne!(faces_out(&ccw, c0, c1), faces_out(&cw, c0, c1));
    // The step up the z axis crossed with a counter-clockwise rim faces in.
    assert!(!faces_out(&ccw, c0, c1));
}

/// A larger crown moves the sheet out where it leaves the tangent section toward the other, never
/// past it: the sources and face count stay, the sheet stays a clean sheet.
#[test]
fn every_crown_in_range_builds() {
    let a = Section::new(level(0.0, 0.0), circle(10.0));
    let b = Section::new(level(0.0, 15.0), circle(6.0));
    for crown in [-0.9, -0.5, 0.0, 1.5, 3.0] {
        for end in [End::Start, End::End] {
            let m = g1(&a, &b, end, crown, true).unwrap();
            clean(&m.body);
            let want = vec![
                SectionCurve {
                    section: 0,
                    curve: 0,
                },
                SectionCurve {
                    section: 1,
                    curve: 0,
                },
            ];
            assert!(m.faces.iter().all(|f| f.sources == want), "{crown}");
        }
    }
}

fn refusal(r: Result<Made<Vec<SheetFace>>, MakeError>) -> LoftRefusal {
    match r {
        Err(MakeError::Loft(LoftError::Refused(r))) => r,
        other => panic!("not refused: {other:?}"),
    }
}

#[test]
fn a_crown_out_of_range_is_refused() {
    let a = Section::new(level(0.0, 0.0), circle(10.0));
    let b = Section::new(level(0.0, 15.0), circle(6.0));
    for crown in [-0.91, 3.01, f64::NAN] {
        let r = refusal(g1(&a, &b, End::Start, crown, true));
        assert!(matches!(r, LoftRefusal::Crown { .. }), "{r:?}");
    }
}

/// Tangent at the last section, whose plane holds the first section's centre: no tangent
/// across it.
#[test]
fn a_step_in_the_tangent_plane_is_refused() {
    let a = Section::new(level(0.0, 0.0), circle(10.0));
    // The plane x = 0 through (0, 0, 30) holds the first centre (the origin).
    let upright = Frame::toward_y(Point3::new(0.0, 0.0, 30.0), Vec3::X, Vec3::Z).unwrap();
    let b = Section::new(upright, circle(5.0));
    let r = refusal(g1(&a, &b, End::End, 0.0, true));
    assert!(matches!(r, LoftRefusal::StepInPlane), "{r:?}");
}

#[test]
fn half_circles_in_the_slot_meet_the_circle_smoothly_at_their_joints() {
    // The slot's arcs as given are each one segment of half a turn: the match keeps them so.
    let s = slot();
    assert!(matches!(s[1], Segment::Arc { .. }));
    let a = Section::new(level(0.0, 0.0), circle(12.0));
    let b = Section::new(level(0.0, 25.0), s);
    let m = g1(&a, &b, End::End, 0.5, true).unwrap();
    clean(&m.body);
    assert_eq!(m.faces.len(), 4);
    for f in &m.faces {
        assert!(matches!(
            m.body.face(f.face).unwrap().surface(),
            Surface::Nurbs(_)
        ));
    }
}
