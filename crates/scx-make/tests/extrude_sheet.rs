// Written for solidcorex. Apache-2.0.
//! The open (uncapped) extrusion, `scx_make::extrude_sheet` (PF1452): the pin's
//! `sweep::extrude` with `cap` false, straight. Each segment of the polycurve sweeps one wall;
//! the sheet has no caps.
//!
//! - The pin's `an_uncapped_profile_with_a_short_segment_keeps_every_wall` (#18515): a
//!   10 x 10 loop whose top side ends in a segment `len` long, open and closed, keeps a wall
//!   per segment, the short wall's two rims `len` long, and is valid.
//! - SolidCraft's rig cases (`surfaces/cov-extrude-*`, `cov-fair-single-span-*`): a line, a
//!   quarter arc and a single-span cubic extruded as a surface, judged by their closed-form
//!   areas.
//! - The smlib `an_l_sheet_thickens` setup: an L of two lines extruded 10 is two walls of
//!   area 400 meeting along one upright.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::disallowed_methods,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_make::{MakeError, Refusal, SheetWalls, Span, extrude_sheet};
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{PlanarError, Polycurve, Segment};
use scx_surface::Surface;
use scx_testkit::bodies::check::{Tolerance, violations};

fn plain() -> Frame {
    Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap()
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1250.0, -2125.0, 600.0),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(-3.0, 0.5, 1.0),
    )
    .unwrap()
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn chain(segments: Vec<Segment>) -> Polycurve {
    Polycurve::new(segments, Document::default().resolution()).unwrap()
}

fn span(h: f64) -> Span {
    Span::new(Length::from_mm(0.0), Length::from_mm(h))
}

fn sheet(c: &Polycurve, frame: &Frame, h: f64) -> scx_make::Made<SheetWalls> {
    extrude_sheet(
        c,
        frame,
        span(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
}

fn area(b: &Brep) -> f64 {
    b.faces()
        .map(|f| {
            face_area(
                f,
                RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        })
        .sum()
}

fn counts(b: &Brep) -> (usize, usize, usize) {
    (b.faces().len(), b.edges().len(), b.vertices().len())
}

fn valid(b: &Brep, what: &str) {
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{what}: {bad:?}");
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

/// A line 10 long extruded 10 (`cov-extrude-line-symmetric`): one plane wall, area 100,
/// four free edges.
#[test]
fn a_line_extruded_open_is_one_plane_wall() {
    let c = chain(vec![Segment::line(p(0.0, 0.0), p(10.0, 0.0))]);
    assert!(!c.closed());
    for frame in [plain(), tilted()] {
        let m = sheet(&c, &frame, 10.0);
        assert_eq!(counts(&m.body), (1, 4, 4));
        assert_eq!(m.faces.walls.len(), 1);
        let f = m.body.face(m.faces.walls[0]).unwrap();
        assert!(matches!(f.surface(), Surface::Plane(_)));
        assert!(rel(area(&m.body), 100.0) < 1e-12, "{}", area(&m.body));
        valid(&m.body, "line");
    }
}

/// A quarter arc of radius 10 extruded 20 (`cov-extrude-quarter-arc-is-a-cylinder`): one
/// cylinder wall, area `(pi / 2) 10 20`.
#[test]
fn a_quarter_arc_extruded_open_is_a_quarter_cylinder() {
    let c = chain(vec![Segment::arc(
        p(0.0, 0.0),
        p(10.0, 0.0),
        p(0.0, 10.0),
        Sense::Forward,
    )]);
    for frame in [plain(), tilted()] {
        let m = sheet(&c, &frame, 20.0);
        assert_eq!(counts(&m.body), (1, 4, 4));
        let f = m.body.face(m.faces.walls[0]).unwrap();
        assert!(matches!(f.surface(), Surface::Cylinder(_)));
        let want = PI / 2.0 * 10.0 * 20.0;
        assert!(rel(area(&m.body), want) < 1e-9, "{}", area(&m.body));
        valid(&m.body, "quarter arc");
    }
}

/// The Bezier (0, 0), (13, 8), (27, -8), (40, 0) extruded 20
/// (`cov-fair-single-span-face-has-nothing-free-to-move`): one wall, area the curve's length
/// (41.3983, Gauss-Legendre 64) times 20, 827.966.
#[test]
fn a_cubic_extruded_open_is_its_surface_of_extrusion() {
    let c = chain(vec![Segment::cubic(
        p(0.0, 0.0),
        p(13.0, 8.0),
        p(27.0, -8.0),
        p(40.0, 0.0),
    )]);
    let m = sheet(&c, &plain(), 20.0);
    assert_eq!(counts(&m.body), (1, 4, 4));
    assert!(
        rel(area(&m.body), 827.966_365_303_615_1) < 1e-9,
        "{}",
        area(&m.body)
    );
    valid(&m.body, "cubic");
}

/// A whole circle of radius 2 extruded 3 open: a tube, one cylinder wall of area
/// `2 pi 2 3`, its two rims and the seam's upright, a vertex at each rim's seam.
#[test]
fn a_circle_extruded_open_is_a_tube() {
    let c = chain(vec![Segment::circle(p(1.0, -1.0), 2.0, Sense::Forward)]);
    assert!(c.closed());
    let m = sheet(&c, &tilted(), 3.0);
    assert_eq!(counts(&m.body), (1, 3, 2));
    assert!(rel(area(&m.body), 12.0 * PI) < 1e-9, "{}", area(&m.body));
    valid(&m.body, "tube");
}

/// An L of two lines 20 long extruded 10 (the setup of smlib's `an_l_sheet_thickens`): two
/// plane walls of area 200 each, sharing one upright: 2 faces, 7 edges, 6 vertices.
#[test]
fn an_l_of_two_lines_is_two_walls_sharing_an_upright() {
    let c = chain(vec![
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        Segment::line(p(20.0, 0.0), p(20.0, 20.0)),
    ]);
    let m = sheet(&c, &plain(), 10.0);
    assert_eq!(counts(&m.body), (2, 7, 6));
    assert_ne!(m.faces.walls[0], m.faces.walls[1]);
    assert!(rel(area(&m.body), 400.0) < 1e-12);
    valid(&m.body, "L");
}

/// #18515 (the pin's `an_uncapped_profile_with_a_short_segment_keeps_every_wall`): a 10 x 10
/// loop whose top side ends in a segment `len` long, extruded 1.2 with no caps, open (four
/// segments, the last one left out) and closed (five). Each segment sweeps one wall: a
/// bottom and a top rim per wall, an upright per profile point, a vertex at each end of an
/// upright, so `(n, 2 n + 5, 10)` faces, edges and vertices; the short wall's two rims are
/// `len` long, and the sheet is valid.
#[test]
fn an_uncapped_profile_with_a_short_segment_keeps_every_wall() {
    for len in [3e-5, 1.7e-4, 3.9e-4] {
        let q = [
            p(0.0, 0.0),
            p(10.0, 0.0),
            p(10.0, 10.0),
            p(len, 10.0),
            p(0.0, 10.0),
        ];
        for closed in [true, false] {
            let n = if closed { 5 } else { 4 };
            let c = chain(
                (0..n)
                    .map(|i| Segment::line(q[i], q[(i + 1) % 5]))
                    .collect(),
            );
            assert_eq!(c.closed(), closed);
            let m = sheet(&c, &plain(), 1.2);
            assert_eq!(
                counts(&m.body),
                (n, 2 * n + 5, 10),
                "len {len}, closed {closed}: faces, edges, vertices"
            );
            let short = m
                .body
                .edges()
                .filter(|e| {
                    let d = e.start().point() - e.end().point();
                    (d.length() - len).abs() <= 1e-12
                })
                .count();
            assert_eq!(
                short, 2,
                "len {len}, closed {closed}: the short wall's edges"
            );
            valid(&m.body, &format!("len {len}, closed {closed}"));
        }
    }
}

/// Refused: a profile at another resolution than the document's, and heights not apart.
#[test]
fn a_profile_at_another_resolution_or_an_empty_span_is_refused() {
    let line = vec![Segment::line(p(0.0, 0.0), p(10.0, 0.0))];
    let coarse = Polycurve::new(
        line.clone(),
        Resolution::new(Length::from_mm(1e-3)).unwrap(),
    )
    .unwrap();
    let doc = Document::default();
    assert!(matches!(
        extrude_sheet(&coarse, &plain(), span(1.0), &mut PlainCx::new().cx(&doc)),
        Err(MakeError::Refused(Refusal::Resolution { .. }))
    ));
    assert!(matches!(
        extrude_sheet(
            &chain(line),
            &plain(),
            span(0.0),
            &mut PlainCx::new().cx(&doc)
        ),
        Err(MakeError::Refused(Refusal::Span { .. }))
    ));
}

/// The polycurve's own refusals: a gap between pieces, a crossing, an open chain's end
/// touching another piece, nothing at all.
#[test]
fn a_chain_with_a_gap_a_crossing_or_a_touch_is_refused() {
    let res = Document::default().resolution();
    let gap = Polycurve::new(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 1.0), p(10.0, 10.0)),
        ],
        res,
    );
    assert!(
        matches!(gap, Err(PlanarError::Open { joint: 0, .. })),
        "{gap:?}"
    );
    let crossing = Polycurve::new(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(5.0, 5.0)),
            Segment::line(p(5.0, 5.0), p(5.0, -5.0)),
        ],
        res,
    );
    assert!(
        matches!(crossing, Err(PlanarError::Crossing { .. })),
        "{crossing:?}"
    );
    let touch = Polycurve::new(
        vec![
            Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
            Segment::line(p(10.0, 0.0), p(10.0, 5.0)),
            Segment::line(p(10.0, 5.0), p(5.0, 0.0)),
        ],
        res,
    );
    assert!(
        matches!(touch, Err(PlanarError::Touching { .. })),
        "{touch:?}"
    );
    assert!(matches!(
        Polycurve::new(vec![], res),
        Err(PlanarError::Empty { .. })
    ));
}
