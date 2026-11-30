// Written for solidcorex. Apache-2.0.
//! The blend operation against closed forms (row `BL8c`'s truth). A block's edge rounded at
//! `r` loses the corner of its section outside the quarter circle, `(1 - π/4) r²` over the
//! edge's length, and gains one cylinder face. A cylinder's rim rounded at `r` loses that
//! section swept about the axis (Pappus: its area times the path of its centroid, at
//! `R - r + r / (6 (1 - π/4))` from the axis), and gains one torus face. A wall running on
//! tangentially into a quarter cylinder is one chain of two faces, losing the section along
//! the line and a quarter turn of it about the arc's axis. Each result passes the check and
//! its contract. Every corner this row does not build, and every other refusal, is named.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

use scx_blend::{
    BlendAsk, Blended, CornerEvent, GeomError, InsertError, JoinKind, SetbackWhy, Size, blend,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{Rho, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn block() -> Brep {
    made::block(&frame([0.0; 3]), [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

fn cylinder() -> Brep {
    made::cylinder(&Frame::WORLD, mm(5.0), mm(4.0), &Document::default())
        .unwrap()
        .body
}

/// A wall along `y = 0` running on into a quarter cylinder about `(10, 5)`, closed by two
/// lines, `h` high.
fn line_and_arc(h: f64) -> Brep {
    let doc = Document::default();
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(10.0, 5.0),
            Point2::new(10.0, 0.0),
            Point2::new(15.0, 5.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(15.0, 5.0), Point2::new(0.0, 5.0)),
        Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

/// The edge whose curve passes nearest `q` at its middle.
fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn run_in(doc: Document, body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    run_in(Document::default(), body, asks)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body passes the check as a solid, and its contract.
fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &cx, Contacts::Refused).unwrap();
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// The corner section's area at `r`.
fn section(r: f64) -> f64 {
    (1.0 - FRAC_PI_4) * r * r
}

/// The volume the section at `r` sweeps turning `angle` about an axis `big` from the
/// material's outer face (Pappus).
fn swept(r: f64, big: f64, angle: f64) -> f64 {
    angle * ((big - r) * section(r) + r * r * r / 6.0)
}

fn surface_of(b: &Brep, f: FaceId) -> Surface {
    b.face(f).unwrap().surface().clone()
}

#[test]
fn a_block_edge_round_takes_the_corner_section_and_adds_a_cylinder() {
    for r in [0.5, 2.0, 4.5] {
        let body = block();
        let e = edge_at(&body, p(5.0, 0.0, 10.0));
        let got = run(&body, &[ask(vec![e], r)]).unwrap();
        let out = &got.done.body;
        sound(out);
        close(vol(out), 1000.0 - section(r) * 10.0);
        assert_eq!(out.faces().len(), 7);
        assert_eq!(got.made.len(), 1);
        let m = &got.made[0];
        assert_eq!((m.edge(), m.chain(), m.ask()), (e, 0, 0));
        assert!(matches!(surface_of(out, m.face()), Surface::Cylinder(_)));
        assert_eq!(m.blend().section(), Section::Circle);
        assert!(out.edge(e).is_none(), "the rounded edge is gone");
        assert!(got.done.report.work > 0);
    }
}

#[test]
fn a_concave_edge_round_adds_the_corner_section() {
    // an L: the inside edge along x at (y, z) = (5, 5)
    let doc = Document::default();
    let pts = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 5.0],
        [5.0, 5.0],
        [5.0, 10.0],
        [0.0, 10.0],
    ];
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let body = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(4.0)), &doc)
        .unwrap()
        .body;
    let e = edge_at(&body, p(5.0, 5.0, 2.0));
    let r = 1.5;
    let got = run(&body, &[ask(vec![e], r)]).unwrap();
    let out = &got.done.body;
    sound(out);
    close(vol(out), 75.0 * 4.0 + section(r) * 4.0);
    assert_eq!(out.faces().len(), body.faces().len() + 1);
    assert!(matches!(
        surface_of(out, got.made[0].face()),
        Surface::Cylinder(_)
    ));
}

#[test]
fn two_parallel_block_edges_round_in_one_draft() {
    let body = block();
    let a = edge_at(&body, p(5.0, 0.0, 10.0));
    let b = edge_at(&body, p(5.0, 10.0, 10.0));
    let got = run(&body, &[ask(vec![a, b], 2.0)]).unwrap();
    let out = &got.done.body;
    sound(out);
    close(vol(out), 1000.0 - 2.0 * section(2.0) * 10.0);
    assert_eq!(out.faces().len(), 8);
    assert_eq!(got.made.len(), 2);
}

#[test]
fn the_four_top_edges_of_a_block_turn_in_four_mitres() {
    let body = block();
    let top = [
        p(5.0, 0.0, 10.0),
        p(10.0, 5.0, 10.0),
        p(5.0, 10.0, 10.0),
        p(0.0, 5.0, 10.0),
    ]
    .map(|q| edge_at(&body, q));
    let r = 1.0;
    let got = run(&body, &[ask(top.to_vec(), r)]).unwrap();
    let out = &got.done.body;
    sound(out);
    // each round stops on the bisector planes at both ends: short by the section's first
    // moment r^3 (5/6 - pi/4) at each
    let moment = r * r * r * (5.0 / 6.0 - FRAC_PI_4);
    close(vol(out), 1000.0 - 4.0 * (section(r) * 10.0 - 2.0 * moment));
    assert_eq!(out.faces().len(), 10);
    assert_eq!(got.made.len(), 4);
}

#[test]
fn a_cylinder_rim_round_is_a_torus_taking_the_swept_section() {
    for r in [0.5, 1.0, 2.0] {
        let body = cylinder();
        let e = edge_at(&body, p(-5.0, 0.0, 4.0));
        let got = run(&body, &[ask(vec![e], r)]).unwrap();
        let out = &got.done.body;
        sound(out);
        close(vol(out), PI * 25.0 * 4.0 - swept(r, 5.0, TAU));
        assert_eq!(out.faces().len(), 4);
        assert_eq!(got.made.len(), 1);
        assert!(matches!(
            surface_of(out, got.made[0].face()),
            Surface::Torus(_)
        ));
    }
}

#[test]
fn a_tangent_line_and_arc_round_as_one_chain_of_two_faces() {
    let body = line_and_arc(4.0);
    let line = edge_at(&body, p(5.0, 0.0, 4.0));
    let c = 5.0 * core::f64::consts::FRAC_1_SQRT_2;
    let arc = edge_at(&body, p(10.0 + c, 5.0 - c, 4.0));
    let r = 1.0;
    let got = run(&body, &[ask(vec![line, arc], r)]).unwrap();
    let out = &got.done.body;
    sound(out);
    let before = (50.0 + PI * 25.0 / 4.0) * 4.0;
    close(vol(&body), before);
    close(
        vol(out),
        before - section(r) * 10.0 - swept(r, 5.0, FRAC_PI_2),
    );
    assert_eq!(out.faces().len(), body.faces().len() + 2);
    assert_eq!(got.made.len(), 2);
    assert!(got.made.iter().all(|m| m.chain() == 0));
    let kinds: Vec<_> = got.made.iter().map(|m| surface_of(out, m.face())).collect();
    assert!(kinds.iter().any(|s| matches!(s, Surface::Cylinder(_))));
    assert!(kinds.iter().any(|s| matches!(s, Surface::Torus(_))));
}

#[test]
fn unequal_sizes_at_a_join_go_to_the_vertex_blend() {
    let body = line_and_arc(4.0);
    let line = edge_at(&body, p(5.0, 0.0, 4.0));
    let c = 5.0 * core::f64::consts::FRAC_1_SQRT_2;
    let arc = edge_at(&body, p(10.0 + c, 5.0 - c, 4.0));
    let err = run(&body, &[ask(vec![line], 1.0), ask(vec![arc], 0.5)]).unwrap_err();
    assert!(
        matches!(
            err,
            InsertError::ViaSetback {
                event: CornerEvent::Join(JoinKind::Unequal),
                why: SetbackWhy::UnequalSizes,
                ..
            }
        ),
        "{err:?}"
    );
    assert_eq!(err.row(), Some("BL14d"));
    assert_eq!(err.name(), "blend_via_setback");
}

#[test]
fn other_sections_are_row_bl17() {
    let body = block();
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    let mut a = ask(vec![e], 1.0);
    a.section = Section::Conic(Rho::new(0.5).unwrap());
    let err = run(&body, &[ask(vec![e], 1.0), a]).unwrap_err();
    assert_eq!(err, InsertError::Section { ask: 1 });
    assert_eq!(err.kind(), ErrorKind::Unsupported);
    assert_eq!(err.row(), Some("BL17"));
    assert_eq!(err.name(), "blend_section");
}

#[test]
fn a_body_of_another_document_is_refused() {
    let body = block();
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    let doc = Document::with_resolution(Resolution::new(mm(1e-4)).unwrap());
    let err = run_in(doc, &body, &[ask(vec![e], 1.0)]).unwrap_err();
    assert_eq!(err, InsertError::OtherDocument);
    assert_eq!(err.kind(), ErrorKind::Refused);
    assert_eq!(err.row(), None);
}

#[test]
fn plan_refusals_pass_through_by_name() {
    let body = block();
    let err = run(&body, &[ask(vec![], 1.0)]).unwrap_err();
    assert!(matches!(err, InsertError::Plan(_)), "{err:?}");
    assert_eq!(err.name(), "plan_no_edges");
}

#[test]
fn a_round_too_wide_for_both_its_faces_is_unrolled_row_bl16() {
    // a 12 mm round on a 10 mm block runs off the faces it rolls on
    let body = block();
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    let err = run(&body, &[ask(vec![e], 12.0)]).unwrap_err();
    assert!(matches!(err, InsertError::Unrolled { .. }), "{err:?}");
    assert_eq!(err.kind(), ErrorKind::Unsupported);
    assert_eq!(err.row(), Some("BL16"));
    assert_eq!(err.name(), "blend_unrolled");
}

#[test]
fn the_error_names_are_stable() {
    let e = InsertError::Geom {
        chain: 0,
        cause: GeomError::NeedsFitter {
            face: FaceId::from_raw(0),
        },
    };
    assert_eq!(e.row(), Some("BL8n"));
    assert_eq!(e.kind(), ErrorKind::Unsupported);
    assert_eq!(InsertError::Stopped.kind(), ErrorKind::Cancelled);
}
