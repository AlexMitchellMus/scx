// Written for solidcorex. Apache-2.0.
//! Ends at a smooth vertex against closed forms (row `BL10`'s truth). A round along a line
//! between two planes that runs on tangentially into an unasked sharp edge stops at the
//! plane through the vertex square to the edge: the round's section there is the rib, and a
//! plane cap closes the round between the rib and the vertex. Removed volume is the
//! section's area `(1 − π/4) r²` times the round's length exactly (each end is square to the
//! edge), each body passes the check as a solid, and a repeat run gives the same record
//! bytes.
//!
//! A corner the cap does not take is refused by name with its row: a chamfer's cap and an end
//! that runs out stay `BL10`'s.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_4;

use scx_blend::{
    BlendAsk, Blended, CornerEvent, CornerKind, CornerRoute, EndKind, InsertError, Size, blend,
    classify, plan,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn extrude(segs: Vec<Segment>, h: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

/// A prism `h` high on the polygon `pts` (its sides in order, collinear runs kept as
/// separate sides, so each split point is a vertex with a smooth seam below it).
fn prism(pts: &[[f64; 2]], h: f64) -> Brep {
    let n = pts.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    extrude(segs, h)
}

/// A wall along `y = 0` running on into a quarter cylinder about `(10, 5)`, closed by two
/// lines, 4 high: its top edges along the line and the arc meet tangentially at `(10, 0)`.
fn line_and_arc() -> Brep {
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
    extrude(segs, 4.0)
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

fn ask(edges: Vec<EdgeId>, r: f64, section: Section) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section,
    }
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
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
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// The corner section's area at `r`.
fn section(r: f64) -> f64 {
    (1.0 - FRAC_PI_4) * r * r
}

/// The plane faces square to x at `x`: the caps there.
fn caps_at(b: &Brep, x: f64) -> usize {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Plane(pl) => {
                let fr = pl.frame();
                Vec3::from(fr.z()).cross(Vec3::new(1.0, 0.0, 0.0)).length() < 1e-12
                    && (fr.origin().x - x).abs() < 1e-12
            }
            _ => false,
        })
        .count()
}

/// Blends `asks` twice: both runs pass, are solids, and give the same record bytes.
fn twice(body: &Brep, asks: &[BlendAsk]) -> Brep {
    let a = run(body, asks).unwrap().done.body;
    let b = run(body, asks).unwrap().done.body;
    sound(&a);
    assert_eq!(
        scx_record::encode(&a).unwrap(),
        scx_record::encode(&b).unwrap()
    );
    a
}

#[test]
fn a_line_round_running_on_into_a_tangent_arc_ends_on_a_cap_square_to_it() {
    let body = line_and_arc();
    let before = vol(&body);
    let line = edge_at(&body, p(5.0, 0.0, 4.0));
    for r in [0.5, 1.0, 2.0] {
        let out = twice(&body, &[ask(vec![line], r, Section::Circle)]);
        // the round's section along its whole 10 mm: square at the far wall and at the cap
        close(vol(&out), before - section(r) * 10.0);
        // the round and the cap besides the six faces; the cap stands at the vertex
        assert_eq!(out.faces().len(), 8);
        assert_eq!(caps_at(&out, 10.0), 1);
        // the arc edge keeps its vertex at the cap
        assert!(
            out.vertices()
                .any(|v| (v.point() - p(10.0, 0.0, 4.0)).length() < 1e-12)
        );
    }
}

#[test]
fn a_round_on_part_of_a_split_edge_ends_on_a_cap_at_the_split() {
    // the front top edge split at x = 6: the round on its first part ends at the split
    let body = prism(
        &[
            [0.0, 0.0],
            [6.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
        ],
        10.0,
    );
    let before = vol(&body);
    let part = edge_at(&body, p(3.0, 0.0, 10.0));
    for r in [0.5, 2.0, 3.0] {
        let out = twice(&body, &[ask(vec![part], r, Section::Circle)]);
        close(vol(&out), before - section(r) * 6.0);
        assert_eq!(caps_at(&out, 6.0), 1);
    }
}

#[test]
fn a_round_on_the_middle_of_a_split_edge_is_capped_at_both_ends() {
    let body = prism(
        &[
            [0.0, 0.0],
            [3.0, 0.0],
            [7.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
        ],
        10.0,
    );
    let before = vol(&body);
    let middle = edge_at(&body, p(5.0, 0.0, 10.0));
    for r in [0.5, 1.5] {
        let out = twice(&body, &[ask(vec![middle], r, Section::Circle)]);
        close(vol(&out), before - section(r) * 4.0);
        assert_eq!(caps_at(&out, 3.0), 1);
        assert_eq!(caps_at(&out, 7.0), 1);
    }
}

#[test]
fn a_smooth_end_routes_to_the_cap_and_a_chamfer_s_stays_bl10_s() {
    let body = prism(
        &[
            [0.0, 0.0],
            [6.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0],
            [0.0, 10.0],
        ],
        10.0,
    );
    let part = edge_at(&body, p(3.0, 0.0, 10.0));
    for (section, built) in [(Section::Circle, true), (Section::Chord, false)] {
        let asks = [ask(vec![part], 1.0, section)];
        let pl = plan(
            &body,
            &asks,
            Document::default().resolution().approx(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let c = pl
            .corners()
            .iter()
            .find(|c| matches!(c.kind(), CornerKind::End(EndKind::AtSmooth { .. })))
            .unwrap();
        let route = classify(&body, &pl, &asks, c, &scx_blend::BlendOptions::default());
        if built {
            assert!(matches!(
                route,
                CornerRoute::Built(CornerEvent::End(EndKind::AtSmooth { .. }))
            ));
        } else {
            assert!(matches!(
                route,
                CornerRoute::Unsupported { row: "BL10", .. }
            ));
            let err = run(&body, &asks).unwrap_err();
            assert_eq!(err.row(), Some("BL10"), "{err:?}");
        }
    }
}
