// Written for solidcorex. Apache-2.0.
//! The End at a smooth vertex where a support passes through the vertex twice (the pin's
//! `make_end_at_smooth_vertex`: the cap plane cuts the side faces whatever their edges, scx
//! `corner::smooth_cap`, its spoke beside the round's edge in the support's loop). A block
//! 10 x 6 x 6 whose bottom-front edge is touched at v = (5, 0, 0) by an oblique triangular
//! prism, its edges along w = (1, 8, 2) through v, (5, 0, 3) and (7, 0, 3): the front face runs
//! through v twice, round the prism's triangle. The piece x 0..5 of the edge is rounded or
//! chamfered; it runs out flush at x = 0 and ends on the plane x = 5 at v, clear of the prism
//! (which lies at x >= 5 inside the block). Each result passes the check and removes the
//! closed form, the section's area over length 5, which the pin's probe matches (round r 1
//! 340.926990816987, chamfer r 1 339.5, round r 2 337.707963267949, from 342).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::FRAC_PI_4;

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The block less the prism: 342, the pin's volume.
fn notched() -> Brep {
    let doc = Document::default();
    let v = Point3::new(5.0, 0.0, 0.0);
    let w = *Vec3::new(1.0, 8.0, 2.0).normalized().unwrap();
    let frame = Frame::new(v, w, Vec3::new(0.0, 0.0, 1.0).cross(w)).unwrap();
    let to2 = |q: Point3| {
        let d = q - v;
        [d.dot(Vec3::from(frame.x())), d.dot(Vec3::from(frame.y()))]
    };
    let mut pts = [
        to2(v),
        to2(Point3::new(5.0, 0.0, 3.0)),
        to2(Point3::new(7.0, 0.0, 3.0)),
    ];
    let [a, b, c] = pts;
    if (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]) < 0.0 {
        pts.swap(1, 2);
    }
    let segs = (0..3)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % 3]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let cut = made::extrude(&region, &frame, Span::new(mm(-3.0), mm(12.0)), &doc)
        .unwrap()
        .body;
    let block = made::block(&Frame::WORLD, [10.0, 6.0, 6.0].map(mm), &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_boolean::boolean(&block, &cut, BooleanOp::Subtract, &mut cx)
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

fn blended(body: &Brep, size: Size, section: Section) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let asks = [BlendAsk {
        edges: vec![edge_at(body, Point3::new(2.5, 0.0, 0.0))],
        size,
        section,
    }];
    blend(body, &asks, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut s,
        &mut budget,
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

fn rel(a: f64, b: f64, what: &str) {
    assert!((a - b).abs() <= 1e-9 * b.abs(), "{what}: {a} against {b}");
}

#[test]
fn the_notched_block_is_the_pins() {
    let b = notched();
    sound(&b);
    rel(vol(&b), 342.0, "block less prism");
}

#[test]
fn a_round_ends_at_a_smooth_vertex_its_front_passes_twice() {
    let b = notched();
    for r in [0.5, 1.0, 2.0] {
        let out = blended(&b, Size::Radius(mm(r)), Section::Circle)
            .unwrap_or_else(|e| panic!("round r {r}: {e}"));
        sound(&out.done.body);
        rel(
            vol(&out.done.body),
            342.0 - (1.0 - FRAC_PI_4) * r * r * 5.0,
            "round",
        );
    }
}

#[test]
fn a_chamfer_ends_at_a_smooth_vertex_its_front_passes_twice() {
    let b = notched();
    for r in [0.5, 1.0, 2.0] {
        let out = blended(&b, Size::Chamfer(Chamfer::Equal(mm(r))), Section::Chord)
            .unwrap_or_else(|e| panic!("chamfer r {r}: {e}"));
        sound(&out.done.body);
        rel(vol(&out.done.body), 342.0 - 0.5 * r * r * 5.0, "chamfer");
    }
}
