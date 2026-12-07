// Written for solidcorex. Apache-2.0.
//! Full cliff roll-overs (the pin's `process_full_roll_over`, its side faces extended by
//! `create_cliff_roll_over_side_fg`): a round or chamfer whose rail lies off its face along
//! the whole edge, so the ball rolls over the cliff and the round is cut at the faces across.
//! Every case is checked against the pin's answer (the volume taken off, recorded with the pin
//! probe at the current pin) and for a sound solid.
//!
//! - `fintop` (row `PF1890`): a fin `0 <= x <= 1`, `|y| <= 4`, whose top is the cylinder of
//!   radius 10 about the x axis through `z = -4`; its top edge on `x = 0` is an arc, so the
//!   round is turned about that axis and its ends are the fin's end planes `y = +-4`, along
//!   the axis. At sizes 2 and 3 the section at each end has not reached its end plane, and is
//!   turned on to it.
//! - tubes, plates and fins whose cliff side face is a cylinder off the edge's axis or a
//!   sphere (the pin's side face of any surface).
//! - `finfar` (rows `PF1891`, `PF1892`): a fin whose far side is the z cylinder of radius 10
//!   about `(-9, 0)`, 1 thick at `y = 0`: a size of 1 puts the rail on that far edge at one
//!   point, a tangent touch; just below it the rail leaves its face twice close together.
//! - `finin`: a fin whose far side is the concave z cylinder of radius 10 about `(11, 0)`, 1
//!   thick at `y = 0`: at size 1 the rail touches the far edge from inside the face.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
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

const H: f64 = 5.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn cuboid([x0, x1]: [f64; 2], [y0, y1]: [f64; 2], [z0, z1]: [f64; 2]) -> Brep {
    let doc = Document::default();
    let pts = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

fn cylinder(c: [f64; 3], r: f64, h: f64) -> Brep {
    let doc = Document::default();
    let frame = Frame::new(
        Point3::new(c[0], c[1], c[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::cylinder(&frame, mm(r), mm(h), &doc).unwrap().body
}

fn sub(a: &Brep, b: &Brep) -> Brep {
    with(|cx| boolean(a, b, BooleanOp::Subtract, cx).unwrap().body)
}

fn inter(a: &Brep, b: &Brep) -> Brep {
    with(|cx| boolean(a, b, BooleanOp::Intersect, cx).unwrap().body)
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=64).any(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                (curve.point(t) - q).length() < 1e-7
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "{found:?}");
    found[0]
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

fn round(body: &Brep, e: EdgeId, r: f64, ch: bool) -> Result<Blended, InsertError> {
    let asks = [if ch {
        BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(r))),
            section: Section::Chord,
        }
    } else {
        BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }
    }];
    with(|cx| blend(body, &asks, cx))
}

fn case(name: &str) -> (Brep, Point3) {
    match name {
        "tube" => (
            sub(
                &cylinder([0.0; 3], 10.0, H),
                &cylinder([0.0, 0.0, -1.0], 9.0, H + 2.0),
            ),
            Point3::new(-10.0, 0.0, H),
        ),
        "ecc" => (
            sub(
                &cylinder([0.0; 3], 10.0, H),
                &cylinder([0.5, 0.0, -1.0], 9.0, H + 2.0),
            ),
            Point3::new(-10.0, 0.0, H),
        ),
        "plate" => (
            sub(
                &cuboid([-10.0, 10.0], [-10.0, 10.0], [0.0, 2.0]),
                &cylinder([0.0, 0.0, -1.0], 3.0, 4.0),
            ),
            Point3::new(-3.0, 0.0, 2.0),
        ),
        "box" => (
            cuboid([0.0, 1.0], [-5.0, 5.0], [0.0, H]),
            Point3::new(0.0, 0.0, H),
        ),
        "finarc" => (
            inter(
                &cuboid([0.0, 1.0], [-8.0, 8.0], [0.0, H]),
                &cylinder([0.0, 0.0, -1.0], 6.0, H + 2.0),
            ),
            Point3::new(0.0, 0.0, H),
        ),
        "finfar" => (
            inter(
                &cuboid([0.0, 3.0], [-4.0, 4.0], [0.0, H]),
                &cylinder([-9.0, 0.0, -1.0], 10.0, H + 2.0),
            ),
            Point3::new(0.0, 0.0, H),
        ),
        "finin" => (
            sub(
                &cuboid([0.0, 3.0], [-4.0, 4.0], [0.0, H]),
                &cylinder([11.0, 0.0, -1.0], 10.0, H + 2.0),
            ),
            Point3::new(0.0, 0.0, H),
        ),
        "curvbot" => {
            let doc = Document::default();
            let frame = Frame::new(
                Point3::new(-20.0, 0.0, 30.5),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            )
            .unwrap();
            let c = made::cylinder(&frame, mm(30.0), mm(40.0), &doc)
                .unwrap()
                .body;
            let plate = inter(&cuboid([-10.0, 10.0], [-10.0, 10.0], [-5.0, 2.0]), &c);
            (
                sub(&plate, &cylinder([0.0, 0.0, -6.0], 3.0, 10.0)),
                Point3::new(-3.0, 0.0, 2.0),
            )
        }
        "sphbot" => {
            let doc = Document::default();
            let frame = Frame::new(
                Point3::new(2.0, 1.0, 40.5),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            let c = made::sphere(&frame, mm(40.0), &doc).unwrap().body;
            let plate = inter(&cuboid([-10.0, 10.0], [-10.0, 10.0], [-5.0, 2.0]), &c);
            (
                sub(&plate, &cylinder([0.0, 0.0, -6.0], 3.0, 10.0)),
                Point3::new(-3.0, 0.0, 2.0),
            )
        }
        "fintop" => {
            let doc = Document::default();
            let frame = Frame::new(
                Point3::new(-10.0, 0.0, -4.0),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 1.0, 0.0),
            )
            .unwrap();
            let c = made::cylinder(&frame, mm(10.0), mm(20.0), &doc)
                .unwrap()
                .body;
            (
                inter(&cuboid([0.0, 1.0], [-4.0, 4.0], [0.0, 8.0]), &c),
                Point3::new(0.0, 0.0, 6.0),
            )
        }
        _ => panic!(),
    }
}

/// The volume a blend of `size` takes off the body `name` (a chamfer where `ch`), and that the
/// result is a sound solid.
fn taken(name: &str, ch: bool, size: f64) -> f64 {
    let (body, q) = case(name);
    let v0 = vol(&body);
    let e = edge_at(&body, q);
    let b = round(&body, e, size, ch).unwrap_or_else(|err| panic!("{name} {ch} {size}: {err:?}"));
    with(|cx| {
        let rep = scx_check::check(&b.done.body, cx, Scope::Import).unwrap();
        assert_eq!(rep.class, Class::Solid, "{name} {ch} {size}: {rep:?}");
        scx_check::contract(&b.done.body, cx, Contacts::Refused).unwrap();
    });
    v0 - vol(&b.done.body)
}

/// `name`'s rows (chamfer, size, the pin's volume taken off) build to the pin's answer.
fn rows(name: &str, rows: &[(bool, f64, f64)]) {
    for &(ch, size, pin) in rows {
        let got = taken(name, ch, size);
        assert!(
            (got - pin).abs() <= 1e-9 * pin,
            "{name} {ch} {size}: {got} against the pin's {pin}"
        );
    }
}

#[test]
fn a_round_over_a_curved_face_is_turned_on_to_its_end_planes() {
    rows(
        "fintop",
        &[
            (false, 0.5, 0.441_869_828_387_716_27),
            (false, 1.0, 1.768_798_415_880_319),
            (false, 2.0, 6.372_399_111_797_428),
            (false, 3.0, 12.019_130_187_663_67),
            (true, 1.0, 4.124_237_777_844_101),
            (true, 2.0, 12.416_498_670_475_093),
            (true, 3.0, 20.798_158_254_408_85),
        ],
    );
}

#[test]
fn full_roll_overs_onto_side_faces_of_any_surface_build_as_the_pin() {
    rows("tube", &[(false, 2.0, 46.753_129_114_341_135)]);
    rows(
        "ecc",
        &[
            (false, 2.0, 44.662_671_626_848_265),
            (true, 2.0, 86.525_379_612_337_16),
        ],
    );
    rows("plate", &[(false, 3.0, 43.454_784_616_466_67)]);
    rows("box", &[(false, 2.0, 7.716_303_013_912_423)]);
    rows(
        "finarc",
        &[
            (false, 2.0, 9.233_809_589_503_33),
            (true, 1.0, 5.986_072_240_666_132),
        ],
    );
    rows(
        "finfar",
        &[
            (false, 2.0, 5.167_932_350_816_766),
            (true, 2.0, 9.268_525_163_684_071),
        ],
    );
    rows(
        "curvbot",
        &[
            (false, 2.0, 18.271_879_302_695_14),
            (true, 2.0, 42.487_905_968_562_7),
        ],
    );
    rows(
        "sphbot",
        &[
            (false, 2.0, 18.023_801_579_298_038),
            (true, 2.0, 40.721_272_806_221_01),
        ],
    );
}

#[test]
fn a_rail_on_its_far_edge_either_side_of_a_tangent_touch_builds_as_the_pin() {
    rows(
        "finfar",
        &[
            (false, 0.999, 1.597_270_638_278_413_2),
            (false, 1.00001, 1.600_256_898_926_545_5),
            (true, 0.8, 2.336_352_074_714_757),
        ],
    );
}

#[test]
fn a_rail_touching_its_far_edge_at_one_point_builds_as_the_pin() {
    rows(
        "finfar",
        &[
            (false, 1.0, 1.600_227_322_020_781_9),
            (true, 1.0, 3.456_234_997_288_550_7),
        ],
    );
}

#[test]
#[ignore = "PF1892"]
fn a_rail_leaving_twice_beside_a_tangent_touch_builds_as_the_pin() {
    rows("finfar", &[(false, 0.99999, 1.600_197_745_314_243_7)]);
}

/// A fin whose far side is a concave cylinder 1 from the edge at its middle: a size of 1
/// puts the rail on that far edge at one point from inside the face, the edge bending away
/// from it, so the round stays on its face as an ordinary one (the other side of row
/// `PF1891`: the touch is not read as off).
#[test]
fn a_rail_touching_an_edge_bending_away_from_its_face_stays_on_it_as_the_pin() {
    rows(
        "finin",
        &[
            (false, 0.999, 1.713_382_780_249_453_7),
            (false, 1.0, 1.716_814_692_820_413_8),
            (false, 1.00001, 1.716_849_029_285_938_9),
            (true, 1.0, 3.999_999_999_999_993),
        ],
    );
}
