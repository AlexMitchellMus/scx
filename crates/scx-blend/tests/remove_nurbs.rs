// Written for solidcorex. Apache-2.0.
//! A round whose support or end face is a NURBS surface, made by `blend` and taken off by
//! `scx_local::blend::remove`, back to the body before blending: the pin's fillet removal
//! takes a fillet off any four neighbours, continuing a NURBS one past its domain
//! (`blend/fillet_removal.rs`, `intersect_tangent_surfaces`, `grow_face`). Each NURBS face is
//! the exact image of a plane or cylinder, so the volume before blending is the truth.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Blended, EdgeLaw, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::blend::{Identified, NotAFillet, Recognised, RoundKind, identify, remove};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{Fullness, LawRound, Measure, Rho, Section, SmoothOrder};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn block() -> Brep {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&f, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

/// A wall along `y = 0` running on into a quarter cylinder of radius 5 about `(10, 5)`,
/// closed by two lines, `h` high.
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

/// The face whose surface passes through `q`.
fn face_on(body: &Brep, q: Point3) -> FaceId {
    let mut on = body.faces().filter(|f| {
        f.surface()
            .invert(q, None, None, &mut Budget::unlimited(), &Stop::new())
            .is_ok_and(|i| i.foot().distance < 1e-9)
    });
    let f = on.next().unwrap().id();
    assert!(on.next().is_none(), "two faces through {q:?}");
    f
}

/// The body with face `f`'s surface replaced by its NURBS image over the face's box.
fn as_nurbs(body: &Brep, f: FaceId) -> Brep {
    let face = body.face(f).unwrap();
    // A whole turn's box may pass its period by rounding: held to one turn.
    let b = face.uv_box().unwrap();
    let d = face.surface().domain();
    let held = |dom: &scx_num::domain::ParamDomain, e: scx_num::extent1d::Extent1d| match *dom {
        scx_num::domain::ParamDomain::Periodic { period, .. } if e.length() > period => {
            scx_num::extent1d::Extent1d::new(e.min(), e.min() + period).unwrap()
        }
        _ => e,
    };
    let over = scx_num::extent2d::Extent2d::from_intervals(
        held(&d.u, b.x_interval()),
        held(&d.v, b.y_interval()),
    );
    let image = face.surface().to_nurbs(&over).unwrap();
    let mut draft = body.clone().into_draft();
    // periodic where its ends are one curve and join smoothly, as every NURBS face scx makes
    // or reads is (`scx_make`'s face surface, the importers)
    draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image).with_smooth_periods());
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn rounded(body: &Brep, edge: EdgeId, r: f64) -> Blended {
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(body, &[ask], cx)).unwrap()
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

/// `edge` of `body` rounded at `r` and the round taken off: the body's volume and face
/// count again, a solid, the same bytes on a second run.
fn round_trip(body: &Brep, edge: EdgeId, r: f64) {
    let got = rounded(body, edge, r);
    let out = &got.done.body;
    let f = got.made[0].face();
    let chain = match with_cx(|cx| identify(out, f, cx)).unwrap() {
        Recognised::Found(c) => c,
        Recognised::NotRecognised { why } => panic!("{why:?}"),
    };
    assert_eq!(chain.faces(), &[f]);
    let done = with_cx(|cx| remove(out, std::slice::from_ref(&chain), cx)).unwrap();
    let want = vol(body);
    let v = vol(&done.body);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    assert_eq!(done.body.faces().len(), body.faces().len());
    let report = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    let again = with_cx(|cx| remove(out, &[chain], cx)).unwrap();
    assert_eq!(
        scx_record::encode(&done.body).unwrap(),
        scx_record::encode(&again.body).unwrap()
    );
}

#[test]
fn a_round_on_a_nurbs_top_comes_off_to_the_block() {
    let b = block();
    let b = as_nurbs(&b, face_on(&b, p(5.0, 5.0, 10.0)));
    round_trip(&b, edge_at(&b, p(5.0, 0.0, 10.0)), 2.0);
}

#[test]
fn a_round_ending_on_a_nurbs_face_comes_off_to_the_block() {
    let b = block();
    let b = as_nurbs(&b, face_on(&b, p(0.0, 5.0, 5.0)));
    round_trip(&b, edge_at(&b, p(5.0, 0.0, 10.0)), 2.0);
}

#[test]
fn a_round_on_a_nurbs_cylinder_comes_off_to_the_sharp_upright() {
    let b = line_and_arc(4.0);
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let b = as_nurbs(&b, wall);
    round_trip(&b, edge_at(&b, p(15.0, 5.0, 2.0)), 1.0);
}

/// The round of `edge` of `body` at `r`, its face put as its NURBS image: read by the pin's
/// sampled test (`identify_fillet`) and taken off, back to `body`.
fn nurbs_round_comes_off(body: &Brep, edge: EdgeId, r: f64) -> scx_local::blend::FilletChain {
    let got = rounded(body, edge, r);
    let f = got.made[0].face();
    let out = as_nurbs(&got.done.body, f);
    let chain = match with_cx(|cx| identify(&out, f, cx)).unwrap() {
        Recognised::Found(c) => c,
        Recognised::NotRecognised { why } => panic!("{why:?}"),
    };
    assert_eq!(chain.faces(), &[f]);
    assert_eq!(chain.kinds(), &[RoundKind::Nurbs]);
    assert_eq!(chain.how(), Identified::Sampled);
    assert_eq!(chain.owed(), Some(Owed::FilletRibs));
    let done = with_cx(|cx| remove(&out, std::slice::from_ref(&chain), cx)).unwrap();
    let want = vol(body);
    let v = vol(&done.body);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    assert_eq!(done.body.faces().len(), body.faces().len());
    let report = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    chain
}

#[test]
fn a_nurbs_round_on_a_block_is_read_and_comes_off() {
    let b = block();
    nurbs_round_comes_off(&b, edge_at(&b, p(5.0, 0.0, 10.0)), 2.0);
}

#[test]
fn a_nurbs_round_on_a_cylinder_s_rim_is_read_and_comes_off() {
    let b = line_and_arc(4.0);
    nurbs_round_comes_off(&b, edge_at(&b, p(15.0, 5.0, 2.0)), 1.0);
}

/// A NURBS face whose edges meet its neighbours at an angle has no rails: not a round.
#[test]
fn a_nurbs_top_is_no_round() {
    let b = block();
    let top = face_on(&b, p(5.0, 5.0, 10.0));
    let b = as_nurbs(&b, top);
    match with_cx(|cx| identify(&b, top, cx)).unwrap() {
        Recognised::NotRecognised { why } => assert_eq!(why, NotAFillet::NoRails),
        Recognised::Found(c) => panic!("{c:?}"),
    }
}

/// An upright cylinder, radius 5 and 4 high, its top rim rounded at 1 (a torus ring), then
/// the face on `q` put as its NURBS image: the ring comes off to the sharp cylinder.
fn ring_with_nurbs_side(q: Point3) {
    let body = made::cylinder(&Frame::WORLD, mm(5.0), mm(4.0), &Document::default())
        .unwrap()
        .body;
    let got = rounded(&body, edge_at(&body, p(-5.0, 0.0, 4.0)), 1.0);
    let ring = got.made[0].face();
    let out = as_nurbs(&got.done.body, face_on(&got.done.body, q));
    let chain = match with_cx(|cx| identify(&out, ring, cx)).unwrap() {
        Recognised::Found(c) => c,
        Recognised::NotRecognised { why } => panic!("{why:?}"),
    };
    assert!(chain.closed());
    let done = with_cx(|cx| remove(&out, std::slice::from_ref(&chain), cx)).unwrap();
    let want = core::f64::consts::PI * 25.0 * 4.0;
    let v = vol(&done.body);
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
    assert_eq!(done.body.faces().len(), body.faces().len());
    let report = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
}

#[test]
fn a_ring_on_a_nurbs_top_comes_off_to_the_sharp_cylinder() {
    ring_with_nurbs_side(p(0.0, 0.0, 4.0));
}

/// The block of 1000 with its top front edge rounded by `size` in `section`, the round put as
/// its NURBS image, read, and taken off: the block again (volume 1000, six faces, a solid),
/// whatever the ribs' shape (a round of no one shape is still a round).
fn block_round_as_nurbs_comes_off(size: Size, section: Section) {
    let body = block();
    let edge = edge_at(&body, p(5.0, 0.0, 10.0));
    let ask = BlendAsk {
        edges: vec![edge],
        size,
        section,
    };
    let got = with_cx(|cx| blend(&body, &[ask], cx)).unwrap();
    assert_eq!(got.made.len(), 1);
    let f = got.made[0].face();
    // The round is there: the rounded block is smaller than the block.
    assert!(vol(&got.done.body) < 1000.0 - 1e-6);
    let out = as_nurbs(&got.done.body, f);
    assert!(matches!(out.face(f).unwrap().surface(), Surface::Nurbs(_)));
    let chain = match with_cx(|cx| identify(&out, f, cx)).unwrap() {
        Recognised::Found(c) => c,
        Recognised::NotRecognised { why } => panic!("{why:?}"),
    };
    assert_eq!(chain.faces(), &[f]);
    assert_eq!(chain.kinds(), &[RoundKind::Nurbs]);
    assert_eq!(chain.how(), Identified::Sampled);
    assert_eq!(chain.owed(), Some(Owed::FilletRibs));
    let done = with_cx(|cx| remove(&out, std::slice::from_ref(&chain), cx)).unwrap();
    let v = vol(&done.body);
    assert!((v - 1000.0).abs() <= 1e-9 * 1000.0, "{v} != 1000");
    assert_eq!(done.body.faces().len(), 6);
    let report = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
}

/// A radius law over the top front edge, its first value at the vertex `(0, 0, 10)`.
fn radius_law(values: &[f64]) -> Size {
    let body = block();
    let e = body.edge(edge_at(&body, p(5.0, 0.0, 10.0))).unwrap();
    let from = e
        .ends()
        .into_iter()
        .find(|v| {
            body.vertex(*v)
                .is_some_and(|x| (x.point() - p(0.0, 0.0, 10.0)).length() < 1e-9)
        })
        .unwrap();
    let v: Vec<Length> = values.iter().map(|&x| mm(x)).collect();
    Size::law(EdgeLaw::new(Measure::Radius, LawRound::CrossSection, &v, from).unwrap())
}

/// A variable-radius round (a linear law 1 to 3 along the edge, and a quadratic one) as its
/// NURBS image: the ribs differ in radius, so the round is read as variable, and comes off.
#[test]
fn a_variable_radius_nurbs_round_is_read_and_comes_off() {
    block_round_as_nurbs_comes_off(radius_law(&[1.0, 3.0]), Section::Circle);
    block_round_as_nurbs_comes_off(radius_law(&[1.0, 4.0, 1.0]), Section::Circle);
}

/// The Gn and conic sections as NURBS images: the ribs are interpolant or conic curves, not
/// arcs, and each round still comes off to the block.
#[test]
fn a_smooth_or_conic_section_nurbs_round_is_read_and_comes_off() {
    for order in [SmoothOrder::G2, SmoothOrder::G3, SmoothOrder::G4] {
        block_round_as_nurbs_comes_off(
            Size::Radius(mm(2.0)),
            Section::Smooth {
                order,
                fullness: Fullness::EqualArea,
            },
        );
    }
    block_round_as_nurbs_comes_off(
        Size::Radius(mm(2.0)),
        Section::Conic(Rho::new(0.5).unwrap()),
    );
    // A variable radius in a smooth section.
    block_round_as_nurbs_comes_off(
        radius_law(&[1.0, 3.0]),
        Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::EqualArea,
        },
    );
}

/// A round tangent to its neighbours on all four sides, so that its NURBS image reads as a
/// round both ways (a ball-cornered round: the supports across its long sides, the balls
/// across its ends; ribs of arcs one way and of lines the other): the rails run the way the
/// face is larger, along the edge, and the whole chain of twenty (12 rounds, 8 balls) comes
/// off to the block.
#[test]
fn a_round_tangent_on_four_sides_is_read_along_its_length_and_comes_off() {
    let body = block();
    let all: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    let r = 1.5;
    let ask = BlendAsk {
        edges: all,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let got = with_cx(|cx| blend(&body, &[ask], cx)).unwrap();
    // The middle of the top front round's arc: its centre line is at (y, z) = (r, 10 - r).
    let a = r / core::f64::consts::SQRT_2;
    let f = face_on(&got.done.body, p(5.0, r - a, 10.0 - r + a));
    let out = as_nurbs(&got.done.body, f);
    let chain = match with_cx(|cx| identify(&out, f, cx)).unwrap() {
        Recognised::Found(c) => c,
        Recognised::NotRecognised { why } => panic!("{why:?}"),
    };
    assert_eq!(chain.faces().len(), 12 + 8);
    assert!(chain.closed());
    assert_eq!(chain.how(), Identified::Sampled);
    let done = with_cx(|cx| remove(&out, std::slice::from_ref(&chain), cx)).unwrap();
    let v = vol(&done.body);
    assert!((v - 1000.0).abs() <= 1e-9 * 1000.0, "{v} != 1000");
    assert_eq!(done.body.faces().len(), 6);
    let report = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
}

/// The wall of the cylinder as its NURBS image (a closed surface, its seam at the piece\x27s end)
/// under the rounded rim: the ring comes off to the sharp cylinder, volume pi r^2 h.
#[test]
fn a_ring_beside_a_nurbs_cylinder_wall_comes_off_to_the_sharp_cylinder() {
    ring_with_nurbs_side(p(-5.0, 0.0, 2.0));
}
