// Written for solidcorex. Apache-2.0.
//! A round down a chamfered step's edge, over the arc below it and down a leaning wall. The step's
//! part of the arc and the column's are two faces on one cylinder, so the two rounds at the
//! step's corner share no face: one an ellipse's net, the other a torus, whose rail ends nearer
//! the corner. No route builds that corner yet, and solidcore refuses it too
//! (`corner vertex computation failure`): the answer is a refusal by name, never a defect.

#![allow(clippy::unwrap_used, clippy::panic)]

use scx_blend::{BlendAsk, Chamfer, InsertError, SetbackWhy, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_make::{Span, block};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_surface::blend::Section;

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The profile in the plane of y and z, from x = 0 to `x`.
fn along_x(profile: Vec<Segment>, x: f64, cx: &mut Cx<'_>) -> Brep {
    let frame = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
    let region = Region::new(profile, Vec::new(), Document::default().resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(x));
    scx_make::extrude(&region, &frame, span, cx).unwrap().body
}

/// The edge through `q`.
fn at(body: &Brep, q: Point3) -> EdgeId {
    let through = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=2000)
            .map(|i| interval.min() + interval.length() * f64::from(i) / 2000.0)
            .any(|t| curve.point(t).distance(q) < 0.02),
        EdgeShape::Collapsed => false,
    };
    let found: Vec<_> = body
        .edges()
        .filter(through)
        .map(scx_brep::Edge::id)
        .collect();
    match found.as_slice() {
        [e] => *e,
        _ => panic!("{} edges at {q:?}", found.len()),
    }
}

/// A wall leaning out by 2 in 5, 14 deep, up to an arc of 5 that ends upright; at `STEP` degrees
/// on that arc the column goes on 10 deep, the step chamfered by 4.
const STEP: f64 = -11.1;

#[test]
fn a_torus_that_ends_nearer_than_the_net_is_refused_by_name() {
    // about the arc's centre: it runs from the leaning wall at -lean to 0 degrees
    let on = |a: f64| {
        let (s, c) = fmath::sin_cos(a.to_radians());
        Point2::new(5.0 * c, 5.0 * s)
    };
    let lean = fmath::atan(0.4).to_degrees();
    let p = Point2::new;
    let (low, mid, o) = (on(-lean), on(STEP), p(0.0, 0.0));
    let foot = p(low.x - 8.0, low.y - 20.0);
    // the arc is drawn in two pieces that meet at the step's height, and stays two faces
    let part = under(Proofs::Prove, |cx| {
        let column = along_x(
            vec![
                Segment::line(p(-20.0, foot.y), foot),
                Segment::line(foot, low),
                Segment::arc(o, low, mid, Sense::Forward),
                Segment::arc(o, mid, p(5.0, 0.0), Sense::Forward),
                Segment::line(p(5.0, 0.0), p(5.0, 30.0)),
                Segment::line(p(5.0, 30.0), p(-20.0, 30.0)),
                Segment::line(p(-20.0, 30.0), p(-20.0, foot.y)),
            ],
            14.0,
            cx,
        );
        let over = Frame::new(Point3::new(10.0, -40.0, mid.y), Vec3::Z, Vec3::X).unwrap();
        let tool = block(&over, [mm(10.0), mm(80.0), mm(80.0)], cx)
            .unwrap()
            .body;
        boolean(&column, &tool, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let ask = |edges, size, section| BlendAsk {
        edges,
        size,
        section,
    };
    let step = at(&part, Point3::new(10.0, -8.0, mid.y));
    let part = under(Proofs::Prove, |cx| {
        let size = Size::Chamfer(Chamfer::Equal(mm(4.0)));
        blend(&part, &[ask(vec![step], size, Section::Chord)], cx)
    })
    .unwrap()
    .done
    .body;
    // the chamfer's plane is x + z = 14 + mid.y: over the upright wall, over the arc, then the
    // column's front edge along the arc and along the leaning wall
    let half = on(0.5 * STEP);
    let picks = [
        Point3::new(12.0 + mid.y, 5.0, 2.0),
        Point3::new(14.0 + mid.y - half.y, half.x, half.y),
        {
            let q = on(0.5 * (STEP - lean));
            Point3::new(14.0, q.x, q.y)
        },
        Point3::new(14.0, 0.5 * (foot.x + low.x), 0.5 * (foot.y + low.y)),
    ];
    let edges = picks.map(|q| at(&part, q)).to_vec();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let round = ask(edges.clone(), Size::Radius(mm(2.0)), Section::Circle);
        let got = under(proofs, |cx| blend(&part, &[round], cx));
        assert!(
            matches!(
                got,
                Err(InsertError::ViaSetback {
                    why: SetbackWhy::NotPlanar,
                    ..
                })
            ),
            "{proofs:?}: {:?}",
            got.map(|m| m.done.body.faces().count())
        );
    }
}
