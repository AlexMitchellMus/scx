// Written for solidcorex. Apache-2.0.
//! A blended edge written as a NURBS line whose first or last control point is repeated: its
//! first derivative is zero at that end, so the blend's spine has no speed there (row `PF1211`).
//! The pin builds the chamfer and the round on such an edge exactly as on the plain line: a
//! 10 mm cube's edge chamfered 1 takes off 5, rounded 1 takes off `10 (1 - pi/4)`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The cube's side.
const SIDE: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The cube `[0, SIDE]^3`.
fn cube() -> Brep {
    let doc = Document::default();
    let o = Point3::new(0.0, 0.0, 0.0);
    let frame = Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let p = [[0.0, 0.0], [SIDE, 0.0], [SIDE, SIDE], [0.0, SIDE]].map(|[x, y]| Point2::new(x, y));
    let next = p.iter().cycle().skip(1);
    let sides = p.iter().zip(next).map(|(a, b)| Segment::line(*a, *b));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    made::extrude(&region, &frame, Span::new(mm(0.0), mm(SIDE)), &doc)
        .unwrap()
        .body
}

/// The edge from `a` to `b` (either way round).
fn edge_at(body: &Brep, a: Point3, b: Point3) -> EdgeId {
    let near = |p: Point3, q: Point3| (p - q).length() < 1e-9;
    let mut found = body.edges().filter(|e| {
        let [s, t] = [e.start().point(), e.end().point()];
        (near(s, a) && near(t, b)) || (near(s, b) && near(t, a))
    });
    let e = found.next().expect("an edge there");
    assert!(found.next().is_none());
    e.id()
}

/// Which end of the edge has no speed.
#[derive(Clone, Copy, Debug)]
enum Still {
    Start,
    End,
}

/// `body` with the edge `g` written as a NURBS line of degree 2 over `12.9..38.7` whose two
/// control points at the `still` end coincide: the curve stays on its line, but its first
/// derivative is zero there (the pin's probe).
fn cusped(body: &Brep, g: EdgeId, still: Still) -> Brep {
    let doc = Document::default();
    let mut draft = body.edit();
    let e = body.edges().find(|e| e.id() == g).unwrap();
    let [p, q] = [e.start().point(), e.end().point()];
    let points = match still {
        Still::Start => [p, p, q],
        Still::End => [p, q, q],
    };
    let knots = KnotVector::new(2, vec![12.9, 12.9, 12.9, 38.7, 38.7, 38.7]).unwrap();
    let points = points.map(|p| [p.x, p.y, p.z]).to_vec();
    let line = NurbsCurve::new(knots, points, None).unwrap();
    let (at, side) = match still {
        Still::Start => (line.domain().min(), Approach::Above),
        Still::End => (line.domain().max(), Approach::Below),
    };
    let [_, d1] = line.derivs::<2>(at, side).unwrap();
    assert!(d1.iter().all(|x| *x == 0.0), "{d1:?}");
    draft.edge_mut(g).unwrap().shape = EdgeShape::Curve {
        interval: line.domain(),
        curve: Curve::Nurbs(Arc::new(line)),
    };
    for f in body.faces() {
        draft
            .write_pcurves_fitting(f.id(), &doc, &mut Budget::unlimited(), &Stop::new())
            .unwrap();
    }
    draft.finish(&doc).unwrap().0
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

/// `body` blended along `g` by `size` and `section` passes the whole check and takes off
/// `takes` to 1e-9 of the cube.
fn takes(body: &Brep, g: EdgeId, size: Size, section: Section, takes: f64, what: &str) {
    let ask = BlendAsk {
        edges: vec![g],
        size,
        section,
    };
    with(|cx| {
        let out = blend(body, &[ask], cx)
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .done
            .body;
        let (got, want) = (vol(&out), SIDE * SIDE * SIDE - takes);
        assert!((got - want).abs() < 1e-9 * want, "{what}: {got} for {want}");
        let report = scx_check::check(&out, cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
        scx_check::contract(&out, cx, Contacts::Refused).unwrap();
    });
}

/// The cube's bottom front edge written with no speed at either end is chamfered 1 and rounded
/// 1 as the plain line is: the pin removes 5.0 and 2.1460183660256.
#[test]
fn an_edge_with_no_speed_at_an_end_blends_as_its_line() {
    let plain = cube();
    let ends = [Point3::new(0.0, 0.0, 0.0), Point3::new(SIDE, 0.0, 0.0)];
    let g = edge_at(&plain, ends[0], ends[1]);
    let round = SIDE * (1.0 - std::f64::consts::FRAC_PI_4);
    assert!((round - 2.146_018_366_025_6).abs() < 1e-12);
    for still in [Still::Start, Still::End] {
        let b = cusped(&plain, g, still);
        let g = edge_at(&b, ends[0], ends[1]);
        let chamfer = Size::Chamfer(Chamfer::Equal(mm(1.0)));
        takes(
            &b,
            g,
            chamfer,
            Section::Chord,
            5.0,
            &format!("chamfer {still:?}"),
        );
        let radius = Size::Radius(mm(1.0));
        takes(
            &b,
            g,
            radius,
            Section::Circle,
            round,
            &format!("round {still:?}"),
        );
    }
}
