// Written for solidcorex. Apache-2.0.
//! Law rounds at a turn (row `PF712`): two rounds at a vertex of a 10 mm block whose third
//! edge stays sharp mitre each other, as the pin's two-fillet mitre does for its variable
//! rounds.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, EdgeLaw, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::{LawRound, Measure, Section};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn block() -> Brep {
    made::block(&Frame::WORLD, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
}

/// The edge whose middle is `p`.
fn edge_at(body: &Brep, p: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - p).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

/// The vertex at `p`.
fn vertex_at(body: &Brep, p: Point3) -> VertexId {
    body.vertices()
        .find(|v| (v.point() - p).length() < 1e-9)
        .unwrap()
        .id()
}

fn removed(before: &Brep, after: &Brep) -> f64 {
    let [a, b] = [before, after].map(|x| {
        volume(
            x,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    });
    a - b
}

fn class(body: &Brep) -> Class {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(body, &mut cx, Scope::Import).unwrap();
    let _ = scx_check::contract(body, &mut cx, Contacts::Refused);
    report.class
}

/// The rolling-ball law `values` from `from`, or one radius where it is constant.
fn sized(values: [f64; 2], from: VertexId, round: LawRound) -> Size {
    Size::law(EdgeLaw::new(Measure::Radius, round, &values.map(mm), from).unwrap())
}

/// The block's vertex `(0, 0, 10)` and its three edges there: along x, along y, down z.
fn corner(body: &Brep) -> (VertexId, [EdgeId; 3]) {
    let v0 = vertex_at(body, Point3::new(0.0, 0.0, 10.0));
    let edges = [(5.0, 0.0, 10.0), (0.0, 5.0, 10.0), (0.0, 0.0, 5.0)]
        .map(|(x, y, z)| edge_at(body, Point3::new(x, y, z)));
    (v0, edges)
}

/// The block with the edges along x and y from `(0, 0, 10)` rounded by `laws` from that
/// vertex (and the edge down z by the third, if given).
fn rounded(laws: &[[f64; 2]], round: LawRound) -> (Brep, Result<Blended, InsertError>) {
    let body = block();
    let (v0, edges) = corner(&body);
    let asks: Vec<BlendAsk> = laws
        .iter()
        .zip(edges)
        .map(|(&l, e)| BlendAsk {
            edges: vec![e],
            size: sized(l, v0, round),
            section: Section::Circle,
        })
        .collect();
    let out = run(&body, &asks);
    (body, out)
}

/// Two rolling-ball laws at a turn are mitred where their cones cross, as the pin's
/// two-fillet mitre meets its variable fillets: a solid of the block's six faces and the two
/// rounds, removing the pin's volume (its rounds are B-spline and procedural fillet
/// surfaces, here the exact cones; held to 1e-4 relative, as SolidCraft holds the pin's
/// variable rounds). A round that runs to zero at the vertex ends on it, beside a round of
/// some width there (the side turn: their rails reach the sharp edge apart).
#[test]
fn rolling_ball_laws_at_a_turn_mitre_as_the_pin_does() {
    // (laws along x and y from the vertex, the pin's volume removed: its
    // `FilletSession::prepare_variable_radius_edges` with `FilletLaw::linear`, all fixes)
    for (laws, pin) in [
        ([[1.0, 2.0], [1.0, 2.0]], 9.878_564_574),
        ([[2.0, 1.0], [2.0, 1.0]], 9.272_291_350),
        ([[1.0, 2.0], [2.0, 3.0]], 18.255_038_582),
        ([[0.0, 2.0], [1.0, 2.0]], 7.813_919_401),
        ([[0.0, 2.0], [2.0, 2.0]], 11.397_499_941),
        ([[0.0, 2.0], [1.0, 1.0]], 4.969_011_295),
        ([[1.0, 1.0], [1.0, 1.0]], 4.196_166_392),
    ] {
        let (body, out) = rounded(&laws, LawRound::RollingBall);
        let out = out.unwrap_or_else(|e| panic!("{laws:?}: {e:?}")).done.body;
        assert_eq!(class(&out), Class::Solid, "{laws:?}");
        assert_eq!(out.faces().count(), 8, "{laws:?}");
        let got = removed(&body, &out);
        assert!(
            (got - pin).abs() <= 1e-4 * pin,
            "{laws:?}: removed {got}, the pin {pin}"
        );
    }
}

/// The cross-section round of the same laws (scx's own round, a circle of the law's radius
/// in each plane across the edge, and a little larger than the ball's) mitres where its side
/// rails leave the sharp edge at one point, two nets met by their intersection. Where they
/// reach it apart, no mitre of nets is built: refused at the route as before, a zero end by
/// the law before any trace (`size_law_not_positive`, as beside the radius), a positive one
/// as the vertex blend's (`blend_via_setback`).
#[test]
fn cross_section_laws_at_a_turn_mitre_where_their_side_rails_meet() {
    let (body, out) = rounded(&[[1.0, 2.0], [1.0, 2.0]], LawRound::CrossSection);
    let out = out.unwrap().done.body;
    assert_eq!(class(&out), Class::Solid);
    assert_eq!(out.faces().count(), 8);
    let got = removed(&body, &out);
    // larger than the balls' 9.8786, by the circles' lean over a ball's touch circle
    assert!(got > 9.878_564_574 && got < 9.95, "{got}");
    for (laws, name) in [
        ([[0.0, 2.0], [1.0, 2.0]], "plan_trace"),
        ([[0.0, 2.0], [2.0, 2.0]], "plan_trace"),
        ([[1.0, 2.0], [2.0, 3.0]], "blend_via_setback"),
    ] {
        let (_, out) = rounded(&laws, LawRound::CrossSection);
        let err = out.unwrap_err();
        assert_eq!(err.name(), name, "{laws:?}: {err:?}");
    }
}

/// Three law rounds at the block's corner meet in the vertex blend's corner, which is not
/// built for laws: refused by name (a zero end beside two rounds of some width by the law,
/// before any trace). The pin builds three constant laws with its Coons patch
/// (`MakeAnalyticCornerSurface` returns false for a variable-radius solver; 10 faces,
/// removing 6.291339894) and refuses [0,2], [1,2], [1,2] (`NoCenterLineTraced`).
#[test]
fn three_law_rounds_at_a_corner_are_refused_by_name() {
    for (laws, name) in [
        ([[1.0, 1.0], [1.0, 1.0], [1.0, 1.0]], "blend_via_setback"),
        ([[0.0, 2.0], [1.0, 2.0], [1.0, 2.0]], "plan_trace"),
    ] {
        let (_, out) = rounded(&laws, LawRound::RollingBall);
        let err = out.unwrap_err();
        assert_eq!(err.name(), name, "{laws:?}: {err:?}");
    }
}
