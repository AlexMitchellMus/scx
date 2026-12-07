// Written for solidcorex. Apache-2.0.
//! A radius law on an edge closed on itself whose two ends are other radii (the pin's
//! `BlendRefusal::LawEndsApart`, `blend_refusal::law_ends_apart` and
//! `FilletSession::refuse_law_ends_apart`): the edge's one vertex would need two balls at
//! once, so the round is refused before the edges are prepared, naming both radii and the
//! body's intersection tolerance. Ends one within that tolerance build, against the closed
//! form of a round on a cylinder's rim.
//!
//! The body is a cylinder of radius 10 and height 10; its top rim (one circular edge, closed
//! on its one vertex) is rounded. A constant round of radius `r` removes the corner's spandrel
//! `(1 - π/4) r²` swept about the axis at its centroid, `r (10 - 3π) / (3 (4 - π))` in from
//! the rim (Pappus).
//!
//! The pin's tests (#3452, `blend_refusal.rs` `a_closed_edge_s_law_ending_at_another_radius_is_refused`
//! and the ops `a_variable_round_of_a_closed_edge_ending_at_another_radius_is_refused`) are
//! ported: the cup's concave floor circle and a cylinder's rim, both ways round; ends within
//! the tolerance (equal, and 1e-12 apart) on the cup's floor build its Pappus closed form with
//! the cup's five faces and the round; an open edge's law is not refused.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, EdgeLaw, InsertError, PlanError, Size, SizeError, TraceError, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, VertexId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{LawRound, Measure, Section};

const RADIUS: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A cylinder about the z axis from `z0`, of radius `r` and height `h`.
fn post(z0: f64, r: f64, h: f64) -> Brep {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, z0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::cylinder(
        &frame,
        mm(r),
        mm(h),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The closed circular edge of `body` of radius `r` at height `z`, and its one vertex.
fn circle(body: &Brep, r: f64, z: f64) -> (EdgeId, VertexId) {
    let rim = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.0, 0.3, 0.7].iter().all(|&s| {
                let p = curve.point(interval.min() + s * interval.length());
                (p.z - z).abs() < 1e-9 && (scx_num::fmath::hypot(p.x, p.y) - r).abs() < 1e-9
            }),
            EdgeShape::Collapsed => false,
        })
        .unwrap();
    let [v, w] = rim.ends();
    assert_eq!(v, w, "the circle is closed on one vertex");
    (rim.id(), v)
}

/// The cylinder of radius 10 and height 10, its top rim and the rim's one vertex.
fn cylinder() -> (Brep, EdgeId, VertexId) {
    let body = post(0.0, RADIUS, 10.0);
    let (rim, v) = circle(&body, RADIUS, 10.0);
    (body, rim, v)
}

/// The pin's cup: a cylinder of radius 450 and height 500 less a pocket of radius 360 from
/// z = 120, its concave floor circle (radius 360 at z = 120) and the circle's vertex.
fn cup() -> (Brep, EdgeId, VertexId) {
    let body = with_cx(|cx| {
        boolean(
            &post(0.0, 450.0, 500.0),
            &post(120.0, 360.0, 400.0),
            BooleanOp::Subtract,
            cx,
        )
    })
    .unwrap()
    .body;
    let (floor, v) = circle(&body, 360.0, 120.0);
    (body, floor, v)
}

fn law(round: LawRound, values: [f64; 2], from: VertexId) -> Size {
    Size::law(EdgeLaw::new(Measure::Radius, round, &values.map(mm), from).unwrap())
}

fn rounded(body: &Brep, rim: EdgeId, size: Size) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![rim],
        size,
        section: Section::Circle,
    };
    with_cx(|cx| blend(body, &[ask], cx)).map(|b| b.done.body)
}

/// The volume a constant round of radius `r` takes off the rim (module docs).
fn rim_round(r: f64) -> f64 {
    let centroid = r * (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    (1.0 - PI / 4.0) * r * r * 2.0 * PI * (RADIUS - centroid)
}

/// The refusal's law ends and tolerance, or a panic naming what came instead.
fn ends_apart(case: &str, refused: Result<Brep, InsertError>, rim: EdgeId) -> (f64, f64, f64) {
    match refused {
        Err(InsertError::Plan(PlanError::Trace {
            ask: 0,
            cause:
                TraceError::Size {
                    edge,
                    cause:
                        SizeError::LawEndsApart {
                            edge: named,
                            start,
                            end,
                            tolerance,
                        },
                },
        })) if edge == rim && named == rim => (start, end, tolerance),
        other => panic!("{case}: {:?}", other.map(|_| "built")),
    }
}

/// A law from 1 to 2 round the rim ends where it starts at another radius: refused before
/// the trace, naming both radii and the body's intersection tolerance (twice its zone), for
/// either round of the law and from either way round.
#[test]
fn a_law_round_a_closed_edge_ending_at_another_radius_is_refused_naming_both() {
    let (body, rim, v) = cylinder();
    let xsect = body.resolution().xsect().mm();
    assert!((xsect - 2.0 * body.resolution().zone().mm()).abs() < 1e-18);
    for round in [LawRound::CrossSection, LawRound::RollingBall] {
        for values in [[1.0, 2.0], [2.0, 1.0]] {
            let case = format!("{round:?} {values:?}");
            let (start, end, tolerance) =
                ends_apart(&case, rounded(&body, rim, law(round, values, v)), rim);
            assert_eq!([start, end], values, "{case}");
            assert_eq!(tolerance, xsect, "{case}");
        }
    }
}

/// Ends apart by five times the intersection tolerance are refused; ends apart by a
/// thousandth of it are one ball, and the round builds a solid taking the constant round's
/// closed form off the rim (to the law's change of a part in 1e9).
#[test]
fn a_law_round_a_closed_edge_builds_only_where_its_ends_are_one_ball() {
    let (body, rim, v) = cylinder();
    let xsect = body.resolution().xsect().mm();
    let apart = law(LawRound::CrossSection, [1.0, 1.0 + 5.0 * xsect], v);
    let (start, end, _) = ends_apart("5 xsect", rounded(&body, rim, apart), rim);
    assert_eq!(start, 1.0);
    assert!((end - start - 5.0 * xsect).abs() < 1e-15, "{end}");

    let before = vol(&body);
    let one = law(LawRound::CrossSection, [1.0, 1.0 + 1e-3 * xsect], v);
    let made = rounded(&body, rim, one).unwrap();
    let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    let took = before - vol(&made);
    let want = rim_round(1.0);
    assert!(
        (took - want).abs() < 1e-7 * want,
        "took {took}, want {want}"
    );
}

/// The pin's #3452 cases: a law from 1.6 to 0.8 (and back) round the cup's concave floor
/// circle and round a cylinder's convex rim (radius 20, height 60) is refused by name; on the
/// floor, ends equal or a rounding (1e-12) apart build the cup plus the concave round's corner
/// `(1 - π/4) r²` at its centroid's radius `360 - c r` turned round the axis (Pappus), with the
/// cup's five faces and the round. A law on an open edge (a block's edge, 1 to 0.5) is not
/// refused and builds.
#[test]
fn the_pins_cup_floor_and_rim_laws_are_refused_both_ways_and_equal_ends_build() {
    let (cup_body, floor, fv) = cup();
    let rim_body = post(0.0, 20.0, 60.0);
    let (rim, rv) = circle(&rim_body, 20.0, 60.0);
    for (case, body, e, v) in [("floor", &cup_body, floor, fv), ("rim", &rim_body, rim, rv)] {
        for radii in [[1.6, 0.8], [0.8, 1.6]] {
            let case = format!("{case} {radii:?}");
            let (start, end, _) = ends_apart(
                &case,
                rounded(body, e, law(LawRound::CrossSection, radii, v)),
                e,
            );
            assert_eq!([start, end], radii, "{case}");
        }
    }
    let c = (10.0 - 3.0 * PI) / (3.0 * (4.0 - PI));
    let cupped = PI * (450.0 * 450.0 * 500.0 - 360.0 * 360.0 * 380.0);
    let want = cupped + 2.0 * PI * (360.0 - c * 1.6) * 1.6 * 1.6 * (1.0 - PI / 4.0);
    for radii in [[1.6, 1.6], [1.6, 1.6 + 1e-12]] {
        let made = rounded(&cup_body, floor, law(LawRound::CrossSection, radii, fv))
            .unwrap_or_else(|e| panic!("{radii:?}: {e:?}"));
        let class = with_cx(|cx| scx_check::check(&made, cx, Scope::Import).unwrap().class);
        assert_eq!(class, Class::Solid, "{radii:?}");
        let got = vol(&made);
        assert!(
            (got - want).abs() < 1e-9 * want,
            "{radii:?}: {got} against {want}"
        );
        assert_eq!(made.faces().count(), 6, "{radii:?}");
    }
    let block = {
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        scx_make::block(
            &frame,
            [10.0, 10.0, 10.0].map(mm),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body
    };
    let open = block
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.min() + 0.5 * interval.length());
                (p - Point3::new(5.0, 0.0, 0.0)).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap();
    let from = open.start().id();
    let made = rounded(
        &block,
        open.id(),
        law(LawRound::CrossSection, [1.0, 0.5], from),
    )
    .unwrap();
    assert_eq!(made.faces().count(), block.faces().count() + 1);
}
