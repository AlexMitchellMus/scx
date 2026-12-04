// Written for solidcorex. Apache-2.0.
//! Blends of both convexities whose rails cross before their corner (research 80
//! "`BL35j` as built"): rounds rolled over at the cusp (row `PF22`), chamfers built as the
//! pin's Mixed corner (research 80 "`BL65` as built").
//!
//! The tangent peg: a bar 40 × 16 × 10 joined with a cylinder `R = 8` about `(40, 8)`,
//! 20 high, so the bar's front face `y = 0` runs tangent into the cylinder along `x = 40`.
//! The front top edge (convex) and the concave arc where the bar's top meets the cylinder
//! both leave `V = (40, 0, 10)` along `-x`: the top closes to a cusp at `V`, and blends of
//! size `d` on the two edges have rails on the top, `y = d` and the circle of radius `8 + d`,
//! that cross at `X = (40 - sqrt(32 d), d, 10)`, before `V`. For rounds the cusp rolls over
//! (row `PF22`, the pin's #23442) in two passes. For chamfers by two distances it is built
//! (row `BL65`): two Coons faces on the corner's closed-form vertices, Sampled
//! (`Owed::MixedCorner`). One equal chamfer of both is built in turns (pin #24186), the
//! convex edge first.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{Map, agree, maps, measure, moved};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn extrude(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

/// The tangent peg.
fn peg() -> Brep {
    let c = [q(0.0, 0.0), q(40.0, 0.0), q(40.0, 16.0), q(0.0, 16.0)];
    let bar = extrude(
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect(),
        0.0,
        10.0,
    );
    let cyl = extrude(
        vec![Segment::circle(q(40.0, 8.0), 8.0, Sense::Forward)],
        0.0,
        20.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&bar, &cyl, BooleanOp::Union, &mut cx).unwrap().body
}

/// The edge whose curve passes nearest `at` at its middle.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - at).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {at:?}");
    best.1.unwrap()
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
}

fn asks_of(body: &Brep, size: &Size, section: Section) -> [BlendAsk; 1] {
    let front = edge_at(body, Point3::new(20.0, 0.0, 10.0));
    let arc = edge_at(body, Point3::new(32.0, 8.0, 10.0));
    [BlendAsk {
        edges: vec![front, arc],
        size: size.clone(),
        section,
    }]
}

/// The cusp rolls over (row `PF22`, the pin's #23442): the front edge rounded first, then
/// the arc's concave remnant with the front round's end arc. The pin's volumes for the same
/// part and asks are its records of the cases `report-peg-front-and-concave-rounds-together-r2`
/// and `-r5`. The second pass's rib at the vanishing end arc is the rib machinery's own
/// Sampled tangent end; the Roll-over adds no Sampled step of its own.
fn rolls_over_at_the_cusp(r: f64, pin: f64) {
    let body = peg();
    let asks = asks_of(&body, &Size::Radius(mm(r)), Section::Circle);
    let out = run(&body, &asks).unwrap();
    let v = vol(&out.done.body);
    assert!((v - pin).abs() < 1e-3, "r{r}: {v}");
    let owed: Vec<_> = sampled_warnings(&out.done.body)
        .into_iter()
        .map(|w| w.kind)
        .collect();
    assert!(
        owed.iter().all(|k| *k
            == WarningKind::Sampled {
                owed: Owed::RibTangentEnd
            }),
        "r{r}: {owed:?}"
    );
}

#[test]
fn the_peg_s_front_edge_and_concave_arc_rounded_together_at_r2_roll_over_at_the_cusp() {
    rolls_over_at_the_cusp(2.0, 9399.383181);
}

#[test]
fn the_peg_s_front_edge_and_concave_arc_rounded_together_at_r5_roll_over_at_the_cusp() {
    rolls_over_at_the_cusp(5.0, 9305.429136);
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

fn has_vertex(b: &Brep, q: Point3) -> bool {
    b.vertices().any(|x| (x.point() - q).length() < 1e-9)
}

/// The chamfered corner (row `BL65`; until it, refused as crossing rails like the rounds),
/// asked as two equal distances along the top (so not as one equal chamfer, which is built
/// in turns: the next test): built twice to the same bytes, a solid that passes the contract, with the corner's six
/// vertices at their closed forms (research 80 "`BL35j` as built") and its new edges
/// Sampled, owed the Mixed corner's proof.
///
/// The volume is bounded independently: away from the box `[X_x - d, 40] x [-d, d] x
/// [10 - d, 10 + d]` the body is the peg less the front chamfer's prism (`d²/2` a unit of
/// length) and with the concave chamfer's half turn (Pappus: area `d²/2` about a centroid
/// `8 + d/3` from the axis), each in closed form (outside the box the two sweeps are
/// disjoint and untrimmed, and the corner's faces lie inside it), so the volume is that
/// within the box's volume.
#[test]
fn the_peg_s_front_edge_and_concave_arc_chamfered_by_distances_are_built_as_a_mixed_corner() {
    let body = peg();
    let top = top_face(&body);
    for d in [2.0_f64, 5.0] {
        let distances = Chamfer::Distances {
            first: mm(d),
            second: mm(d),
            along: top,
        };
        let asks = asks_of(&body, &Size::Chamfer(distances), Section::Chord);
        let a = run(&body, &asks).unwrap().done.body;
        let b = run(&body, &asks).unwrap().done.body;
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let report = scx_check::check(&a, &mut cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "d = {d}: {report:?}");
        scx_check::contract(&a, &mut cx, Contacts::Refused).unwrap();
        assert_eq!(
            scx_record::encode(&a).unwrap(),
            scx_record::encode(&b).unwrap()
        );
        let x = 40.0 - (32.0 * d).sqrt();
        for p in [
            Point3::new(x, d, 10.0),
            Point3::new(40.0 - (16.0 * d + d * d).sqrt(), 0.0, 10.0 - d),
            Point3::new(40.0, 0.0, 10.0 - d),
            Point3::new(40.0, 0.0, 10.0),
            Point3::new(40.0, 0.0, 10.0 + d),
            Point3::new(40.0 - (16.0 * d - d * d).sqrt(), d, 10.0 + d),
        ] {
            assert!(has_vertex(&a, p), "d = {d}: no vertex at {p:?}");
        }
        let owed: Vec<_> = sampled_warnings(&a).into_iter().map(|w| w.kind).collect();
        assert!(!owed.is_empty());
        assert!(
            owed.iter().all(|k| *k
                == WarningKind::Sampled {
                    owed: Owed::MixedCorner
                }),
            "{owed:?}"
        );
        let pi = core::f64::consts::PI;
        let peg = 40.0 * 16.0 * 10.0 + 960.0 * pi;
        let swept = peg - 40.0 * d * d / 2.0 + pi * (8.0 + d / 3.0) * d * d / 2.0;
        let boxed = (40.0 - (x - d)) * (2.0 * d) * (2.0 * d);
        let got = vol(&a);
        assert!(
            (got - swept).abs() <= boxed,
            "d = {d}: volume {got}, {swept} within {boxed}"
        );
    }
}

/// The bar's top: the face both asked edges bound.
fn top_face(body: &Brep) -> FaceId {
    let faces =
        |e: EdgeId| -> Vec<FaceId> { body.edge(e).unwrap().fins().map(|f| f.face).collect() };
    let front = faces(edge_at(body, Point3::new(20.0, 0.0, 10.0)));
    let arc = faces(edge_at(body, Point3::new(32.0, 8.0, 10.0)));
    *front.iter().find(|f| arc.contains(f)).unwrap()
}

/// One equal chamfer of the front edge and the concave arc (pin #24186): the convex edge
/// turns over into the concave one at `V`, so they are built in two turns, the front edge
/// first and the arc on what it leaves. The body is the two edges chamfered one at a time,
/// to the same bytes, with nothing Sampled (no Mixed corner), a solid under the contract.
/// At `d = 2` its volume is the case `report-peg-front-and-concave-chamfers-together-d2`'s
/// integration of that rule (research 80 "PM1-5 as built"), 9374.142833 to the case's 4e-5.
#[test]
fn the_peg_s_front_edge_and_concave_arc_in_one_chamfer_are_the_edges_chamfered_one_at_a_time() {
    let body = peg();
    for d in [2.0_f64, 5.0] {
        let size = Size::Chamfer(Chamfer::Equal(mm(d)));
        let [both] = asks_of(&body, &size, Section::Chord);
        let together = run(&body, std::slice::from_ref(&both)).unwrap();
        let a = together.done.body;
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let report = scx_check::check(&a, &mut cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "d = {d}: {report:?}");
        scx_check::contract(&a, &mut cx, Contacts::Refused).unwrap();
        assert!(sampled_warnings(&a).is_empty(), "d = {d}");
        assert_eq!(together.made.len(), 2, "d = {d}");
        assert!(together.made.iter().all(|m| m.ask() == 0));
        let one = |edge: EdgeId| BlendAsk {
            edges: vec![edge],
            size: size.clone(),
            section: Section::Chord,
        };
        let first = run(&body, &[one(both.edges[0])]).unwrap().done.body;
        let second = run(&first, &[one(both.edges[1])]).unwrap().done.body;
        assert_eq!(
            scx_record::encode(&a).unwrap(),
            scx_record::encode(&second).unwrap(),
            "d = {d}"
        );
        if d == 2.0 {
            let got = vol(&a);
            assert!((got - 9374.142833).abs() <= 4e-5, "volume {got}");
        }
    }
}

/// The body's largest distance between an edge's curve and one of its pcurves on its
/// surface, at one parameter, less the edge's record (row `PF841`): at 4097 stations an edge,
/// and how many sampled edges it read.
fn past_record(b: &Brep) -> (f64, usize) {
    let (mut worst, mut sampled) = (f64::NEG_INFINITY, 0);
    for e in b.edges() {
        let Some(Recorded {
            basis: Basis::Sampled { .. },
            acc,
        }) = e.accuracy()
        else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        sampled += 1;
        for u in e.uses() {
            let UseGeom::Pcurve { curve: on, .. } = u.geom() else {
                continue;
            };
            for i in 0..=4096 {
                let t = interval.min() + f64::from(i) / 4096.0 * interval.length();
                let off = (curve.point(t) - u.face().surface().point(on.point(t))).length();
                worst = worst.max(off - acc.length().mm());
            }
        }
    }
    (worst, sampled)
}

/// The concave arc rounded alone (row `PF841`; the fix is row `PF791`'s): the round fades out
/// at the cusp on each side of the bar, so it ends in two ribs marched from a tangent end
/// across its torus. A rib's curve runs evenly along its chords and the torus's parameters
/// do not, so pcurves straight between the stations lay up to 2.1e-5 mm off the curve, past
/// the edge's record and the checker's 1e-5. The bodies pass the check, in place and turned,
/// mirrored and scaled, and no pcurve is further from its curve than the edge records.
#[test]
fn the_peg_s_concave_arc_rounded_alone_ends_in_ribs_their_pcurves_follow() {
    let body = peg();
    let arc = edge_at(&body, Point3::new(32.0, 8.0, 10.0));
    for r in [2.0, 3.0] {
        let round = |x: &Brep, map: &Map| {
            let ask = BlendAsk {
                edges: vec![arc],
                size: Size::Radius(mm(map.length(r))),
                section: Section::Circle,
            };
            run(x, &[ask])
                .map(|o| o.done.body)
                .map_err(|e| format!("{e:?}"))
        };
        let out = round(&body, &Map::IDENTITY).unwrap();
        let (past, sampled) = past_record(&out);
        assert!(sampled == 2 && past <= 1e-12, "r{r}: {past:e} of {sampled}");
        let here = measure(&out).unwrap_or_else(|e| panic!("r{r}: {e}"));
        for map in maps() {
            let there = round(&moved(&body, &map).unwrap(), &map)
                .and_then(|b| measure(&b))
                .and_then(|m| agree(&here.mapped(&map), &m, map.rounding(&here), true));
            assert_eq!(there, Ok(()), "r{r} {}", map.name);
        }
    }
}

/// Where the Roll-over is tried and refused, the corner's refusal names why: at `r = 10` the
/// second pass's round runs off its face as a concave chain, which no overflow is built for.
#[test]
fn a_refused_cusp_says_why_its_roll_over_was() {
    let body = peg();
    let asks = asks_of(&body, &Size::Radius(mm(10.0)), Section::Circle);
    let refused = run(&body, &asks).unwrap_err();
    let InsertError::RailsCross {
        rolled: Some(why), ..
    } = &refused
    else {
        panic!("{refused:?}")
    };
    assert!(matches!(**why, InsertError::Unrolled { .. }), "{why:?}");
    let (said, why) = (refused.to_string(), why.to_string());
    assert!(
        said.ends_with(&format!(
            "rolling one round over the other was tried first: {why}"
        )),
        "{said}"
    );
}
