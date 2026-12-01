// Written for solidcorex. Apache-2.0.
//! The blend's result relations (research 74 MR1, docs/02-testing.md §5): where the closed
//! forms of `insert.rs` and `corner.rs` say what one body is, these say how bodies relate.
//!
//! - **Equivariance.** A round on a moved, mirrored or scaled block is the moved round (the
//!   radius scaled with the body); the asks are by id, which a transform keeps. A mirror
//!   swaps every face's sides and reverses the edges' turns, so a convexity test that reads
//!   a sign wrongly shows here and nowhere a closed form reaches.
//! - **Order.** The asks' order, and one ask against one ask per edge, give one body.
//! - **Round trip.** The record's save and load gives the body back.
//! - **Cut then join.** A rounded block cut by a box and joined to its common part is the
//!   rounded block again, faces included.
//! - **Jitter.** A radius changed by `1e-9` mm changes the volume within that.
//!
//! The wide sweeps (`wide_*`, ignored; CI's slow tier) add more radii, the far map and the
//! whole-block rounds; their run time is in research 74's MR1 section.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{self as rel, Known, Map, Outcome, Sweep};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn block() -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

fn cylinder() -> Brep {
    made::cylinder(&Frame::WORLD, mm(5.0), mm(4.0), &Document::default())
        .unwrap()
        .body
}

fn extruded(segs: Vec<Segment>, h: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

fn polygon(pts: &[[f64; 2]], h: f64) -> Brep {
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    extruded(segs, h)
}

/// An L whose inside edge runs along z at `(5, 5)`.
fn ell() -> Brep {
    polygon(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 5.0],
            [5.0, 5.0],
            [5.0, 10.0],
            [0.0, 10.0],
        ],
        4.0,
    )
}

/// A wall along `y = 0` running on into a quarter cylinder about `(10, 5)`.
fn line_and_arc() -> Brep {
    extruded(
        vec![
            Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
            Segment::arc(
                Point2::new(10.0, 5.0),
                Point2::new(10.0, 0.0),
                Point2::new(15.0, 5.0),
                Sense::Forward,
            ),
            Segment::line(Point2::new(15.0, 5.0), Point2::new(0.0, 5.0)),
            Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
        ],
        4.0,
    )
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

/// The rounds asked: each a set of edges and a radius.
type Asks = Vec<(Vec<EdgeId>, f64)>;

/// `body` rounded by `asks`, each radius carried by `map`.
fn round(body: &Brep, asks: &Asks, map: &Map) -> Result<Brep, String> {
    let asks: Vec<BlendAsk> = asks
        .iter()
        .map(|(edges, r)| BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(mm(map.length(*r))),
            section: Section::Circle,
        })
        .collect();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, &asks, &mut cx)
        .map(|b| b.done.body)
        .map_err(|e| format!("{e:?}"))
}

fn bool_op(op: BooleanOp) -> impl Fn(&Brep, &Brep) -> Result<Brep, String> {
    move |a, b| {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        boolean(a, b, op, &mut cx)
            .map(|d| d.body)
            .map_err(|e| format!("{e:?}"))
    }
}

/// A case: a label, its body and its asks.
struct Case {
    label: String,
    body: Brep,
    asks: Asks,
}

fn case(label: &str, body: Brep, at: &[&[[f64; 3]]], radii: &[f64]) -> Case {
    let asks = at
        .iter()
        .zip(radii)
        .map(|(qs, &r)| {
            let edges = qs
                .iter()
                .map(|q| edge_at(&body, p(q[0], q[1], q[2])))
                .collect();
            (edges, r)
        })
        .collect();
    Case {
        label: label.to_string(),
        body,
        asks,
    }
}

/// The fast tier's cases: one convex edge, a concave one, two edges at a mitre, three at a
/// ball, a cylinder's rim, a tangent chain and a suitcase corner.
fn cases(r: f64) -> Vec<Case> {
    let corner: &[[f64; 3]] = &[[5.0, 10.0, 10.0], [10.0, 5.0, 10.0], [10.0, 10.0, 5.0]];
    let c = 5.0 * core::f64::consts::FRAC_1_SQRT_2;
    vec![
        case("edge", block(), &[&[[5.0, 0.0, 10.0]]], &[r]),
        case("concave", ell(), &[&[[5.0, 5.0, 2.0]]], &[r * 0.75]),
        case(
            "mitre",
            block(),
            &[&[[5.0, 0.0, 10.0], [10.0, 5.0, 10.0]]],
            &[r * 0.5],
        ),
        case("ball", block(), &[corner], &[r]),
        case("rim", cylinder(), &[&[[-5.0, 0.0, 4.0]]], &[r * 0.5]),
        case(
            "chain",
            line_and_arc(),
            &[&[[5.0, 0.0, 4.0], [10.0 + c, 5.0 - c, 4.0]]],
            &[r * 0.5],
        ),
        case(
            "suitcase",
            block(),
            &[
                &[[5.0, 10.0, 10.0], [10.0, 5.0, 10.0]],
                &[[10.0, 10.0, 5.0]],
            ],
            &[r * 0.5, r * 1.5],
        ),
    ]
}

/// Known failures of the relations, each with its cause and the row proposed to fix it
/// (research 74 MR1).
const KNOWN: &[Known] = &[];

fn equivariance(cases: &[Case], maps: &[Map], sweep: &mut Sweep) {
    for c in cases {
        for m in maps {
            let label = format!("{} {}", c.label, m.name);
            sweep.case(KNOWN, &label, || {
                rel::equivariant(&c.body, m, |b, m| round(b, &c.asks, m))
            });
        }
    }
}

#[test]
fn a_round_on_a_moved_body_is_the_moved_round() {
    let mut sweep = Sweep::default();
    equivariance(&cases(2.0), &rel::maps(), &mut sweep);
    let report = sweep.report("blend equivariance");
    println!("{report}");
    assert!(sweep.clean(), "{report}");
    assert!(sweep.held > 0, "{report}");
}

#[test]
fn the_relation_sees_a_radius_left_unscaled() {
    // the harness's own check: a round that forgets to scale its radius with the body, or
    // is 0.5% off (a 10 µm change on a 10 mm block: the bands are A δ, the whole boundary
    // moved by the zones, so a 0.01% error over one face stays inside them), is a finding
    let body = block();
    let asks: Asks = vec![(vec![edge_at(&body, p(5.0, 0.0, 10.0))], 2.0)];
    let x3 = rel::scaled("scaled x3", 3.0);
    let out = rel::equivariant(&body, &x3, |b, m| {
        round(b, &asks, &Map { scale: 1.0, ..*m })
    });
    assert!(out.is_broken(), "{out}");
    let off = rel::equivariant(&body, &rel::turned(), |b, m| {
        let r = if m.name == "identity" { 2.0 } else { 2.01 };
        round(b, &vec![(asks[0].0.clone(), r)], m)
    });
    assert!(off.is_broken(), "{off}");
}

#[test]
fn the_order_of_the_asks_gives_one_body() {
    let body = block();
    let corner: Vec<EdgeId> = [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)]
        .iter()
        .map(|&q| edge_at(&body, q))
        .collect();
    let r = 2.0;
    let one: Asks = vec![(corner.clone(), r)];
    let fwd: Asks = corner.iter().map(|&e| (vec![e], r)).collect();
    let back: Asks = corner.iter().rev().map(|&e| (vec![e], r)).collect();
    let rev_edges: Asks = vec![(corner.iter().rev().copied().collect(), r)];
    let id = Map::IDENTITY;
    let out = rel::all_same(&[
        ("one ask", round(&body, &one, &id)),
        ("an ask per edge", round(&body, &fwd, &id)),
        ("asks reversed", round(&body, &back, &id)),
        ("edges reversed", round(&body, &rev_edges, &id)),
    ]);
    assert_eq!(out, Outcome::Holds, "{out}");
}

#[test]
fn a_rounded_body_saves_and_loads_unchanged() {
    for c in cases(2.0) {
        let Ok(b) = round(&c.body, &c.asks, &Map::IDENTITY) else {
            continue;
        };
        let out = rel::round_trip(&b, |x| {
            let bytes = scx_record::encode(x).map_err(|e| format!("{e:?}"))?;
            scx_record::decode(&bytes, &Document::default(), scx_record::Limits::default())
                .map_err(|e| format!("{e:?}"))
        });
        assert_eq!(out, Outcome::Holds, "{}: {out}", c.label);
    }
}

#[test]
fn a_rounded_block_cut_and_joined_is_itself() {
    let body = block();
    let e = edge_at(&body, p(5.0, 0.0, 10.0));
    let rounded = round(&body, &vec![(vec![e], 2.0)], &Map::IDENTITY).unwrap();
    // a box over half the round, its faces crossing the round's cylinder
    let tool = made::block(
        &Frame::new(p(5.0, -2.0, 7.0), Vec3::Z, Vec3::X).unwrap(),
        [mm(10.0), mm(5.0), mm(5.0)],
        &Document::default(),
    )
    .unwrap()
    .body;
    let out = rel::cut_then_join(
        &rounded,
        &tool,
        bool_op(BooleanOp::Subtract),
        bool_op(BooleanOp::Intersect),
        bool_op(BooleanOp::Union),
    );
    assert_eq!(out, Outcome::Holds, "{out}");
}

#[test]
fn a_radius_jittered_by_a_nanometre_moves_the_body_by_as_little() {
    let eps = 1e-9;
    for c in cases(2.0) {
        // a ball of radius r + ε on a wedge of half angle θ sits ε / sin θ further in, so
        // every point of the round moves by at most ε (1 + 1 / sin θ): 1 + √2 at a square
        // edge, and the corner balls by as much; 3 ε covers both
        let out = rel::jitter(
            |e| {
                let asks = c.asks.iter().map(|(es, r)| (es.clone(), r + e)).collect();
                round(&c.body, &asks, &Map::IDENTITY)
            },
            eps,
            3.0 * eps,
        );
        assert_eq!(out, Outcome::Holds, "{}: {out}", c.label);
    }
}

/// A curvature-continuous round's face is a rational net; built far out (`1e6`, turned)
/// its volume is measured as in place, within the stated bounds (74 `MR1t` as built: the
/// net is evaluated about its own origin, where before its partials rounded at the
/// distance and the estimate gave up with `StepControl`). Only the volume is judged, at
/// [`rel::REL`]; the far result's validity and the other cases are the difftest rows' and
/// the wide sweep's.
#[test]
fn a_far_curvature_continuous_round_measures_as_in_place() {
    let block = block();
    let round = |m: &Map| -> Brep {
        let body = rel::moved(&block, m).expect("the block moves");
        let asks = [BlendAsk {
            edges: vec![edge_at(&body, m.point(p(5.0, 0.0, 10.0)))],
            size: Size::Radius(mm(2.0)),
            section: Section::Smooth {
                order: SmoothOrder::G2,
                fullness: Fullness::EqualArea,
            },
        }];
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        blend(&body, &asks, &mut cx)
            .expect("the round builds")
            .done
            .body
    };
    let far = rel::far();
    let m0 = rel::measure(&round(&Map::IDENTITY)).expect("the in-place round measures");
    let v1 = volume(
        &round(&far),
        RelAccuracy::new(rel::REL).expect("a relative accuracy"),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .expect("the far round's volume is estimated");
    // both rounds within their accuracy of the exact one, and the map's rounding
    let band = m0.area * (2.0 * m0.accuracy + far.rounding(&m0)) + m0.volume_err + v1.error;
    let dv = (v1.value - m0.volume).abs();
    assert!(
        dv <= band,
        "volume {} vs {} (differ {dv:.3e}, band {band:.3e})",
        v1.value,
        m0.volume
    );
}

#[test]
#[ignore = "wide sweep (MR1): CI's slow tier"]
fn wide_rounds_on_moved_bodies() {
    let mut sweep = Sweep::default();
    let mut all = Vec::new();
    for r in [0.5, 1.0, 2.0, 3.0] {
        all.extend(cases(r).into_iter().map(|mut c| {
            c.label = format!("{} r{r}", c.label);
            c
        }));
    }
    let body = block();
    let every: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    all.push(Case {
        label: "every edge".to_string(),
        body,
        asks: vec![(every, 1.5)],
    });
    equivariance(&all, &rel::wide_maps(), &mut sweep);
    let report = sweep.report("blend equivariance, wide");
    println!("{report}");
    assert!(sweep.clean(), "{report}");
}
