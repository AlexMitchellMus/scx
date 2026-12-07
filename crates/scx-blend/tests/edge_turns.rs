// Written for solidcorex. Apache-2.0.
//! Per-edge turn rules (row `PF1268`, the pin's `blend_with_turns` and `EdgeTurn`, #25510):
//! a turn of two rounds takes the [`TurnChoice`] of its edge in the highest group.
//!
//! The pin's test `blend_with_turns_preserves_per_corner_turn_by_group`, cases 1 to 4. The
//! L block `30 x 30 x 10` less a `15 x 15` notch at `x > 15, y > 15` (volume 6750, perimeter
//! 120), its six top edges, six bottom edges and the convex upright edge at `(30, 15)` rounded
//! `r = 2`. With `A = 1 - pi / 4` and `M = 5 / 6 - pi / 4`, a mitred loop takes
//! `120 r^2 A - 8 r^3 M`, a loop with its reflex turn swept `120 r^2 A - (10 - pi / 2) r^3 M`,
//! and the upright edge, meeting both loops in sphere octants, `(10 - 2 r) r^2 A +
//! 2 (2 / 3 - pi / 6) r^3`: the body is the pin's closed form whichever loop sweeps, and the
//! horn torus lies at the loop whose group's rule is Auto.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, EdgeTurn, InsertError, Size, TurnChoice, blend_with,
};
use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const R: f64 = 2.0;
const A: f64 = 1.0 - PI / 4.0;
const M: f64 = 5.0 / 6.0 - PI / 4.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(pts: &[[f64; 2]], z: [f64; 2]) -> Brep {
    let doc = Document::default();
    let n = pts.len();
    let segs = (0..n)
        .map(|i| {
            let (p, q) = (pts[i], pts[(i + 1) % n]);
            Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z[0]), mm(z[1])), &doc)
        .unwrap()
        .body
}

fn bx(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let [x, y, z] = lo;
    let [a, b, c] = size;
    prism(
        &[[x, y], [x + a, y], [x + a, y + b], [x, y + b]],
        [z, z + c],
    )
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Subtract, &mut cx).unwrap().body
}

fn l_block() -> Brep {
    prism(
        &[
            [0.0, 0.0],
            [30.0, 0.0],
            [30.0, 15.0],
            [15.0, 15.0],
            [15.0, 30.0],
            [0.0, 30.0],
        ],
        [0.0, 10.0],
    )
}

/// The edge of `body` whose middle is at `p`.
fn edge_at(body: &Brep, p: [f64; 3]) -> EdgeId {
    let p = Point3::new(p[0], p[1], p[2]);
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - p).length() < 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .unwrap()
}

/// The edges of `body` with both ends at height `z`.
fn edges_at_height(body: &Brep, z: f64) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            [e.start(), e.end()]
                .iter()
                .all(|v| (v.point().z - z).abs() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// Round `edges` by `r`, each with its rule, the blend's own turn `turn`.
fn run(
    body: &Brep,
    edges: &[(EdgeId, TurnChoice, u32)],
    r: f64,
    turn: TurnChoice,
) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        turn,
        edge_turns: edges
            .iter()
            .map(|&(edge, turn, group)| EdgeTurn::new(edge, turn, group))
            .collect(),
        ..BlendOptions::default()
    };
    let ask = BlendAsk {
        edges: edges.iter().map(|e| e.0).collect(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blend_with(body, &[ask], &opts, &mut cx)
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

fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The collapsed edges of `b` (a horn torus's apex).
fn collapsed(b: &Brep) -> usize {
    b.edges()
        .filter(|e| matches!(e.shape(), EdgeShape::Collapsed))
        .count()
}

/// The heights of the horn tori of `b`: each torus face's vertices' mean height.
fn tori_heights(b: &Brep) -> Vec<f64> {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(_)))
        .map(|f| {
            let zs: Vec<f64> = f
                .uses()
                .flat_map(|u| {
                    let e = b.edge(u.record().edge).unwrap();
                    [e.start().point().z, e.end().point().z]
                })
                .collect();
            zs.iter().sum::<f64>() / zs.len() as f64
        })
        .collect()
}

const TOP: [[f64; 3]; 6] = [
    [15.0, 0.0, 10.0],
    [30.0, 7.5, 10.0],
    [22.5, 15.0, 10.0],
    [15.0, 22.5, 10.0],
    [7.5, 30.0, 10.0],
    [0.0, 15.0, 10.0],
];
const UPRIGHT: [f64; 3] = [30.0, 15.0, 5.0];

/// The L block's top loop with `top`'s rule in group 0, its bottom loop and upright edge with
/// `bottom`'s in group 1.
fn l_asks(body: &Brep, top: TurnChoice, bottom: TurnChoice) -> Vec<(EdgeId, TurnChoice, u32)> {
    let mut out: Vec<_> = TOP.iter().map(|&p| (edge_at(body, p), top, 0)).collect();
    out.push((edge_at(body, UPRIGHT), bottom, 1));
    out.extend(
        TOP.iter()
            .map(|&[x, y, _]| (edge_at(body, [x, y, 0.0]), bottom, 1)),
    );
    out
}

fn l_volume() -> f64 {
    6750.0 - 246.0 * R * R * A + (18.0 - PI / 2.0) * fmath::powi(R, 3) * M
        - 2.0 * (2.0 / 3.0 - PI / 6.0) * fmath::powi(R, 3)
}

#[test]
fn the_later_groups_auto_sweeps_its_reflex_turn_and_the_earlier_mitre_stays() {
    // pin case 1: top Mitre (group 0), bottom and upright Auto (group 1), the blend's Auto;
    // pin case 3: the groups' rules the other way, the blend's Mitre
    for (top, bottom, turn, swept_at) in [
        (TurnChoice::Mitre, TurnChoice::Auto, TurnChoice::Auto, 0.0),
        (TurnChoice::Auto, TurnChoice::Mitre, TurnChoice::Mitre, 10.0),
    ] {
        let body = l_block();
        let b = run(&body, &l_asks(&body, top, bottom), R, turn)
            .unwrap()
            .done
            .body;
        sound(&b);
        // the pin's 24, 49, 27 and a collapsed edge at the horn torus's apex
        assert_eq!(counts(&b), [24, 50, 27], "{top:?}");
        assert_eq!(collapsed(&b), 1, "{top:?}");
        let v = vol(&b);
        assert!(rel(v, l_volume()) < 1e-9, "{top:?}: {v} vs {}", l_volume());
        let tori = tori_heights(&b);
        assert_eq!(tori.len(), 1, "{top:?}: {tori:?}");
        assert!((tori[0] - swept_at).abs() < R, "{top:?}: {tori:?}");
    }
}

#[test]
fn an_edges_swept_rule_is_kept_where_the_blends_turn_is_mitre() {
    // pin case 2: Swept on the top loop (group 0) refuses its convex turns, whatever the
    // blend's own turn
    let body = l_block();
    let got = run(
        &body,
        &l_asks(&body, TurnChoice::Swept, TurnChoice::Mitre),
        R,
        TurnChoice::Mitre,
    )
    .map(|_| ());
    assert!(
        matches!(got, Err(InsertError::TurnRefused { .. })),
        "{got:?}"
    );
}

/// A chamfer may not take a swept turn (row `PF1376`): the pin's `any_swept` reads the blend's
/// turn only where no edge has a rule of its own, else the edges' rules. A chamfer whose edge
/// asks Swept is refused whatever the blend's turn; one whose edges all ask Mitre builds under
/// a swept blend turn.
#[test]
fn a_chamfer_is_refused_a_swept_rule_and_not_a_blend_turn_its_rules_override() {
    let body = l_block();
    let chamfer = |rules: &[(EdgeId, TurnChoice, u32)], turn: TurnChoice| {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let opts = BlendOptions {
            turn,
            edge_turns: rules
                .iter()
                .map(|&(edge, turn, group)| EdgeTurn::new(edge, turn, group))
                .collect(),
            ..BlendOptions::default()
        };
        let ask = BlendAsk {
            edges: rules.iter().map(|e| e.0).collect(),
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.0))),
            section: Section::Chord,
        };
        blend_with(&body, &[ask], &opts, &mut cx)
    };
    let top = edges_at_height(&body, 10.0);
    let mut rules: Vec<_> = top.iter().map(|&e| (e, TurnChoice::Mitre, 0)).collect();
    let built = chamfer(&rules, TurnChoice::Swept).unwrap();
    sound(&built.done.body);
    rules[0].1 = TurnChoice::Swept;
    let got = chamfer(&rules, TurnChoice::Mitre).map(|_| ());
    assert!(
        matches!(
            got,
            Err(InsertError::Plan(scx_blend::PlanError::SweptNotRound {
                ask: 0
            }))
        ),
        "{got:?}"
    );
}

#[test]
fn each_groups_auto_is_decided_at_its_own_turns() {
    // pin case 4: a 60 x 40 x 25 block with a wide 10 x 10 notch on its bottom front edge
    // (group 0, Auto) and a narrow 4.8 x 2.4 notch on its top back edge (group 1, Auto), all
    // sixteen edges rounded 2.8: the bottom notch's reflex turns sweep, the top notch's, whose
    // side edges (2.4) are shorter than the radius, are mitred (the pin by stepping its newest
    // Auto group down to Mitre after the blend refuses, scx deciding each turn up front)
    let rf = 2.8_f64;
    let body = cut(
        &cut(
            &bx([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]),
            &bx([-5.0, -20.0, 0.0], [10.0, 10.0, 10.0]),
        ),
        &bx([-2.4, 17.6, 12.5], [4.8, 4.8, 12.5]),
    );
    let (bottom, top) = (edges_at_height(&body, 0.0), edges_at_height(&body, 25.0));
    assert_eq!((bottom.len(), top.len()), (8, 8));
    let asks: Vec<_> = bottom
        .iter()
        .map(|&e| (e, TurnChoice::Auto, 0))
        .chain(top.iter().map(|&e| (e, TurnChoice::Auto, 1)))
        .collect();
    let b = run(&body, &asks, rf, TurnChoice::Auto).unwrap().done.body;
    sound(&b);
    // the pin's 32, 72, 42 and a collapsed edge at each horn torus's apex
    assert_eq!(counts(&b), [32, 74, 42]);
    assert_eq!(collapsed(&b), 2);
    let want = 58_856.0 - (204.8 + 220.0) * rf * rf * A + (20.0 - PI) * fmath::powi(rf, 3) * M;
    let v = vol(&b);
    assert!(rel(v, want) < 1e-9, "{v} vs {want}");
    let tori = tori_heights(&b);
    assert_eq!(tori.len(), 2, "{tori:?}");
    assert!(tori.iter().all(|z| *z < rf), "{tori:?}");
}

#[test]
fn a_turn_with_no_edge_rule_takes_the_blends_turn() {
    // only the bottom loop has rules: the top reflex turn takes the blend's Auto and sweeps,
    // the bottom one its edges' Mitre
    let body = l_block();
    let mut asks = l_asks(&body, TurnChoice::Mitre, TurnChoice::Mitre);
    let top: Vec<EdgeId> = asks[..6].iter().map(|a| a.0).collect();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        turn: TurnChoice::Auto,
        edge_turns: asks
            .split_off(6)
            .into_iter()
            .map(|(edge, turn, group)| EdgeTurn::new(edge, turn, group))
            .collect(),
        ..BlendOptions::default()
    };
    let mut edges = top;
    edges.extend(opts.edge_turns.iter().map(|t| t.edge));
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(R)),
        section: Section::Circle,
    };
    let b = blend_with(&body, &[ask], &opts, &mut cx).unwrap().done.body;
    sound(&b);
    let tori = tori_heights(&b);
    assert_eq!(tori.len(), 1, "{tori:?}");
    assert!((tori[0] - 10.0).abs() < R, "{tori:?}");
    assert!(rel(vol(&b), l_volume()) < 1e-9);
}

/// The L block with its top split by the plane x = 24: the front's and the inner side's top
/// edges are each in two pieces, the split between them on one plane.
fn split_l_block() -> Brep {
    let b = l_block();
    let top: Vec<_> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => (p.frame().origin().z - 10.0).abs() < 1e-9,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(top.len(), 1);
    let frame = Frame::new(
        Point3::new(24.0, 0.0, 0.0),
        scx_num::vector3d::Vec3::new(1.0, 0.0, 0.0),
        scx_num::vector3d::Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let tool = Surface::Plane(Plane::new(frame));
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    split_faces(&b, &top, &[Tool::Surface(&tool)], &mut cx)
        .unwrap()
        .body
}

/// The pin's `EdgeEndTurns` through `without_splits_with_ends` (#16654): two asked pieces of
/// one edge with different rules are joined across the split between them before the blend,
/// and each end of the joined edge keeps its own piece's rule. The reflex turn at (15, 15)
/// takes the inner piece's rule whichever piece's id the joined edge keeps, so the body is the
/// unsplit block's with that rule on the whole edge (the outer end's convex turn is mitred
/// under either rule).
#[test]
fn each_end_of_a_joined_edge_keeps_its_own_pieces_rule() {
    use TurnChoice::{Auto, Mitre};
    for (inner, outer) in [(Auto, Mitre), (Mitre, Auto)] {
        let split = split_l_block();
        let mut asks: Vec<_> = TOP
            .iter()
            .filter(|p| p[1] != 15.0 || p[0] != 22.5)
            .filter(|p| p[1] != 0.0)
            .map(|&p| (edge_at(&split, p), Mitre, 0))
            .collect();
        asks.push((edge_at(&split, [12.0, 0.0, 10.0]), Mitre, 0));
        asks.push((edge_at(&split, [27.0, 0.0, 10.0]), Mitre, 0));
        asks.push((edge_at(&split, [19.5, 15.0, 10.0]), inner, 1));
        asks.push((edge_at(&split, [27.0, 15.0, 10.0]), outer, 1));
        let got = run(&split, &asks, R, Mitre).unwrap().done.body;
        sound(&got);
        let whole = l_block();
        let want_asks: Vec<_> = TOP
            .iter()
            .map(|&p| {
                if p == [22.5, 15.0, 10.0] {
                    (edge_at(&whole, p), inner, 1)
                } else {
                    (edge_at(&whole, p), Mitre, 0)
                }
            })
            .collect();
        let want = run(&whole, &want_asks, R, Mitre).unwrap().done.body;
        assert_eq!(counts(&got), counts(&want), "{inner:?}");
        assert_eq!(
            tori_heights(&got).len(),
            usize::from(inner == Auto),
            "{inner:?}"
        );
        assert_eq!(
            tori_heights(&want).len(),
            usize::from(inner == Auto),
            "{inner:?}"
        );
        let (v, w) = (vol(&got), vol(&want));
        assert!(rel(v, w) < 1e-9, "{inner:?}: {v} vs {w}");
    }
}

/// The 40 x 30 x 6 plate's twelve edges, each with the rule `rule` gives it (its index and
/// whether it is upright), rounded at half the plate's thickness: the full round in turns
/// (`full_round_in_turns`, #25477). The volume is the closed form of `pin_move_pm1_8c`.
fn plate_round(
    rule: impl Fn(usize, bool) -> (TurnChoice, u32),
    turn: TurnChoice,
) -> Result<Blended, InsertError> {
    let plate = bx([0.0; 3], [40.0, 30.0, 6.0]);
    let edges: Vec<(EdgeId, TurnChoice, u32)> = plate
        .edges()
        .enumerate()
        .map(|(i, e)| {
            let upright = (e.start().point().z - e.end().point().z).abs() > 1.0;
            let (t, g) = rule(i, upright);
            (e.id(), t, g)
        })
        .collect();
    assert_eq!(edges.len(), 12);
    run(&plate, &edges, 3.0, turn)
}

/// The pin's full round in turns with per-edge rules (#25510): each turn takes its own edges'
/// rules, and the second turn's caps the rule of the highest group among its edges (the pin's
/// `cap_turn`); the turns of a full round all run on tangentially, so the plate is the same
/// whichever rules it is given and in whichever groups.
#[test]
fn a_plates_full_round_takes_its_edges_rules() {
    use TurnChoice::{Auto, Mitre};
    let (r, inner, perimeter) = (3.0, 34.0 * 24.0, 2.0 * (40.0 + 30.0 - 12.0));
    let want = 2.0 * r * inner + perimeter * PI * r * r / 2.0 + 4.0 * PI * r * r * r / 3.0;
    let rules: [&dyn Fn(usize, bool) -> (TurnChoice, u32); 4] = [
        &|_, _| (Mitre, 0),
        &|_, up| if up { (Mitre, 0) } else { (Auto, 1) },
        &|_, up| if up { (Auto, 1) } else { (Mitre, 0) },
        &|i, _| {
            (
                if i % 2 == 0 { Auto } else { Mitre },
                u32::try_from(i).unwrap(),
            )
        },
    ];
    for (k, rule) in rules.into_iter().enumerate() {
        let b = plate_round(rule, Auto).unwrap_or_else(|e| panic!("rules {k}: {e:?}"));
        let b = b.done.body;
        sound(&b);
        assert_eq!(b.faces().count(), 18, "rules {k}");
        let v = vol(&b);
        assert!(rel(v, want) < 1e-9, "rules {k}: {v} vs {want}");
    }
}

/// A swept turn is built in turns too, where the pin keeps the blend's refusal (its
/// `!any_swept` before `full_round_in_turns`): the full round's turns all run on tangentially,
/// so no corner takes a swept rule, and the plate is the closed form's whichever turn is asked
/// (the more correct result: the pin refuses a valid full round for a rule it never reads).
#[test]
fn a_plates_full_round_with_a_swept_rule_is_built() {
    use TurnChoice::{Mitre, Swept};
    let (r, inner, perimeter) = (3.0, 34.0 * 24.0, 2.0 * (40.0 + 30.0 - 12.0));
    let want = 2.0 * r * inner + perimeter * PI * r * r / 2.0 + 4.0 * PI * r * r * r / 3.0;
    let check = |case: &str, made: Result<Blended, InsertError>| {
        let b = made.unwrap_or_else(|e| panic!("{case}: {e:?}")).done.body;
        sound(&b);
        assert_eq!(b.faces().count(), 18, "{case}");
        let v = vol(&b);
        assert!(rel(v, want) < 1e-9, "{case}: {v} vs {want}");
    };
    check("all swept", plate_round(|_, _| (Swept, 0), Mitre));
    check(
        "rims swept",
        plate_round(|_, up| if up { (Mitre, 0) } else { (Swept, 1) }, Mitre),
    );
    let plate = bx([0.0; 3], [40.0, 30.0, 6.0]);
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let ask = BlendAsk {
        edges: plate.edges().map(scx_brep::Edge::id).collect(),
        size: Size::Radius(mm(3.0)),
        section: Section::Circle,
    };
    let opts = BlendOptions {
        turn: Swept,
        ..BlendOptions::default()
    };
    check("blend swept", blend_with(&plate, &[ask], &opts, &mut cx));
}

/// Chamfers built in turns with per-edge rules (#25510, the pin's `turns_for_at` in
/// `in_turns`): a 20 mm cube's upright edges chamfered 2, then its four top edges chamfered
/// past the upright chamfers' short top edges, which meet across those edges (#19065,
/// `crossing_ends_in_turns`) and are built two by two, each turn with its own edges' rules
/// carried to the pieces the turn before left of them. A chamfer's turn takes no rule, so the
/// cube is the closed form of `pin_move_pm1_2c` whichever rules its edges carry.
#[test]
fn chamfers_built_in_turns_carry_their_edges_rules() {
    use TurnChoice::{Auto, Mitre};
    let doc = Document::default();
    let cube = bx([0.0; 3], [20.0; 3]);
    let uprights: Vec<EdgeId> = [[0.0, 0.0], [20.0, 0.0], [0.0, 20.0], [20.0, 20.0]]
        .iter()
        .map(|&[x, y]| edge_at(&cube, [x, y, 10.0]))
        .collect();
    let chamfer = |edges: Vec<EdgeId>, d: f64| BlendAsk {
        edges,
        size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let b = blend_with(
        &cube,
        &[chamfer(uprights, 2.0)],
        &BlendOptions::default(),
        &mut cx,
    )
    .unwrap()
    .done
    .body;
    let top: Vec<EdgeId> = [[10.0, 0.0], [10.0, 20.0], [0.0, 10.0], [20.0, 10.0]]
        .iter()
        .map(|&[x, y]| edge_at(&b, [x, y, 20.0]))
        .collect();
    for s in [1.2, 1.5, 2.0] {
        let want = {
            let past: f64 = s - 1.0;
            7840.0 - 32.0 * s * s - 4.0 * s * s * s / 3.0 + 8.0 * past * past * past / 3.0
        };
        for k in 0..2_u32 {
            let opts = BlendOptions {
                edge_turns: top
                    .iter()
                    .zip(0_u32..)
                    .map(|(&e, i)| {
                        EdgeTurn::new(e, if (i + k) % 2 == 0 { Auto } else { Mitre }, i % 2)
                    })
                    .collect(),
                ..BlendOptions::default()
            };
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = blend_with(&b, &[chamfer(top.clone(), s)], &opts, &mut cx)
                .unwrap_or_else(|e| panic!("s {s}, rules {k}: {e:?}"))
                .done
                .body;
            sound(&made);
            let v = vol(&made);
            assert!(rel(v, want) < 1e-9, "s {s}, rules {k}: {v} vs {want}");
        }
    }
}
