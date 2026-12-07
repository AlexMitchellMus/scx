// Written for solidcorex. Apache-2.0.
//! Rounds meeting a tangent chain at a tab's corner (SolidCraft #21749, the pin's
//! `rounds_meeting_a_tangent_chain_at_a_tab_corner_build`): a ring (outer radius 13, inner 10,
//! `z` 0 to 10) joined to a tab, the box `x` -13..-10, `y` -30..0. The tab's outer face
//! `x = -13` runs on tangent into the ring's outer cylinder at (-13, 0); its inner face
//! `x = -10` meets the cylinder at an angle at (-10, -y0), `y0 = sqrt(13^2 - 10^2)`. The four
//! top edges of the tangent chain (the tab's two long ones and the ring's two outer arcs) are
//! rounded with mitred turns. At the corner (-10, -y0, 10) the inner edge's round (a cylinder)
//! and the near arc's (a torus) meet over the top plane, and their mitre lies past the end of
//! the rail they share there, farther than the trace runs on (row PF1602, blend-pt3 slice 2):
//! each line or circle rail runs on to the mitre, as the pin's round-round intersection reads
//! the rounds' whole surfaces.
//!
//! The volumes are SolidCraft 0.45.0's for this design (2844.9272 at 1.4, 2841.1111 at 1.45),
//! which the pin builds. A check from closed forms bounds them from above: the part less the
//! round's section `a r^2` (`a = 1 - pi/4`) swept along the straight edges (30 and 30 - y0
//! long) and, by Pappus, round the arcs (the `2 pi - acos(10/13)` the ring keeps, at the
//! section centroid's radius `13 - r + r / (6 a)`) leaves in what the mitre's run-on takes
//! past the corner, so the body is smaller than that.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The ring with its tab, the outer cylinder's arc split at +x as the pin's seam splits it.
fn ring_with_tab() -> Brep {
    ring_with_tab_drilled(None)
}

/// [`ring_with_tab`] with a hole of radius `r` through it at `(x, y)`, if asked.
fn ring_with_tab_drilled(drill: Option<([f64; 2], f64)>) -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let o = p(0.0, 0.0);
    let y0 = (13.0_f64 * 13.0 - 10.0 * 10.0).sqrt();
    let outer = vec![
        Segment::line(p(-13.0, -30.0), p(-10.0, -30.0)),
        Segment::line(p(-10.0, -30.0), p(-10.0, -y0)),
        Segment::arc(o, p(-10.0, -y0), p(13.0, 0.0), Sense::Forward),
        Segment::arc(o, p(13.0, 0.0), p(-13.0, 0.0), Sense::Forward),
        Segment::line(p(-13.0, 0.0), p(-13.0, -30.0)),
    ];
    let mut holes = vec![vec![Segment::circle(o, 10.0, Sense::Reversed)]];
    if let Some((c, r)) = drill {
        holes.push(vec![Segment::circle(p(c[0], c[1]), r, Sense::Reversed)]);
    }
    let region = Region::new(outer, holes, doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// The edge passing nearest `q`, by points along each edge's curve.
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best: Option<(f64, EdgeId)> = None;
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        for i in 0..=512 {
            let t = interval.min() + interval.length() * f64::from(i) / 512.0;
            let d = (curve.point(t) - q).length();
            if best.is_none_or(|(bd, _)| d < bd) {
                best = Some((d, e.id()));
            }
        }
    }
    let (d, e) = best.unwrap();
    assert!(d < 0.1, "no edge near {q:?}");
    e
}

fn mass(b: &Brep) -> f64 {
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

#[test]
fn rounds_meeting_a_tangent_chain_at_a_tab_corner_build() {
    let part = ring_with_tab();
    // the pin's part before the round
    assert!((mass(&part) - 2897.31).abs() < 1e-2, "{}", mass(&part));
    let edges = [
        [-10.0, -20.0, 10.0],
        [-13.0, -20.0, 10.0],
        [0.0, -13.0, 10.0],
        [0.0, 13.0, 10.0],
    ]
    .map(|q| edge_at(&part, q));
    let y0 = (13.0_f64 * 13.0 - 10.0 * 10.0).sqrt();
    let a = 1.0 - PI / 4.0;
    for (r, want) in [(1.4, 2844.9272), (1.45, 2841.1111)] {
        let asks = [BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        }];
        let options = BlendOptions {
            turn: TurnChoice::Mitre,
            ..BlendOptions::default()
        };
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = blend_with(&part, &asks, &options, &mut cx)
            .unwrap_or_else(|e| panic!("round {r}: {e:?}"))
            .done;
        let report = scx_check::check(&made.body, &mut cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "round {r}: {report:?}");
        scx_check::contract(&made.body, &mut cx, Contacts::Refused).unwrap();
        let v = mass(&made.body);
        assert!((v - want).abs() < 1e-4, "round {r}: {v}, 0.45.0 {want}");
        let section = a * r * r;
        let kept_turn = 2.0 * PI - fmath::acos(10.0 / 13.0);
        let swept = section * (30.0 + 30.0 - y0) + section * kept_turn * (13.0 - r + r / (6.0 * a));
        assert!(v < mass(&part) - swept, "round {r}: {v}");
    }
}

/// What the pin's `rounds_overlapping_past_a_tab_corner_are_refused` holds (TG56, `PF711`). Past
/// the corner each side of the top face keeps what lies beyond its round's rail, so the corner
/// takes off the rest near it: the lens in both bands, and the two wings beside it. A small
/// hole through the part, its top rim rounded with the chain, puts that rim's rail inside what
/// the corner takes off: (-10.8, -6) radius 0.15, rim 0.1, in the lens; (-10.9, -7.85) radius
/// 0.1, rim 0.05, in the tab's wing; (-9.6, -7.2) radius 0.1, rim 0.05, in the ring's wing.
/// Each is refused (the pin: `NoRoom`), and each rim alone builds.
#[test]
fn rounds_overlapping_past_a_tab_corner_are_refused() {
    for (centre, hole, rim) in [
        ([-10.8, -6.0], 0.15, 0.1),
        ([-10.9, -7.85], 0.1, 0.05),
        ([-9.6, -7.2], 0.1, 0.05),
    ] {
        let holed = ring_with_tab_drilled(Some((centre, hole)));
        let chain = [
            [-10.0, -20.0, 10.0],
            [-13.0, -20.0, 10.0],
            [0.0, -13.0, 10.0],
            [0.0, 13.0, 10.0],
        ]
        .map(|q| edge_at(&holed, q));
        let rim_edge = edge_at(&holed, [centre[0] + hole, centre[1], 10.0]);
        let ask = |edges: Vec<EdgeId>, r: f64| BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(r)),
            section: Section::Circle,
        };
        let options = BlendOptions {
            turn: TurnChoice::Mitre,
            ..BlendOptions::default()
        };
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let both = [ask(chain.to_vec(), 1.4), ask(vec![rim_edge], rim)];
        let got = blend_with(&holed, &both, &options, &mut cx);
        let err = got.expect_err(&format!("hole at {centre:?} is built"));
        // the pin names it `NoRoom`; scx names the round that would break through, and where,
        // or, for the lens's rim, whose rail lies wholly inside the chain's band on the top,
        // the two bands (`touch::rail_in_band`, before the build)
        assert!(
            matches!(
                err,
                scx_blend::InsertError::BreaksThrough(_)
                    | scx_blend::InsertError::BandsCross { .. }
            ),
            "hole at {centre:?}: {err:?}"
        );
        let alone = blend_with(&holed, &[ask(vec![rim_edge], rim)], &options, &mut cx)
            .unwrap_or_else(|e| panic!("rim alone at {centre:?}: {e:?}"))
            .done;
        scx_check::contract(&alone.body, &mut cx, Contacts::Refused).unwrap();
    }
}
