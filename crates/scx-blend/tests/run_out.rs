// Written for solidcorex. Apache-2.0.
//! Ends that run out on a smooth face at an end face (row `BL35`) against closed forms.
//!
//! A box 40 × 40 × 20 joined with a cylinder `R = 12` stood on its side face about
//! `(40, 20)`: the round on the cylinder's exposed bottom half circle runs out at both ends,
//! where the bottom (one face across box and boss) runs on past the vertex and the round
//! ends on the box's side plane `x = 40` through the axis. The round removes its corner
//! section over exactly half a revolution, by Pappus `A π (R − x̄)` with
//! `A = (1 − π/4) r²` and the section's centroid `x̄ = r (5/6 − π/4) / (1 − π/4)` in from
//! the wall. (The half circle is two edges, split at the cylinder's seam; the round takes
//! both, a tangent chain.)
//!
//! Each body passes the check as a solid, a repeat run gives the same record bytes, and the
//! run-out corners route to the end face's cut.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::{FRAC_PI_4, PI};

use scx_blend::{
    BlendAsk, Blended, CornerEvent, CornerKind, CornerRoute, EndKind, InsertError, Size, blend,
    classify, plan,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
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

fn unite(a: &Brep, b: &Brep) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, BooleanOp::Union, &mut cx).unwrap().body
}

fn rect(x: f64, y: f64) -> Vec<Segment> {
    let c = [q(0.0, 0.0), q(x, 0.0), q(x, y), q(0.0, y)];
    (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect()
}

/// The box with the cylinder `R = 12`, 40 high, on its side face about `(40, 20)`.
fn boss() -> Brep {
    let block = extrude(rect(40.0, 40.0), 0.0, 20.0);
    let cyl = extrude(
        vec![Segment::circle(q(40.0, 20.0), 12.0, Sense::Forward)],
        0.0,
        40.0,
    );
    unite(&block, &cyl)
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

/// Blends `asks` twice: both runs pass the check as solids and give the same record bytes.
fn twice(body: &Brep, asks: &[BlendAsk]) -> Brep {
    let a = run(body, asks).unwrap().done.body;
    let b = run(body, asks).unwrap().done.body;
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&a, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&a, &mut cx, Contacts::Refused).unwrap();
    assert_eq!(
        scx_record::encode(&a).unwrap(),
        scx_record::encode(&b).unwrap()
    );
    a
}

/// Every run-out corner of `asks` on `body` routes to the end face's cut, and there is one.
fn routes_built(body: &Brep, asks: &[BlendAsk]) {
    let pl = plan(
        body,
        asks,
        Document::default().resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let mut seen = 0;
    for c in pl.corners() {
        if matches!(c.kind(), CornerKind::End(EndKind::RunsOut)) {
            seen += 1;
            let route = classify(body, &pl, asks, c, &scx_blend::BlendOptions::default());
            assert!(
                matches!(
                    route,
                    CornerRoute::Built(CornerEvent::End(EndKind::RunsOut))
                ),
                "{route:?}"
            );
        }
    }
    assert!(seen > 0, "no run-out corner");
}

#[test]
fn a_round_on_a_boss_s_bottom_half_circle_runs_out_onto_the_box_side() {
    let body = boss();
    let before = vol(&body);
    let s = core::f64::consts::FRAC_1_SQRT_2 * 12.0;
    let halves = vec![
        edge_at(&body, p(40.0 + s, 20.0 - s, 0.0)),
        edge_at(&body, p(40.0 + s, 20.0 + s, 0.0)),
    ];
    for r in [0.5, 0.8, 2.0] {
        let asks = [BlendAsk {
            edges: halves.clone(),
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        routes_built(&body, &asks);
        let out = twice(&body, &asks);
        let area = (1.0 - FRAC_PI_4) * r * r;
        let inset = r * (5.0 / 6.0 - FRAC_PI_4) / (1.0 - FRAC_PI_4);
        let removed = area * PI * (12.0 - inset);
        let got = before - vol(&out);
        assert!(
            (got - removed).abs() <= 1e-7 * before,
            "r {r}: {got} != {removed}"
        );
    }
}

fn poly(pts: &[(f64, f64)]) -> Vec<Segment> {
    (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(q(a.0, a.1), q(b.0, b.1))
        })
        .collect()
}

/// The pin's `round_end_past_side_edge.rs` blocks: a step (the profile below, 20 deep) whose
/// raised top-front edge is rounded `r`, and the same with its lower part sheared. At the
/// step the end face is the riser, whose side edge on the front face is 2 long: a round of
/// `r <= 2` crosses it (the cliff's cut, volume `8800 - 20 r^2 (1 - pi/4)`), and a larger
/// one's front rail crosses only that edge's line, below its end, where the cut would need a
/// face of its own across the lower part (research 80 `BL35` Open). That is refused by name
/// (`geom_run_out`), never trimmed to a point off the edge.
#[test]
fn a_run_out_rail_crossing_its_side_edge_s_line_past_its_end_is_refused() {
    let step = [
        (0.0, 0.0),
        (40.0, 0.0),
        (40.0, 10.0),
        (20.0, 10.0),
        (20.0, 12.0),
        (0.0, 12.0),
    ];
    let sheared = [
        (12.0, 0.0),
        (52.0, 0.0),
        (42.0, 10.0),
        (22.0, 10.0),
        (20.0, 12.0),
        (0.0, 12.0),
    ];
    for profile in [step, sheared] {
        for r in [1.5, 2.5, 3.0, 4.0, 6.0] {
            let b = extrude(poly(&profile), 0.0, 20.0);
            let e = edge_at(&b, p(10.0, 12.0, 0.0));
            let ask = BlendAsk {
                edges: vec![e],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            if r <= 2.0 {
                let want = 8800.0 - 20.0 * r * r * (1.0 - FRAC_PI_4);
                let got = vol(&twice(&b, &[ask]));
                assert!((got - want).abs() <= 1e-9 * want, "r {r}: {got} vs {want}");
            } else {
                let err = run(&b, &[ask]).expect_err("built");
                assert_eq!(err.name(), "geom_run_out", "r {r}: {err}");
                assert_eq!(err.kind(), ErrorKind::Unsupported, "r {r}");
            }
        }
    }
}
