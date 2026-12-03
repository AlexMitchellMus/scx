// Written for solidcorex. Apache-2.0.
//! The L prism with every convex edge rounded (row `PF505`, brep-bench
//! `fillet/l-prism-convex-edges`): a prism 5 high on the hexagon (0, 0), (9, 0), (9, 3),
//! (3, 3), (3, 7), (0, 7), every edge but the concave upright one at (3, 3) rounded at
//! `r = 1`. At the concave edge's two ends the top (and bottom) rounds on y = 3 and x = 3 meet
//! across it, and the ball swings round it on a quarter circle: a quarter horn torus about the
//! edge (`R = r`), by default. The case's closed form, with `V_X` and `S_X` the box `X`
//! swelled by `r` (Steiner) and `A`, `B`, `C` the arm along x, the arm along y and their
//! common column, each shrunk by `r`:
//! `V = V_A + V_B - V_C - k ((h - 2r) r^2 + 4 r^3 / 3) + 2 k (5/3 - pi/2) r^3` and
//! `S = S_A + S_B - S_C - k (2 (h - 2r) r + 4 r^2) - 2 ((2 - pi/2)(pi/2 - 1) - k) r^2`,
//! `k = 1 - pi/4`. The mitre on x = y, asked, gouges past the ball: short of `V` by the last
//! term, `2 k (5/3 - pi/2) r^3`.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Size, TurnChoice, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

const H: f64 = 5.0;
const R: f64 = 1.0;
const K: f64 = 1.0 - PI / 4.0;

fn l_prism() -> Brep {
    let doc = Document::default();
    let pts = [
        [0.0, 0.0],
        [9.0, 0.0],
        [9.0, 3.0],
        [3.0, 3.0],
        [3.0, 7.0],
        [0.0, 7.0],
    ];
    let segs = (0..pts.len())
        .map(|i| {
            let (p, q) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(H));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// Every edge of the L prism but the concave upright one rounded at `R`.
fn run(opts: &BlendOptions) -> Brep {
    let body = l_prism();
    let concave = Point3::new(3.0, 3.0, H / 2.0);
    let edges = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - concave).length() > 1e-9
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(R)),
        section: Section::Circle,
    }];
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = blend_with(&body, &asks, opts, &mut cx).unwrap().done.body;
    let report = scx_check::check(&body, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(&body, &mut cx, Contacts::Refused).unwrap();
    body
}

fn steiner_v([x, y, z]: [f64; 3]) -> f64 {
    x * y * z
        + 2.0 * (x * y + y * z + z * x) * R
        + PI * (x + y + z) * R * R
        + 4.0 * PI * (R * R * R) / 3.0
}

fn steiner_s([x, y, z]: [f64; 3]) -> f64 {
    2.0 * (x * y + y * z + z * x) + 2.0 * PI * (x + y + z) * R + 4.0 * PI * R * R
}

const ARMS: [[f64; 3]; 3] = [[7.0, 1.0, 3.0], [1.0, 5.0, 3.0], [1.0, 1.0, 3.0]];

/// The mitre's gouge past the ball, both ends.
const GOUGE: f64 = 2.0 * K * (5.0 / 3.0 - PI / 2.0);

fn volume_truth() -> f64 {
    steiner_v(ARMS[0]) + steiner_v(ARMS[1])
        - steiner_v(ARMS[2])
        - K * ((H - 2.0 * R) * R * R + 4.0 * (R * R * R) / 3.0)
        + GOUGE * (R * R * R)
}

fn area_truth() -> f64 {
    steiner_s(ARMS[0]) + steiner_s(ARMS[1])
        - steiner_s(ARMS[2])
        - K * (2.0 * (H - 2.0 * R) * R + 4.0 * R * R)
        - 2.0 * ((2.0 - PI / 2.0) * (PI / 2.0 - 1.0) - K) * R * R
}

fn mass(b: &Brep) -> (f64, f64) {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let v = volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    let a = area(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    (v.unwrap().value, a.unwrap().value)
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

fn tori(b: &Brep) -> Vec<(f64, f64)> {
    b.faces()
        .filter_map(|f| match f.surface() {
            Surface::Torus(t) => Some((t.major().mm(), t.minor().mm())),
            _ => None,
        })
        .collect()
}

#[test]
fn an_l_prism_s_rounds_swing_round_its_concave_edge_on_horn_tori() {
    let b = run(&BlendOptions::default());
    assert_eq!(tori(&b), vec![(R, R); 2]);
    let (v, a) = mass(&b);
    assert!(
        rel(v, volume_truth()) < 1e-9,
        "{v} against {}",
        volume_truth()
    );
    assert!(rel(a, area_truth()) < 1e-9, "{a} against {}", area_truth());
}

#[test]
fn an_l_prism_s_mitre_asked_gouges_past_the_ball() {
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    let b = run(&opts);
    assert!(tori(&b).is_empty());
    let (v, _) = mass(&b);
    let want = volume_truth() - GOUGE * (R * R * R);
    assert!(rel(v, want) < 1e-9, "{v} against {want}");
}
