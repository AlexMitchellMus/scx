// Written for solidcorex. Apache-2.0.
//! The pin's tests of the side edges an End reads at its vertex (`make_nx1_corner_topology`):
//! the tangent side edge passed for the corner's edge past it (WR-457), the round's own
//! continuation of the other convexity passed once (WR-499), and the tangent end at a
//! tangent seam (WR-600).
//!
//! - `wr_468_overhanging_boss_fork_parity.rs` (WR-457, WR-499): a boss whose base arc runs
//!   on past the block's outline as the overhang's rim, its arc over the block rounded R 2.
//!   The rounded-plan block of the pin's 4369 case, held to the pin's closed form (the
//!   material within 2 of the boss's foot under the quarter disc, over the block's outline);
//!   and the 30 x 60 x 10 block with its boss over the wall `x = 0` (WR-641), held to the
//!   pin's volume.
//! - `issue_418_fillet_edge_on_tangent_seam.rs` (#418, #17605): a stadium bar with a slot
//!   across one end, the straight edge where the slot floor meets the flat top rounded r 2,
//!   its ends on (or 0.5 off) the tangent seam where the top runs into the round end. The
//!   round ends in the slot walls, square to the edge.
//! - `fork_856b54e_tangent_end.rs` (WR-600): the tangent-end peg, a bar whose far end is a
//!   half disc with a disc of the same radius standing on it; the front top edge and the
//!   concave arc, chamfered and rounded 2, each end on the tangent seam where the front face
//!   runs into the cylinder.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{Fullness, Section, SmoothOrder};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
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

fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    scx_make::block(&frame(o), size.map(mm), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn cylinder(o: [f64; 3], r: f64, h: f64) -> Brep {
    let doc = Document::default();
    scx_make::cylinder(&frame(o), mm(r), mm(h), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The outline `segs` in `z = 0` extruded `h` up.
fn extrude(segs: Vec<Segment>, h: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx)).unwrap().body
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// The distance from `p` to edge `e`, over 4001 points along it (the pin's pick).
fn distance_to_edge(b: &Brep, e: EdgeId, p: Point3) -> f64 {
    match b.edge(e).unwrap().shape() {
        EdgeShape::Curve { curve, interval } => (0..=4000)
            .map(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 4000.0;
                (curve.point(t) - p).length()
            })
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    }
}

/// The edge nearest `p`.
fn nearest(b: &Brep, p: Point3) -> EdgeId {
    b.edges()
        .map(scx_brep::Edge::id)
        .min_by(|&x, &y| distance_to_edge(b, x, p).total_cmp(&distance_to_edge(b, y, p)))
        .unwrap()
}

/// The edge whose curve's middle is `p`.
fn edge_with_midpoint(b: &Brep, p: Point3) -> EdgeId {
    let found: Vec<EdgeId> = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - p).length() < 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "edges with midpoint {p:?}");
    found[0]
}

/// The edge from `a` to `b`, either way.
fn edge_between(body: &Brep, a: Point3, b: Point3) -> EdgeId {
    let near = |x: Point3, y: Point3| (x - y).length() < 1e-6;
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| {
            let [s, t] = e.ends();
            let (s, t) = (
                body.vertex(s).unwrap().point(),
                body.vertex(t).unwrap().point(),
            );
            (near(s, a) && near(t, b)) || (near(s, b) && near(t, a))
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(found.len(), 1, "edges from {a:?} to {b:?}");
    found[0]
}

/// `edges` blended with `size` and `section` in one call, or the refusal.
fn try_blend(
    body: &Brep,
    edges: Vec<EdgeId>,
    size: Size,
    section: Section,
) -> Result<Brep, InsertError> {
    let asks = [BlendAsk {
        edges,
        size,
        section,
    }];
    with_cx(|cx| blend(body, &asks, cx)).map(|b| b.done.body)
}

/// `edges` blended with `size` and `section` in one call; the result checks as a solid.
fn blended(body: &Brep, edges: Vec<EdgeId>, size: Size, section: Section) -> Brep {
    let asks = [BlendAsk {
        edges,
        size,
        section,
    }];
    let out = with_cx(|cx| blend(body, &asks, cx)).unwrap().done.body;
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    out
}

fn round(r: f64) -> (Size, Section) {
    (Size::Radius(mm(r)), Section::Circle)
}

fn chamfer(d: f64) -> (Size, Section) {
    (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
}

/// Simpson's rule over `a..b` in `n` (even) intervals.
fn simpson(n: u32, a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let h = (b - a) / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * f(a + f64::from(i) * h)
        })
        .sum();
    sum * h / 3.0
}

// ---- WR-468: the overhanging bosses (WR-457, WR-499) ----

/// The pin's 4369 block: a 60 x 40 rectangle with corners rounded r 10, extruded 10.
fn rounded_block() -> Brep {
    let f = Sense::Forward;
    extrude(
        vec![
            Segment::line(q(10.0, 0.0), q(50.0, 0.0)),
            Segment::arc(q(50.0, 10.0), q(50.0, 0.0), q(60.0, 10.0), f),
            Segment::line(q(60.0, 10.0), q(60.0, 30.0)),
            Segment::arc(q(50.0, 30.0), q(60.0, 30.0), q(50.0, 40.0), f),
            Segment::line(q(50.0, 40.0), q(10.0, 40.0)),
            Segment::arc(q(10.0, 30.0), q(10.0, 40.0), q(0.0, 30.0), f),
            Segment::line(q(0.0, 30.0), q(0.0, 10.0)),
            Segment::arc(q(10.0, 10.0), q(0.0, 10.0), q(10.0, 0.0), f),
        ],
        10.0,
    )
}

/// The pin test's closed form: the integral of `2 - sqrt(4 - (12 - rho)^2)` over the plan
/// annulus `10 < rho < 12` about the boss's axis inside the block's outline (its 1000 x 8000
/// midpoint rule).
fn added_by_the_round() -> f64 {
    let in_outline = |x: f64, y: f64| {
        let qx = (10.0 - x).max(0.0).max(x - 50.0);
        let qy = (10.0 - y).max(0.0).max(y - 30.0);
        (0.0..=60.0).contains(&x) && (0.0..=40.0).contains(&y) && qx * qx + qy * qy <= 100.0
    };
    let (n_rho, n_turn) = (1000, 8000);
    let mut added = 0.0;
    for i in 0..n_rho {
        let rho = 10.0 + (f64::from(i) + 0.5) * 2.0 / f64::from(n_rho);
        let height = 2.0 - (4.0 - (12.0 - rho) * (12.0 - rho)).sqrt();
        for j in 0..n_turn {
            let t = (f64::from(j) + 0.5) * 2.0 * PI / f64::from(n_turn);
            if in_outline(12.0 + rho * fmath::cos(t), 32.0 + rho * fmath::sin(t)) {
                added += height * rho * (2.0 / f64::from(n_rho)) * (2.0 * PI / f64::from(n_turn));
            }
        }
    }
    added
}

/// The pin's `fork_4369_boss_rounds_to_its_closed_form`: a boss r 10 x 10 at (12, 32)
/// overhanging the rounded block's corner, its base arc over the block rounded R 2.
#[test]
fn an_overhanging_boss_on_a_rounded_block_rounds_to_its_closed_form() {
    let joined = op(
        &rounded_block(),
        &cylinder([12.0, 32.0, 10.0], 10.0, 10.0),
        BooleanOp::Union,
    );
    let foot = [
        Point3::new(12.0, 22.0, 10.0),
        Point3::new(
            12.0 + 10.0 * fmath::cos(PI / 6.0),
            32.0 + 10.0 * fmath::sin(PI / 6.0),
            10.0,
        ),
    ];
    let mut edges: Vec<EdgeId> = foot.iter().map(|&p| nearest(&joined, p)).collect();
    edges.dedup();
    let (size, section) = round(2.0);
    let out = blended(&joined, edges, size, section);
    let (v, want) = (vol(&out), vol(&joined) + added_by_the_round());
    // the pin's bound: its closed form is a midpoint rule
    assert!(((v - want) / want).abs() < 1e-7, "{v} against {want}");
}

/// The pin's `wr_641_wall_boss_rounds`: the 30 x 60 x 10 block with a boss r 5 x 10 at
/// (4, 33) over its wall `x = 0`, the boss's base arc over the block rounded R 2.
#[test]
fn a_boss_over_a_wall_rounds_to_the_pins_volume() {
    let joined = op(
        &block([0.0, 0.0, 0.0], [30.0, 60.0, 10.0]),
        &cylinder([4.0, 33.0, 10.0], 5.0, 10.0),
        BooleanOp::Union,
    );
    let a = PI / 3.0;
    let picks = [
        Point3::new(4.0 + 5.0 * fmath::cos(a), 33.0 + 5.0 * fmath::sin(a), 10.0),
        Point3::new(4.0 + 5.0 * fmath::cos(a), 33.0 - 5.0 * fmath::sin(a), 10.0),
    ];
    let mut edges: Vec<EdgeId> = picks.iter().map(|&p| nearest(&joined, p)).collect();
    edges.dedup();
    let (size, section) = round(2.0);
    let v = vol(&blended(&joined, edges, size, section));
    // the pin's (and the fork's main without d33890f's hunk: 18807.824471782)
    assert!((v - 18807.824471783).abs() < 1e-9 * v, "{v}");
}

// ---- #418: the slot's edge on a tangent seam (WR-457) ----

const R: f64 = 9.5;

/// A stadium of half width `R` from `x = 0` to `x = len` (round ends about both, or about
/// `x = 0` only and square at `len`), on `z = 0`.
fn stadium(len: f64, both: bool) -> Vec<Segment> {
    let f = Sense::Forward;
    let mut segs = vec![Segment::line(q(0.0, -R), q(len, -R))];
    if both {
        segs.push(Segment::arc(q(len, 0.0), q(len, -R), q(len, R), f));
    } else {
        segs.push(Segment::line(q(len, -R), q(len, R)));
    }
    segs.push(Segment::line(q(len, R), q(0.0, R)));
    segs.push(Segment::arc(q(0.0, 0.0), q(0.0, R), q(0.0, -R), f));
    segs
}

/// The issue's bar (its coordinates turned so the end cylinders run along z): 25 long, 19
/// wide, 14 high, the slot 6 wide at z 3.5..9.5 cut in from x < 0 across the top `y = 9.5`
/// down to `x = slot_floor` (0 on the seam).
fn bar_with_slot(slot_floor: f64) -> Brep {
    let bar = extrude(stadium(25.0, true), 14.0);
    let slot = block([slot_floor - 12.0, -10.0, 3.5], [12.0, 20.0, 6.0]);
    op(&bar, &slot, BooleanOp::Subtract)
}

/// The bar less the slot (its half disc of the round end, and the strip of `slot_floor` x
/// 19 beyond the seam), less the round's section `4 - pi` (r 2, convex) over the slot's 6 mm:
/// the round's ends lie in the slot walls z = 3.5 and 9.5, square to the edge.
fn slot_round_volume(slot_floor: f64) -> f64 {
    14.0 * (25.0 * 19.0 + PI * R * R)
        - 6.0 * (PI * R * R / 2.0 + slot_floor * 2.0 * R)
        - 6.0 * (4.0 - PI)
}

fn slot_round(slot_floor: f64) -> f64 {
    let body = bar_with_slot(slot_floor);
    let e = edge_between(
        &body,
        Point3::new(slot_floor, R, 3.5),
        Point3::new(slot_floor, R, 9.5),
    );
    let (size, section) = round(2.0);
    vol(&blended(&body, vec![e], size, section))
}

/// The pin's `seam_edge_round_with_the_fix`: the slot floor on the seam.
#[test]
fn a_slot_edge_on_the_tangent_seam_rounds_square_to_its_walls() {
    let (v, want) = (slot_round(0.0), slot_round_volume(0.0));
    assert!((v - want).abs() < 1e-6 * want, "{v} vs {want}");
}

/// The pin's `off_seam_round_holds_its_closed_form`: the slot floor 0.5 past the seam.
#[test]
fn a_slot_edge_off_the_tangent_seam_rounds_square_to_its_walls() {
    let want = slot_round_volume(0.5);
    // pins the arithmetic of the closed form, as the pin's test does
    assert!((want - 9_706.665_662_772_806).abs() < 1e-9);
    let v = slot_round(0.5);
    assert!((v - want).abs() < 1e-6 * want, "{v} vs {want}");
}

/// #17605's bar: 30 high, its one round end at x < 0, the slot 6 wide at z 12..18 down to the
/// seam, and a notch x < -5 across the round end at its foot (`notch_at_foot`, z < 4) or its
/// head (z > 26). The notch's concave edge ends on the round end's face beside the slot.
fn bar_with_slot_and_notch(notch_at_foot: bool) -> Brep {
    let bar = extrude(stadium(25.0, false), 30.0);
    let bar = op(
        &bar,
        &block([-12.0, -10.0, 12.0], [12.0, 20.0, 6.0]),
        BooleanOp::Subtract,
    );
    let z = if notch_at_foot { -1.0 } else { 26.0 };
    op(
        &bar,
        &block([-12.0, -10.0, z], [7.0, 20.0, 5.0]),
        BooleanOp::Subtract,
    )
}

/// The material a round of radius `r` adds along the notch's edge (x = -5): at x = -5 - r +
/// r sin(t) it is r (1 - cos(t)) thick and reaches the round end at y = +-sqrt(R^2 - x^2).
fn notch_round_volume(r: f64) -> f64 {
    simpson(2000, 0.0, PI / 2.0, |t| {
        let x = -5.0 - r + r * fmath::sin(t);
        r * (1.0 - fmath::cos(t)) * 2.0 * (R * R - x * x).sqrt() * r * fmath::cos(t)
    })
}

/// The sharp bar: the block, the half disc over 30 - 6 of its height, less the notch's
/// circular segment (x < -5) over 4.
fn bar_with_slot_and_notch_volume() -> f64 {
    let segment = R * R * fmath::acos(5.0 / R) - 5.0 * (R * R - 25.0).sqrt();
    25.0 * 19.0 * 30.0 + 24.0 * PI * R * R / 2.0 - 4.0 * segment
}

/// The slot's edge and the notch's blended in one call, for the notch at the foot and the
/// head, sizes 1 and 2 and both edge orders: the volume is the bar's and `change`'s.
fn blends_beside_the_arcs_other_face(kind: fn(f64) -> (Size, Section), change: fn(f64) -> f64) {
    for notch_at_foot in [true, false] {
        let b = bar_with_slot_and_notch(notch_at_foot);
        let bar = bar_with_slot_and_notch_volume();
        let v = vol(&b);
        assert!((v - bar).abs() < 1e-9 * bar, "{v} vs {bar}");
        let notch_z = if notch_at_foot { 4.0 } else { 26.0 };
        let slot = edge_with_midpoint(&b, Point3::new(0.0, R, 15.0));
        let notch = edge_with_midpoint(&b, Point3::new(-5.0, 0.0, notch_z));
        for size in [1.0, 2.0] {
            for edges in [vec![slot, notch], vec![notch, slot]] {
                let case = format!("notch at foot {notch_at_foot}, size {size}, {edges:?}");
                let (s, section) = kind(size);
                let v = vol(&blended(&b, edges, s, section));
                let want = bar + change(size);
                assert!((v - want).abs() < 1e-6 * want, "{case}: {v} vs {want}");
            }
        }
    }
}

/// The pin's `seam_edge_round_beside_a_corner_ending_on_the_arcs_other_face` (#17605): the
/// slot's round ends at its vertex on the slot's wall, past the tangent seam, in one call
/// with the notch's round, whose ends lie on the round end.
#[test]
fn a_slot_edge_round_beside_a_notch_round_on_the_round_end() {
    blends_beside_the_arcs_other_face(round, |r| {
        notch_round_volume(r) - 6.0 * r * r * (1.0 - PI / 4.0)
    });
}

/// The material a chamfer of `d` by `d` adds along the notch's edge: at x = -5 - u it is
/// `d - u` thick and `2 sqrt(R^2 - x^2)` wide.
fn notch_chamfer_volume(d: f64) -> f64 {
    simpson(2000, 0.0, d, |u| {
        let x = -5.0 - u;
        (d - u) * 2.0 * (R * R - x * x).sqrt()
    })
}

/// The pin's `seam_edge_chamfer_beside_a_corner_ending_on_the_arcs_other_face` (#17605): the
/// chamfers of the same edges, the bar's volume plus the notch chamfer's less a right triangle
/// of legs `d` over the slot's 6 mm. The slot chamfer's ends run out at the slot walls past the
/// tangent seam, capped there square to the edge as the round is (row `PF1169`).
#[test]
fn a_slot_edge_chamfer_beside_a_notch_chamfer_on_the_round_end() {
    blends_beside_the_arcs_other_face(chamfer, |d| notch_chamfer_volume(d) - 3.0 * d * d);
}

/// The slot's edge chamfered alone: it runs out at both slot walls, past the tangent seam, and
/// ends flush with them (row `PF1169`), a right triangle of legs `d` over 6 mm.
#[test]
fn a_slot_edge_chamfer_alone_ends_flush_with_the_slot_walls() {
    for notch_at_foot in [true, false] {
        let b = bar_with_slot_and_notch(notch_at_foot);
        let bar = bar_with_slot_and_notch_volume();
        let slot = edge_with_midpoint(&b, Point3::new(0.0, R, 15.0));
        for d in [1.0, 2.0] {
            let (s, section) = chamfer(d);
            let v = vol(&blended(&b, vec![slot], s, section));
            let want = bar - 3.0 * d * d;
            assert!(
                (v - want).abs() < 1e-9 * want,
                "{notch_at_foot} {d}: {v} vs {want}"
            );
        }
    }
}

// ---- WR-600: the tangent-end peg ----

/// The fork's tangent-end peg: a bar 40 x 16 x 10 whose far end is a half disc R 8 about
/// (40, 8), and a disc R 8 standing 10 on its top about the same axis.
fn peg() -> Brep {
    let f = Sense::Forward;
    let bar = extrude(
        vec![
            Segment::line(q(0.0, 0.0), q(40.0, 0.0)),
            Segment::arc(q(40.0, 8.0), q(40.0, 0.0), q(40.0, 16.0), f),
            Segment::line(q(40.0, 16.0), q(0.0, 16.0)),
            Segment::line(q(0.0, 16.0), q(0.0, 0.0)),
        ],
        10.0,
    );
    op(
        &bar,
        &cylinder([40.0, 8.0, 10.0], 8.0, 10.0),
        BooleanOp::Union,
    )
}

fn peg_blend(front: bool, kind: (Size, Section)) -> Result<f64, InsertError> {
    let body = peg();
    let e = if front {
        edge_between(
            &body,
            Point3::new(0.0, 0.0, 10.0),
            Point3::new(40.0, 0.0, 10.0),
        )
    } else {
        edge_between(
            &body,
            Point3::new(40.0, 0.0, 10.0),
            Point3::new(40.0, 16.0, 10.0),
        )
    };
    let out = try_blend(&body, vec![e], kind.0, kind.1)?;
    let report = with_cx(|cx| scx_check::check(&out, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    Ok(vol(&out))
}

/// The peg: the bar, its half-disc end and the disc.
fn peg_volume() -> f64 {
    6400.0 + 32.0 * PI * 10.0 + 64.0 * PI * 10.0
}

/// A concave blend of the arc whose section stands `h(r)` above the top at radius `r` from
/// the axis: swept about the axis over the part of the top it lies on, `2 asin(8 / r)` of a
/// turn (the front and back planes cut it at both tangent ends).
fn concave_volume(h: impl Fn(f64) -> f64) -> f64 {
    // r = 10 - 2 sin(s): smooth in s where the round's section meets the wall
    peg_volume()
        + simpson(20_000, 0.0, PI / 2.0, |s| {
            let r = 10.0 - 2.0 * fmath::sin(s);
            h(r) * r * 2.0 * fmath::asin(8.0 / r) * 2.0 * fmath::cos(s)
        })
}

/// The pin's `front_chamfer_ends_at_its_tangent_end` and `front_round_ends_at_its_tangent_end`.
/// The truth is the blend's section along the edge, area `a(m)` where the top is `m` wide
/// (the chamfer's triangle of legs 2, the round's `4 - pi` at `m = 2`), narrowed past
/// `x = 40 - sqrt(28)` by the disc's cylinder, outside which only `y < c(u) = 8 - sqrt(64 - u^2)`
/// (`u = 40 - x`) is the top. Refused `ViaSetback End(OnEndFace) Crowded` while the union
/// left a cut edge inside the merged cylinder (row `PF1167`).
#[test]
fn a_front_blend_ends_at_its_tangent_end() {
    let c = |u: f64| 8.0 - (64.0 - u * u).sqrt();
    // The round's corner area to width m: the integral of 2 - sqrt(4 - (2 - y)^2) over [0, m].
    let quarter = |w: f64| 0.5 * (w * (4.0 - w * w).max(0.0).sqrt() + 4.0 * fmath::asin(w / 2.0));
    let chamfer_area = |m: f64| 2.0 * m - 0.5 * m * m;
    let round_area = |m: f64| 2.0 * m - (quarter(2.0) - quarter(2.0 - m));
    let reach = 28.0_f64.sqrt();
    for (kind, area) in [
        (chamfer(2.0), &chamfer_area as &dyn Fn(f64) -> f64),
        (round(2.0), &round_area),
    ] {
        let want = peg_volume()
            - area(2.0) * (40.0 - reach)
            - simpson(20_000, 0.0, reach, |u| area(c(u).min(2.0)));
        let v = peg_blend(true, kind).unwrap();
        assert!((v - want).abs() < 1e-5, "V {v} vs {want}");
    }
}

/// The pin's `concave_chamfer_ends_at_its_tangent_ends`: the pin builds it to
/// `concave_volume(|r| 10 - r)`. Refused while the union left a cut edge inside the merged
/// cylinder (row `PF1168`).
#[test]
fn a_concave_chamfer_ends_at_its_tangent_ends() {
    let want = concave_volume(|r| 10.0 - r);
    let v = peg_blend(false, chamfer(2.0)).unwrap();
    assert!((v - want).abs() < 1e-5, "V {v} vs {want}");
}

/// The pin's `concave_round_ends_at_its_tangent_ends`.
#[test]
fn a_concave_round_ends_at_its_tangent_ends() {
    let want = concave_volume(|r| 2.0 - (4.0 - (10.0 - r) * (10.0 - r)).max(0.0).sqrt());
    let v = peg_blend(false, round(2.0)).unwrap();
    assert!((v - want).abs() < 1e-5, "V {v} vs {want}");
}

/// The pin's `front_gn_quadrature_volume`: the peg less the order-`n` section of radius 2 and
/// thumbweight `w`, `(y(t), d(t))` across the front face and down from the top, swept along the
/// front top edge up to the half disc's cylinder `(40 - x)^2 + (8 - y)^2 = 64` (composite
/// Simpson in the section's parameter).
fn front_gn_quadrature_volume(n: i32, w: f64) -> f64 {
    let point = |u: f64| -> (f64, f64) {
        let (a, b) = (fmath::powi(1.0 - u, n + 1), fmath::powi(u, n + 1));
        let f = a / (a + b);
        let p1 = u / (1.0 - w + w * u);
        let p2 = u * (1.0 - w) / (1.0 - w * u);
        ((1.0 - f) * p2 * 2.0, f * (1.0 - p1) * 2.0)
    };
    let h = 1e-7;
    let removed = simpson(10_000, 0.0, 1.0, |t| {
        let (y, d) = point(t);
        let dy = if t <= h {
            (point(t + h).0 - y) / h
        } else if t >= 1.0 - h {
            (y - point(t - h).0) / h
        } else {
            (point(t + h).0 - point(t - h).0) / (2.0 * h)
        };
        d * (40.0 - (16.0 * y - y * y).max(0.0).sqrt()) * dy
    });
    peg_volume() - removed
}

/// The pin's `g2_and_g3_front_round_gn_section_end_rib_and_quadrature_volumes` at the
/// equal-area weight (its `w = 0` arm has no scx form: `Fullness` takes no thumbweight): the
/// peg's front round of radius 2 at G2 (contact order 4 between the planes, its end rib
/// regular) and G3 (order 5, the rib zero-speed at its tangent end), each a solid to the
/// quadrature volume. The weights are the pin's `equal_area_thumbweight(n, pi / 2)`. The G3
/// round refused `RibTrace Unresolved` while the end rib's stations stopped at Newton's
/// residual: one 3e-5 off along the rail, and no station count fitted past it (row `PF1567`).
#[test]
fn smooth_front_rounds_end_at_their_tangent_end() {
    for (order, n, w) in [
        (SmoothOrder::G2, 2, -5.252_124_045_875_581e-1),
        (SmoothOrder::G3, 3, -5.809_492_873_021_957e-1),
    ] {
        let section = Section::Smooth {
            order,
            fullness: Fullness::EqualArea,
        };
        let v = peg_blend(true, (Size::Radius(mm(2.0)), section)).unwrap();
        let want = front_gn_quadrature_volume(n, w);
        assert!((v - want).abs() < 2e-5, "{order:?}: V {v} vs {want}");
    }
}

// ---- a variable round closing onto its vertex (`variable_radius_at_vertex`) ----

/// SolidCraft's taper of `radius` along the wedge's edge, from x = 0 (the pin test's
/// `taper`): the cubic radius spline of 8 uniform spans whose control radii are
/// `min(radius, 0.9 room)` at the ends (the room 15 at x = 0, 0 at the point) and
/// `0.9 room` at the inner Greville positions, `room(u) = min(radius / 0.9, 15, 20 (1 - u))`.
fn taper(radius: f64) -> (Vec<f64>, Vec<f64>) {
    let spans: u8 = 8;
    let mut knots = vec![0.0; 4];
    knots.extend((1..spans).map(|i| f64::from(i) / f64::from(spans)));
    knots.extend([1.0; 4]);
    let n = usize::from(spans) + 3;
    let greville: Vec<f64> = (0..n)
        .map(|j| (knots[j + 1] + knots[j + 2] + knots[j + 3]) / 3.0)
        .collect();
    let room = |u: f64| (radius / 0.9).min(15.0).min(20.0 * (1.0 - u));
    let radii: Vec<f64> = (0..n)
        .map(|j| match j {
            0 => (0.9 * 15.0_f64).min(radius),
            j if j == n - 1 => 0.0,
            _ => 0.9 * room(greville[j]),
        })
        .collect();
    (knots, radii)
}

/// The pin's `taper_closing_to_a_point_rounds_the_wedge` (SolidCraft #11360): a wedge
/// against a wall, its top face closing to a point at x = 40, its top front edge rounded
/// with the taper law, 13.5 at x = 0 down to 0 at the point. The corner at the point is of
/// mixed convexity; the round closes onto it, with no cap: the body is sound, smaller, and
/// keeps the tip vertex.
#[test]
fn a_taper_closing_to_a_point_rounds_the_wedge() {
    use scx_blend::EdgeLaw;
    use scx_surface::blend::{LawRound, Measure};
    let prism = |pts: &[(f64, f64)], z0: f64, h: f64| {
        let n = pts.len();
        let segs = (0..n)
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % n]);
                Segment::line(q(a.0, a.1), q(b.0, b.1))
            })
            .collect();
        let doc = Document::default();
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z0 + h)), &doc)
            .unwrap()
            .body
    };
    let wedge = prism(&[(0.0, 0.0), (40.0, 0.0), (0.0, 20.0)], 0.0, 15.0);
    let wall = prism(
        &[(40.0, 0.0), (0.0, 20.0), (0.0, 30.0), (40.0, 30.0)],
        -15.0,
        45.0,
    );
    let body = op(&wedge, &wall, BooleanOp::Union);
    let before = vol(&body);
    let e = edge_between(
        &body,
        Point3::new(0.0, 0.0, 15.0),
        Point3::new(40.0, 0.0, 15.0),
    );
    let from = body
        .vertices()
        .find(|v| (v.point() - Point3::new(0.0, 0.0, 15.0)).length() < 1e-6)
        .unwrap()
        .id();
    let (knots, radii) = taper(16.0);
    let v: Vec<Length> = radii.iter().map(|&x| mm(x)).collect();
    let law =
        EdgeLaw::bspline(Measure::Radius, LawRound::CrossSection, 3, &knots, &v, from).unwrap();
    let out = blended(&body, vec![e], Size::law(law), Section::Circle);
    let after = vol(&out);
    assert!(after < before, "{before} -> {after}");
    assert!(
        out.vertices()
            .any(|v| (v.point() - Point3::new(40.0, 0.0, 15.0)).length() <= 1e-9),
        "no tip vertex"
    );
}

/// The peg's union completes the merged cylinder's seam as the pin's
/// `complete_merged_face_seam` does (`PF1167`): the disc's seam is run on down across the
/// bar's round end, which is split where it crosses, so the cylinder has one seam from z 0 to
/// 20 at (48, 8) and no cut edge is left inside it from the front vertex (40, 0, 10). The
/// pin's `wr599_full_turn_wall_takes_in_the_half_round` (fork 16bf1cb): 7 faces, the volume,
/// the bottom arc split where the seam crosses it.
#[test]
fn the_pegs_union_runs_the_disc_seam_down_the_whole_cylinder() {
    let body = peg();
    assert_eq!(
        body.faces().len(),
        7,
        "the disc's wall takes in the bar's round end"
    );
    let report = with_cx(|cx| scx_check::check(&body, cx, Scope::Import)).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!((vol(&body) - peg_volume()).abs() < 1e-6 * peg_volume());
    let front = Point3::new(40.0, 0.0, 10.0);
    let at_front = body
        .edges()
        .filter(|e| e.start().point() == front || e.end().point() == front)
        .count();
    assert_eq!(
        at_front, 3,
        "the bar's front top edge, its upright and its back arc"
    );
    let cylinder = body
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap();
    let mut seams: Vec<EdgeId> = cylinder.uses().map(|u| u.edge().id()).collect();
    seams.sort_unstable();
    let twice: Vec<EdgeId> = seams
        .windows(2)
        .filter(|w| w[0] == w[1])
        .map(|w| w[0])
        .collect();
    let [seam] = twice.as_slice() else {
        panic!("one seam: {twice:?}");
    };
    let e = body.edge(*seam).unwrap();
    let (a, b) = (e.start().point(), e.end().point());
    let (lo, hi) = if a.z < b.z { (a, b) } else { (b, a) };
    let near = |p: Point3, q: Point3| p.distance(q) < 1e-9;
    assert!(
        near(lo, Point3::new(48.0, 8.0, 0.0)) && near(hi, Point3::new(48.0, 8.0, 20.0)),
        "{lo:?} {hi:?}"
    );
}
