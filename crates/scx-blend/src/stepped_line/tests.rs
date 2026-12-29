// Written for solidcorex. Apache-2.0.
//! What the division costs, that it is paid before it is read, and what the reports keep.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Raise};
use scx_brep::{Document, RegionId};
use scx_make::{Span, extrude};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};

use super::*;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The prism over `outline` from `z` up `high`.
fn prism(outline: &[[f64; 2]], z: f64, high: f64) -> Brep {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let cx = &mut plain.cx(&doc);
    let on = |i: usize| Point2::new(outline[i][0], outline[i][1]);
    let n = outline.len();
    let sides = (0..n).map(|i| Segment::line(on(i), on((i + 1) % n)));
    let region = Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let at = Frame::new(Point3::new(0.0, 0.0, 0.0), up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let span = Span::new(mm(z), mm(z + high));
    extrude(&region, &at, span, cx).unwrap().body
}

fn combined(a: &Brep, b: &Brep, op: BooleanOp) -> Done<scx_boolean::NoItems> {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc)).unwrap()
}

/// `n` layers 5 high about one upright edge, turn about square and narrower.
fn tower(n: usize) -> Brep {
    let mut body: Option<Brep> = None;
    for k in 0..n {
        let low = if k % 2 == 0 { 0.0 } else { 9.0 };
        let layer = prism(
            &[[0.0; 2], [20.0, low], [20.0, 20.0], [0.0, 20.0]],
            5.0 * k as f64,
            5.0,
        );
        body = Some(match body {
            Some(under) => combined(&under, &layer, BooleanOp::Union).body,
            None => layer,
        });
    }
    body.unwrap()
}

/// The upright edges of `body` at which `at` holds of the start, lowest first.
fn uprights(body: &Brep, at: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    let mut out: Vec<(f64, EdgeId)> = Vec::new();
    for e in body.edges() {
        let (p, q) = (e.start().point(), e.end().point());
        if (p.x - q.x).abs() < 1e-9 && (p.y - q.y).abs() < 1e-9 && at(p) {
            out.push((p.z.min(q.z), e.id()));
        }
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out.into_iter().map(|x| x.1).collect()
}

fn chamfers(edges: Vec<EdgeId>) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
        section: Section::Chord,
    }
}

type Parted = Result<Option<Vec<Vec<BlendAsk>>>, InsertError>;

fn parted(body: &Brep, asks: &[BlendAsk], limit: u64) -> (Parted, u64) {
    let mut budget = Budget::new(limit);
    let made = passes(body, asks, 1e-5, &mut budget, &Stop::new());
    (made, budget.used())
}

/// The prism over a regular polygon of `n` corners, and its upright edges.
fn drum(n: usize) -> (Brep, Vec<EdgeId>) {
    let corner = |k: usize| {
        let t = core::f64::consts::TAU * k as f64 / n as f64;
        [100.0 * fmath::cos(t), 100.0 * fmath::sin(t)]
    };
    let body = prism(&(0..n).map(corner).collect::<Vec<_>>(), 0.0, 10.0);
    let edges = uprights(&body, |_| true);
    assert_eq!(edges.len(), n);
    (body, edges)
}

/// No step: twice the edges are twice the work, also where the last of them ends the reading.
#[test]
fn picks_with_no_step_cost_their_number() {
    let (few, some) = drum(64);
    let (many, more) = drum(128);
    let whole = |body: &Brep, edges: &[EdgeId]| {
        let (made, used) = parted(body, &[chamfers(edges.to_vec())], u64::MAX);
        assert!(made.unwrap().is_none());
        used
    };
    let (one, two) = (whole(&few, &some), whole(&many, &more));
    assert!(one >= 64 / 16 && two <= 2 * one + 2, "{one} and {two}");
    // an edge named again, last
    let again = |edges: &[EdgeId]| [edges, &edges[..1]].concat();
    let (one, two) = (whole(&few, &again(&some)), whole(&many, &again(&more)));
    assert!(
        one >= 64 / 16 && two <= 2 * one + 2,
        "late: {one} and {two}"
    );
}

/// Twice the steps on one line are at most about twice the work, and two passes hold them all.
#[test]
fn a_line_up_many_steps_costs_their_number() {
    let cost = |n: usize| {
        let body = tower(n);
        let edges = uprights(&body, |p| p.x.abs() < 1e-9 && p.y.abs() < 1e-9);
        assert_eq!(edges.len(), n);
        let (made, used) = parted(&body, &[chamfers(edges)], u64::MAX);
        let made = made.unwrap().unwrap();
        let held: Vec<usize> = made.iter().map(|t| t[0].edges.len()).collect();
        assert_eq!(held, [n.div_ceil(2), n / 2]);
        used
    };
    let (one, two) = (cost(6), cost(12));
    // the ends of the line have no step beyond them
    assert!(two <= 2 * one + one / 2, "{one} and {two}");
}

/// Every grant short of the whole ends in a spent budget and never past it by a read not paid for; a
/// stop set ends it too.
#[test]
fn a_short_grant_and_a_stop_end_the_division() {
    let body = tower(4);
    let asks = [chamfers(uprights(&body, |_| true))];
    let (made, whole) = parted(&body, &asks, u64::MAX);
    assert!(made.unwrap().is_some());
    for limit in 0..whole {
        let (made, _) = parted(&body, &asks, limit);
        assert!(
            matches!(
                made,
                Err(InsertError::Exhausted(_) | InsertError::Plan(crate::PlanError::Exhausted(_)))
            ),
            "{limit} of {whole}: {made:?}"
        );
    }
    assert!(parted(&body, &asks, whole).0.unwrap().is_some());
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::new(u64::MAX);
    let made = passes(&body, &asks, 1e-5, &mut budget, &stop);
    assert!(
        matches!(
            made,
            Err(InsertError::Stopped | InsertError::Plan(crate::PlanError::Stopped))
        ),
        "{made:?}"
    );
}

/// An ask with no edge, first or last, leaves the request to the plan.
#[test]
fn an_empty_ask_is_not_parted() {
    let body = tower(2);
    let full = chamfers(uprights(&body, |p| p.x.abs() < 1e-9 && p.y.abs() < 1e-9));
    let empty = chamfers(Vec::new());
    assert!(
        parted(&body, core::slice::from_ref(&full), u64::MAX)
            .0
            .unwrap()
            .is_some()
    );
    for asks in [[full.clone(), empty.clone()], [empty, full]] {
        assert!(parted(&body, &asks, u64::MAX).0.unwrap().is_none());
    }
}

/// Of two boxes that overlap, what each one's report says of an edge the intersection keeps stays on what
/// the edge became, what it says of one cut off goes, and a pick it names by the body asked stands.
#[test]
fn a_pass_s_warnings_and_raises_go_through_the_intersection() {
    let square = |a: f64, b: f64| prism(&[[a, a], [b, a], [b, b], [a, b]], 0.0, 10.0);
    let (first, second) = (square(0.0, 10.0), square(5.0, 15.0));
    let cut = combined(&first, &second, BooleanOp::Intersect);
    // a body with more edges than either, for an id only it has
    let asked = drum(32).0;
    let pick = Entity::Edge(asked.edges().map(scx_brep::Edge::id).max().unwrap());
    let ledger = |body: &Brep, x: f64| {
        let kept = uprights(body, |p| (p.x - x).abs() < 1e-9 && (p.y - x).abs() < 1e-9);
        Entity::Edge(kept[0])
    };
    // each box's corner inside the other, and its corner outside
    for (body, from, inside, outside) in [
        (&first, None, 10.0, 0.0),
        (&second, Some(Operand::from_raw(1)), 5.0, 15.0),
    ] {
        let kind = WarningKind::AccuracyRaised;
        let tight = Accuracy::new(mm(1e-7)).unwrap();
        let raise = |entity| Raise {
            entity,
            before: tight,
            after: tight,
        };
        let on = [ledger(body, inside), ledger(body, outside), pick];
        assert!(!holds(body, pick));
        let whole = Entity::Region(RegionId::OUTSIDE);
        let mut warnings = on.map(|entity| Warning { entity, kind }).to_vec();
        warnings.push(Warning {
            entity: whole,
            kind,
        });
        let mut report = Report::empty(7);
        report.warnings = warnings;
        report.raised = on.map(raise).to_vec();
        let pass = Done {
            body: body.clone(),
            changes: scx_brep::Changes::default(),
            report,
        };
        let said = still_said(&asked, &pass, from, &cut);
        let now = ledger(&cut.body, inside);
        let of: Vec<Entity> = said.warnings.iter().map(|w| w.entity).collect();
        assert_eq!(of, [now, pick, whole], "{from:?}");
        let of: Vec<Entity> = said.raised.iter().map(|r| r.entity).collect();
        assert_eq!(of, [now, pick], "{from:?}");
    }
}
