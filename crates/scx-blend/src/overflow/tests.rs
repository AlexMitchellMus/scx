// Written for solidcorex. Apache-2.0.
//! A rolled-off face that ends on two end faces (row `PF10874`): which rail tells it, which end its
//! second side edge belongs to, and what the searches cost.

use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

use super::*;

const TOL: f64 = 1e-5;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(segments: Vec<Segment>, frame: &Frame, span: [f64; 2]) -> Brep {
    let doc = Document::default();
    let region = Region::new(segments, vec![], doc.resolution()).unwrap();
    made::extrude(&region, frame, Span::new(mm(span[0]), mm(span[1])), &doc)
        .unwrap()
        .body
}

/// The upright prism whose wall `y = 0` meets the side `x = 0` over an arc r 5 about `(5, 3)`, under
/// a top level at 10 to `x = 0.5` and falling at 1 in 4 from there: a round of the edge at `(1, 0)`
/// past r 3 rolls off the arc, which ends on both top faces.
fn body() -> Brep {
    let q = Point2::new;
    let section = vec![
        Segment::arc(q(5.0, 3.0), q(0.0, 3.0), q(1.0, 0.0), Sense::Forward),
        Segment::line(q(1.0, 0.0), q(20.0, 0.0)),
        Segment::line(q(20.0, 0.0), q(20.0, 20.0)),
        Segment::line(q(20.0, 20.0), q(0.0, 20.0)),
        Segment::line(q(0.0, 20.0), q(0.0, 3.0)),
    ];
    let low = 10.0 - 0.25 * 24.5;
    let top = vec![
        Segment::line(q(-5.0, -1.0), q(25.0, -1.0)),
        Segment::line(q(25.0, -1.0), q(25.0, low)),
        Segment::line(q(25.0, low), q(0.5, 10.0)),
        Segment::line(q(0.5, 10.0), q(-5.0, 10.0)),
        Segment::line(q(-5.0, 10.0), q(-5.0, -1.0)),
    ];
    let across = Frame::new(Point3::ORIGIN, -Vec3::Y, Vec3::X).unwrap();
    let (upright, top) = (
        prism(section, &Frame::WORLD, [0.0, 20.0]),
        prism(top, &across, [-25.0, 5.0]),
    );
    let doc = Document::default();
    let mut cx = PlainCx::new();
    boolean(&upright, &top, BooleanOp::Intersect, &mut cx.cx(&doc))
        .unwrap()
        .body
}

/// The upright edge at `(x, y)`.
fn upright(body: &Brep, x: f64, y: f64) -> EdgeId {
    let on = |p: Point3| fmath::hypot(p.x - x, p.y - y) < 1e-6;
    let mut found = body.edges().filter(|e| {
        e.ends()
            .iter()
            .all(|v| on(body.vertex(*v).unwrap().point()))
    });
    let e = found.next().unwrap().id();
    assert!(found.next().is_none());
    e
}

/// Asks for the edge at `(1, 0)` rounded 3.2, then each of `others` rounded 1.
fn asks(body: &Brep, others: &[[f64; 2]]) -> Vec<BlendAsk> {
    let ask = |e: EdgeId, r: f64| BlendAsk {
        edges: vec![e],
        size: crate::Size::Radius(mm(r)),
        section: Section::Circle,
    };
    core::iter::once(ask(upright(body, 1.0, 0.0), 3.2))
        .chain(others.iter().map(|p| ask(upright(body, p[0], p[1]), 1.0)))
        .collect()
}

fn planned(body: &Brep, asks: &[BlendAsk]) -> Plan {
    crate::plan(body, asks, mm(TOL), &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn rolled(
    body: &Brep,
    plan: &Plan,
    asks: &[BlendAsk],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<OverflowPlan, InsertError> {
    plan_overflow(body, plan, asks, TOL, body.resolution(), budget, stop)
}

/// The top end of the rounded edge, with its split.
fn split_of(plan: &OverflowPlan) -> (VertexId, VertexId, Split) {
    let [r] = plan.rolls() else {
        panic!("{plan:?}")
    };
    match (r.at, r.split) {
        ([v, w], [Some(x), None]) | ([w, v], [None, Some(x)]) => (v, w, x),
        got => panic!("{got:?}"),
    }
}

/// Only the rounded edge's own rail, on the face it rolled onto and at this end, tells that the face
/// rolled off ends on two end faces: not the same crossing on another run of the chain, at the run's
/// other end or on its other rail, whether alone or listed before the right one.
#[test]
fn only_the_edges_own_rail_at_that_end_tells_a_split_end() {
    let body = body();
    let all = asks(&body, &[[20.0, 0.0]]);
    let plan = planned(&body, &all);
    let got = rolled(&body, &plan, &all, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let (v, other_end, split) = split_of(&got);
    let roll = &got.rolls()[0];
    let far = body.edge(roll.far).unwrap().ends();
    let side = body.edge(split.side).unwrap().ends();
    let w = far.into_iter().find(|w| side.contains(w)).unwrap();
    let exit = |v: VertexId| Exit {
        edge: roll.edge,
        v,
        onto: roll.onto,
        w,
        face: split.face,
    };
    let [own, other] = [0, 1].map(|c| plan.chains()[c].trace().unwrap().runs()[0].clone());
    assert!(own.covers(roll.edge) && !other.covers(roll.edge));
    let ask = |runs: &[Run], leaves: &[Vec<Leave>], v: VertexId| {
        let mut free = Budget::unlimited();
        rail_leaves(&body, (runs, leaves), &exit(v), &mut free, &Stop::new()).unwrap()
    };
    let one = |l: Leave, v: VertexId| ask(core::slice::from_ref(&own), &[vec![l]], v);
    let good: Vec<Leave> = plan.chains()[0].leaves()[0]
        .iter()
        .copied()
        .filter(|l| one(*l, v))
        .collect();
    let [good] = good.as_slice() else {
        panic!("{good:?}")
    };
    let wrong_end = Leave {
        end: 1 - good.end,
        ..*good
    };
    let wrong_rail = Leave {
        rail: 1 - good.rail,
        ..*good
    };
    assert!(!one(*good, other_end));
    assert!(!one(wrong_end, v));
    assert!(!one(wrong_rail, v));
    assert!(!ask(core::slice::from_ref(&other), &[vec![*good]], v));
    let runs = [other, own];
    assert!(!ask(&runs, &[vec![*good], vec![wrong_end, wrong_rail]], v));
    let beside = [vec![*good], vec![wrong_end, wrong_rail, *good]];
    assert!(ask(&runs, &beside, v));

    // a long miss: every run and leave is paid for, and neither a short grant nor a stop is "no"
    let n = 1000;
    let misses = [
        (vec![runs[0].clone(); n], vec![vec![*good]; n], n),
        (vec![runs[1].clone()], vec![vec![wrong_end; n]], n + 1),
    ];
    for (runs, leaves, cost) in misses {
        let walk = |budget: &mut Budget, stop: &Stop| {
            rail_leaves(&body, (&runs, &leaves), &exit(v), budget, stop)
        };
        let cost = u64::try_from(cost).unwrap();
        let mut paid = Budget::new(cost);
        assert_eq!(walk(&mut paid, &Stop::new()), Ok(false));
        assert_eq!(paid.used(), cost);
        let short = walk(&mut Budget::new(cost - 1), &Stop::new());
        assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
        let set = Stop::new();
        set.set();
        let mut free = Budget::unlimited();
        assert_eq!(walk(&mut free, &set), Err(InsertError::Stopped));
        assert_eq!(free.used(), 0);
    }
}

/// The second side edge is consumed at its own end alone, and an ordinary end's at the vertex it
/// starts from.
#[test]
fn each_consumed_side_belongs_to_its_own_end() {
    let body = body();
    let all = asks(&body, &[]);
    let plan = planned(&body, &all);
    let (mut free, stop) = (Budget::unlimited(), Stop::new());
    let got = rolled(&body, &plan, &all, &mut free, &stop).unwrap();
    let (v, other_end, split) = split_of(&got);
    let e = got.rolls()[0].edge;
    let sides = got.consumed_sides(&body, &mut free, &stop).unwrap();
    assert_eq!(sides.len(), 3, "{sides:?}");
    assert!(sides.contains(&(e, v, split.face, split.side)));
    for (_, at, _, side) in &sides {
        let starts = body.edge(*side).unwrap().ends().contains(at);
        assert_eq!(starts, *side != split.side, "{side:?}");
    }
    let at = |v: VertexId| sides.iter().filter(|s| s.1 == v).count();
    assert_eq!((at(v), at(other_end)), (2, 1));
    let short = got.consumed_sides(&body, &mut Budget::new(0), &stop);
    assert!(matches!(short, Err(InsertError::Exhausted(_))), "{short:?}");
}

/// What the strip's searches cost is paid for, other chains that do not touch it among them, and a
/// grant short of it is an interruption, never a refusal's name.
#[test]
fn a_split_ends_searches_are_paid_for() {
    let body = body();
    let cost = |others: &[[f64; 2]]| {
        let all = asks(&body, others);
        let plan = planned(&body, &all);
        let mut free = Budget::unlimited();
        rolled(&body, &plan, &all, &mut free, &Stop::new()).unwrap();
        for grant in 0..free.used() {
            let short = rolled(&body, &plan, &all, &mut Budget::new(grant), &Stop::new());
            assert!(
                matches!(short, Err(InsertError::Exhausted(_))),
                "{grant}: {short:?}"
            );
        }
        let set = Stop::new();
        set.set();
        let ended = rolled(&body, &plan, &all, &mut Budget::unlimited(), &set);
        assert_eq!(ended, Err(InsertError::Stopped));
        free.used()
    };
    let alone = cost(&[]);
    // the roll, the strip's five uses, the run and at least one leave
    assert!(alone >= 8, "{alone}");
    // each other chain's edge twice: in the index of which chain rolls a side, and in the search
    assert_eq!(cost(&[[20.0, 0.0], [20.0, 20.0]]), alone + 4);
}

/// A bound is told no smaller than it is: rounded up in the sixth decimal, and as written where it has
/// six decimals or fewer but for the rounding of its own sum.
#[test]
fn a_bound_is_written_rounded_up() {
    for (x, said) in [
        (1.5, "1.500000"),
        (0.1 + 0.2, "0.300000"),
        (1.234_567_1, "1.234568"),
        (1.234_567_9, "1.234568"),
        (1.499_999_9, "1.500000"),
        (0.999_999_2, "1.000000"),
        (1e-7, "0.000001"),
    ] {
        assert_eq!(rounded_up(x), said);
    }
}
