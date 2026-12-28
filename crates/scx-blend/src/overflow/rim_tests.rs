// Written for solidcorex. Apache-2.0.
//! A rim in several arcs that rolls off its ring (row `PF11236`): each side of the rim has pieces of
//! its own far rim, and what is read and cut is paid for.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use super::*;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::frame::Frame;
use scx_testkit::bodies::made::cylinder;

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// A cylinder about the axis between two heights, its seam `turn` degrees round.
fn cyl([z, top]: [f64; 2], r: f64, turn: f64) -> Brep {
    let (s, c) = scx_num::fmath::sin_cos(turn.to_radians());
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let [r, h] = [r, top - z].map(Length::from_mm);
    cylinder(&frame, r, h, &Document::default()).unwrap().body
}

fn union(a: &Brep, b: &Brep) -> Brep {
    with_cx(|cx| boolean(a, b, BooleanOp::Union, cx).unwrap().body)
}

fn ask(edges: Vec<EdgeId>, r: f64) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: crate::Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }]
}

/// The closed edges and arcs about the axis at radius `r` and height `z`.
fn circles(b: &Brep, r: f64, z: f64) -> Vec<EdgeId> {
    let at = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => [0.3, 0.6].iter().all(|k| {
            let p = curve.point(interval.min() + k * interval.length());
            (p.z - z).abs() < 1e-3 && (scx_num::fmath::hypot(p.x, p.y) - r).abs() < 1e-3
        }),
        EdgeShape::Collapsed => false,
    };
    b.edges().filter(at).map(scx_brep::Edge::id).collect()
}

/// A boss of radius `r` on a plate, its foot rounded 4.
fn foot(z: f64, top: f64, r: f64, plate: f64, turn: f64) -> Brep {
    let b = union(&cyl([-5.0, z], plate, turn), &cyl([z, top], r, turn));
    let rim = circles(&b, r, z);
    assert_eq!(rim.len(), 1);
    with_cx(|cx| crate::blend(&b, &ask(rim, 4.0), cx).unwrap().done.body)
}

/// Two feet rounded 4 whose rounds meet in a circle of two arcs: a round of more than 3 leaves the
/// one for the plate and the other for the wall (`tests/ring_rolled_over.rs`).
fn ridge() -> (Brep, Vec<EdgeId>) {
    let b = union(
        &foot(0.0, 15.0, 4.0, 20.0, 0.0),
        &foot(-1.0, 20.0, 5.0, 15.0, 90.0),
    );
    let t = 0.25 * (14.0 - 124.0_f64.sqrt());
    let rim = circles(&b, 5.0 + t, t);
    assert_eq!(rim.len(), 2);
    (b, rim)
}

fn planned(b: &Brep, asks: &[BlendAsk]) -> Plan {
    let tol = Document::default().resolution().approx();
    crate::plan(b, asks, tol, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn overflow(b: &Brep, plan: &Plan, asks: &[BlendAsk]) -> OverflowPlan {
    let tol = Document::default().resolution().approx();
    let res = Resolution::new(tol * 2.0).unwrap();
    let mut budget = Budget::unlimited();
    plan_overflow(b, plan, asks, tol.mm(), res, &mut budget, &Stop::new()).unwrap()
}

/// Each arc of a rim that rolls on both sides takes the place of a piece of its own side's far rim:
/// four sides, four pieces, whichever way the rolls are listed. The near edge alone told neither
/// the second side's ring nor whose piece a rail was given.
#[test]
fn each_side_of_a_rim_in_arcs_has_its_own_pieces() {
    let (b, rim) = ridge();
    for picks in [rim.clone(), rim.iter().rev().copied().collect()] {
        let asks = ask(picks, 3.5);
        let mut plan = planned(&b, &asks);
        assert_eq!(plan.rolled_over().len(), 4);
        for turns in 0..4 {
            // by edge or by side first, and each of them backwards
            let rolled = plan.rolled_over_mut();
            match turns {
                1 | 3 => rolled.reverse(),
                2 => rolled.sort_by_key(|r| (r.off, r.edge)),
                _ => {}
            }
            let rolls = overflow(&b, &plan, &asks);
            assert_eq!(rolls.rolls().len(), 2);
            let mut draft = b.edit();
            let cleared = rolls
                .clear(&mut draft, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            let mut seen = BTreeSet::new();
            for r in plan.rolled_over() {
                let (piece, _) = rolls.replaced(r.onto, r.edge, &cleared).unwrap();
                assert!(seen.insert(piece), "{piece} twice");
                // it lies on this side's far rim, in this side's face across
                let curve = |e: EdgeId| match draft.edge(e).unwrap().shape().unwrap() {
                    EdgeShape::Curve { curve, .. } => curve.clone(),
                    EdgeShape::Collapsed => panic!("{e} is collapsed"),
                };
                assert_eq!(curve(piece), curve(r.far));
                let onto = draft.face(r.onto).unwrap().record();
                let used = onto.loops.iter().flat_map(|l| &l.uses);
                assert_eq!(used.filter(|u| u.edge == piece).count(), 1);
                // cleared without this piece, the rail has no place, and is not given another's
                let none = rolls.replaced(r.onto, r.edge, &Cleared::default());
                assert!(matches!(none, Err(InsertError::Loop { face }) if face == r.onto));
            }
            rolls
                .sweep(&mut draft, &cleared, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            assert!(seen.iter().all(|e| draft.edge(*e).is_none()));
        }
    }
}

/// A boss of 4 with its foot rounded 4 and widened to 5, the rim cut in `arcs` and the plate's outer
/// edge in `outer`: the body, the rim's arcs, the ring, the plate and the far rim.
fn cut_boss(arcs: usize, outer: usize) -> (Brep, BTreeSet<EdgeId>, [FaceId; 2], EdgeId) {
    let b = union(
        &foot(0.0, 20.0, 4.0, 20.0, 0.0),
        &cyl([0.0, 20.0], 5.0, 0.0),
    );
    let rim = circles(&b, 5.0, 4.0 - 7.0_f64.sqrt());
    let (far, edge) = (circles(&b, 8.0, 0.0), circles(&b, 20.0, 0.0));
    assert_eq!([rim.len(), far.len(), edge.len()], [1; 3]);
    let faces = |e: EdgeId| BTreeSet::from_iter(b.edge_faces(e));
    let ring = *faces(rim[0]).intersection(&faces(far[0])).next().unwrap();
    let plate = *faces(edge[0]).intersection(&faces(far[0])).next().unwrap();
    let mut draft = b.edit();
    let mut cut = |e: EdgeId, n: usize| -> Vec<EdgeId> {
        let EdgeShape::Curve { interval, .. } = b.edge(e).unwrap().shape() else {
            panic!("{e} is collapsed");
        };
        let at = (1..n).map(|k| interval.min() + interval.length() * k as f64 / n as f64);
        let news = draft.split_edge_at(e, &at.collect::<Vec<_>>()).unwrap();
        core::iter::once(e)
            .chain(news.iter().map(|x| x.1))
            .collect()
    };
    let rim = cut(rim[0], arcs).into_iter().collect();
    cut(edge[0], outer);
    let b = draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    (b, rim, [ring, plate], far[0])
}

/// The ring read, then cleared and swept, on what `budget` grants: how many pieces were cut.
fn rolled(
    (b, rim, [off, onto], far): &(Brep, BTreeSet<EdgeId>, [FaceId; 2], EdgeId),
    plan: &Plan,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<usize, InsertError> {
    let tol = Document::default().resolution().approx();
    let at = At {
        body: b,
        plan,
        chain: 0,
        edge: *rim.first().unwrap(),
        off: *off,
        tol: tol.mm(),
        res: Resolution::new(tol * 2.0).unwrap(),
    };
    let r = ring(&at, rim, *far, budget, stop)?.unwrap();
    assert_eq!(r.arcs.len(), rim.len());
    let pieces: BTreeSet<usize> = r.arcs.iter().map(|a| a.piece).collect();
    assert!(pieces.into_iter().eq(0..rim.len()));
    let roll = Roll {
        chain: 0,
        edge: at.edge,
        off: *off,
        onto: *onto,
        far: *far,
        far_reversed: r.far_reversed,
        sides: r.seam.into_iter().collect(),
        far_ends: vec![r.w0],
        trims: Vec::new(),
        ends: Vec::new(),
        at: [r.v0, r.v0],
        turned: [false; 2],
        open: [None; 2],
        split: [None; 2],
        arcs: r.arcs,
        closed: None,
    };
    let rolls = OverflowPlan::new(vec![roll], Vec::new(), budget, stop)?;
    let mut draft = b.edit();
    let cleared = rolls.clear(&mut draft, budget, stop)?;
    rolls.sweep(&mut draft, &cleared, budget, stop)?;
    assert!(draft.edge(*far).is_none());
    Ok(cleared.arcs.len())
}

/// The work of a rim in many arcs, and of a face across with a long loop that is no part of the
/// roll, is paid in proportion; a grant one short runs out, and a stop is read at the first use.
#[test]
fn a_ring_in_many_arcs_is_paid_for_and_stops() {
    let (b, rim) = ridge();
    let plan = planned(&b, &ask(rim, 3.5));
    let used = |arcs: usize, outer: usize| {
        let body = cut_boss(arcs, outer);
        let mut all = Budget::unlimited();
        let n = rolled(&body, &plan, &mut all, &Stop::new()).unwrap();
        assert_eq!(n, arcs);
        let spent = all.used();
        for short in [1, spent / 2, spent - 1] {
            let got = rolled(&body, &plan, &mut Budget::new(short), &Stop::new());
            assert!(
                matches!(got, Err(InsertError::Exhausted(_))),
                "{short}: {got:?}"
            );
        }
        rolled(&body, &plan, &mut Budget::new(spent), &Stop::new()).unwrap();
        let (mut some, stop) = (Budget::unlimited(), Stop::new());
        stop.set();
        let got = rolled(&body, &plan, &mut some, &stop);
        assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
        assert_eq!(some.used(), 1);
        spent
    };
    let [few, many, long] = [used(50, 1), used(200, 1), used(50, 500)];
    assert!(many >= 3 * few && many <= 4 * few, "{few}, {many}");
    // the long loop is read once
    assert_eq!(long, few + 499);
}

/// Which chain rolls over a side is looked up once for the plan, each edge of every chain paid for:
/// behind a chain of many edges, and where no chain has it. The rim rolls off its ring beside the
/// plate's outer edge in `outer` arcs, asked for first or last.
#[test]
fn the_chains_edges_are_read_once_and_paid_for() {
    let tol = Document::default().resolution().approx();
    let res = Resolution::new(tol * 2.0).unwrap();
    let used = |outer: usize, late: bool, miss: bool| {
        let (b, rim, _, _) = cut_boss(1, outer);
        let first = |e: Vec<EdgeId>, r: f64| ask(e, r)[0].clone();
        let mut asks = vec![
            first(circles(&b, 20.0, 0.0), 0.5),
            first(rim.iter().copied().collect(), 3.5),
        ];
        if !late {
            asks.reverse();
        }
        let mut plan = planned(&b, &asks);
        let edges = |p: &Plan| -> Vec<usize> {
            let links = |c: &crate::Planned| c.chain().links().len();
            p.chains().iter().map(links).collect()
        };
        let want = if late { [outer, 1] } else { [1, outer] };
        assert_eq!(edges(&plan), want);
        assert_eq!(plan.rolled_over().len(), 1);
        if miss {
            // an edge no chain has: the plate's lower one
            plan.rolled_over_mut()[0].edge = circles(&b, 20.0, -5.0)[0];
        }
        let run = |budget: &mut Budget, stop: &Stop| {
            plan_overflow(&b, &plan, &asks, tol.mm(), res, budget, stop)
        };
        let mut all = Budget::unlimited();
        let rolls = run(&mut all, &Stop::new()).unwrap();
        assert_eq!(rolls.rolls().len(), usize::from(!miss));
        let spent = all.used();
        for short in [1, spent / 2, spent - 1] {
            let got = run(&mut Budget::new(short), &Stop::new());
            assert!(
                matches!(got, Err(InsertError::Exhausted(_))),
                "{short}: {got:?}"
            );
        }
        run(&mut Budget::new(spent), &Stop::new()).unwrap();
        spent
    };
    for miss in [false, true] {
        for late in [false, true] {
            let [few, many] = [used(10, late, miss), used(60, late, miss)];
            assert_eq!(many, few + 50, "late {late}, miss {miss}");
        }
    }
}

/// The lookup keeps an edge's first chain, and a stop set while the edges are read ends it there.
#[test]
fn a_stop_ends_the_lookup_of_the_chains_where_it_is_set() {
    let (b, _) = ridge();
    let edges: Vec<(usize, EdgeId)> = b.edges().map(scx_brep::Edge::id).enumerate().collect();
    let twice = || edges.iter().chain(&edges).copied().enumerate();
    let mut all = Budget::unlimited();
    let of = twice().map(|(k, (_, e))| (k, e));
    let first = owners(of, &mut all, &Stop::new()).unwrap();
    assert_eq!(first, edges.iter().map(|&(k, e)| (e, k)).collect());
    assert_eq!(all.used(), 2 * edges.len() as u64);
    let (mut some, stop) = (Budget::unlimited(), Stop::new());
    let of = twice().map(|(k, (_, e))| {
        if k == 7 {
            stop.set();
        }
        (k, e)
    });
    let got = owners(of, &mut some, &stop);
    assert!(matches!(got, Err(InsertError::Stopped)), "{got:?}");
    assert_eq!(some.used(), 8);
}

/// A face that is no ring of the rim is paid for as far as it is read, and so are the edges and
/// faces at the far rim's vertex.
#[test]
fn a_ring_that_is_none_is_paid_for() {
    let (b, rim, [off, onto], far) = cut_boss(50, 1);
    let picked = ridge();
    let plan = planned(&picked.0, &ask(picked.1, 3.5));
    let tol = Document::default().resolution().approx();
    let at = At {
        body: &b,
        plan: &plan,
        chain: 0,
        edge: *rim.first().unwrap(),
        off,
        tol: tol.mm(),
        res: Resolution::new(tol * 2.0).unwrap(),
    };
    let read = |rim: &BTreeSet<EdgeId>, limit: u64| {
        let mut budget = Budget::new(limit);
        let got = ring(&at, rim, far, &mut budget, &Stop::new());
        (got.map(|r| r.is_ok()), budget.used())
    };
    let (got, whole) = read(&rim, u64::MAX);
    assert!(got.unwrap());
    // one arc is left out: another edge than the seam, found in the second reading
    let short: BTreeSet<EdgeId> = rim.iter().copied().skip(1).collect();
    let (got, spent) = read(&short, u64::MAX);
    assert!(!got.unwrap());
    let uses = b.face(off).unwrap().uses().count() as u64;
    assert!(spent > uses && spent < whole, "{uses}, {spent}, {whole}");
    let (got, _) = read(&short, spent - 1);
    assert!(matches!(got, Err(InsertError::Exhausted(_))));

    let w = b.edge(far).unwrap().start().id();
    let star = || b.vertex(w).unwrap().edges();
    let mut budget = Budget::unlimited();
    let gone = [Some(far), None];
    let got = trims_at(&at, w, gone, onto, &mut budget, &Stop::new());
    let trims = got.unwrap().unwrap();
    let on = |e: EdgeId| b.edge_faces(e).contains(&onto) && e != far;
    let want: Vec<EdgeId> = star().map(scx_brep::Edge::id).filter(|e| on(*e)).collect();
    assert_eq!(trims, want);
    assert!(budget.used() >= star().count() as u64);
    let mut short = Budget::new(budget.used() - 1);
    let got = trims_at(&at, w, gone, onto, &mut short, &Stop::new());
    assert!(matches!(got, Err(InsertError::Exhausted(_))));
}
