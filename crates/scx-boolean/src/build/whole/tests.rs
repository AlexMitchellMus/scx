// Written for solidcorex. Apache-2.0.
//! What the seam search of a whole group costs, and where it ends early.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

use scx_num::error::ErrorKind;

use super::*;

type Ends = Vec<[VertexId; 2]>;

const POLES: [VertexId; 2] = [VertexId::from_raw(0), VertexId::from_raw(1)];

fn v(i: usize) -> VertexId {
    VertexId::from_raw(u32::try_from(i).unwrap())
}

fn ids(range: std::ops::Range<usize>) -> BTreeSet<EdgeId> {
    range
        .map(|i| EdgeId::from_raw(u32::try_from(i).unwrap()))
        .collect()
}

/// Two meridians between the poles, each in `n` edges: `0..n`, then `n..2n`.
fn meridians(n: usize) -> Ends {
    let mut ends = Vec::new();
    for side in 0..2 {
        let at = |k: usize| match k {
            0 => POLES[0],
            k if k == n => POLES[1],
            k => v(2 + side * n + k),
        };
        ends.extend((0..n).map(|k| [at(k), at(k + 1)]));
    }
    ends
}

fn ask(
    first: &BTreeSet<EdgeId>,
    ends: &Ends,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<BTreeSet<EdgeId>>, BooleanError> {
    let at = |e: EdgeId| ends.get(e.index()).copied();
    let all = ids(0..ends.len());
    let asked = Asked {
        before: first,
        all: &all,
        own: &BTreeSet::new(),
    };
    let pace = &mut Pace::new(budget, stop);
    asked.run(
        at,
        &BTreeSet::from([POLES[0]]),
        &BTreeSet::from([POLES[1]]),
        pace,
    )
}

/// A path of `n` among `2n` edges costs a fixed number of steps an edge, at `n` and at `2n`.
#[test]
fn a_run_of_many_edges_is_paid_by_the_edge() {
    let used = [1000, 2000].map(|n| {
        let mut budget = Budget::unlimited();
        let got = ask(&BTreeSet::new(), &meridians(n), &mut budget, &Stop::new()).unwrap();
        assert_eq!(got, Some(ids(0..n)));
        budget.used()
    });
    // the look at none first takes 1; then 2n edges laid out, 2n vertices come to, the edges seen
    // from each of those but the last, n back
    assert_eq!(used, [8999, 17999]);
}

/// The preferred edges join the poles: taken, though another run is as short and comes first.
/// They fall one edge short of it: the run is found among them all.
#[test]
fn the_preferred_run_is_taken_and_a_miss_goes_on_to_the_rest() {
    let n = 40;
    let ends = meridians(n);
    for (first, want) in [
        (ids(n..2 * n), ids(n..2 * n)),
        (ids(n..2 * n - 1), ids(0..n)),
    ] {
        let mut budget = Budget::unlimited();
        let got = ask(&first, &ends, &mut budget, &Stop::new()).unwrap();
        assert_eq!(got, Some(want));
    }
    // no run at all
    let apart = vec![[POLES[0], v(2)], [v(3), POLES[1]]];
    let got = ask(&ids(0..1), &apart, &mut Budget::unlimited(), &Stop::new());
    assert_eq!(got.unwrap(), None);
}

/// Every grant short of the whole ends the search at what it paid for.
#[test]
fn a_short_grant_ends_the_search() {
    let n = 12;
    let (ends, first) = (meridians(n), ids(n..2 * n - 1));
    let mut budget = Budget::unlimited();
    ask(&first, &ends, &mut budget, &Stop::new()).unwrap();
    let whole = budget.used();
    for limit in 0..whole {
        let e = ask(&first, &ends, &mut Budget::new(limit), &Stop::new()).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit} of {whole}");
    }
    ask(&first, &ends, &mut Budget::new(whole), &Stop::new()).unwrap();
}

/// A stop that comes while the edges are laid out ends that within one block; one that comes
/// later ends the search, a fan of edges at one vertex too, within one block of steps.
#[test]
fn a_late_stop_ends_the_search_within_a_block() {
    let n = 5000;
    let fan: Ends = (0..n).map(|k| [POLES[0], v(2 + k)]).collect();
    for (ends, at) in [(meridians(n), 100), (meridians(n), 2 * n), (fan.clone(), n)] {
        let (stop, seen) = (Stop::new(), AtomicUsize::new(0));
        let mut budget = Budget::unlimited();
        let end = |e: EdgeId| {
            if seen.fetch_add(1, Relaxed) + 1 == at {
                stop.set();
            }
            ends.get(e.index()).copied()
        };
        let all = ids(0..ends.len());
        let goals = BTreeSet::from([POLES[1]]);
        let pace = &mut Pace::new(&mut budget, &stop);
        let got = run(
            &all,
            &BTreeSet::new(),
            end,
            &BTreeSet::from([POLES[0]]),
            &goals,
            pace,
        );
        assert_eq!(got.unwrap_err().kind(), ErrorKind::Cancelled);
        assert_eq!(seen.load(Relaxed), if at == 100 { 1024 } else { at });
        assert_eq!(budget.used(), (at as u64).next_multiple_of(1024));
    }
}

/// Two faces of `n` uses each, of the same edges, the first of them a pole's: the uses read, and
/// what was asked for them. `at`: the use that sets the stop.
fn read(n: usize, limit: u64, at: usize) -> (Result<Group, BooleanError>, usize, u64) {
    let (stop, seen, mut budget) = (Stop::new(), AtomicUsize::new(0), Budget::new(limit));
    let faces = [0, 1].map(FaceId::from_raw);
    let uses = |_| {
        Some(ids(0..n).into_iter().inspect(|_| {
            if seen.fetch_add(1, Relaxed) + 1 == at {
                stop.set();
            }
        }))
    };
    let pole = |e: EdgeId| (e.index() == 0).then_some(POLES[0]);
    let got = Group::of(&faces, uses, pole, &mut Pace::new(&mut budget, &stop));
    (got, seen.load(Relaxed), budget.used())
}

/// The list of a group's uses is paid before it is made: a grant buys no use past it, and a stop
/// that comes while it is read ends it within one block.
#[test]
fn the_groups_uses_are_paid_before_they_are_read() {
    for n in [1000, 2000] {
        let (got, seen, used) = read(n, u64::MAX, 0);
        let group = got.unwrap();
        assert!(group.closes());
        assert_eq!(*group.inside(), ids(1..n));
        assert_eq!((seen, used), (2 * n, (3 * n as u64 + 4) / 64));
    }
    // 304 looks
    for limit in 0..4 {
        let (got, seen, _) = read(100, limit, 0);
        assert_eq!(got.err().unwrap().kind(), ErrorKind::Exhausted, "{limit}");
        assert!((seen as u64) < 64 * (limit + 1), "{seen} read on {limit}");
    }
    assert!(read(100, 4, 0).0.is_ok());
    let (got, seen, used) = read(5000, u64::MAX, 3000);
    assert_eq!(got.err().unwrap().kind(), ErrorKind::Cancelled);
    assert_eq!((seen, used), (3007, 47));
}

/// A seam that is there is kept as far as it goes, though another way is shorter, and left where it
/// does not lead to a goal.
#[test]
fn a_run_keeps_to_the_seam_that_is_there() {
    let n = 6;
    let mut ends = meridians(n);
    // straight from pole to pole, and an edge hanging at the first
    ends.extend([POLES, [POLES[0], v(90)]]);
    let all = ids(0..ends.len());
    let ask = |own: &BTreeSet<EdgeId>| {
        let mut budget = Budget::unlimited();
        let (stop, goals) = (Stop::new(), BTreeSet::from([POLES[1]]));
        let at = |e: EdgeId| ends.get(e.index()).copied();
        run(
            &all,
            own,
            at,
            &BTreeSet::from([POLES[0]]),
            &goals,
            &mut Pace::new(&mut budget, &stop),
        )
        .unwrap()
    };
    assert_eq!(ask(&BTreeSet::new()), Some(ids(12..13)));
    assert_eq!(ask(&ids(n..2 * n)), Some(ids(n..2 * n)));
    assert_eq!(ask(&ids(n..2 * n - 1)), Some(ids(12..13)));
    assert_eq!(ask(&ids(13..14)), Some(ids(12..13)));
}

/// A boundary is one simple loop: not two apart, not two that touch at a vertex. One edge that
/// closes on itself is a loop too.
#[test]
fn two_loops_that_touch_are_not_one() {
    let ring = |at: &[usize]| -> Vec<[usize; 2]> {
        (0..at.len())
            .map(|i| [at[i], at[(i + 1) % at.len()]])
            .collect()
    };
    for (edges, one) in [
        (ring(&[2, 3, 4]), true),
        (ring(&[2]), true),
        (ring(&[2, 3]), true),
        ([ring(&[2, 3, 4]), ring(&[5, 6, 7])].concat(), false),
        ([ring(&[2, 3, 4]), ring(&[4, 5, 6])].concat(), false),
        (vec![], false),
    ] {
        let mut rim: BTreeMap<VertexId, Vec<VertexId>> = BTreeMap::new();
        for &[a, b] in &edges {
            rim.entry(v(a)).or_default().push(v(b));
            rim.entry(v(b)).or_default().push(v(a));
        }
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let got = lone_loop(&rim, &mut Pace::new(&mut budget, &stop)).unwrap();
        assert_eq!(got, one.then(|| rim.keys().copied().collect()), "{edges:?}");
    }
}
