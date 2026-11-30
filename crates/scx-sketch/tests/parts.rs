// Written for solidcorex. Apache-2.0.
//! The solver's component contract (04, SK-arch; research 79 §35.7): independent parts are
//! public, solve alone and merge to the whole solve bit for bit in any order; budget is
//! charged per part; ids survive edits that add to a system.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_num::budget::{Budget, Stop};
use scx_num::units::Resolution;
use scx_sketch::{
    Constraint, Construction, Part, PointVar, Prepare, SolveError, Solved, System, solve_part,
    solve_with,
};

fn bits(x: &[f64]) -> Vec<u64> {
    x.iter().map(|v| v.to_bits()).collect()
}

/// Three independent parts and one constraint on fixed points only:
/// a triangle built on a fixed point (constructed), a free triangle (left to LM: nothing
/// pins it), and a free segment of length 2 (LM).
fn sketch() -> System {
    let mut s = System::new();
    let a = s.fixed_point();
    let [b, c] = [s.point(), s.point()];
    let [p, q, r] = [s.point(), s.point(), s.point()];
    let [u, v] = [s.point(), s.point()];
    let f = s.fixed_point();
    let d = |a: PointVar, b: PointVar, distance: f64| Constraint::Distance { a, b, distance };
    for k in [
        d(p, q, 3.0),
        Constraint::HorizontalDistance {
            a,
            b,
            distance: 6.0,
        },
        d(u, v, 2.0),
        Constraint::Horizontal { a, b },
        d(q, r, 4.0),
        d(a, c, 5.0),
        d(a, f, 1.0),
        d(r, p, 5.0),
        d(b, c, 5.0),
    ] {
        s.add(k).unwrap();
    }
    s
}

fn start() -> Vec<f64> {
    vec![
        0.0, 0.0, // a (fixed)
        5.5, 0.3, // b
        2.8, 3.7, // c
        10.0, 0.0, // p
        13.2, 0.4, // q
        12.9, 4.1, // r
        -3.0, 1.0, // u
        -1.5, 1.6, // v
        1.0, 0.0, // f (fixed)
    ]
}

fn whole(s: &System, x0: &[f64], prepare: Prepare, budget: &mut Budget) -> Solved {
    solve_with(s, x0, Resolution::DEFAULT, prepare, budget, &Stop::new()).unwrap()
}

fn one(s: &System, part: &Part, x0: &[f64], prepare: Prepare, budget: &mut Budget) -> Solved {
    solve_part(
        s,
        part,
        x0,
        Resolution::DEFAULT,
        prepare,
        budget,
        &Stop::new(),
    )
    .unwrap()
}

#[test]
fn the_parts_are_the_independent_components_in_first_constraint_order() {
    let s = sketch();
    let parts = s.parts();
    let ids = |p: &Part| {
        p.constraints()
            .iter()
            .map(|c| c.index())
            .collect::<Vec<_>>()
    };
    let vars = |p: &Part| p.vars().iter().map(|v| v.index()).collect::<Vec<_>>();
    assert_eq!(parts.len(), 3);
    assert_eq!(ids(&parts[0]), [0, 4, 7]);
    assert_eq!(vars(&parts[0]), [6, 7, 8, 9, 10, 11]);
    assert_eq!(ids(&parts[1]), [1, 3, 5, 8]);
    assert_eq!(vars(&parts[1]), [2, 3, 4, 5]);
    assert_eq!(ids(&parts[2]), [2]);
    assert_eq!(vars(&parts[2]), [12, 13, 14, 15]);
}

#[test]
fn parts_solved_alone_in_any_order_merge_to_the_whole_solve_bit_for_bit() {
    let s = sketch();
    let x0 = start();
    let parts = s.parts();
    for prepare in [Prepare::Construct, Prepare::AsGiven] {
        let all = whole(&s, &x0, prepare, &mut Budget::unlimited());
        for order in [[0, 1, 2], [2, 1, 0], [1, 2, 0]] {
            let mut merged = x0.clone();
            let mut solved: Vec<Option<Solved>> = vec![None; parts.len()];
            for &k in &order {
                let one = one(&s, &parts[k], &x0, prepare, &mut Budget::unlimited());
                // Nothing outside the part moves.
                for (i, (v, w)) in one.values.iter().zip(&x0).enumerate() {
                    if !parts[k].vars().iter().any(|p| p.index() == i) {
                        assert_eq!(v.to_bits(), w.to_bits());
                    }
                }
                for v in parts[k].vars() {
                    merged[v.index()] = one.values[v.index()];
                }
                solved[k] = Some(one);
            }
            assert_eq!(bits(&merged), bits(&all.values), "{prepare:?} {order:?}");
            // In part order, the parts' components and construction add up to the whole's.
            let solved: Vec<Solved> = solved.into_iter().map(Option::unwrap).collect();
            let components: Vec<_> = solved.iter().flat_map(|p| p.components.clone()).collect();
            assert_eq!(components, all.components);
            let sum = solved.iter().fold(Construction::default(), |t, p| {
                let c = p.construction;
                Construction {
                    placed: t.placed + c.placed,
                    eliminated: t.eliminated + c.eliminated,
                    unknowns: t.unknowns + c.unknowns,
                }
            });
            assert_eq!(sum, all.construction);
        }
    }
}

#[test]
fn the_budget_is_charged_per_part_whatever_the_order() {
    let s = sketch();
    let x0 = start();
    let parts = s.parts();
    let mut used = vec![0; parts.len()];
    for order in [[0, 1, 2], [2, 1, 0]] {
        let mut budget = Budget::unlimited();
        for &k in &order {
            let before = budget.used();
            one(&s, &parts[k], &x0, Prepare::AsGiven, &mut budget);
            let own = budget.used() - before;
            assert!(
                used[k] == 0 || used[k] == own,
                "part {k}: {own} vs {}",
                used[k]
            );
            used[k] = own;
        }
    }
    let mut budget = Budget::unlimited();
    whole(&s, &x0, Prepare::AsGiven, &mut budget);
    assert_eq!(budget.used(), used.iter().sum::<u64>());
    // A limit that covers every part but the last in component order fails on that part,
    // with every earlier part solved: the same verdict as solving the parts in order.
    let short = used[0] + used[1] + used[2] - 1;
    let err = solve_with(
        &s,
        &x0,
        Resolution::DEFAULT,
        Prepare::AsGiven,
        &mut Budget::new(short),
        &Stop::new(),
    )
    .unwrap_err();
    let SolveError::Exhausted { best, limit, .. } = err else {
        panic!("{err:?}")
    };
    assert_eq!(limit, short);
    let all = whole(&s, &x0, Prepare::AsGiven, &mut Budget::unlimited());
    for k in [0, 1] {
        for v in parts[k].vars() {
            assert_eq!(best[v.index()].to_bits(), all.values[v.index()].to_bits());
        }
    }
}

#[test]
fn adding_a_part_keeps_ids_and_the_old_parts_solution() {
    let mut s = sketch();
    let x0 = start();
    let before = whole(&s, &x0, Prepare::Construct, &mut Budget::unlimited());
    let old_parts = s.parts();
    let n = s.constraints().len();
    let [g, h] = [s.point(), s.point()];
    let id = s
        .add(Constraint::Distance {
            a: g,
            b: h,
            distance: 1.0,
        })
        .unwrap();
    assert_eq!(id.index(), n);
    assert_eq!((g.x.index(), h.y.index()), (x0.len(), x0.len() + 3));
    let mut x1 = x0.clone();
    x1.extend([20.0, 20.0, 20.5, 20.5]);
    let after = whole(&s, &x1, Prepare::Construct, &mut Budget::unlimited());
    assert_eq!(&s.parts()[..old_parts.len()], &old_parts[..]);
    assert_eq!(bits(&after.values[..x0.len()]), bits(&before.values));
}

#[test]
fn the_solver_types_are_plain_data() {
    fn shared<T: Send + Sync>() {}
    shared::<System>();
    shared::<Part>();
    shared::<Solved>();
    shared::<SolveError>();
    shared::<Construction>();
}
