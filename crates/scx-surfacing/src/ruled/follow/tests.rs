// Written for solidcorex. Apache-2.0.
//! The work before the first ruling is read: paid for, and ended by a short grant or a stop.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_num::budget::{Budget, Stop};
use scx_nurbs::{KnotVector, NurbsCurve};

use super::super::clear::{Asked, clear};
use super::super::{StripError, without_smooth_joints};
use super::knots_for;

/// A grant of all there is less this much or less sets the stop on the way ([`late`]).
const LATE: u64 = 1 << 32;

/// Asked by [`super::pay`] before each payment: a grant of `u64::MAX - n` sets the stop once `n` is
/// charged.
pub(super) fn late(budget: &Budget, stop: &Stop) {
    let at = u64::MAX - budget.limit();
    if (1..LATE).contains(&at) && budget.used() >= at {
        stop.set();
    }
}

/// A gently bent cubic of `count` spans, smooth at every knot or, `jointed`, with each knot taken
/// three times; moved up by `up`.
fn dense(count: u32, jointed: bool, up: f64) -> NurbsCurve<3> {
    let copies = if jointed { 3 } else { 1 };
    let mut knots = vec![0.0; 4];
    knots.extend((1..count).flat_map(|k| std::iter::repeat_n(f64::from(k), copies)));
    knots.extend([f64::from(count); 4]);
    let points = knots
        .windows(5)
        .map(|w| {
            let t = (w[1] + w[2] + w[3]) / 3.0;
            [t, 0.001 * t * t + up, 0.0]
        })
        .collect();
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap()
}

type Did = Result<bool, StripError>;

/// What `run` charges with no limit. Every grant short of that ends it, and so does every stop set
/// on the way, no more than `most`, its largest payment, after it.
fn ends_where_told(most: u64, run: &dyn Fn(&mut Budget, &Stop) -> Did) -> u64 {
    let mut whole = Budget::unlimited();
    run(&mut whole, &Stop::new()).unwrap();
    let used = whole.used();
    for part in 1..40 {
        let at = used * part / 40;
        let mut short = Budget::new(at);
        let e = run(&mut short, &Stop::new()).unwrap_err();
        assert_eq!(e.kind(), scx_num::error::ErrorKind::Exhausted, "{at}: {e}");
        let mut open = Budget::new(u64::MAX - at);
        let e = run(&mut open, &Stop::new());
        if let Err(e) = e {
            assert_eq!(e.kind(), scx_num::error::ErrorKind::Cancelled, "{at}: {e}");
        }
        assert!(open.used() <= at + most, "{at}: {}", open.used());
    }
    used
}

/// A list of handles of a length no round has, for an edge of 4000 knots: the edge's knots are read
/// once and not for each round.
#[test]
fn a_list_no_round_has_costs_one_reading_of_the_knots() {
    let c = dense(4000, false, 0.0);
    let used = ends_where_told(c.knots().len() as u64 / 16 + 1, &|budget, stop| {
        Ok(knots_for(&c, &c, 5, budget, stop)?.is_some())
    });
    assert!(used <= c.knots().len() as u64 / 16 + 1, "{used}");
    // one that a round has is made, a payment a knot
    let two = c.points().len() + 4000;
    let made = knots_for(&c, &c, two, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(made.unwrap().points().len(), two);
}

/// The joints of a dense edge are taken out a payment each, and asking whether a dense strip lies on
/// itself is paid before its pieces are cut and copied.
#[test]
fn preparation_of_a_dense_strip_ends_where_told() {
    let c = dense(300, true, 0.0);
    let each = 1 + c.points().len() as u64 / 64;
    ends_where_told(each, &|budget, stop| {
        Ok(without_smooth_joints(&c, 1e-9, budget, stop)?
            .points()
            .len()
            < c.points().len())
    });
    let (base, top) = (dense(300, false, 0.0), dense(300, false, 1.0));
    let asked = Asked {
        base: &base,
        top: &top,
        place: 0,
        along: None,
        given: true,
        plain: false,
        zone: 1e-5,
    };
    // what two of its curves' meetings take, which poll the stop themselves but do not set it here
    ends_where_told(400, &|budget, stop| clear(&asked, budget, stop));
}
