// Written for solidcorex. Apache-2.0.
//! The work of a rim's bends (row `PF11513`): paid for and stopped wherever it stands, whatever comes of it.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::collections::BTreeMap;
use std::f64::consts::TAU;
use std::sync::Mutex;

use scx_brep::op::PlainCx;
use scx_make::{Span, extrude_joined};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2 as P2;
use scx_planar::{Region, Segment};

use super::*;

/// The stops (by address) set at a payment here, and how many payments go first.
static STOPS: Mutex<BTreeMap<usize, usize>> = Mutex::new(BTreeMap::new());

fn key(stop: &Stop) -> usize {
    core::ptr::from_ref(stop).addr()
}

pub(super) fn sets_the_stop(stop: &Stop) {
    let mut at = STOPS.lock().unwrap();
    if let Some(left) = at.get_mut(&key(stop)) {
        if *left == 0 {
            stop.set();
            at.remove(&key(stop));
        } else {
            *left -= 1;
        }
    }
}

/// `f` under `limit` units, the stop set at its payment after `stop_after` others; with the units it paid.
fn under<T>(
    limit: u64,
    stop_after: Option<usize>,
    f: impl FnOnce(&mut Budget, &Stop) -> T,
) -> (T, u64) {
    let (mut budget, stop) = (Budget::new(limit), Stop::new());
    if let Some(k) = stop_after {
        STOPS.lock().unwrap().insert(key(&stop), k);
    }
    let got = f(&mut budget, &stop);
    STOPS.lock().unwrap().remove(&key(&stop));
    (got, budget.used())
}

/// That `f`, which gives `Ok` for some units, ends by the budget with any fewer and by a stop at any payment.
/// Those units.
fn halts<T>(f: &dyn Fn(&mut Budget, &Stop) -> Result<T, Halt>) -> u64 {
    let (whole, used) = under(u64::MAX, None, f);
    assert!(whole.is_ok());
    assert!(under(used, None, f).0.is_ok());
    for limit in [0, 1, used / 3, used / 2, used - 1] {
        let (got, _) = under(limit, None, f);
        assert!(matches!(got, Err(Halt::Exhausted(_))), "{limit} of {used}");
    }
    let mut first = usize::MAX;
    for after in [0, 1, 20, 100, 400] {
        let (got, spent) = under(u64::MAX, Some(after), f);
        if got.is_ok() {
            // fewer payments than that
            first = first.min(after);
            continue;
        }
        assert!(matches!(got, Err(Halt::Stopped)), "{after}");
        assert!(spent <= used, "{after}: {spent} of {used}");
    }
    assert!(first > 20, "no late stop");
    used
}

fn extruded(outline: Vec<Segment>, joins: &[Vec<bool>], height: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(height));
    let cx = &mut PlainCx::new();
    extrude_joined(&region, joins, &Frame::WORLD, span, &mut cx.cx(&doc))
        .unwrap()
        .body
}

/// The rim at the top, `height` up, rounded `r`.
fn top(body: &Brep, height: f64, r: f64) -> Vec<BlendAsk> {
    let edges = (body.edges())
        .filter(|e| {
            let ends = [e.start(), e.end()].map(|v| v.point().z);
            ends.iter().all(|z| (z - height).abs() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .collect();
    vec![BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }]
}

/// A disc of radius about 20 in `n` splines, each smooth to the next.
fn disc(n: u32) -> Brep {
    let step = TAU / f64::from(n);
    let at = |a: f64, r: f64| P2::new(r * fmath::cos(a), r * fmath::sin(a));
    let outline = (0..n)
        .map(|k| {
            let a = step * f64::from(k);
            let b = if k + 1 == n { 0.0 } else { a + step };
            // the cubic nearest the arc: its handles along the tangents
            let (start, end, reach) = (
                at(a, 20.0),
                at(b, 20.0),
                4.0 / 3.0 * fmath::tan(0.25 * step),
            );
            Segment::Cubic {
                start,
                c1: P2::new(start.x - reach * start.y, start.y + reach * start.x),
                c2: P2::new(end.x + reach * end.y, end.y - reach * end.x),
                end,
            }
        })
        .collect();
    extruded(outline, &[], 30.0)
}

/// The lobe of the case lab, its one bend beside a sharp notch on either side and one at its middle.
fn lobe() -> Brep {
    let whole = [
        [0.0, 0.0],
        [0.0, -10.0],
        [30.0, 30.0],
        [-10.0, 0.0],
        [0.0, 0.0],
    ];
    let halves = |c: &[[f64; 2]]| {
        let mut row = c.to_vec();
        let (mut before, mut after) = (vec![row[0]], vec![row[row.len() - 1]]);
        while row.len() > 1 {
            row = (row.windows(2))
                .map(|w| [0.5 * (w[0][0] + w[1][0]), 0.5 * (w[0][1] + w[1][1])])
                .collect();
            before.push(row[0]);
            after.push(row[row.len() - 1]);
        }
        after.reverse();
        [before, after]
    };
    let quarters = (halves(&whole).iter().flat_map(|h| halves(h.as_slice())))
        .map(|c| {
            let at: Vec<P2> = c.iter().map(|q| P2::new(q[0], q[1])).collect();
            Segment::bezier(&at).unwrap()
        })
        .collect();
    extruded(quarters, &[vec![false, true, false, true]], 10.0)
}

/// A rim of many splines that bend nowhere so tightly: read a little and left, or, where the round is over half
/// the bend's radius, read whole. Both are paid for a piece at a time, and end where they stand.
#[test]
fn an_easy_dense_rim_is_paid_for_and_stopped() {
    for (r, least) in [(3.0, 4), (12.0, 256)] {
        let mut works = Vec::new();
        for n in [32, 64, 128] {
            let body = disc(n);
            let asks = top(&body, 30.0, r);
            assert_eq!(asks[0].edges.len(), n as usize);
            let used = halts(&|budget, stop| {
                let got = found(&body, &asks, budget, stop)?;
                assert!(got.bends.is_empty() && got.short.is_empty());
                Ok(())
            });
            assert!(used >= least * u64::from(n), "{n} at {r}: {used}");
            works.push(used);
        }
        for w in works.windows(2) {
            assert!(w[1] < 5 * w[0] / 2, "{r}: {works:?}");
        }
    }
}

/// The search of the largest size for a refusal, on one that has none, ends by the caller's budget and stop as by
/// its own.
#[test]
fn a_failed_search_of_a_size_is_paid_for_and_stopped() {
    let body = lobe();
    let asks = top(&body, 10.0, 1.5);
    let got = found(&body, &asks, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let [short] = got.short.as_slice() else {
        panic!("{got:?}")
    };
    assert!(got.bends.is_empty());
    let used = halts(&|budget, stop| {
        let (below, limit) = short.below(&body, budget, stop)?.unwrap();
        assert!((below - 1.3833).abs() < 1e-4, "{below}");
        assert_eq!(limit, BendLimit::Room);
        Ok(())
    });
    assert!(used > 1000, "{used}");
}

/// The bends, the cuts and each face beside a bend, of one fit or on a wall in two pieces.
#[test]
fn a_bend_s_corner_is_paid_for_and_stopped() {
    let body = lobe();
    let asks = top(&body, 10.0, 1.2);
    let proofs = Proofs::Sample;
    let doc = Document::default();
    halts(&|budget, stop| {
        let cut = cut(&body, &asks, proofs, doc, budget, stop)?.unwrap();
        assert!(cut.unsettled.is_none());
        Ok(())
    });
    let mut whole = Budget::unlimited();
    let stop = Stop::new();
    let cut = cut(&body, &asks, proofs, doc, &mut whole, &stop).unwrap();
    let cut = cut.unwrap();
    let bends = bends(&cut.body, &cut.asks, proofs, &mut whole, &stop).unwrap();
    assert_eq!(bends.bends.len(), 3);
    let mut pieces = Vec::new();
    for b in bends.bends {
        let near = 0.01 * body.resolution().approx().mm();
        for i in 0..2 {
            let used = halts(&|budget, stop| {
                let side = settled(b.side(i, near, &mut Work { budget, stop }))?;
                assert!(side.is_some());
                Ok(())
            });
            assert!(used > 1000, "{used}");
        }
        let tol = cut.body.resolution().approx().mm();
        let made = b.bridge(&cut.body, tol, &mut whole, &stop).unwrap();
        pieces.push(made.unwrap().edges.len());
    }
    // the far bend's rim is in two
    assert!(pieces.contains(&2), "{pieces:?}");
}

/// The contacts are looked for once more on the cut rim: a rim that was not cut there is told by its first contact.
#[test]
fn a_contact_not_at_its_cut_is_told() {
    let body = lobe();
    let asks = top(&body, 10.0, 1.2);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let work = &mut Work {
        budget: &mut budget,
        stop: &stop,
    };
    let got = bends(&body, &asks, Proofs::Sample, work.budget, work.stop).unwrap();
    assert_eq!(uncut(&body, &got.bends, work).unwrap().len(), 6);
    let doc = Document::default();
    let cut = cut_at(&body, &asks, &got.bends, doc, work).unwrap();
    // read on the cut rim, a round a little larger has its contacts past the cuts
    let larger = top(&cut.body, 10.0, 1.21);
    let again = bends(&cut.body, &larger, Proofs::Sample, work.budget, work.stop).unwrap();
    let left = uncut(&cut.body, &again.bends, work).unwrap();
    assert_eq!(left.len(), 6);
    assert!((left[0].big - 1.21).abs() < 1e-12);
}
