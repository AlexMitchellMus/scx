// Written for solidcorex. Apache-2.0.
//! What the readings of a request cost (row `PF12569`), also where they find nothing to do.

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::frame::Frame;
use scx_testkit::bodies::made;

use super::*;

/// A block of 10.
fn block() -> Brep {
    let side = Length::from_mm(10.0);
    let made = made::block(&Frame::WORLD, [side; 3], &Document::default());
    made.unwrap().body
}

fn chamfer(edges: Vec<EdgeId>) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Chamfer(crate::Chamfer::Equal(Length::from_mm(1.0))),
        section: Section::Chord,
    }
}

/// Chamfers of a block's edges have no passes. That is said on what the reading costs and on no less, and
/// not once the stop is set.
#[test]
fn chamfers_with_no_passes_pay_for_the_reading() {
    let body = block();
    let all: Vec<EdgeId> = body.edges().map(scx_brep::Edge::id).collect();
    let doc = Document::default();
    let mut costs = Vec::new();
    for asks in [
        vec![chamfer(all.clone())],
        vec![chamfer(all.repeat(1000))],
        all.iter().map(|&e| chamfer(vec![e])).collect(),
    ] {
        let on = |grant| {
            let mut plain = PlainCx::with_budget(grant);
            let got = passes(&body, &asks, &mut plain.cx(&doc));
            (got, plain.charged())
        };
        let (got, cost) = on(u64::MAX);
        assert!(got.unwrap().is_none());
        let named = asks.iter().map(|a| a.edges.len()).sum::<usize>() as u64;
        assert!(cost >= named, "{cost} for {named}");
        assert!(on(cost).0.unwrap().is_none());
        for grant in [0, 1, cost / 2, cost - 1] {
            assert!(matches!(on(grant).0, Err(InsertError::Exhausted(_))));
        }
        let stop = Stop::new();
        stop.set();
        let mut plain = PlainCx::new();
        let stopped = passes(&body, &asks, &mut plain.cx_stopping(&doc, &stop));
        assert!(matches!(stopped, Err(InsertError::Stopped)));
        costs.push(cost);
    }
    // a thousand times the names, no more than a thousand times the cost
    assert!(costs[1] < 1000 * costs[0], "{costs:?}");
}
