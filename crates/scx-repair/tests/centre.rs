// Written for solidcorex. Apache-2.0.
//! Centring wide vertices (PT30; the pin's `wide_vertices.rs` tests, research 88), on the
//! unit block of seed 0. The truths are constructions: a block vertex moved off its corner
//! with a reach that covers the move has its edges' ends still at the corner, so centring
//! puts it back on the corner exactly, with the zone for its accuracy; scx-check then finds
//! the body clean where it found the vertex wide.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, VertexId};
use scx_check::{Finding, Scope};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::units::{Accuracy, Length};
use scx_repair::{
    CentreCause, OnItemFailure, RepairCause, RepairError, Step, centre_wide_vertices, repair,
};
use scx_testkit::bodies::{Kind, generate};

fn recorded(mm: f64) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    }))
}

fn finish(d: scx_brep::Draft) -> Brep {
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn plain() -> Brep {
    finish(generate(Kind::Block, 0, 1).unwrap().draft)
}

/// The zone and the ratio limit of the block's resolution.
fn limit() -> (f64, f64) {
    let zone = plain().resolution().zone().mm();
    (zone, 1000.0 * zone)
}

/// The block with its first vertex moved `off` along x and given accuracy `acc`, and with
/// `edge_acc` on the vertex's first edge where given; the vertex.
fn moved(off: f64, acc: f64, edge_acc: Option<f64>) -> (Brep, VertexId) {
    let b = plain();
    let v = b.vertices().next().unwrap();
    let (id, e) = (v.id(), v.edges().next().unwrap().id());
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    let r = d.vertex_mut(id).unwrap();
    r.point.x += off;
    r.accuracy = recorded(acc);
    if let Some(a) = edge_acc {
        d.edge_mut(e).unwrap().accuracy = recorded(a);
    }
    (finish(d), id)
}

fn run<T>(b: &Brep, stop: &Stop, f: impl FnOnce(&Brep, &mut Cx<'_>) -> T) -> T {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    f(b, &mut cx)
}

fn check(b: &Brep) -> scx_check::Findings {
    run(b, &Stop::new(), |b, cx| {
        scx_check::check(b, cx, Scope::Full)
    })
    .unwrap()
}

/// The pin's `a_wide_vertex_is_centred_on_its_edges_ends` and `the_limit_itself_is_outside`
/// (a vertex at the limit is moved): back on its corner, at the zone, and clean.
#[test]
fn a_wide_vertex_is_centred_on_its_edges_ends() {
    let (zone, limit) = limit();
    let corner = plain().vertices().next().unwrap().point();
    for (off, acc) in [(0.5 * limit, limit), (2.5 * limit, 3.0 * limit)] {
        let (b, v) = moved(off, acc, None);
        let before = check(&b);
        assert_eq!(
            acc > 2.0 * limit,
            before
                .list
                .iter()
                .any(|f| matches!(f, Finding::WideVertex { .. })),
            "{acc}"
        );
        let done = run(&b, &Stop::new(), |b, cx| {
            centre_wide_vertices(b, OnItemFailure::Stop, cx)
        })
        .unwrap();
        assert!(done.report.skipped.is_empty());
        let after = done.body.vertex(v).unwrap();
        assert_eq!(after.point(), corner, "{acc}");
        assert_eq!(after.accuracy().unwrap().acc.length().mm(), zone);
        assert!(check(&done.body).is_clean(), "{acc}");
    }
}

/// The pin's `a_vertex_whose_move_does_not_fit_is_left_as_it_was`: an edge at the vertex
/// as wide as the limit makes the move need the limit. `Skip` leaves the vertex as it was
/// and reports it; `Stop` refuses with the cause; `Collect` lists it.
#[test]
fn a_vertex_whose_move_does_not_fit_is_left_as_it_was() {
    let (_, limit) = limit();
    let (b, v) = moved(0.5 * limit, 1.5 * limit, Some(limit));
    let done = run(&b, &Stop::new(), |b, cx| {
        centre_wide_vertices(b, OnItemFailure::Skip, cx)
    })
    .unwrap();
    assert_eq!(
        done.body.vertex(v).unwrap().point(),
        b.vertex(v).unwrap().point()
    );
    let [s] = &done.report.skipped[..] else {
        panic!("{:?}", done.report.skipped);
    };
    let CentreCause::Limit {
        vertex,
        need,
        limit: l,
    } = &s.cause
    else {
        panic!("{:?}", s.cause);
    };
    assert_eq!((*vertex, need.mm(), l.mm()), (v, limit, limit));
    let e = run(&b, &Stop::new(), |b, cx| {
        centre_wide_vertices(b, OnItemFailure::Stop, cx)
    })
    .unwrap_err();
    assert!(matches!(
        e,
        RepairError::Cause(RepairCause::Centre(CentreCause::Limit { .. }))
    ));
    let e = run(&b, &Stop::new(), |b, cx| {
        centre_wide_vertices(b, OnItemFailure::Collect, cx)
    })
    .unwrap_err();
    assert!(matches!(e, RepairError::Items(ref v) if v.len() == 1));
}

/// The pin's `a_body_inside_the_limit_is_unchanged`: a vertex under the limit, moved or
/// not, is not an item; as a repair step that is nothing to repair.
#[test]
fn a_body_inside_the_limit_is_unchanged() {
    let (_, limit) = limit();
    for b in [plain(), moved(0.4 * limit, 0.9 * limit, None).0] {
        let done = run(&b, &Stop::new(), |b, cx| {
            centre_wide_vertices(b, OnItemFailure::Stop, cx)
        })
        .unwrap();
        assert!(done.changes.is_empty() && done.report.skipped.is_empty());
        assert_eq!(
            done.body.vertices().map(|v| v.point()).collect::<Vec<_>>(),
            b.vertices().map(|v| v.point()).collect::<Vec<_>>()
        );
        let e = run(&b, &Stop::new(), |b, cx| {
            repair(b, &[Step::Centre], OnItemFailure::Skip, cx)
        })
        .unwrap_err();
        assert_eq!(e, RepairError::Cause(RepairCause::NothingToRepair));
    }
    let (b, v) = moved(0.5 * limit, limit, None);
    let done = run(&b, &Stop::new(), |b, cx| {
        repair(b, &[Step::Centre], OnItemFailure::Skip, cx)
    })
    .unwrap();
    assert_eq!(
        done.body.vertex(v).unwrap().point(),
        plain().vertex(v).unwrap().point()
    );
}

/// The pin's `a_cancelled_pass_returns_cancelled_and_puts_everything_back`: the input is
/// never written, so a set stop is `Cancelled` and the body is as it was.
#[test]
fn a_cancelled_pass_returns_cancelled() {
    let (_, limit) = limit();
    let (b, _) = moved(0.5 * limit, limit, None);
    let stop = Stop::new();
    stop.set();
    let e = run(&b, &stop, |b, cx| {
        centre_wide_vertices(b, OnItemFailure::Stop, cx)
    })
    .unwrap_err();
    assert_eq!(e, RepairError::Cancelled);
}
