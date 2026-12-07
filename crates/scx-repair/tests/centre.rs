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
use scx_brep::{Brep, Document, EdgeShape, VertexId};
use scx_check::{Finding, Scope};
use scx_curve::{Curve, Line};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::Vec3;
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

/// The block with its first vertex wide (3 limits) and its first edge, which starts there,
/// translated `delta` along a direction square to it, as far from the vertex as from the
/// other end, and given the accuracy `2 delta` that covers it: a section `delta` off one
/// face of the edge (the other face it bounds is parallel to the shift) and off the vertex.
fn edge_off(delta: f64) -> (Brep, VertexId) {
    let (_, limit) = limit();
    let b = plain();
    let v = b.vertices().next().unwrap();
    let (id, e) = (v.id(), v.edges().next().unwrap().id());
    let mut d = generate(Kind::Block, 0, 1).unwrap().draft;
    d.vertex_mut(id).unwrap().accuracy = recorded(3.0 * limit);
    let g = d.edge_mut(e).unwrap();
    if let EdgeShape::Curve {
        curve: Curve::Line(l),
        interval,
    } = g.shape.clone()
    {
        let dir = l.direction();
        let side = if dir.x.abs() < 0.5 { Vec3::X } else { Vec3::Y };
        let shift = side * delta;
        g.shape = EdgeShape::Curve {
            curve: Curve::Line(Line::new(l.origin() + shift, dir).unwrap()),
            interval,
        };
    } else {
        panic!("the block's edge is not a line");
    }
    g.accuracy = recorded(2.0 * delta);
    (finish(d), id)
}

/// Row `PF800`, the centring writer: a vertex wide on a body whose first edge stands 1e-6 to
/// 9e-6 off its ends (inside the resolution) is put back on the corner with the accuracy
/// that covers it, which is the zone: the body is then clean, as the pin's check finds it,
/// and its volume, the unit block's, is the same where it stands and moved 10 mm.
#[test]
fn a_wide_vertex_whose_edge_stands_a_hair_off_is_centred_and_covers_it() {
    let (zone, _) = limit();
    let corner = plain().vertices().next().unwrap().point();
    for delta in [1e-6, 5e-6, 9e-6] {
        let (b, v) = edge_off(delta);
        let done = run(&b, &Stop::new(), |b, cx| {
            centre_wide_vertices(b, OnItemFailure::Stop, cx)
        })
        .unwrap_or_else(|e| panic!("{delta}: {e:?}"));
        let after = done.body.vertex(v).unwrap();
        assert!(
            after.point().distance(corner) <= delta,
            "{delta}: {:?}",
            after.point()
        );
        let acc = after.accuracy().unwrap().acc.length().mm();
        // the largest of twice the gap (delta: the ends spread delta, the centre is half of it
        // from each), the spread (delta), the edge's reach (2 delta) and the zone
        let want = zone.max(2.0 * delta);
        assert!((acc - want).abs() <= 1e-15, "{delta}: {acc} against {want}");
        assert!(
            check(&done.body).is_clean(),
            "{delta}: {:?}",
            check(&done.body)
        );
        let volume = |b: &Brep| {
            scx_mass::volume(
                b,
                scx_mass::RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut scx_num::budget::Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        };
        let doc = Document::with_resolution(done.body.resolution());
        let mut m = done.body.edit();
        m.transform(
            &scx_num::math::Affine::translation(Vec3::new(10.0, 10.0, 10.0)),
            &doc,
        )
        .unwrap();
        let there = m.finish(&doc).unwrap().0;
        assert!(
            (volume(&there) - 1.0).abs() <= 1e-9 && (volume(&done.body) - 1.0).abs() <= 1e-9,
            "{delta}: {} and {}",
            volume(&done.body),
            volume(&there)
        );
    }
}
