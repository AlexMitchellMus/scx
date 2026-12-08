// Written for solidcorex. Apache-2.0.
//! Curve cusps (PF2083, the pin's `heal_curve_cusps` tests, research 88), on one-face planar
//! sheets whose first edge is a cubic NURBS curve. The truths are constructions:
//!
//! - **A compressed domain.** The pin's
//!   `heal_curve_cusps_reparameterizes_compressed_domain_curve_and_trim`: a quarter circle of
//!   radius `0.05` as a cubic over `[0, 8e-5]`. Its tolerance (a ten-thousandth of its
//!   control box over its parameter length) is above its radius, so test 14 fails though the
//!   curve is smooth. Spread over `[0, 1]` (its length is below 1) the tolerance is far
//!   below the radius: the heal reparametrizes the edge and its trim, the check passes on
//!   both, and no accuracy grew.
//! - **A hairpin.** A cubic Bezier `(0,0) (0.7,h) (0.3,h) (1,0)` on `[0, 1]`, its tip's
//!   radius below the tolerance. At `h = 200` spreading it over its length clears it; at
//!   `h = 2000` no edit of this slice (trim, reparametrize, split) does: the heal refuses
//!   it, `Skip` lists it and leaves the body as it was.
//! - **Nothing to heal** and **cancelled**: a smooth sheet is left unchanged; a set stop is
//!   `Cancelled`.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexId, VertexRecord,
};
use scx_check::{Finding, Findings};
use scx_curve::{Curve, Line, ShapeTest};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_repair::{OnItemFailure, RepairError, heal_cusps};
use scx_surface::{Plane, Surface, pcurve_of};

fn recorded(mm: f64) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    }))
}

fn cubic(points: [[f64; 3]; 4], t_max: f64) -> Curve {
    let knots = KnotVector::new(3, vec![0., 0., 0., 0., t_max, t_max, t_max, t_max]).unwrap();
    Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, points.to_vec(), None).unwrap(),
    ))
}

/// A sheet in `z = 0`: the face bounded counter-clockwise by `first` (from `corners[0]` to
/// `corners[1]`, over `interval`) and straight edges through the other corners back to the
/// first; every vertex, edge and use of accuracy `acc`.
fn sheet(first: Curve, interval: Extent1d, corners: &[Point3], acc: f64) -> Brep {
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let vs: Vec<VertexId> = corners
        .iter()
        .map(|&p| {
            let mut r = VertexRecord::new(p);
            r.accuracy = recorded(acc);
            d.add_vertex(r).unwrap()
        })
        .collect();
    let frame = Frame::new(Point3::ORIGIN, Vec3::new(0., 0., 1.), Vec3::new(1., 0., 0.)).unwrap();
    let surface = Surface::Plane(Plane::new(frame));
    let res = Document::default().resolution();
    let n = corners.len();
    let mut uses = Vec::new();
    for k in 0..n {
        let (a, b) = (k, (k + 1) % n);
        let (curve, over) = if k == 0 {
            (first.clone(), interval)
        } else {
            let line = Line::new(corners[a], corners[b] - corners[a]).unwrap();
            (Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap())
        };
        let mut g = EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval: over,
            },
            [vs[a], vs[b]],
        );
        g.accuracy = recorded(acc);
        let e = d.add_edge(g).unwrap();
        let c2 = pcurve_of(&curve, &surface, over, res).unwrap();
        let mut u = EdgeUse::new(
            e,
            Sense::Forward,
            UseGeom::Pcurve {
                curve: c2,
                interval: over,
            },
        );
        u.bound = recorded(acc);
        uses.push(u);
    }
    d.add_face(FaceRecord::new(
        surface,
        [outer, outer],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

const R: f64 = 0.05;
const K: f64 = 0.552_284_749_8;

/// The pin's quarter circle of radius `R` over `[0, t_max]`, closed by two lines.
fn arc_sheet(t_max: f64) -> Brep {
    let arc = cubic(
        [
            [0.0, 0.0, 0.0],
            [R * K, 0.0, 0.0],
            [R, R * (1.0 - K), 0.0],
            [R, R, 0.0],
        ],
        t_max,
    );
    sheet(
        arc,
        Extent1d::new(0.0, t_max).unwrap(),
        &[
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(R, R, 0.0),
            Point3::new(0.0, R, 0.0),
        ],
        4e-4,
    )
}

fn run<T>(b: &Brep, stop: &Stop, f: impl FnOnce(&Brep, &mut Cx<'_>) -> T) -> T {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    f(b, &mut cx)
}

fn shapes(b: &Brep) -> Findings {
    run(b, &Stop::new(), |b, cx| scx_check::shapes(b, &[], cx)).unwrap()
}

fn radius_fails(f: &Findings) -> usize {
    f.list
        .iter()
        .filter(|x| {
            matches!(
                x,
                Finding::CurveShape {
                    test: ShapeTest::Radius,
                    ..
                }
            )
        })
        .count()
}

fn no_accuracy_grew(before: &Brep, after: &Brep) {
    let mm = |r: Option<&Recorded>| r.map(|r| r.acc.length().mm());
    for v in after.vertices() {
        let was = before.vertex(v.id()).unwrap();
        assert_eq!(mm(v.accuracy()), mm(was.accuracy()), "{}", v.id());
    }
    for e in after.edges() {
        let was = before.edge(e.id()).unwrap();
        assert_eq!(mm(e.accuracy()), mm(was.accuracy()), "{}", e.id());
    }
}

/// The pin's compressed-domain case: test 14 fails on the arc over `[0, 8e-5]`; healed, the
/// arc runs over `[0, 1]` (its length is below 1), the same points, and the check's shape
/// tests and trim tests pass on every edge.
#[test]
fn a_compressed_domain_is_reparametrized() {
    let b = arc_sheet(8e-5);
    let before = shapes(&b);
    assert!(radius_fails(&before) >= 1, "{before:?}");
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert!(done.report.skipped.is_empty(), "{:?}", done.report.skipped);
    let after = shapes(&done.body);
    assert!(after.is_clean(), "{after:?}");
    no_accuracy_grew(&b, &done.body);
    assert_eq!(done.body.edges().len(), b.edges().len());
    let e = b.edges().next().unwrap().id();
    let EdgeShape::Curve { curve, interval } = done.body.edge(e).unwrap().shape() else {
        panic!()
    };
    assert_eq!(*interval, Extent1d::new(0.0, 1.0).unwrap());
    // the same points at the corresponding parameters
    let was = b.edge(e).unwrap();
    let EdgeShape::Curve { curve: old, .. } = was.shape() else {
        panic!()
    };
    for k in 0..=8 {
        let s = f64::from(k) / 8.0;
        let p = curve.point(s);
        let q = old.point(s * 8e-5);
        assert!((p - q).length() < 1e-12, "{s}: {p:?} {q:?}");
    }
}

/// The same arc over `[0, 1]` passes the check; the heal changes nothing.
#[test]
fn a_smooth_sheet_is_left_alone() {
    let b = arc_sheet(1.0);
    assert!(shapes(&b).is_clean());
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert!(done.changes.is_empty() && done.report.skipped.is_empty());
}

/// A hairpin of height `h` on `[0, 1]`: the cubic Bezier `(0,0) (0.7,h) (0.3,h) (1,0)`,
/// its speed never zero, its tip's radius `|C'|^2 / |C''| = 0.45^2 / 6h`, closed by the
/// line back along `x`.
fn hairpin(h: f64) -> Brep {
    let c = cubic(
        [
            [0.0, 0.0, 0.0],
            [0.7, h, 0.0],
            [0.3, h, 0.0],
            [1.0, 0.0, 0.0],
        ],
        1.0,
    );
    sheet(
        c,
        Extent1d::new(0.0, 1.0).unwrap(),
        &[Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)],
        1e-6,
    )
}

/// `h = 200`: the tip's radius (`1.7e-4`) is below the tolerance on `[0, 1]` (about
/// `200 / 1e4`) but far above it once spread over the curve's length (about 400): the heal
/// reparametrizes and the check passes.
#[test]
fn a_hairpin_on_a_short_domain_is_reparametrized() {
    let b = hairpin(200.0);
    assert!(radius_fails(&shapes(&b)) >= 1);
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Stop, cx)
    })
    .unwrap();
    assert!(!done.changes.is_empty());
    assert!(shapes(&done.body).is_clean());
    no_accuracy_grew(&b, &done.body);
}

/// `h = 2000`: the tip's radius (`1.7e-5`) is below the tolerance even over the curve's
/// length; no edit of this slice (trim, reparametrize, split) clears it (the refit is a
/// later slice). `Skip` lists it and leaves the body as it was; `Stop` refuses with the
/// cause.
#[test]
fn a_sharp_hairpin_is_refused() {
    let b = hairpin(2000.0);
    let before = shapes(&b);
    assert!(radius_fails(&before) >= 1, "{before:?}");
    let done = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Skip, cx)
    })
    .unwrap();
    assert_eq!(done.report.skipped.len(), 1, "{:?}", done.report.skipped);
    assert!(done.changes.is_empty());
    assert_eq!(radius_fails(&shapes(&done.body)), radius_fails(&before));
    let e = run(&b, &Stop::new(), |b, cx| {
        heal_cusps(b, OnItemFailure::Stop, cx)
    })
    .unwrap_err();
    assert!(matches!(e, RepairError::Cause(_)), "{e:?}");
}

/// A set stop is `Cancelled`; the input is never written.
#[test]
fn a_cancelled_heal_returns_cancelled() {
    let b = arc_sheet(8e-5);
    let stop = Stop::new();
    stop.set();
    let e = run(&b, &stop, |b, cx| heal_cusps(b, OnItemFailure::Stop, cx)).unwrap_err();
    assert_eq!(e, RepairError::Cancelled);
}
