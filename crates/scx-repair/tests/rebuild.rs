// Written for solidcorex. Apache-2.0.
//! The analytic rebuild (research 75 §6.5, RP7), on bodies whose curved faces were put on
//! their exact NURBS forms, so the truth is the closed form the body was made from. Each
//! rebuild is held to 75 §7's truths for RP7: the face is back on its kind with its exact
//! sizes and axis, the check passes, the volume and area are the closed forms', and a
//! perturbed form is refuted and kept.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Findings, Scope};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_repair::{
    OnItemFailure, Outcome, Rebuild, RepairCause, RepairError, rebuild_analytic, rebuild_items,
};
use scx_surface::Surface;
use scx_surface::certificate::Analytic;
use scx_testkit::bodies::made;

const EXACT: f64 = 1e-9;

// ---------------------------------------------------------------------------------------
// Bodies and measures.

fn frame() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(1.0, 2.0, 2.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `body` with each of `faces` on its surface's exact NURBS form over the face's box; its
/// pcurves stay as they are (an analytic surface's uv is its NURBS form's, 63 D13).
fn on_nurbs(body: &Brep, faces: &[FaceId]) -> Brep {
    with_surfaces(
        body,
        faces
            .iter()
            .map(|&f| {
                let face = body.face(f).unwrap();
                (f, face.surface().to_nurbs(&face_box(body, f)).unwrap())
            })
            .collect(),
    )
}

/// `face`'s uv box, a direction the face goes all round snapped to one whole period (the
/// box is an enclosure, a few ulps past it), the others within the surface's domain.
fn face_box(body: &Brep, face: FaceId) -> Extent2d {
    let f = body.face(face).unwrap();
    let b = f.uv_box().unwrap();
    let dom = f.surface().domain();
    let fit = |e: Extent1d, d: ParamDomain| match d {
        ParamDomain::Periodic { period, base, .. } if e.length() >= period * (1.0 - 1e-12) => {
            let lo = base + period * ((e.min() - base) / period).round();
            Extent1d::new(lo, lo + period).unwrap()
        }
        ParamDomain::Bounded(d) => e.intersect(d).unwrap(),
        ParamDomain::AtLeast { from, .. } => Extent1d::new(e.min().max(from), e.max()).unwrap(),
        ParamDomain::AtMost { to, .. } => Extent1d::new(e.min(), e.max().min(to)).unwrap(),
        _ => e,
    };
    Extent2d::from_intervals(fit(b.x_interval(), dom.u), fit(b.y_interval(), dom.v))
}

fn with_surfaces(body: &Brep, surfaces: Vec<(FaceId, NurbsSurface<3>)>) -> Brep {
    let mut d = body.edit();
    for (f, s) in surfaces {
        d.edit_face(f, |rec| rec.surface = Surface::Nurbs(Arc::new(s)))
            .unwrap();
    }
    d.finish(&Document::with_resolution(body.resolution()))
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// `n` with a knot inserted inside each direction (off its knots) and the control point nearest
/// the middle of the net moved by `by` along `dir`: the edges stay on it, its inside moves.
fn perturbed(n: &NurbsSurface<3>, dir: Vec3, by: f64) -> NurbsSurface<3> {
    perturbed_at(n, dir, by, |rows, cols| (rows / 2, cols / 2))
}

/// `n` with the control point `at(rows, cols)` moved by `by` along `dir`, after a knot
/// inserted in each direction.
fn perturbed_at(
    n: &NurbsSurface<3>,
    dir: Vec3,
    by: f64,
    at: impl Fn(usize, usize) -> (usize, usize),
) -> NurbsSurface<3> {
    let d = n.domain();
    let inside = |e: Extent1d| e.min() + 0.37 * e.length();
    let n = n
        .insert_knot(ParamAxis::U, inside(d.x_interval()), 1)
        .unwrap()
        .insert_knot(ParamAxis::V, inside(d.y_interval()), 1)
        .unwrap();
    let pts = n.points();
    let (rows, cols) = (pts.rows().len(), pts.row(0).unwrap().len());
    let (i, j) = at(rows, cols);
    let mut points: Vec<[f64; 3]> = pts.points().to_vec();
    let p = &mut points[i * cols + j];
    let u = dir.normalized().unwrap().as_vec() * by;
    *p = [p[0] + u.x, p[1] + u.y, p[2] + u.z];
    let knots = |a: ParamAxis| KnotVector::new(n.degree(a), n.knots(a).to_vec()).unwrap();
    NurbsSurface::new(
        knots(ParamAxis::U),
        knots(ParamAxis::V),
        Net::new(rows, cols, points).unwrap(),
        n.weights().cloned(),
    )
    .unwrap()
}

fn run(b: &Brep, mode: OnItemFailure, budget: u64) -> Result<Rebuild, RepairError> {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_budget(budget);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    rebuild_analytic(b, mode, &mut cx)
}

fn check(b: &Brep) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check(b, &mut cx, Scope::Import).unwrap()
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn area(b: &Brep) -> f64 {
    scx_mass::area(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs().max(1.0)
}

/// The axis `z` and the true one agree, up to sign, and `o` is on the true axis.
fn on_axis(f: &Frame, truth: &Frame) {
    let (z, t) = (f.z().as_vec(), truth.z().as_vec());
    assert!(z.cross(t).length() <= EXACT, "axis {z:?} against {t:?}");
    let w = f.origin() - truth.origin();
    assert!(w.cross(t).length() <= EXACT, "origin {w:?} off the axis");
}

/// Rebuilds `nurbs` (from `exact`, faces `curved` on NURBS): every curved face rebuilt, the
/// result clean, its volume and area the closed forms'; returns the rebuild.
fn rebuilt(exact: &Brep, curved: &[FaceId], vol: f64, ar: f64) -> Rebuild {
    let nurbs = on_nurbs(exact, curved);
    assert_eq!(rebuild_items(&nurbs), curved.to_vec());
    let r = run(&nurbs, OnItemFailure::Stop, u64::MAX).unwrap();
    assert_eq!(r.faces.len(), curved.len());
    for f in &r.faces {
        assert!(
            matches!(f.outcome, Outcome::Rebuilt { .. }),
            "{:?}: {:?}",
            f.face,
            f.outcome
        );
    }
    let body = &r.done.body;
    assert!(rebuild_items(body).is_empty());
    assert!(!r.done.changes.is_empty());
    assert!(r.done.report.skipped.is_empty());
    let found = check(body);
    assert!(found.is_clean(), "{:?} {:?}", found.list, found.undecided);
    assert!(close(volume(body), vol, 1e-9), "{} {vol}", volume(body));
    assert!(close(area(body), ar, 1e-9), "{} {ar}", area(body));
    r
}

fn surface(r: &Rebuild, face: FaceId) -> Analytic {
    let f = r.faces.iter().find(|f| f.face == face).unwrap();
    let Outcome::Rebuilt { surface, deviation } = f.outcome else {
        panic!("{:?}", f.outcome)
    };
    assert!(deviation.mm() <= Document::default().resolution().approx().mm());
    surface
}

// ---------------------------------------------------------------------------------------
// The four kinds, and the plane.

#[test]
fn a_nurbs_cylinder_is_rebuilt_as_the_cylinder() {
    let (r, h) = (2.0, 5.0);
    let m = made::cylinder(&frame(), mm(r), mm(h), &Document::default()).unwrap();
    let res = rebuilt(
        &m.body,
        &[m.faces.wall],
        PI * r * r * h,
        2.0 * PI * r * h + 2.0 * PI * r * r,
    );
    let Analytic::Cylinder(c) = surface(&res, m.faces.wall) else {
        panic!()
    };
    assert!((c.radius().mm() - r).abs() <= EXACT);
    on_axis(c.frame(), &frame());
}

#[test]
fn every_face_of_a_nurbs_cylinder_is_rebuilt() {
    let (r, h) = (2.0, 5.0);
    let m = made::cylinder(&frame(), mm(r), mm(h), &Document::default()).unwrap();
    let mut all = [m.faces.bottom, m.faces.top, m.faces.wall];
    all.sort();
    let res = rebuilt(
        &m.body,
        &all,
        PI * r * r * h,
        2.0 * PI * r * h + 2.0 * PI * r * r,
    );
    for cap in [m.faces.bottom, m.faces.top] {
        let Analytic::Plane(p) = surface(&res, cap) else {
            panic!()
        };
        let z = p.frame().z().as_vec();
        assert!(z.cross(frame().z().as_vec()).length() <= EXACT);
    }
}

#[test]
fn a_nurbs_frustum_is_rebuilt_as_the_cone() {
    let (r0, r1, h) = (3.0, 1.0, 4.0);
    let m = made::cone(&frame(), [mm(r0), mm(r1)], mm(h), &Document::default()).unwrap();
    let slant = ((r0 - r1) * (r0 - r1) + h * h).sqrt();
    let res = rebuilt(
        &m.body,
        &[m.faces.wall],
        PI * h * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0,
        PI * (r0 + r1) * slant + PI * (r0 * r0 + r1 * r1),
    );
    let Analytic::Cone(c) = surface(&res, m.faces.wall) else {
        panic!()
    };
    on_axis(c.frame(), &frame());
    let half = scx_num::fmath::atan((r0 - r1) / h);
    assert!((c.half_angle().abs() - half).abs() <= EXACT);
    // The radius at the frame's origin is the true cone's there.
    let t = (c.frame().origin() - frame().origin()).dot(frame().z().as_vec());
    assert!((c.radius().mm() - (r0 - (r0 - r1) * t / h)).abs() <= EXACT);
}

#[test]
fn a_nurbs_cone_with_its_apex_is_rebuilt() {
    let (r0, h) = (2.0, 3.0);
    let m = made::cone(&frame(), [mm(r0), mm(0.0)], mm(h), &Document::default()).unwrap();
    let res = rebuilt(
        &m.body,
        &[m.faces.wall],
        PI * r0 * r0 * h / 3.0,
        PI * r0 * (r0 * r0 + h * h).sqrt() + PI * r0 * r0,
    );
    let Analytic::Cone(c) = surface(&res, m.faces.wall) else {
        panic!()
    };
    on_axis(c.frame(), &frame());
    assert!((c.half_angle().abs() - scx_num::fmath::atan(r0 / h)).abs() <= EXACT);
}

#[test]
fn a_nurbs_sphere_is_rebuilt_as_the_sphere() {
    let r = 2.5;
    let m = made::sphere(&frame(), mm(r), &Document::default()).unwrap();
    let res = rebuilt(
        &m.body,
        &[m.faces.face],
        4.0 * PI * r * r * r / 3.0,
        4.0 * PI * r * r,
    );
    let Analytic::Sphere(s) = surface(&res, m.faces.face) else {
        panic!()
    };
    assert!((s.radius().mm() - r).abs() <= EXACT);
    assert!((s.frame().origin() - frame().origin()).length() <= EXACT);
    // Its poles are the body's.
    on_axis(s.frame(), &frame());
}

#[test]
fn a_nurbs_torus_is_rebuilt_as_the_torus() {
    let (big, small) = (4.0, 1.0);
    let m = made::torus(&frame(), mm(big), mm(small), &Document::default()).unwrap();
    let res = rebuilt(
        &m.body,
        &[m.faces.face],
        2.0 * PI * PI * big * small * small,
        4.0 * PI * PI * big * small,
    );
    let Analytic::Torus(t) = surface(&res, m.faces.face) else {
        panic!()
    };
    assert!((t.major().mm() - big).abs() <= EXACT);
    assert!((t.minor().mm() - small).abs() <= EXACT);
    assert!((t.frame().origin() - frame().origin()).length() <= EXACT);
    on_axis(t.frame(), &frame());
}

// ---------------------------------------------------------------------------------------
// Refuted and kept.

/// The cylinder with its wall's NURBS form bulged by `by` inside.
fn bulged(by: f64) -> (Brep, FaceId) {
    bulged_at(by, |rows, cols| (rows / 2, cols / 2))
}

/// The cylinder with its wall on its NURBS form, the control point `at` bulged out by `by`.
fn bulged_at(by: f64, at: impl Fn(usize, usize) -> (usize, usize)) -> (Brep, FaceId) {
    let m = made::cylinder(&frame(), mm(2.0), mm(5.0), &Document::default()).unwrap();
    let wall = m.faces.wall;
    let face = m.body.face(wall).unwrap();
    let n = face.surface().to_nurbs(&face_box(&m.body, wall)).unwrap();
    let mid = n.domain().mid();
    let out = face.surface().normal(mid, [scx_nurbs::Approach::Above; 2]);
    let dir = out.unwrap().as_vec();
    (
        with_surfaces(&m.body, vec![(wall, perturbed_at(&n, dir, by, at))]),
        wall,
    )
}

#[test]
fn a_perturbed_cylinder_is_refuted_and_kept() {
    let (b, wall) = bulged(1e-3);
    assert!(check(&b).is_clean());
    let r = run(&b, OnItemFailure::Stop, u64::MAX).unwrap();
    assert_eq!(r.faces.len(), 1);
    let Outcome::Refuted { by, .. } = r.faces[0].outcome else {
        panic!("{:?}", r.faces[0].outcome)
    };
    assert_eq!(r.faces[0].face, wall);
    assert!(by.mm() > b.resolution().approx().mm());
    assert!(r.done.changes.is_empty());
    assert!(r.done.report.skipped.is_empty());
    assert_eq!(rebuild_items(&r.done.body), vec![wall]);
    let same = |x: &Brep| x.face(wall).unwrap().surface().clone();
    assert_eq!(same(&r.done.body), same(&b));
}

#[test]
fn a_perturbation_within_the_tolerance_is_rebuilt() {
    // A cap bulged by a tenth of the approximation tolerance is the plane within it.
    let tenth = Document::default().resolution().approx().mm() / 10.0;
    let m = made::cylinder(&frame(), mm(2.0), mm(5.0), &Document::default()).unwrap();
    let top = m.faces.top;
    let face = m.body.face(top).unwrap();
    let n = face.surface().to_nurbs(&face_box(&m.body, top)).unwrap();
    let b = with_surfaces(
        &m.body,
        vec![(top, perturbed(&n, frame().z().as_vec(), tenth))],
    );
    assert!(check(&b).is_clean());
    let r = run(&b, OnItemFailure::Stop, u64::MAX).unwrap();
    let Outcome::Rebuilt { surface, deviation } = r.faces[0].outcome else {
        panic!("{:?}", r.faces[0].outcome)
    };
    assert!(matches!(surface, Analytic::Plane(_)));
    assert!(deviation.mm() >= tenth * 0.1);
    assert!(check(&r.done.body).is_clean());
    assert_eq!(r.faces[0].face, top);
}

#[test]
fn a_whole_turn_whose_fit_leaves_its_seam_is_put_on_one_seam_line() {
    // A wall bulged by a tenth of the tolerance is proved a cylinder, but the bulge moves
    // the fitted axis off the seam's line: the seam's exact pcurve (a ruling taken where
    // the line stands farthest from the axis) is not where the caps' circles meet it, and
    // the face would span more than a turn. The writer puts the seam's two uses on one iso
    // line pair where the caps meet them and certifies their gap, so the face is installed.
    let tenth = Document::default().resolution().approx().mm() / 10.0;
    let (b, wall) = bulged(tenth);
    let r = run(&b, OnItemFailure::Stop, u64::MAX).unwrap();
    assert!(matches!(
        r.faces[0].outcome,
        Outcome::Rebuilt {
            surface: Analytic::Cylinder(_),
            ..
        }
    ));
    assert!(r.done.report.skipped.is_empty());
    assert!(check(&r.done.body).is_clean());
    let face = r.done.body.face(wall).unwrap();
    let period = face.surface().domain().u.period().unwrap();
    let zone = b.resolution().zone().mm();
    let uses: Vec<_> = face.record().loops.iter().flat_map(|l| &l.uses).collect();
    let seam: Vec<_> = uses
        .iter()
        .filter(|u| uses.iter().filter(|w| w.edge == u.edge).count() == 2)
        .collect();
    assert_eq!(seam.len(), 2);
    let iso_u = |u: &scx_brep::EdgeUse| match &u.geom {
        scx_brep::UseGeom::Pcurve {
            curve: scx_curve::Curve2::Line(l),
            ..
        } => {
            assert_eq!(l.direction().x, 0.0);
            l.origin().x
        }
        g => panic!("{g:?}"),
    };
    // One line and that line a turn on, to rounding.
    let (u0, u1) = (iso_u(seam[0]), iso_u(seam[1]));
    assert!(((u1 - u0).abs() - period).abs() <= 4.0 * f64::EPSILON * period);
    // Each a certified gap, within the seam edge's reach (the zone).
    for u in &seam {
        let bound = u.bound.as_ref().unwrap();
        assert!(matches!(bound.basis, scx_num::cert::Basis::Certified(_)));
        assert!(bound.acc.length().mm() > 0.0 && bound.acc.length().mm() <= zone);
    }
}

#[test]
fn a_whole_turn_off_its_seam_is_rebuilt_wherever_the_bulge_is() {
    // The bulge beside a cap (tilting the fitted axis) or at the middle, up to nine tenths
    // of the tolerance: every one is installed and passes the check.
    let tol = Document::default().resolution().approx().mm();
    for at in [
        (|r: usize, c: usize| (r / 2, c / 2)) as fn(usize, usize) -> (usize, usize),
        |_, c| (1, c / 2),
    ] {
        for by in [0.1, 0.5, 0.9] {
            let (b, _) = bulged_at(tol * by, at);
            let r = run(&b, OnItemFailure::Stop, u64::MAX).unwrap();
            assert!(
                matches!(r.faces[0].outcome, Outcome::Rebuilt { .. }),
                "{by}: {:?}",
                r.faces[0].outcome
            );
            assert!(check(&r.done.body).is_clean());
        }
    }
}

#[test]
fn the_seam_line_is_written_only_with_its_gap_certified() {
    // The rebuild's install, by hand: the exact body's wall put on the cylinder fitted to
    // the bulged one. Its seam's two uses come back as projections, each gap certified
    // within the zone; with no budget to certify a gap the writer refuses, and the face
    // keeps its pcurves.
    let tenth = Document::default().resolution().approx().mm() / 10.0;
    let (b, wall) = bulged(tenth);
    let r = run(&b, OnItemFailure::Stop, u64::MAX).unwrap();
    let Outcome::Rebuilt {
        surface: Analytic::Cylinder(k),
        ..
    } = r.faces[0].outcome
    else {
        panic!("{:?}", r.faces[0].outcome)
    };
    let m = made::cylinder(&frame(), mm(2.0), mm(5.0), &Document::default()).unwrap();
    let doc = Document::with_resolution(m.body.resolution());
    let zone = m.body.resolution().zone();
    let put = |budget: &mut Budget| {
        let mut d = m.body.edit();
        d.edit_face(wall, |rec| rec.surface = Surface::Cylinder(k))
            .unwrap();
        let w = d.write_pcurves_projecting(wall, &doc, zone, budget, &Stop::new());
        (w, d)
    };
    let (w, d) = put(&mut Budget::unlimited());
    let p = w.unwrap();
    assert_eq!(p.len(), 2);
    assert_eq!(p[0].edge, p[1].edge);
    assert!(
        p.iter()
            .all(|p| p.gap.upper() > 0.0 && p.gap.upper() <= zone.mm())
    );
    assert!(d.finish(&doc).is_ok());
    // A budget of one unit: the search proves no finite upper end, so no gap.
    let (w, d) = put(&mut Budget::new(1));
    assert!(
        matches!(
            w,
            Err(scx_brep::PcurveWriteError::Gap {
                cause: scx_surface::GapError::Undecided {
                    why: scx_surface::Short::Exhausted(_),
                    ..
                },
                ..
            })
        ),
        "{w:?}"
    );
    let loops = |x: &scx_brep::FaceRecord| x.loops.clone();
    assert_eq!(
        loops(d.face(wall).unwrap().record()),
        loops(m.body.face(wall).unwrap().record())
    );
}

// ---------------------------------------------------------------------------------------
// The call: modes, budget, stop, document, determinism.

#[test]
fn a_body_with_no_nurbs_face_is_given_back() {
    let m = made::cylinder(&frame(), mm(2.0), mm(5.0), &Document::default()).unwrap();
    let r = run(&m.body, OnItemFailure::Stop, u64::MAX).unwrap();
    assert!(r.faces.is_empty());
    assert!(r.done.changes.is_empty());
    assert_eq!(r.done.report.work, 3);
}

#[test]
fn the_budget_and_stop_end_a_rebuild_typed() {
    let m = made::sphere(&frame(), mm(2.5), &Document::default()).unwrap();
    let b = on_nurbs(&m.body, &[m.faces.face]);
    let full = run(&b, OnItemFailure::Stop, u64::MAX)
        .unwrap()
        .done
        .report
        .work;
    let err = run(&b, OnItemFailure::Stop, full - 1).unwrap_err();
    let RepairError::Exhausted { item, work } = err else {
        panic!("{err:?}")
    };
    assert_eq!(item, 0);
    assert!(work < full);
    assert_eq!(err.kind(), ErrorKind::Exhausted);
    assert_eq!(
        run(&b, OnItemFailure::Stop, full).unwrap().done.report.work,
        full
    );

    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    stop.set();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    assert_eq!(
        rebuild_analytic(&b, OnItemFailure::Stop, &mut cx).unwrap_err(),
        RepairError::Cancelled
    );
}

#[test]
fn a_body_of_another_document_is_refused() {
    let m = made::sphere(&frame(), mm(2.5), &Document::default()).unwrap();
    let b = on_nurbs(&m.body, &[m.faces.face]);
    let doc =
        Document::with_resolution(scx_num::units::Resolution::new(Length::from_mm(1e-7)).unwrap());
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    assert_eq!(
        rebuild_analytic(&b, OnItemFailure::Stop, &mut cx).unwrap_err(),
        RepairError::Cause(RepairCause::OtherDocument)
    );
}

#[test]
fn refuted_and_rebuilt_faces_mix_in_every_mode() {
    // A body with one perturbed face and one exact: every mode rebuilds the exact one and
    // keeps the other, for a refutation is a verdict, not a failure.
    let m = made::cylinder(&frame(), mm(2.0), mm(5.0), &Document::default()).unwrap();
    let wall = m.faces.wall;
    let face = m.body.face(wall).unwrap();
    let n = face.surface().to_nurbs(&face_box(&m.body, wall)).unwrap();
    let dir = face
        .surface()
        .normal(n.domain().mid(), [scx_nurbs::Approach::Above; 2])
        .unwrap()
        .as_vec();
    let top = m.body.face(m.faces.top).unwrap();
    let top_n = top
        .surface()
        .to_nurbs(&face_box(&m.body, m.faces.top))
        .unwrap();
    let b = with_surfaces(
        &m.body,
        vec![(wall, perturbed(&n, dir, 1e-3)), (m.faces.top, top_n)],
    );
    for mode in [
        OnItemFailure::Stop,
        OnItemFailure::Collect,
        OnItemFailure::Skip,
    ] {
        let r = run(&b, mode, u64::MAX).unwrap();
        let kinds: Vec<_> = r
            .faces
            .iter()
            .map(|f| matches!(f.outcome, Outcome::Rebuilt { .. }))
            .collect();
        let rebuilt_top = r.faces.iter().find(|f| f.face == m.faces.top).unwrap();
        assert!(matches!(rebuilt_top.outcome, Outcome::Rebuilt { .. }));
        assert_eq!(kinds.iter().filter(|k| **k).count(), 1);
        assert_eq!(rebuild_items(&r.done.body), vec![wall]);
        assert!(check(&r.done.body).is_clean());
    }
}

#[test]
fn rebuild_is_deterministic() {
    let m = made::torus(&frame(), mm(4.0), mm(1.0), &Document::default()).unwrap();
    let b = on_nurbs(&m.body, &[m.faces.face]);
    let one = run(&b, OnItemFailure::Stop, u64::MAX).unwrap();
    let two = run(&b, OnItemFailure::Stop, u64::MAX).unwrap();
    assert_eq!(one.faces, two.faces);
    assert_eq!(one.done.report, two.done.report);
    let s = |r: &Rebuild| r.done.body.face(m.faces.face).unwrap().surface().clone();
    assert_eq!(s(&one), s(&two));
}
