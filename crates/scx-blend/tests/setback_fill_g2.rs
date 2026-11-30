// Written for solidcorex. Apache-2.0.
//! The Setback's G2 fill against truth (row `BL14c`'s): on the block corner at
//! `(10, 10, 10)` with G2 rounds of radii 1, 2 and 3, each round's side of the hole is its
//! Gⁿ section at the setback, which meets both its planes at the ball's feet with zero
//! curvature (a plane's normal curvature is zero, so G2 contact is zero curvature there);
//! the fill is `G2Unproven` with a finite jump bound at least every sampled jump, and a
//! repeat gives the same fill, bounds and budget. A Gⁿ round under a fit other than exact is
//! refused before any work (62 F16); a circle corner's fill is the G1 fill unchanged. At a
//! corner with a cylinder face G2 is refused under `RefuseBelowG2`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, ContinuityDemand, Corner, FillContinuity, FillError, Size, SmoothFill,
    plan, setback_fill, setback_fill_g2,
};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::NurbsSurface;
use scx_surface::Surface;
use scx_surface::blend::{Fullness, NetError, NetFit, Section, SmoothOrder};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn block() -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

const G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

fn ask(edges: Vec<EdgeId>, r: f64, section: Section) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section,
    }
}

fn planned(body: &Brep, asks: &[BlendAsk]) -> scx_blend::Plan {
    let doc = Document::default();
    plan(
        body,
        asks,
        doc.resolution().approx(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn corner_of(plan: &scx_blend::Plan, n: usize) -> &Corner {
    plan.corners()
        .iter()
        .find(|c| c.blended().len() == n)
        .unwrap()
}

/// The block corner at `(10, 10, 10)` with radii `r` along x, y and z, of `section`: the
/// body, the asks and the plan.
fn setup(r: [f64; 3], section: Section) -> (Brep, Vec<BlendAsk>, scx_blend::Plan) {
    let body = block();
    let [x, y, z] =
        [p(5.0, 10.0, 10.0), p(10.0, 5.0, 10.0), p(10.0, 10.0, 5.0)].map(|q| edge_at(&body, q));
    let asks = vec![
        ask(vec![x], r[0], section),
        ask(vec![y], r[1], section),
        ask(vec![z], r[2], section),
    ];
    let plan = planned(&body, &asks);
    (body, asks, plan)
}

/// The G2 fill at the block corner, and the budget it used.
fn g2(
    r: [f64; 3],
    section: Section,
    opts: &BlendOptions,
) -> (Brep, Result<SmoothFill, FillError>, u64) {
    let (body, asks, plan) = setup(r, section);
    let mut budget = Budget::unlimited();
    let made = setback_fill_g2(
        &body,
        &plan,
        &asks,
        corner_of(&plan, 3),
        opts,
        &mut budget,
        &Stop::new(),
    );
    (body, made, budget.used())
}

fn nurbs_of(body: &Brep, f: FaceId) -> NurbsSurface<3> {
    match body.face(f).unwrap().surface() {
        Surface::Nurbs(s) => (**s).clone(),
        other => panic!("not a NURBS face: {other:?}"),
    }
}

fn plane_normal(body: &Brep, f: FaceId) -> Vec3 {
    match body.face(f).unwrap().surface() {
        Surface::Plane(pl) => pl.frame().z().as_vec(),
        other => panic!("not a plane: {other:?}"),
    }
}

/// The point, first and second derivatives of `c` at `u` in `[0, 1]`.
fn jet(c: &NurbsCurve<3>, u: f64) -> [Vec3; 3] {
    let side = if u < 0.5 {
        Approach::Above
    } else {
        Approach::Below
    };
    c.derivs::<3>(u, side).unwrap().map(Vec3::from)
}

/// Each G2 round's side is its Gⁿ section: from rail end to rail end, tangent to both
/// planes there, with zero curvature at both (G2 to a plane), so the patch is asked for the
/// same contact the round has.
#[test]
fn each_g2_side_is_the_rounds_section_with_zero_curvature_at_its_feet() {
    let (body, f, _) = g2([1.0, 2.0, 3.0], G2, &BlendOptions::default());
    let f = f.unwrap();
    assert_eq!(f.fill.sheet.faces().count(), 6);
    for s in &f.fill.hole.sections {
        let Curve::Nurbs(c) = &s.curve else {
            panic!("a G2 round's side is not its NURBS section: {:?}", s.curve);
        };
        assert_eq!((s.over.min(), s.over.max()), (0.0, 1.0));
        for (k, u) in [0.0, 1.0].into_iter().enumerate() {
            let [pt, d1, d2] = jet(c, u);
            let foot = s.ends[k].to_vec();
            assert!((pt - foot).length() < 1e-9, "foot {k}: {pt:?} vs {foot:?}");
            let n = plane_normal(&body, s.faces[k]);
            assert!(
                d1.normalized().unwrap().as_vec().dot(n).abs() < 1e-9,
                "not tangent at foot {k}"
            );
            let kappa = d1.cross(d2).length() / (d1.length() * d1.length() * d1.length());
            assert!(kappa < 1e-9, "curvature {kappa} at foot {k}");
        }
    }
}

/// The fill is `G2Unproven` with a finite bound at least every sampled jump, its outer
/// sides the hole's six and its inner sides the six between its faces; a repeat is the same
/// to the bit and the budget.
#[test]
fn a_g2_corner_is_unproven_with_a_bound_and_repeats() {
    let opts = BlendOptions::default();
    let (_, f, used) = g2([1.0, 2.0, 3.0], G2, &opts);
    let f = f.unwrap();
    let FillContinuity::G2Unproven { jump, outer, inner } = &f.continuity else {
        panic!("not G2Unproven: {:?}", f.continuity);
    };
    assert_eq!((outer.len(), inner.len()), (6, 6));
    let jump = jump.expect("every side bounded");
    assert!(jump.is_finite() && jump > 0.0, "jump {jump}");
    for j in outer.iter().chain(inner) {
        let b = j.bound().unwrap();
        assert!(b >= j.sampled() && b <= jump, "{j:?} vs {jump}");
    }
    assert!(used > 0);
    let (_, again, again_used) = g2([1.0, 2.0, 3.0], G2, &opts);
    let again = again.unwrap();
    assert_eq!(f.continuity, again.continuity);
    assert_eq!(used, again_used);
    for (a, b) in f
        .fill
        .faces
        .fill
        .faces
        .iter()
        .zip(&again.fill.faces.fill.faces)
    {
        assert_eq!(nurbs_of(&f.fill.sheet, *a), nurbs_of(&again.fill.sheet, *b));
    }
}

/// A Gⁿ round with a fit other than exact is refused before any work: a bound proves a
/// position, not an order of contact (62 F16).
#[test]
fn a_g2_corner_under_a_reduced_fit_is_refused_before_any_work() {
    let opts = BlendOptions {
        fit: NetFit::Reduce { bound: 1e-3 },
        ..BlendOptions::default()
    };
    let (_, f, used) = g2([1.0, 2.0, 3.0], G2, &opts);
    let Err(FillError::Net { cause, .. }) = f else {
        panic!("not refused: {f:?}");
    };
    assert!(matches!(cause, NetError::ContactNeedsExact { .. }));
    assert_eq!(used, 0);
}

/// Circle rounds through the G2 path give the G1 fill unchanged, now with its jumps
/// bounded.
#[test]
fn a_circle_corner_is_the_g1_fill_unchanged() {
    let opts = BlendOptions::default();
    let (body, asks, plan) = setup([1.0, 2.0, 3.0], Section::Circle);
    let corner = corner_of(&plan, 3);
    let g1 = setback_fill(
        &body,
        &plan,
        &asks,
        corner,
        &opts,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let (_, f, _) = g2([1.0, 2.0, 3.0], Section::Circle, &opts);
    let f = f.unwrap();
    assert_eq!(f.fill.hole, g1.hole);
    assert_eq!(f.fill.faces.outer, g1.faces.outer);
    for (a, b) in f.fill.faces.fill.faces.iter().zip(&g1.faces.fill.faces) {
        assert_eq!(nurbs_of(&f.fill.sheet, *a), nurbs_of(&g1.sheet, *b));
    }
    assert!(matches!(
        f.continuity,
        FillContinuity::G2Unproven { jump: Some(_), .. }
    ));
}

/// A wall along `y = 0` running into a quarter cylinder about `(10, 5)`, closed by two
/// lines, 4 high: the corner at `(15, 5, 4)` has the cylinder face beside two of its rounds.
fn line_and_arc() -> Brep {
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(10.0, 0.0)),
        Segment::arc(
            Point2::new(10.0, 5.0),
            Point2::new(10.0, 0.0),
            Point2::new(15.0, 5.0),
            Sense::Forward,
        ),
        Segment::line(Point2::new(15.0, 5.0), Point2::new(0.0, 5.0)),
        Segment::line(Point2::new(0.0, 5.0), Point2::new(0.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(4.0)), &doc)
        .unwrap()
        .body
}

/// G2 beside the cylinder face is refused under `RefuseBelowG2`, naming that face, before
/// any work; under `AcceptG1Fill` it is not refused for G2 (the hole itself is still built
/// only between planes, so today it ends at the hole).
#[test]
fn g2_beside_a_cylinder_is_refused_only_when_demanded() {
    let body = line_and_arc();
    let arc = edge_at(
        &body,
        p(10.0 + 2.5 * 2f64.sqrt(), 5.0 - 2.5 * 2f64.sqrt(), 4.0),
    );
    let back = edge_at(&body, p(7.5, 5.0, 4.0));
    let up = edge_at(&body, p(15.0, 5.0, 2.0));
    let asks = vec![
        ask(vec![arc], 0.5, G2),
        ask(vec![back], 0.5, G2),
        ask(vec![up], 0.5, G2),
    ];
    let plan = planned(&body, &asks);
    let corner = plan
        .corners()
        .iter()
        .find(|c| {
            body.vertex(c.vertex())
                .is_some_and(|v| (v.point() - p(15.0, 5.0, 4.0)).length() < 1e-6)
        })
        .unwrap();
    let cylinder = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    let run = |continuity| {
        let opts = BlendOptions {
            continuity,
            ..BlendOptions::default()
        };
        let mut budget = Budget::unlimited();
        let made = setback_fill_g2(
            &body,
            &plan,
            &asks,
            corner,
            &opts,
            &mut budget,
            &Stop::new(),
        );
        (made, budget.used())
    };
    let (refused, used) = run(ContinuityDemand::RefuseBelowG2);
    let Err(FillError::BelowG2 { face }) = refused else {
        panic!("not refused: {refused:?}");
    };
    assert_eq!((face, used), (cylinder, 0));
    let (accepted, _) = run(ContinuityDemand::AcceptG1Fill);
    assert!(
        !matches!(accepted, Err(FillError::BelowG2 { .. })),
        "{accepted:?}"
    );
}
