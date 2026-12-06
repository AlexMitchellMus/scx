// Written for solidcorex. Apache-2.0.
//! [`patch_edges`] (research 88 PT32) on closed-form truths:
//!
//! - a 10 x 20 x 30 block less its top, its four edges picked by points near their middles:
//!   the hole is filled by the plane, the body proved, its volume 6000;
//! - a 30 x 20 x 10 block rounded at 3 on every edge, less one ball corner, asked G1: the
//!   hole is filled by the patch made tangent to the three cylinders round it, the body
//!   proved, the ball's corner cube bounding the change in volume; through scx-repair's
//!   `patch_loop` the same hole asked G0 is the plain n-sided patch, asked G1 its joins to
//!   the cylinders are ten times nearer tangent and its inner joins proved G1, and asked G2
//!   each curvature jump is bounded;
//! - the pin's refusals of a spec out of range or picks off the loop, by name, and what has
//!   no fill here yet refused as unsupported.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::PlainCx;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape, FaceId};
use scx_make::{CurvatureJump, G1_ANGLE, Tangency};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_repair::{self as repair, Fill, PatchCause, RepairCause, RepairError, patch_loop};
use scx_stitch::open_edges;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_surfacing::fill::{Continuity, FillCause, MAX_FILL_POINTS, PatchSpec, patch_edges};
use scx_surfacing::{FeatureError, Stage};

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `body` less `faces`, a sheet, and the middles of its open edges.
fn opened(body: &Brep, faces: &[FaceId]) -> (Brep, Vec<Point3>) {
    let r = with_cx(|cx| scx_local::remove_faces(body, faces, cx)).unwrap();
    let b = r.done.body;
    let middles = r
        .open
        .iter()
        .map(|&e| match b.edge(e).unwrap().shape() {
            EdgeShape::Curve { curve, interval } => curve.point(interval.mid()),
            EdgeShape::Collapsed => panic!("{e}"),
        })
        .collect();
    (b, middles)
}

fn block() -> Brep {
    scx_make::block(
        &Frame::WORLD,
        [10.0, 20.0, 30.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// The block less its top face (the one at z = 30), and its open edges' middles.
fn open_box() -> (Brep, Vec<Point3>) {
    let b = block();
    let top = b
        .faces()
        .find(|f| match f.surface() {
            Surface::Plane(p) => (p.frame().origin().z - 30.0).abs() < 1e-9,
            _ => false,
        })
        .unwrap()
        .id();
    opened(&b, &[top])
}

fn cause<T: core::fmt::Debug>(r: Result<T, FeatureError<FillCause>>) -> (Stage, FillCause) {
    match r.unwrap_err() {
        FeatureError::Op { step, cause } => (step.stage, cause),
        e => panic!("{e:?}"),
    }
}

#[test]
fn a_box_less_its_top_is_patched_by_picks_near_its_edges() {
    let (b, middles) = open_box();
    assert_eq!(middles.len(), 4);
    // Picks a little off the edges, within the reach; one picked twice.
    let mut at: Vec<Point3> = middles
        .iter()
        .map(|p| *p + Vec3::new(0.2, -0.1, 0.3))
        .collect();
    at.push(middles[0]);
    let p = with_cx(|cx| patch_edges(&b, &at, &PatchSpec::default(), cx)).unwrap();
    let s = p.featured.body.body();
    assert_eq!(s.faces().count(), 6);
    assert!((vol(s) - 6000.0).abs() < 1e-6, "{}", vol(s));
    assert_eq!((p.hole.fill, p.hole.edges.len()), (Fill::Plane, 4));
}

/// The 30 x 20 x 10 block with every edge rounded at 3, less one ball corner, and the
/// rounded block's volume.
fn ball_less() -> (Brep, Vec<Point3>, f64) {
    let b = scx_make::block(
        &Frame::WORLD,
        [30.0, 20.0, 10.0].map(mm),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let ask = scx_blend::BlendAsk {
        edges: b.edges().map(Edge::id).collect(),
        size: scx_blend::Size::Radius(mm(3.0)),
        section: Section::Circle,
    };
    let r = with_cx(|cx| scx_blend::blend(&b, &[ask], cx))
        .unwrap()
        .done
        .body;
    let ball = r
        .faces()
        .find(|f| matches!(f.surface(), Surface::Sphere(_)))
        .unwrap()
        .id();
    let (open, at) = opened(&r, &[ball]);
    (open, at, vol(&r))
}

#[test]
fn a_ball_corner_is_patched_tangent_to_its_rounds() {
    let (b, at, truth) = ball_less();
    assert_eq!(at.len(), 3);
    let spec = PatchSpec {
        continuity: Continuity::G1,
        ..PatchSpec::default()
    };
    let p = with_cx(|cx| patch_edges(&b, &at, &spec, cx)).unwrap();
    let s = p.featured.body.body();
    assert_eq!((p.hole.fill, p.hole.faces.len()), (Fill::Tangent, 3));
    // The patch stays in the ball's corner cube of side 3.
    assert!((vol(s) - truth).abs() < 27.0, "{} {truth}", vol(s));
    // The same asked edge by edge.
    let spec = PatchSpec {
        continuity: Continuity::G0,
        edges: at.iter().map(|p| (*p, Continuity::G1)).collect(),
        ..PatchSpec::default()
    };
    let q = with_cx(|cx| patch_edges(&b, &at, &spec, cx)).unwrap();
    assert_eq!(q.hole, p.hole);
}

/// The largest angle sampled across `joins`.
fn worst(joins: &[scx_repair::Join]) -> f64 {
    joins
        .iter()
        .map(|j| match j.tangency {
            Tangency::Within { angle } => angle,
            Tangency::Unproven { sampled } => sampled,
        })
        .fold(0.0, f64::max)
}

/// The ball corner's hole through scx-repair's `patch_loop` at each order it fills.
#[test]
fn the_ball_corner_at_g0_g1_and_g2() {
    let (b, _, truth) = ball_less();
    let open = open_edges(&b);
    assert_eq!(open.len(), 3);
    let picked = |edges: &[EdgeId], c| with_cx(|cx| patch_loop(&b, edges, c, cx));
    // Asked G0 the hole is the n-sided patch, made with no regard to the cylinders.
    let plain = picked(&open, repair::Continuity::G0).unwrap();
    assert_eq!(plain.holes[0].fill, Fill::NSided);
    assert!(plain.holes[0].jumps.is_empty());
    let p = picked(&open, repair::Continuity::G1).unwrap();
    let s = &p.done.body;
    assert!(open_edges(s).is_empty());
    assert_eq!(p.holes.len(), 1);
    let h = &p.holes[0];
    assert_eq!(
        (h.fill, h.edges.len(), h.faces.len()),
        (Fill::Tangent, 3, 3)
    );
    assert!(h.jumps.is_empty());
    // Each side is two of the patch's edges, each joined to its cylinder; the patch is
    // made tangent at the sides' ends and middles only, so the joins are measured and
    // not proved, and lie far nearer tangent than the plain patch's.
    assert_eq!(h.joins.len(), 6, "{:?}", h.joins);
    for j in &h.joins {
        assert!(h.faces.contains(&j.faces[0]), "{j:?}");
    }
    assert!(
        worst(&h.joins) < worst(&plain.holes[0].joins) / 10.0,
        "{:?} {:?}",
        h.joins,
        plain.holes[0].joins
    );
    // Inside the patch its faces are proved G1.
    assert_eq!(h.inner.len(), 3);
    for j in &h.inner {
        assert!(
            matches!(j.tangency, Tangency::Within { angle } if angle <= G1_ANGLE),
            "{j:?}"
        );
    }
    // The patch stays in the ball's corner cube of side 3.
    assert!((vol(s) - truth).abs() < 27.0, "{} {truth}", vol(s));
    // The picks in any order, repeated, are the same hole.
    let mut again: Vec<EdgeId> = open.iter().rev().copied().collect();
    again.push(open[0]);
    let q = picked(&again, repair::Continuity::G1).unwrap();
    assert_eq!(q.holes, p.holes);
    // Asked G2 the same patch, with its curvature jump to each cylinder bounded.
    let g2 = picked(&open, repair::Continuity::G2).unwrap();
    let h2 = &g2.holes[0];
    assert_eq!((h2.fill, h2.jumps.len()), (Fill::Tangent, 3));
    assert_eq!(h2.joins, h.joins);
    for j in &h2.jumps {
        let CurvatureJump::Within { jump, sampled } = *j else {
            panic!("{j:?}");
        };
        assert!(jump.is_finite() && sampled <= jump, "{j:?}");
    }
    assert!(open_edges(&g2.done.body).is_empty());
}

#[test]
fn a_spec_out_of_range_is_refused_by_name() {
    let (b, at) = open_box();
    let run = |at: &[Point3], spec: &PatchSpec| with_cx(|cx| patch_edges(&b, at, spec, cx));
    let plain = PatchSpec::default();
    let refused = |r, want: FillCause| {
        let (stage, c) = cause(r);
        assert_eq!((stage, &c), (Stage::Params, &want));
        assert_eq!(scx_surfacing::Caused::kind(&c), ErrorKind::Refused);
    };
    refused(run(&[], &plain), FillCause::Picks { count: 0 });
    for crown in [3.5, -1.0] {
        refused(
            run(
                &at,
                &PatchSpec {
                    crown,
                    ..PatchSpec::default()
                },
            ),
            FillCause::Crown { crown },
        );
    }
    let (stage, c) = cause(run(
        &at,
        &PatchSpec {
            crown: f64::NAN,
            ..PatchSpec::default()
        },
    ));
    assert!(matches!(
        (stage, c),
        (Stage::Params, FillCause::Crown { .. })
    ));
    let nan = Point3::new(f64::NAN, 0.0, 0.0);
    refused(
        run(
            &at,
            &PatchSpec {
                edges: vec![(nan, Continuity::G1)],
                ..PatchSpec::default()
            },
        ),
        FillCause::EdgePicks { count: 1 },
    );
    let many = vec![Point3::new(5.0, 5.0, 5.0); MAX_FILL_POINTS + 1];
    refused(
        run(
            &at,
            &PatchSpec {
                points: many,
                ..PatchSpec::default()
            },
        ),
        FillCause::Points {
            count: MAX_FILL_POINTS + 1,
        },
    );
    let far = Point3::new(100.0, 0.0, 0.0);
    refused(run(&[at[0], far], &plain), FillCause::NoEdgeAt { at: far });
    // An edge of the block, not of the hole: the bottom's.
    let bottom = Point3::new(5.0, 0.0, 0.0);
    refused(
        run(
            &at,
            &PatchSpec {
                edges: vec![(bottom, Continuity::G1)],
                ..PatchSpec::default()
            },
        ),
        FillCause::NotOnLoop { at: bottom },
    );
}

#[test]
fn what_has_no_fill_yet_is_unsupported_by_name() {
    let (b, at) = open_box();
    let run = |spec: &PatchSpec| cause(with_cx(|cx| patch_edges(&b, &at, spec, cx)));
    let unsupported = |spec: PatchSpec, want: FillCause| {
        let (stage, c) = run(&spec);
        assert_eq!((stage, &c), (Stage::Params, &want));
        assert_eq!(scx_surfacing::Caused::kind(&c), ErrorKind::Unsupported);
    };
    unsupported(
        PatchSpec {
            continuity: Continuity::G3,
            ..PatchSpec::default()
        },
        FillCause::Order {
            continuity: Continuity::G3,
        },
    );
    unsupported(
        PatchSpec {
            edges: vec![(at[0], Continuity::G2)],
            ..PatchSpec::default()
        },
        FillCause::MixedOrders,
    );
    unsupported(
        PatchSpec {
            points: vec![Point3::new(5.0, 10.0, 31.0)],
            ..PatchSpec::default()
        },
        FillCause::ThroughPoints { count: 1 },
    );
    unsupported(
        PatchSpec {
            crown: 0.5,
            ..PatchSpec::default()
        },
        FillCause::Crowned { crown: 0.5 },
    );
}

#[test]
fn picks_that_are_not_one_open_loop_fail_at_the_patch() {
    let (b, at) = open_box();
    let (stage, c) = cause(with_cx(|cx| {
        patch_edges(&b, &at[..2], &PatchSpec::default(), cx)
    }));
    assert_eq!(stage, Stage::Make);
    assert!(
        matches!(
            c,
            FillCause::Patch(RepairError::Cause(RepairCause::Patch(
                PatchCause::NotALoop { .. }
            )))
        ),
        "{c:?}"
    );
    // A block's own edge is no hole's.
    let solid = block();
    let (stage, c) = cause(with_cx(|cx| {
        patch_edges(
            &solid,
            &[Point3::new(5.0, 0.0, 0.0)],
            &PatchSpec::default(),
            cx,
        )
    }));
    assert_eq!(stage, Stage::Make);
    assert!(
        matches!(
            c,
            FillCause::Patch(RepairError::Cause(RepairCause::Patch(
                PatchCause::NotOpen { .. }
            )))
        ),
        "{c:?}"
    );
}

/// Row KC-5: [`scx_surfacing::patches::patch_sheet`] (SolidCraft's `tspline_sheet` /
/// `patch_faces`) on three pieces of one bilinear saddle laid as a T-junction: one piece below
/// two, its top side cut at the others' shared corner. The sheet is one open shell with ten
/// edges (each inner piece shared once), none left open between patches, and its area is the
/// whole saddle's.
#[test]
fn patches_meeting_at_a_t_junction_sew_into_the_whole_saddle() {
    use scx_mass::{MassSpec, mass};
    use scx_num::extent2d::Extent2d;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surfacing::patches::{PatchSheetError, patch_sheet};
    let k = || KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 2.0, 0.0],
            [2.0, 0.0, 0.0],
            [2.0, 2.0, 4.0],
        ],
    )
    .unwrap();
    let whole = NurbsSurface::new(k(), k(), net, None).unwrap();
    let piece = |s0, s1, t0, t1| {
        whole
            .restrict(&Extent2d::from_bounds(s0, t0, s1, t1).unwrap())
            .unwrap()
    };
    let patches = [
        piece(0.0, 2.0, 0.0, 1.0),
        piece(0.0, 1.0, 1.0, 2.0),
        piece(1.0, 2.0, 1.0, 2.0),
    ];
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let sewn = patch_sheet(&patches, &mut plain.cx(&doc)).unwrap();
    assert!(sewn.report.left.is_empty(), "{:?}", sewn.report.left);
    let body = &sewn.done.body;
    assert_eq!(body.faces().count(), 3);
    assert_eq!(body.edges().count(), 10);
    // Only the outer boundary (seven pieces) stays open.
    assert_eq!(open_edges(body).len(), 7);
    let area = |b: &Brep| {
        let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
        mass(
            b,
            &spec,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .area
    };
    let one = scx_make::nurbs_sheet(whole.clone(), None, &mut plain.cx(&doc)).unwrap();
    let (got, want) = (area(body), area(&one.body));
    assert!((got - want).abs() <= 1e-10 * want, "{got} vs {want}");
    assert_eq!(
        patch_sheet(&[], &mut plain.cx(&doc)).map(|_| ()),
        Err(PatchSheetError::Empty)
    );
}
