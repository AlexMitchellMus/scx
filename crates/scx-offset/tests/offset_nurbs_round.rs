// Written for solidcorex. Apache-2.0.
//! A NURBS round all the way round a boss follows its moved wall (row `PF1448`, SolidCraft's
//! #3468 rig case "offset-face-boss-wall-next-to-fillet"): the round is read the pin's way at
//! samples (`identify_fillet`), its rails' tangency proved across the net's own seam, and it is
//! taken off and made again at its radius on the moved wall, as the pin's offset puts it back.
//! The body's volume is the closed form (Pappus): a 60 x 40 x 10 block, a boss of radius `R`
//! and height 10, its foot rounded by 2.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, Size as AskSize, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_local::blend::{Identified, Recognised, RoundKind, identify};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_offset::{Join, offset_faces};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The foot round's radius.
const ROUND: f64 = 2.0;
/// The boss's radius.
const BOSS: f64 = 10.0;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The closed form: block, boss of radius `r` and the foot round about it (Pappus: the
/// corner region's area `A = ρ² (1 − π/4)`, its centroid `d = ρ³ (5/6 − π/4) / A` from the
/// wall).
fn closed_form(r: f64) -> f64 {
    let a = ROUND * ROUND * (1.0 - PI / 4.0);
    let d = ROUND * ROUND * ROUND * (5.0 / 6.0 - PI / 4.0) / a;
    24_000.0 + PI * r * r * 10.0 + 2.0 * PI * (r + d) * a
}

/// The block with its boss, the foot rounded by [`ROUND`], and the round's torus put on its
/// NURBS image over the face's box (a net closed round the boss, as SolidCraft's record has
/// it).
fn bossed() -> (Brep, FaceId, FaceId) {
    let doc = Document::default();
    let up = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let block = scx_make::block(
        &Frame::WORLD,
        [mm(60.0), mm(40.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let axis = Frame::new(Point3::new(30.0, 20.0, 10.0), up, x).unwrap();
    let boss = scx_make::cylinder(&axis, mm(BOSS), mm(10.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&block, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let foot = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let p = curve.point(interval.mid());
                (p.z - 10.0).abs() < 1e-9
                    && ((p - Point3::new(30.0, 20.0, 10.0)).length() - BOSS).abs() < 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![foot],
        size: AskSize::Radius(mm(ROUND)),
        section: Section::Circle,
    };
    let body = with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done.body;
    let round = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Torus(_)))
        .unwrap()
        .id();
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap()
        .id();
    (as_nurbs(&body, round), round, wall)
}

/// The body with face `f`'s surface replaced by its NURBS image over the face's box.
fn as_nurbs(body: &Brep, f: FaceId) -> Brep {
    let face = body.face(f).unwrap();
    // A whole turn's box may pass its period by rounding: held to one turn.
    let b = face.uv_box().unwrap();
    let d = face.surface().domain();
    let held = |dom: &ParamDomain, e: Extent1d| match *dom {
        ParamDomain::Periodic { period, .. } if e.length() > period => {
            Extent1d::new(e.min(), e.min() + period).unwrap()
        }
        _ => e,
    };
    let over = Extent2d::from_intervals(held(&d.u, b.x_interval()), held(&d.v, b.y_interval()));
    let image = face.surface().to_nurbs(&over).unwrap();
    // its knots round the boss put on [0, 1] (a rounding from them), as SolidCraft's record
    // has them: the turn's length exact, so the net is proved closed (`with_period`)
    let unit = |axis: ParamAxis| {
        let kv = image.knot_vector(axis);
        let (lo, hi) = kv.ends();
        let knots = kv
            .knots()
            .iter()
            .map(|&k| ((k - lo) / (hi - lo)).clamp(0.0, 1.0))
            .collect();
        KnotVector::new(kv.degree(), knots).unwrap()
    };
    // and its last row of points the first's (they differ by the image's rounding)
    let mut points = image.points().clone();
    let mut weights = image.weights().cloned().unwrap();
    let last = points.rows().len() - 1;
    let first = points.row(0).unwrap().to_vec();
    points.row_mut(last).unwrap().copy_from_slice(&first);
    let first = weights.row(0).unwrap().to_vec();
    weights.row_mut(last).unwrap().copy_from_slice(&first);
    let image = NurbsSurface::new(
        unit(ParamAxis::U),
        image.knot_vector(ParamAxis::V).clone(),
        points,
        Some(weights),
    )
    .unwrap();
    let mut draft = body.clone().into_draft();
    draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// The NURBS round is read as a lone round of the boss's foot, at samples, its section a
/// circle of radius 2 between the wall and the top: its rails' tangency is proved along the
/// whole circle, which runs onto the net's seam.
#[test]
fn a_nurbs_round_round_a_boss_is_read_across_its_seam() {
    let (body, round, wall) = bossed();
    assert!(matches!(
        body.face(round).unwrap().surface(),
        Surface::Nurbs(_)
    ));
    let got = with_cx(|cx| identify(&body, round, cx)).unwrap();
    let Recognised::Found(chain) = got else {
        panic!("not read as a round: {got:?}");
    };
    assert_eq!(chain.faces(), &[round]);
    assert_eq!(chain.kinds(), &[RoundKind::Nurbs]);
    assert_eq!(chain.how(), Identified::Sampled);
    let r = chain.circles()[0].unwrap();
    assert!((r - ROUND).abs() < 1e-9, "{r}");
    assert!(chain.supports()[0].contains(&wall));
    assert_eq!(chain.supports()[0].len(), 2);
}

/// The boss's wall moved out by 1 and in by 1: the round follows at radius 2, and the body is
/// the closed form's at the moved radius (before `PF1448` the round stayed where it was and
/// the moved wall cut it: 55.6 mm³ short on growing). The round made again is recorded
/// owing the ribs' proof.
#[test]
fn a_nurbs_round_follows_the_boss_wall_it_rounds() {
    let (body, _, wall) = bossed();
    assert!((vol(&body) - closed_form(BOSS)).abs() < 1e-6 * closed_form(BOSS));
    for d in [1.0, -1.0] {
        let out = with_cx(|cx| offset_faces(&body, &[(wall, mm(d))], Join::Extend, cx))
            .unwrap()
            .body;
        let want = closed_form(BOSS + d);
        let got = vol(&out);
        assert!((got - want).abs() < 1e-6 * want, "d {d}: {got} vs {want}");
        assert_eq!(out.faces().count(), 9);
        let made = out
            .faces()
            .find(|f| matches!(f.surface(), Surface::Torus(_) | Surface::Procedural(_)))
            .expect("the round made again");
        assert!(made.uses().any(|u| {
            u.edge().accuracy().is_some_and(|a| {
                matches!(
                    a.basis,
                    Basis::Sampled {
                        owed: Owed::FilletRibs
                    }
                )
            })
        }));
    }
}
