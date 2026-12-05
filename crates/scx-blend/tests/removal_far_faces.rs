// Written for solidcorex. Apache-2.0.
//! A ring round deleted beside a face that crosses the surfaces the heal extends far from the
//! round (PF1129, the pin's `wr605_ring_fillet_fixtures.rs` `nurb_fillet`): the face's
//! vertices lie on both sides of an extended carrier, but its surface keeps out of the round's
//! box, so it cannot meet the patch there and the heal goes on.
//!
//! The cup: the ball of radius 5 about the origin less the bore of radius 9/2 down to `z = 0`,
//! with a boss of radius 2 up to `z = 3` on its floor, the boss's root rounded 1/5. The ball's
//! face runs from the bore's rim (`z > 0`) to its pole (`z = -5`), so it crosses the floor's
//! plane and the boss's cylinder, each far from the round, whose box lies inside the ball.
//! The round deleted gives back the cup and boss without it.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::{
    DeleteRefusal, DeleteUnsupported, LocalCause, LocalError, LocalRefusal, delete_faces,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::hypot;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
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
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn upright(z: f64) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, z),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The cup with its boss, sharp.
fn cup() -> Brep {
    let doc = Document::default();
    let ball = made::sphere(&upright(0.0), mm(5.0), &doc).unwrap().body;
    let bore = made::cylinder(&upright(0.0), mm(4.5), mm(6.0), &doc)
        .unwrap()
        .body;
    let boss = made::cylinder(&upright(-1.0), mm(2.0), mm(4.0), &doc)
        .unwrap()
        .body;
    let cup = with_cx(|cx| boolean(&ball, &bore, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&cup, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The boss's root: the edges on the floor at radius 2.
fn root(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let q = curve.point(interval.mid());
            q.z.abs() < 1e-9 && (hypot(q.x, q.y) - 2.0).abs() < 1e-9
        })
        .map(scx_brep::Edge::id)
        .collect()
}

#[test]
fn a_ring_round_beside_a_ball_crossing_its_floor_far_off_comes_off() {
    let sharp = cup();
    let edges = root(&sharp);
    assert!(!edges.is_empty());
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(0.2)),
        section: Section::Circle,
    };
    let rounded = with_cx(|cx| blend(&sharp, &[ask], cx)).unwrap().done.body;
    let tori: Vec<FaceId> = rounded
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert!(!tori.is_empty());
    let done = with_cx(|cx| delete_faces(&rounded, &tori, cx)).unwrap();
    let class = with_cx(|cx| {
        scx_check::check(&done.body, cx, Scope::Import)
            .unwrap()
            .class
    });
    assert_eq!(class, Class::Solid);
    assert_eq!(done.body.faces().count(), sharp.faces().count());
    let (v, want) = (vol(&done.body), vol(&sharp));
    assert!((v - want).abs() <= 1e-9 * want, "{v} != {want}");
}

/// A cube of side 1/20 hanging in the air over the round (its centre `(2.15, 0, 0.15)`,
/// inside the round's ball, a second lump of the body) lies in a piece of the round's
/// reach: no certificate shows it apart, so the deletion still names it and refuses.
#[test]
fn a_ring_round_with_a_lump_inside_its_reach_is_refused() {
    let sharp = cup();
    let edges = root(&sharp);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(0.2)),
        section: Section::Circle,
    };
    let rounded = with_cx(|cx| blend(&sharp, &[ask], cx)).unwrap().done.body;
    let doc = Document::default();
    let at = Frame::new(
        Point3::new(2.125, -0.025, 0.125),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cube = made::block(&at, [mm(0.05), mm(0.05), mm(0.05)], &doc)
        .unwrap()
        .body;
    let body = with_cx(|cx| boolean(&rounded, &cube, BooleanOp::Union, cx))
        .unwrap()
        .body;
    let tori: Vec<FaceId> = body
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Torus(_)))
        .map(scx_brep::Face::id)
        .collect();
    let lump: Vec<FaceId> = body
        .faces()
        .filter(|f| {
            f.bounding_box()
                .is_some_and(|b| b.max_length() < 0.1 && b.min().x > 2.0)
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(lump.len(), 6);
    let err = with_cx(|cx| delete_faces(&body, &tori, cx)).unwrap_err();
    let named = match &err {
        LocalError::Unsupported(LocalCause::Delete(DeleteUnsupported::MeetsOtherFaces {
            faces,
        })) => faces.clone(),
        LocalError::Refused(LocalRefusal::Delete(
            DeleteRefusal::PatchIntersectsFace { face } | DeleteRefusal::PatchEnclosesFace { face },
        )) => vec![*face],
        other => panic!("{other:?}"),
    };
    assert!(named.iter().all(|f| lump.contains(f)), "{err:?}");
}
