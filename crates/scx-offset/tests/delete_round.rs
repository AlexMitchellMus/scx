// Written for solidcorex. Apache-2.0.
//! A crossed arc rules out only one route across a removed fillet.
#![allow(clippy::unwrap_used, clippy::panic)]
use scx_brep::{
    Brep, Document, FaceId,
    op::{Cx, PlainCx, Scratch},
};
use scx_local::{DeleteRefusal, LocalError, LocalRefusal, Motion, ReplaceRefusal};
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    units::Length,
    vector3d::{Point3, Vec3},
};

use scx_surface::{Surface, blend::Section};
fn mm(x: f64) -> Length {
    Length::from_mm(x)
}
fn frame(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}
fn valid(b: &Brep, cx: &mut Cx<'_>) -> f64 {
    let c = scx_check::check(b, cx, scx_check::Scope::Full).unwrap();
    assert!(c.is_clean() && c.class == scx_check::Class::Solid, "{c:?}");
    scx_check::contract(b, cx, scx_check::Contacts::Manifold).unwrap();
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}
use scx_blend::{BlendAsk, Size};

#[test]
fn only_one_pair_of_opposite_faces_has_to_close() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    // The two flats cut a bar into two arcs and two chords at each
    // end. Tilt one of the cylindrical patches away from the other.
    let bar = scx_make::cylinder(&frame(0., 0., -12.), mm(10.), mm(24.), cx)
        .unwrap()
        .body;
    let block = scx_make::block(&frame(-8., -14., -8.), [23., 23.9, 16.].map(mm), cx)
        .unwrap()
        .body;
    let cut = scx_boolean::boolean(&block, &bar, scx_boolean::BooleanOp::Intersect, cx)
        .unwrap()
        .body;
    let wall = cut
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Cylinder(_))
                && f.uses().any(|u| u.start().point().y < 0.)
        })
        .unwrap()
        .id();
    for angle in [0.05, -0.05] {
        let by = Motion::TurnThenShift {
            point: Point3::ORIGIN,
            axis: Vec3::Y.normalized().unwrap(),
            angle,
            shift: Vec3::new(0.6, 0.1, 0.),
        };
        let stock = scx_local::move_faces(&cut, &[wall], by, cx).unwrap().body;
        // The chord at x = z = -8 joins the arcs. Restoring it
        // extends both arcs. Extending the walls to one another
        // instead can run one arc past its far end.
        let edge = stock
            .edges()
            .find(|e| {
                [e.start(), e.end()]
                    .iter()
                    .all(|v| (v.point().z + 8.).abs() < 1e-6 && (v.point().x + 8.).abs() < 1e-6)
            })
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![edge],
            size: Size::Radius(mm(0.3)),
            section: Section::Circle,
        };
        let b = scx_blend::blend(&stock, &[ask], cx).unwrap().done.body;
        let id = b
            .faces()
            .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius().mm()<1.))
            .unwrap()
            .id();
        let back = scx_local::delete_faces(&b, &[id], cx).unwrap().body;
        assert!((valid(&back, cx) - valid(&stock, cx)).abs() < 1e-7);
        assert_eq!(stock.faces().len(), back.faces().len());
        assert_eq!(stock.edges().len(), back.edges().len());
        assert_eq!(stock.vertices().len(), back.vertices().len());
        for v in stock.vertices() {
            assert!(
                back.vertices()
                    .any(|w| (w.point() - v.point()).length() < 1e-7)
            );
        }
    }
}

/// The part between `y = -1.6` and `y = -1` of two discs of radius 10, 16 apart, or of the one
/// right of a flat wall at `x = 8`. Its two ends lean in on each other and meet over the line
/// `y = at`. With it the face at `y = -1`.
fn sliver(flat: bool, at: f64, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let left = if flat { 8. } else { 5. };
    let points: Vec<Point3> = [-1., 1.]
        .iter()
        .flat_map(|side| {
            [(left, -1.6), (11., -1.6), (11., -1.), (left, -1.)]
                .map(|(x, y)| Point3::new(x, y, side * (at - y)))
        })
        .collect();
    let loops = [
        [3, 2, 1, 0],
        [4, 5, 6, 7],
        [0, 1, 5, 4],
        [1, 2, 6, 5],
        [2, 3, 7, 6],
        [3, 0, 4, 7],
    ]
    .map(|l| l.to_vec());
    let mut body = scx_make::polyhedron(&points, &loops, cx).unwrap().body;
    for &x in if flat { &[0.][..] } else { &[0., 16.] } {
        let bar = scx_make::cylinder(&frame(x, 0., -20.), mm(10.), mm(40.), cx)
            .unwrap()
            .body;
        body = scx_boolean::boolean(&body, &bar, scx_boolean::BooleanOp::Intersect, cx)
            .unwrap()
            .body;
    }
    let top = body
        .faces()
        .find(|f| f.uses().all(|u| (u.start().point().y + 1.).abs() < 1e-9))
        .unwrap()
        .id();
    (body, top)
}

/// The volume of the sliver with a flat wall run on up to `y = at`: the ends' distance
/// `2 (at - y)` over the width `s - 8`, `s = sqrt(100 - y^2)`.
fn right_of_eight(at: f64) -> f64 {
    let part = |y: f64| {
        let s = (100. - y * y).sqrt();
        let width = 0.5 * (y * s + 100. * scx_num::fmath::asin(y / 10.)) - 8. * y;
        let moment = -s * s * s / 3. - 4. * y * y;
        2. * (at * width - moment)
    };
    part(at) - part(-1.6)
}

/// The two walls meet at `y = 6` and `y = -6`. The nearer place, `-6`, lies past the far ends of
/// the short arcs, which says nothing of the other. Ends that meet below `y = 6` close the body.
/// Ends that meet above it do so only past the walls' ridge, where each end's boundary has
/// crossed itself: that is refused, not built.
#[test]
fn a_pair_that_closes_past_the_other_ones_ridge_does_not_stand_in_for_it() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for at in [0., 2.5, 5.9] {
        let (body, top) = sliver(false, at, cx);
        let back = scx_local::delete_faces(&body, &[top], cx).unwrap().body;
        // The discs' common width is twice the one right of `x = 8`.
        let want = 2. * right_of_eight(at);
        let got = valid(&back, cx);
        assert!((got - want).abs() < 1e-8 * want, "{at}: {got} {want}");
        assert_eq!(back.faces().len(), 5, "{at}");
    }
    for at in [6.1, 8., 26.] {
        let (body, top) = sliver(false, at, cx);
        let got = scx_local::delete_faces(&body, &[top], cx).map(|d| d.body.faces().len());
        assert!(
            matches!(
                got,
                Err(LocalError::Refused(LocalRefusal::Replace(
                    ReplaceRefusal::EndsPassed { .. }
                )))
            ),
            "{at}: {got:?}"
        );
    }
}

/// Beside a flat wall it is that wall's straight edges the nearer place, `y = -6`, lies past: the
/// walls give no closure at all, and the ends' was taken with nothing said (row PF10921).
#[test]
fn a_closure_alone_does_not_run_through_the_other_pairs_ridge() {
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    for at in [0., 2.5, 5.9] {
        let (body, top) = sliver(true, at, cx);
        let back = scx_local::delete_faces(&body, &[top], cx).unwrap().body;
        let (got, want) = (valid(&back, cx), right_of_eight(at));
        assert!((got - want).abs() < 1e-8 * want, "{at}: {got} {want}");
        assert_eq!(back.faces().len(), 5, "{at}");
    }
    for at in [6.1, 8., 26.] {
        let (body, top) = sliver(true, at, cx);
        let got = scx_local::delete_faces(&body, &[top], cx).map(|d| d.body.faces().len());
        assert!(
            matches!(
                got,
                Err(LocalError::Refused(LocalRefusal::Delete(
                    DeleteRefusal::GapDoesNotClose { .. }
                )))
            ),
            "{at}: {got:?}"
        );
    }
}
