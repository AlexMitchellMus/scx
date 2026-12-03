// Written for solidcorex. Apache-2.0.
//! `Draft::finish` refuses a closed solid that is inside out (task CO23, research 74 §100):
//! each body the constructors make, with every face's two sides swapped, is the same surface
//! with the solid on the outside, and finishing it is refused by the shell's orientation.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_1_SQRT_2;
use scx_brep::op::PlainCx;

use scx_brep::{Brep, Document, FaceId, FinishCause, OrientationCause, RegionId};
use scx_make::{block, block_with_cavity, cylinder, nurbs_solid};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn world() -> Frame {
    Frame::new(
        Point3::new(3.0, -2.0, 1.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// `body` finished again as it is, and with the faces in `flip` (every face if `None`) turned
/// over; the second refusal's cause.
fn flipped(body: &Brep, flip: Option<&[FaceId]>) -> Result<(), FinishCause> {
    let mut d = body.edit();
    let ids: Vec<FaceId> = d.faces().map(scx_brep::Face::id).collect();
    for id in ids
        .into_iter()
        .filter(|i| flip.is_none_or(|f| f.contains(i)))
    {
        d.face_mut(id).unwrap().sides.swap(0, 1);
    }
    d.finish(&Document::default())
        .map(|_| ())
        .map_err(|e| e.cause)
}

fn assert_whole_and_inward(body: &Brep, what: &str) {
    assert!(
        body.edit().finish(&Document::default()).is_ok(),
        "{what}: the body as made"
    );
    match flipped(body, None) {
        Err(FinishCause::Orientation(OrientationCause::Inward { region, volume, .. })) => {
            assert_eq!(region, RegionId::OUTSIDE, "{what}");
            assert!(volume > 0.0, "{what}: {volume}");
        }
        other => panic!("{what}: wanted inward_shell, got {other:?}"),
    }
}

#[test]
fn an_inside_out_block_is_refused() {
    let made = block(
        &world(),
        [mm(4.0), mm(5.0), mm(6.0)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_whole_and_inward(&made.body, "block");
}

#[test]
fn an_inside_out_cylinder_is_refused() {
    let made = cylinder(
        &world(),
        mm(3.0),
        mm(7.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_whole_and_inward(&made.body, "cylinder");
}

fn nurbs_ball(r: f64, at: [f64; 3]) -> NurbsSurface<3> {
    let h = FRAC_1_SQRT_2;
    let circle = [
        ([1.0, 0.0], 1.0),
        ([1.0, 1.0], h),
        ([0.0, 1.0], 1.0),
        ([-1.0, 1.0], h),
        ([-1.0, 0.0], 1.0),
        ([-1.0, -1.0], h),
        ([0.0, -1.0], 1.0),
        ([1.0, -1.0], h),
        ([1.0, 0.0], 1.0),
    ];
    let meridian = [
        ([0.0, -1.0], 1.0),
        ([1.0, -1.0], h),
        ([1.0, 0.0], 1.0),
        ([1.0, 1.0], h),
        ([0.0, 1.0], 1.0),
    ];
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for (c, w) in circle {
        for (m, v) in meridian {
            points.push([
                at[0] + r * m[0] * c[0],
                at[1] + r * m[0] * c[1],
                at[2] + r * m[1],
            ]);
            weights.push(w * v);
        }
    }
    let u = KnotVector::new(
        2,
        vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
    )
    .unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(
        u,
        v,
        Net::new(9, 5, points).unwrap(),
        Some(Net::new(9, 5, weights).unwrap()),
    )
    .unwrap()
}

#[test]
fn an_inside_out_nurbs_ball_is_refused() {
    // The case the task names: the ball's one face, with the solid put on its outer side.
    let made = nurbs_solid(
        nurbs_ball(5.0, [40.0, 0.0, 0.0]),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    assert_whole_and_inward(&made.body, "nurbs ball");
}

fn seg(a: [f64; 2], b: [f64; 2]) -> Segment {
    Segment::line(Point2::from(a), Point2::from(b))
}

fn quarter(a: f64, c: f64, s: [f64; 2], e: [f64; 2]) -> Segment {
    let (major, ratio) = if a >= c {
        (Vec2::new(a, 0.0), c / a)
    } else {
        (Vec2::new(0.0, c), a / c)
    };
    Segment::ellipse(
        Point2::new(0.0, 0.0),
        major,
        ratio,
        [Point2::from(s), Point2::from(e)],
        Sense::Forward,
    )
}

fn cavity_cases() -> Vec<(&'static str, Vec<Segment>)> {
    vec![
        (
            "cylindrical cavity",
            vec![
                seg([0.0, -2.0], [3.0, -2.0]),
                seg([3.0, -2.0], [3.0, 4.0]),
                seg([3.0, 4.0], [0.0, 4.0]),
                seg([0.0, 4.0], [0.0, -2.0]),
            ],
        ),
        (
            "spheroidal cavity",
            vec![
                quarter(6.0, 3.0, [0.0, -3.0], [6.0, 0.0]),
                quarter(6.0, 3.0, [6.0, 0.0], [0.0, 3.0]),
                seg([0.0, 3.0], [0.0, -3.0]),
            ],
        ),
    ]
}

#[test]
fn a_cavity_turned_inside_out_is_refused_by_its_own_region() {
    let doc = Document::default();
    for (what, segments) in cavity_cases() {
        let region = Region::new(segments, vec![], doc.resolution()).unwrap();
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let cube = Frame::new(
            Point3::new(-10.0, -10.0, -10.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let made = block_with_cavity(
            &cube,
            [mm(20.0); 3],
            &region,
            &frame,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        assert!(made.body.edit().finish(&doc).is_ok(), "{what}");
        // The faces that bound a void other than the outside.
        let mut d = made.body.edit();
        let ids: Vec<FaceId> = d.faces().map(scx_brep::Face::id).collect();
        let mut walls = Vec::new();
        for id in ids {
            let sides = d.face_mut(id).unwrap().sides;
            let regions = sides.map(|s| d.shell_mut(s).unwrap().region);
            if regions.iter().all(|&r| r != RegionId::OUTSIDE) {
                walls.push(id);
            }
        }
        assert!(!walls.is_empty(), "{what}");
        match flipped(&made.body, Some(&walls)) {
            Err(FinishCause::Orientation(OrientationCause::Inward { region, volume, .. })) => {
                assert_ne!(region, RegionId::OUTSIDE, "{what}");
                assert!(volume < 0.0, "{what}: {volume}");
            }
            other => panic!("{what}: wanted inward_shell, got {other:?}"),
        }
        // The whole body turned over is refused by the outside.
        assert_whole_and_inward(&made.body, what);
    }
}

#[test]
fn finishing_unoriented_accepts_it_and_an_edit_cannot_launder_it() {
    let doc = Document::default();
    let made = block(
        &world(),
        [mm(4.0), mm(5.0), mm(6.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let mut d = made.body.edit();
    let ids: Vec<FaceId> = d.faces().map(scx_brep::Face::id).collect();
    for id in ids {
        d.face_mut(id).unwrap().sides.swap(0, 1);
    }
    let (inside_out, _) = d.finish_unoriented(&doc).unwrap();
    // A draft of it, written nowhere, is still checked whole.
    match inside_out.edit().finish(&doc) {
        Err(e) => assert_eq!(e.name(), "inward_shell"),
        Ok(_) => panic!("an unoriented body was finished as oriented"),
    }
    // The oriented body's edit, written nowhere, still finishes.
    assert!(made.body.edit().finish(&doc).is_ok());
}
