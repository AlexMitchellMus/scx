// Written for solidcorex. Apache-2.0.
//! brep-bench sweep/helical-pipe-round-ends (row PF1551): a disk of radius 1 swept three
//! turns along a helix of radius 10 rising 5 a turn, with a ball of the pipe's radius on
//! each end. Each ball touches the wall along the end circle and lies inside the pipe behind
//! it, so it adds its outer half: the pipe by Pappus (the disk's area times the helix's
//! length) and a ball's volume. The pin builds it with 3 faces.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Region, Segment};

const RISE: f64 = 5.0 / TAU;

fn pipe(doc: Document) -> Brep {
    let disk = Region::new(
        vec![Segment::circle(Point2::new(0.0, 0.0), 1.0, Sense::Forward)],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let path = Path::new(
        &[Piece::Helix {
            centre: Point3::ORIGIN,
            axis: UnitVec3::Z,
            start: Point3::new(10.0, 0.0, 0.0),
            angle: 3.0 * TAU,
            rise: RISE,
        }],
        doc.resolution(),
    )
    .unwrap();
    let plane = Frame::new(
        Point3::new(10.0, 0.0, 0.0),
        Vec3::new(0.0, 10.0, RISE),
        Vec3::X,
    )
    .unwrap();
    sweep(
        &disk,
        &plane,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn ball(doc: Document, at: Point3) -> Brep {
    let f = Frame::new(at, Vec3::Z, Vec3::X).unwrap();
    scx_make::sphere(&f, Length::from_mm(1.0), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

#[test]
fn a_helical_pipe_with_a_ball_on_each_end_is_united() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let p = pipe(doc);
    let first = boolean(
        &p,
        &ball(doc, Point3::new(10.0, 0.0, 0.0)),
        BooleanOp::Union,
        &mut cx,
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .body;
    let body = boolean(
        &first,
        &ball(doc, Point3::new(10.0, 0.0, 15.0)),
        BooleanOp::Union,
        &mut cx,
    )
    .unwrap_or_else(|e| panic!("{e:?}"))
    .body;
    assert_eq!(body.faces().len(), 3);
    let found = scx_check::check(&body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert_eq!(found.class, Class::Solid);
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    let m = mass(
        &body,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let length = 3.0 * fmath::hypot(TAU * 10.0, 5.0);
    let v = PI * length + 4.0 * PI / 3.0;
    assert!(
        (m.volume - v).abs() <= 1e-9 * v,
        "volume {} want {v}",
        m.volume
    );
}
