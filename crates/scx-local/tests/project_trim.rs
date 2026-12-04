// Written for solidcorex. Apache-2.0.
//! `project_and_trim` (the pin's `SmBrep::ProjectAndTrim`, research 88 PT310) judged against
//! closed forms on a 10 mm cube `[0, 10]^3`:
//!
//! - a line across the top at `y = 4` swept along `-z` splits the top, bottom and both `x`
//!   faces; keeping the reference's side (`y < 4`) leaves area 260, deleting it leaves 340,
//!   and a split keeps every face (area 600, ten faces);
//! - a whole circle of radius 3 about the cube's middle, swept along `-z`, cuts a disk from
//!   the top and the bottom; with the reference over the middle the two disks are kept
//!   (area `18 pi`) or taken away (area `600 - 18 pi`);
//! - the refusals: a direction of no length, a line along the direction, a reference point
//!   on the curve as the direction sees it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::common;

use core::f64::consts::{PI, TAU};

use common::{doc, mm, plain, rel, total_area, with_cx};
use scx_brep::Brep;
use scx_brep::op::PlainCx;
use scx_curve::{Circle, Curve, Line};
use scx_local::{
    ProjectTrim, ProjectTrimError, ProjectTrimRefusal, ProjectTrimmed, project_and_trim,
};
use scx_make::block;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};

fn cube() -> Brep {
    block(
        &plain(),
        [mm(10.0), mm(10.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc()),
    )
    .unwrap()
    .body
}

fn across() -> (Curve, Extent1d) {
    let l = Line::through(Point3::new(-1.0, 4.0, 20.0), Point3::new(11.0, 4.0, 20.0)).unwrap();
    (Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap())
}

fn ring() -> (Curve, Extent1d) {
    let f = Frame::new(Point3::new(5.0, 5.0, 20.0), Vec3::Z, Vec3::X).unwrap();
    let c = Circle::new(f, mm(3.0), Sense::Forward).unwrap();
    (Curve::Circle(c), Extent1d::new(0.0, TAU).unwrap())
}

fn run(
    (curve, extent): (Curve, Extent1d),
    along: Vec3,
    reference: Point3,
    trim: ProjectTrim,
) -> Result<ProjectTrimmed, ProjectTrimError> {
    let b = cube();
    with_cx(|cx| project_and_trim(&b, &curve, extent, along, reference, trim, cx))
}

#[track_caller]
fn area_is(r: &ProjectTrimmed, want: f64) {
    let got = total_area(&r.done.body);
    assert!(rel(got, want) < 1e-9, "area {got} vs {want}");
}

const DOWN: Vec3 = Vec3::new(0.0, 0.0, -1.0);

#[test]
fn a_line_split_cuts_four_faces_and_keeps_them_all() {
    let r = run(
        across(),
        DOWN,
        Point3::new(5.0, 2.0, 15.0),
        ProjectTrim::Split,
    )
    .unwrap();
    assert_eq!(r.done.body.faces().len(), 10);
    assert!(r.removed.is_empty());
    area_is(&r, 600.0);
}

#[test]
fn a_line_keeps_the_reference_side() {
    let r = run(
        across(),
        DOWN,
        Point3::new(5.0, 2.0, 15.0),
        ProjectTrim::KeepPoint,
    )
    .unwrap();
    assert_eq!(r.done.body.faces().len(), 5);
    area_is(&r, 260.0);
    // Every face left lies at y <= 4.
    for v in r.done.body.vertices() {
        assert!(v.point().y <= 4.0 + 1e-9, "{:?}", v.point());
    }
}

#[test]
fn a_line_deletes_the_reference_side() {
    let r = run(
        across(),
        DOWN,
        Point3::new(5.0, 2.0, 15.0),
        ProjectTrim::DeletePoint,
    )
    .unwrap();
    assert_eq!(r.done.body.faces().len(), 5);
    area_is(&r, 340.0);
    for v in r.done.body.vertices() {
        assert!(v.point().y >= 4.0 - 1e-9, "{:?}", v.point());
    }
}

#[test]
fn the_side_follows_the_reference_not_the_curve_direction() {
    // The same line run the other way: the reference still picks y < 4.
    let l = Line::through(Point3::new(11.0, 4.0, 20.0), Point3::new(-1.0, 4.0, 20.0)).unwrap();
    let c = (Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap());
    let r = run(c, DOWN, Point3::new(5.0, 2.0, 15.0), ProjectTrim::KeepPoint).unwrap();
    area_is(&r, 260.0);
}

#[test]
fn a_circle_keeps_the_two_disks_under_it() {
    let r = run(
        ring(),
        DOWN,
        Point3::new(5.0, 5.0, 15.0),
        ProjectTrim::KeepPoint,
    )
    .unwrap();
    assert_eq!(r.done.body.faces().len(), 2);
    area_is(&r, 18.0 * PI);
}

#[test]
fn a_circle_deletes_the_two_disks_under_it() {
    let r = run(
        ring(),
        DOWN,
        Point3::new(5.0, 5.0, 15.0),
        ProjectTrim::DeletePoint,
    )
    .unwrap();
    assert_eq!(r.done.body.faces().len(), 6);
    area_is(&r, 600.0 - 18.0 * PI);
}

#[test]
fn the_refusals() {
    let at = Point3::new(5.0, 2.0, 15.0);
    let refused = |r: Result<ProjectTrimmed, ProjectTrimError>| match r {
        Err(ProjectTrimError::Refused(why)) => why,
        other => panic!("{other:?}"),
    };
    assert_eq!(
        refused(run(across(), Vec3::ZERO, at, ProjectTrim::KeepPoint)),
        ProjectTrimRefusal::Direction
    );
    let up = Line::through(Point3::new(5.0, 5.0, 20.0), Point3::new(5.0, 5.0, 30.0)).unwrap();
    assert_eq!(
        refused(run(
            (Curve::Line(up), Extent1d::new(0.0, 1.0).unwrap()),
            DOWN,
            at,
            ProjectTrim::KeepPoint
        )),
        ProjectTrimRefusal::AlongDirection
    );
    // Over the line as the direction sees it.
    assert_eq!(
        refused(run(
            across(),
            DOWN,
            Point3::new(5.0, 4.0, 15.0),
            ProjectTrim::KeepPoint
        )),
        ProjectTrimRefusal::ReferenceOpen
    );
}
