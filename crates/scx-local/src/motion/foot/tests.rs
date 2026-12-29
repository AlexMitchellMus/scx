// Written for solidcorex. Apache-2.0.
//! What the reads of [`super::foot`] are held to: the translation, what counts as tangent, and the work.

use super::*;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_make::Span;
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Region, Segment};
use scx_surface::{Cylinder, Plane, Sphere, Torus};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// t2 1381D: a move so long along the round that its rounding is more than the zone does not take the
/// round off its wall with it.
#[test]
fn no_wall_is_left_by_more_than_the_zone_however_long_the_move() {
    let zone = 1.0e-5;
    let far = f64::from(1_u32 << 28);
    for (off, up, along) in [
        (1.0e-4, 1.0, far),
        (-1.0e-4, 1.0, far),
        (1.0e-4, -1.0, -far),
        (1.0e-4, 1.0, 0.0),
        (1.0e-4, 1.0, 1024.0 * far),
    ] {
        let t = Vec3::new(off, up, along);
        let asks = Asks {
            walls: vec![(X, 0.0)],
            moved: vec![(Y, up)],
            whole: false,
        };
        let by = asks.translation(t, zone).unwrap();
        assert!(
            by.x.abs() <= zone && (by.y - up).abs() <= zone,
            "{t:?}: {by:?}"
        );
        // A curved face asked for with it goes all the way or not at all.
        let whole = Asks {
            whole: true,
            ..asks
        };
        assert_eq!(whole.translation(t, zone), None, "{t:?}");
    }
    // Along the wall to rounding the move asked for is the move made, bit for bit.
    let t = Vec3::new(1.0e-9, 1.0, far);
    for whole in [false, true] {
        let asks = Asks {
            walls: vec![(X, 0.0)],
            moved: vec![(Y, 1.0)],
            whole,
        };
        assert_eq!(asks.translation(t, zone), Some(t));
    }
}

/// The circle of a ball of radius 2 on every surface it rolls out, a horn torus's among them, and none
/// where the circle, its size or its plane is off by what a crease of 5e-5 would be.
#[test]
fn a_circle_of_the_ball_is_told_from_one_a_hair_off() {
    let at = |o: Point3, z: Vec3, x: Vec3| Frame::new(o, z, x).unwrap();
    let c = Point3::new(12.0, 7.0, 3.0);
    let r = mm(2.0);
    for sense in [Sense::Forward, Sense::Reversed] {
        let mut on: Vec<Surface> = vec![
            Surface::Sphere(Sphere::new(at(c, Z, X), r, sense).unwrap()),
            Surface::Cylinder(Cylinder::new(at(c + Y * 40.0, Y, X), r, sense).unwrap()),
            Surface::Torus(Torus::horn(at(c - X * 2.0, Z, X), r, sense).unwrap()),
        ];
        let major = mm(5.0);
        on.push(Surface::Torus(
            Torus::new(at(c - X * 5.0, Z, X), major, r, sense).unwrap(),
        ));
        for s in &on {
            let circle = |o: Point3, z: Vec3, r: f64| {
                Circle::new(at(o, z, X), mm(r), Sense::Forward).unwrap()
            };
            assert_eq!(ball_of(s, &circle(c, Y, 2.0)), Some(sense.sign()), "{s:?}");
            assert_eq!(ball_of(s, &circle(c + X * 1.0e-4, Y, 2.0)), None, "{s:?}");
            assert_eq!(ball_of(s, &circle(c, Y, 2.0001)), None, "{s:?}");
            if !matches!(s, Surface::Sphere(_)) {
                let tilted = (Y + Z * 5.0e-5) * (1.0 / (Y + Z * 5.0e-5).length());
                assert_eq!(ball_of(s, &circle(c, tilted, 2.0)), None, "{s:?}");
            }
        }
        let flat = Surface::Plane(Plane::new(at(c, Z, X)));
        let circle = Circle::new(at(c, Y, X), r, Sense::Forward).unwrap();
        assert_eq!(ball_of(&flat, &circle), None);
    }
}

/// A plate with a rib whose foot is rounded by 2, `slots` slots across the floor and into the round,
/// so that the round meets the floor `slots + 1` times. With it the floor.
fn split(slots: u32) -> (Brep, FaceId) {
    let doc = scx_brep::Document::default();
    let mut own = PlainCx::new();
    let mut cx = own.cx(&doc);
    let p = Point2::new;
    let long = 2.0 * f64::from(slots) + 2.0;
    let (foot, up) = (p(28.0, 20.0), p(30.0, 22.0));
    let corners = [p(38.0, 32.0), p(38.0, 0.0), p(0.0, 0.0), p(0.0, 20.0)];
    let sides = vec![
        Segment::arc(p(28.0, 22.0), foot, up, Sense::Forward),
        Segment::line(up, p(30.0, 32.0)),
        Segment::line(p(30.0, 32.0), corners[0]),
        Segment::line(corners[0], corners[1]),
        Segment::line(corners[1], corners[2]),
        Segment::line(corners[2], corners[3]),
        Segment::line(corners[3], foot),
    ];
    // Clockwise as drawn: turned round for the outline.
    let sides = sides.into_iter().rev().map(|s| s.reversed()).collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(long));
    let mut body = scx_make::extrude(&region, &Frame::WORLD, span, &mut cx)
        .unwrap()
        .body;
    for i in 0..slots {
        let from = Point3::new(20.0, 15.0, 1.5 + 2.0 * f64::from(i));
        let at = Frame::new(from, Z, X).unwrap();
        let tool = scx_make::block(&at, [9.0, 10.0, 1.0].map(mm), &mut cx).unwrap();
        body = boolean(&body, &tool.body, BooleanOp::Subtract, &mut cx)
            .unwrap()
            .body;
    }
    let mut floors = body.faces().filter(|f| {
        matches!(f.surface(), Surface::Plane(p)
            if p.frame().z().y.abs() > 0.5 && (p.frame().origin().y - 20.0).abs() < 1e-9)
    });
    let floor = floors.next().unwrap().id();
    assert!(floors.next().is_none());
    drop(floors);
    (body, floor)
}

fn read(b: &Brep, f: FaceId, budget: &mut Budget, stop: &Stop) -> Result<Option<Foot>, LocalError> {
    let doc = scx_brep::Document::default();
    let settings = scx_brep::op::Settings::new();
    let mut scratch = Scratch::new();
    let cx = Cx::new(&doc, &settings, &mut scratch, stop, &scx_brep::op::NoTrace);
    foot(b, &BTreeSet::from([f]), Y, budget, &cx)
}

/// t2 1381D: a round that meets the floor in many pieces is read once, not once a piece. Each grant
/// short of the whole ends as spent within a unit or one tangency, the last contact's too, and a stop before
/// anything is paid.
#[test]
fn a_round_in_many_pieces_is_read_once_and_every_part_of_it_is_paid() {
    let mut works = Vec::new();
    for slots in [8, 16, 32] {
        let (b, floor) = split(slots);
        let mut budget = Budget::unlimited();
        let found = read(&b, floor, &mut budget, &Stop::new()).unwrap().unwrap();
        assert_eq!(found.rounds.len(), 1);
        works.push(budget.used());
    }
    // Linear in the pieces: twice as many cost at most twice as much and a little.
    assert!(works.windows(2).all(|w| w[1] <= 2 * w[0] + 16), "{works:?}");
    let (b, floor) = split(8);
    for grant in 0..works[0] {
        let mut budget = Budget::new(grant);
        match read(&b, floor, &mut budget, &Stop::new()) {
            Err(e) => assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}: {e:?}"),
            Ok(_) => panic!("{grant} of {} was enough", works[0]),
        }
    }
    let stop = Stop::new();
    stop.set();
    let mut budget = Budget::unlimited();
    let stopped = read(&b, floor, &mut budget, &stop);
    assert!(matches!(stopped, Err(LocalError::Stopped)));
    assert_eq!(budget.used(), 0);
}
