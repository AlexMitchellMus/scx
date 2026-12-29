// Written for solidcorex. Apache-2.0.
use scx_brep::Document;
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_planar::{Region, Segment};
use scx_testkit::bodies::made;

use super::*;

const ZONE: f64 = 1e-5;

/// A round plate about (`x`, 0) of radius `r`, with a round hole of radius `hole` where that is not 0,
/// from `z` up to `z + 1`.
fn plate(x: f64, r: f64, hole: f64, z: f64) -> Brep {
    let doc = Document::default();
    let ring = |r: f64, sense| {
        let (c, on) = (Point2::new(x, 0.0), Point2::new(x + r, 0.0));
        vec![Segment::circle_seamed_at(c, r, on, sense).unwrap()]
    };
    let holes = (hole > 0.0).then(|| ring(hole, Sense::Reversed));
    let outline = ring(r, Sense::Forward);
    let region = Region::new(outline, holes.into_iter().collect(), doc.resolution()).unwrap();
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    let span = made::Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
    made::extrude(&region, &frame, span, &doc).unwrap().body
}

/// `lower` and `upper` as one body, as nets where `net`.
fn facing(lower: &Brep, upper: &Brep, net: bool) -> Brep {
    let as_asked = |b: &Brep| {
        if net {
            scx_bodyq::nurbs_twin(b, &[]).unwrap().body
        } else {
            b.clone()
        }
    };
    let mut draft = as_asked(lower).into_draft();
    draft.append(&as_asked(upper)).unwrap();
    let made = draft.finish(&Document::default());
    made.map_err(|u| u.cause).unwrap().0
}

/// What is said of the wall behind the lower plate's top (or, `down`, the upper one's underside), and
/// the units it took.
fn said(body: &Brep, down: bool, grant: u64, stop: &Stop) -> (Result<Wall, InsertError>, u64) {
    let face = body.faces().find(|f| {
        let up = f.inner_point().map(|p| p.z);
        let flat = f.bounding_box().unwrap();
        let level = flat.max().z - flat.min().z < 1e-3;
        level && up.is_some_and(|z| z.abs() < 1e-3) && {
            let mut b = Budget::unlimited();
            let read = Flats::default().of(body, *f, ZONE, &mut b, &Stop::new());
            (read.unwrap().unwrap().out.z < 0.0) == down
        }
    });
    let mut budget = Budget::new(grant);
    let mut flats = Flats::default();
    let said = wall(body, face.unwrap(), ZONE, &mut flats, &mut budget, stop);
    (said, budget.used())
}

/// Two discs facing each other: gone under the resolution, whichever of the two is the chamfer's and
/// however little they overlap; standing at the resolution and past it.
#[test]
fn a_wall_under_the_resolution_is_gone_and_one_of_it_stands() {
    for net in [false, true] {
        for (x, r) in [(0.0, 7.0), (0.0, 20.0), (16.0, 7.0)] {
            for (gap, want) in [
                (0.0, Wall::Gone),
                (5e-6, Wall::Gone),
                (9.995e-6, Wall::Gone),
                (1e-5, Wall::Stands),
                (1.0005e-5, Wall::Stands),
                (1e-3, Wall::Stands),
            ] {
                let upper = plate(0.0, 10.0, 0.0, 0.0);
                let body = facing(&plate(x, r, 0.0, -1.0 - gap), &upper, net);
                for down in [false, true] {
                    let got = said(&body, down, u64::MAX, &Stop::new()).0.unwrap();
                    assert_eq!(got, want, "net {net}, at {x}, {r}, gap {gap:e}, {down}");
                }
            }
        }
    }
}

/// An island in the hole of a ring that faces it, 5e-6 below: its box is in the ring's, and they have
/// no part in common. It is never refused. One that reaches under the ring is, and one beside it stands.
#[test]
fn an_island_in_the_hole_of_a_facing_ring_is_not_refused() {
    for net in [false, true] {
        for (x, r, want) in [
            (0.0, 3.0, Wall::Doubt),
            (1.0, 3.0, Wall::Doubt),
            (0.0, 5.5, Wall::Gone),
            (3.0, 3.0, Wall::Gone),
            (14.0, 3.0, Wall::Stands),
        ] {
            let ring = plate(0.0, 10.0, 5.0, 0.0);
            let body = facing(&plate(x, r, 0.0, -1.0 - 5e-6), &ring, net);
            for down in [false, true] {
                let got = said(&body, down, u64::MAX, &Stop::new()).0.unwrap();
                assert_eq!(got, want, "net {net}, at {x}, {r}, {down}");
            }
        }
    }
}

/// Every short grant ends the reading, and a stop does before anything is read.
#[test]
fn a_short_grant_and_a_stop_end_the_reading() {
    let ring = plate(0.0, 10.0, 5.0, 0.0);
    let body = facing(&plate(0.0, 3.0, 0.0, -1.0 - 5e-6), &ring, true);
    let (whole, all) = said(&body, false, u64::MAX, &Stop::new());
    assert_eq!(whole.unwrap(), Wall::Doubt);
    for grant in 0..all {
        let (short, _) = said(&body, false, grant, &Stop::new());
        assert!(
            matches!(short, Err(InsertError::Exhausted(_))),
            "{grant} of {all}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let (halted, _) = said(&body, false, u64::MAX, &stop);
    assert!(matches!(halted, Err(InsertError::Stopped)));
}
