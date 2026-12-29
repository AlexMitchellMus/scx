// Written for solidcorex. Apache-2.0.
use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Sense;
use scx_num::units::Length;
use scx_planar::{Region, Segment};
use scx_testkit::bodies::{joined_block, made};

use super::*;

const ZONE: f64 = 1e-5;

/// The most units paid at once, but for a net's box.
const BLOCK: u64 = 1024;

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

const FREE: [u64; 2] = [u64::MAX; 2];

/// What is said of the wall behind the lower plate's top (or, `down`, the upper one's underside), and
/// the units it took; the stop is set after `halt` of them.
fn said(body: &Brep, down: bool, [grant, halt]: [u64; 2]) -> (Result<Wall, InsertError>, u64) {
    let face = body.faces().find(|f| {
        let up = f.inner_point().map(|p| p.z);
        let flat = f.bounding_box().unwrap();
        let level = flat.max().z - flat.min().z < 1e-3;
        level && up.is_some_and(|z| z.abs() < 1e-3) && {
            let (mut free, stop) = (Budget::unlimited(), Stop::new());
            let read = Flats::default().of(body, *f, ZONE, &mut Meter::new(&mut free, &stop));
            (read.unwrap().unwrap().out.z < 0.0) == down
        }
    });
    let (mut budget, stop) = (Budget::new(grant), Stop::new());
    let mut meter = Meter::new(&mut budget, &stop);
    meter.halt = halt;
    let said = wall(body, face.unwrap(), ZONE, &mut Flats::default(), &mut meter);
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
                    let got = said(&body, down, FREE).0.unwrap();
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
                let got = said(&body, down, FREE).0.unwrap();
                assert_eq!(got, want, "net {net}, at {x}, {r}, {down}");
            }
        }
    }
}

/// Two discs that overlap by less than the resolution, 5e-6 over the one: there is a common strip, too
/// narrow for the lines across them to meet a point of. That is no proof they are apart: it is in doubt,
/// and so owed. As far apart as they overlapped, they are proved so.
#[test]
fn an_overlap_under_the_resolution_is_no_proof_of_none() {
    for net in [false, true] {
        for (x, want) in [
            (17.0 - 5e-6, [Wall::Doubt, Wall::Gone]),
            (17.0 + 5e-6, [Wall::Stands; 2]),
        ] {
            let body = facing(
                &plate(x, 7.0, 0.0, -1.0 - 5e-6),
                &plate(0.0, 10.0, 0.0, 0.0),
                net,
            );
            for down in [false, true] {
                let got = said(&body, down, FREE).0.unwrap();
                assert!(want.contains(&got), "net {net}, at {x}, {down}: {got:?}");
            }
        }
    }
}

/// Every short grant ends the reading, and a stop at each step of it does: through a ring's trims, and
/// past sixty plates its box meets that have no part in common with it.
#[test]
fn a_short_grant_and_a_stop_end_the_reading() {
    let ring = plate(0.0, 10.0, 5.0, 0.0);
    let one = facing(&plate(0.0, 3.0, 0.0, -1.0 - 5e-6), &ring, true);
    let mut many = plate(0.0, 200.0, 150.0, 0.0).into_draft();
    for i in 0..60 {
        let x = 4.0 * f64::from(i) - 118.0;
        many.append(&plate(x, 1.0, 0.0, -1.0 - 1e-3)).unwrap();
    }
    let many = many.finish(&Document::default());
    let many = many.map_err(|u| u.cause).unwrap().0;
    for (body, down, want) in [(one, false, Wall::Doubt), (many, true, Wall::Stands)] {
        let (whole, all) = said(&body, down, FREE);
        assert_eq!(whole.unwrap(), want);
        if down {
            // each of the plates' tops is looked at
            assert!(all > 180, "{all}");
        }
        for part in 0..all {
            let (short, _) = said(&body, down, [part, u64::MAX]);
            let spent = matches!(short, Err(InsertError::Exhausted(_)));
            assert!(spent, "{part} of {all}");
            let (halted, used) = said(&body, down, [u64::MAX, part]);
            assert!(matches!(halted, Err(InsertError::Stopped)), "{part}");
            assert!(used <= part + BLOCK, "{used} past {part}");
        }
    }
}

/// The units the boxes of `body` take, and the most of them at once, asked cold and once more: as much
/// where a reading has made them.
fn boxed(mut body: Brep) -> [u64; 2] {
    body.shed_cells();
    let [first, again] = [(); 2].map(|()| {
        let [mut units, mut most] = [0; 2];
        let free: Result<(), InsertError> = body.read_boxes_by(|n| {
            units += n as u64;
            most = most.max(n as u64);
            Ok(())
        });
        free.unwrap();
        [units, most]
    });
    assert_eq!(first, again, "read again");
    first
}

/// The boxes of the whole body are paid for before the first walk of its tree, a far face's with a rim of
/// 4,000 spans by what that rim holds, and as much where an earlier read has made them. Every short grant
/// ends the reading and so does a stop inside it, at the next payment: the largest is the net's. Two
/// plain plates cost what little they hold.
#[test]
fn the_box_of_a_far_face_with_a_long_rim_is_paid_for() {
    let doc = Document::default();
    let spans = 4000;
    let mut knots = vec![0.0, 0.0];
    knots.extend((0..=spans).map(|i| f64::from(i) / f64::from(spans)));
    knots.extend([1.0, 1.0]);
    let plates = || {
        facing(
            &plate(100.0, 7.0, 0.0, -2.0),
            &plate(100.0, 10.0, 0.0, 0.0),
            false,
        )
    };
    let far = || {
        let fall = vec![1.0; knots.len() - 3];
        let (block, _) = joined_block(1.0, &knots, &fall, &doc).unwrap();
        let mut both = plates().into_draft();
        let block = block.finish(&doc).map_err(|u| u.cause).unwrap().0;
        both.append(&block).unwrap();
        both.finish(&doc).map_err(|u| u.cause).unwrap().0
    };
    let (small, few) = said(&plates(), true, FREE);
    assert_eq!(small.unwrap(), Wall::Stands);
    assert!(few < 250, "{few}");

    let body = far();
    let (whole, all) = said(&body, true, FREE);
    assert_eq!(whole.unwrap(), Wall::Stands);
    assert_eq!(said(&body, true, FREE).1, all, "read again");
    let [boxes, net] = boxed(far());
    assert!(few < boxes && boxes < all, "{boxes} of {all}");
    // past the read of the net's box: the trims of two faces along the rims, the pieces they are cut
    // into, and the curves
    assert!(
        all - net > few + 4000,
        "{all}, {net} at once, {few} without"
    );
    for part in (0..64).map(|i| all * i / 64).chain([all - 1]) {
        let (short, _) = said(&body, true, [part, u64::MAX]);
        let spent = matches!(short, Err(InsertError::Exhausted(_)));
        assert!(spent, "{part} of {all}");
        let (halted, used) = said(&body, true, [u64::MAX, part]);
        assert!(matches!(halted, Err(InsertError::Stopped)), "{part}");
        assert!(used <= part + net, "{used} past {part}");
    }
}

/// Two plates beside `n` far ones that were appended and taken away again: their slots stay, and every
/// walk of the body steps over them. The price counts them, whether or not the body was read before, and
/// a short grant and a stop end the walk among them.
#[test]
fn the_slots_of_faces_taken_away_are_paid_for() {
    let doc = Document::default();
    let holed = |n: u32| {
        let two = facing(
            &plate(0.0, 7.0, 0.0, -2.0),
            &plate(0.0, 10.0, 0.0, 0.0),
            false,
        );
        let mut draft = two.edit();
        for i in 0..n {
            draft
                .append(&plate(100.0 + 20.0 * f64::from(i), 7.0, 0.0, 0.0))
                .unwrap();
        }
        let faces: Vec<_> = draft.faces().map(Face::id).collect();
        for f in faces.into_iter().filter(|&f| two.face(f).is_none()) {
            draft.remove_face(f).unwrap();
        }
        let edges: Vec<_> = draft.edges().map(scx_brep::Edge::id).collect();
        for e in edges.into_iter().filter(|&e| two.edge(e).is_none()) {
            draft.remove_edge(e).unwrap();
        }
        let vertices: Vec<_> = draft.vertices().map(scx_brep::Vertex::id).collect();
        for v in vertices.into_iter().filter(|&v| two.vertex(v).is_none()) {
            draft.remove_vertex(v).unwrap();
        }
        let shells: Vec<_> = draft.shells().map(scx_brep::Shell::id).collect();
        for s in shells.into_iter().filter(|&s| two.shell(s).is_none()) {
            draft.remove_shell(s).unwrap();
        }
        let regions: Vec<_> = draft.regions().map(scx_brep::Region::id).collect();
        for r in regions.into_iter().filter(|&r| two.region(r).is_none()) {
            draft.remove_region(r).unwrap();
        }
        draft.finish(&doc).map_err(|u| u.cause).unwrap().0
    };
    let slots = |b: &Brep| (b.face_slots() + b.edge_slots() + b.vertex_slots()) as u64;
    let n = 300;
    let [none, one, both] = [0, n, 2 * n].map(holed);
    assert_eq!(both.faces().len(), none.faces().len());
    let added = slots(&one) - slots(&none);
    // three faces, two rims and their vertices, and more where a seam is an edge
    assert!(added >= 7 * u64::from(n), "{added}");
    assert_eq!(slots(&both) - slots(&one), added);

    let [(at_none, bare), (at_one, half), (at_both, all)] =
        [&none, &one, &both].map(|b| said(b, true, FREE));
    for got in [at_none, at_one, at_both] {
        assert_eq!(got.unwrap(), Wall::Stands);
    }
    assert_eq!([half - bare, all - half], [added; 2]);
    // what pays for the smaller falls short of the larger
    let (short, _) = said(&both, true, [half, u64::MAX]);
    assert!(matches!(short, Err(InsertError::Exhausted(_))));
    for part in (0..64).map(|i| all * i / 64).chain([all - 1]) {
        let (short, _) = said(&both, true, [part, u64::MAX]);
        let spent = matches!(short, Err(InsertError::Exhausted(_)));
        assert!(spent, "{part} of {all}");
        let (halted, used) = said(&both, true, [u64::MAX, part]);
        assert!(matches!(halted, Err(InsertError::Stopped)), "{part}");
        assert!(used <= part + BLOCK, "{used} past {part}");
    }
    let [bare, half, all] = [none, one, both].map(|b| boxed(b)[0]);
    assert_eq!([half - bare, all - half], [added; 2], "each slot once");
}
