// Written for solidcorex. Apache-2.0.
//! The choice between the two ends, the history a mitre gets, and what the walks cost.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::Document;
use scx_brep::op::{NoTrace, Scratch, Settings};
use scx_num::error::ErrorKind;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::UnitVec3;
use scx_surface::{Cylinder, Plane};

use super::*;

fn unit(v: Vec3) -> UnitVec3 {
    v.normalized().unwrap()
}

fn frame(origin: Point3, z: Vec3, x: Vec3) -> Frame {
    Frame::new(origin, z, x).unwrap()
}

/// The corner `x, y >= 0` over the plane `z = 0.2 x`, 10 on its two edges and 3 on the upright one, its
/// walls ending on a plane `end` above that one.
fn uneven(end: f64) -> Option<Past> {
    let tilt = 1.04_f64.sqrt();
    let (x, y, z) = (
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
    );
    let along = [unit(x + z * 0.2).as_vec(), y];
    let rim = Rim {
        vertex: VertexId::from_raw(0),
        wall: EdgeId::from_raw(0),
        plane: FaceId::from_raw(0),
        up: z,
        along,
        pair: [EdgeId::from_raw(1), EdgeId::from_raw(2)],
        radii: [10.0, 3.0],
        // the rails of the walls y = 0 and x = 0
        setbacks: [10.0 * tilt, 10.0 * tilt + 2.0],
        crossing: [10.0, 10.0],
    };
    let at = Point3::new(0.0, 0.0, end);
    let normal = unit(z - x * 0.2);
    let face = Surface::Plane(Plane::new(frame(at, normal.as_vec(), y)));
    rim.past(
        Point3::new(0.0, 0.0, 0.0),
        &face,
        (at, normal.as_vec()),
        1e-5,
    )
}

/// Between the two rails one wall still carries the ball, so the mitre alone is no end there.
#[test]
fn the_mitre_alone_is_chosen_only_where_neither_wall_is_left() {
    let near = 10.0 * 1.04_f64.sqrt();
    for end in [9.0, 10.0, near - 1e-6] {
        assert_eq!(uneven(end), Some(Past::Mitre), "{end}");
    }
    for end in [near + 1e-6, 10.5, 11.2, 12.0, near + 2.0 - 1e-6, 12.5] {
        assert!(matches!(uneven(end), Some(Past::Wedge(_))), "{end}");
    }
}

/// A line runs into the open of a bore, and never into that of a round bar through its far side.
#[test]
fn only_a_bore_is_open_behind_its_wall() {
    let (x, z) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 0.0, 1.0));
    let wall = Surface::Cylinder(
        Cylinder::new(
            frame(Point3::new(0.0, 0.0, 0.0), z, x),
            Length::from_mm(5.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let bore = open_behind(
        &wall,
        (Point3::new(-5.0, 0.0, 0.0), x),
        Point3::new(-9.0, 0.0, 0.0),
        x,
    );
    assert_eq!(bore, Some([4.0, 14.0]));
    let bar = open_behind(
        &wall,
        (Point3::new(5.0, 0.0, 0.0), x),
        Point3::new(-1.0, 0.0, 0.0),
        x,
    );
    assert_eq!(bar, None);
}

/// A block with two top edges rounded, what that pass made and changed, and the corner between them.
fn rounded() -> (Blended, UsedUp, FaceId) {
    let p = |x, y, z| Point3::new(x, y, z);
    let corners = [
        p(0.0, 0.0, 9.0),
        p(9.0, 0.0, 9.0),
        p(9.0, 9.0, 9.0),
        p(0.0, 9.0, 9.0),
        p(0.0, 0.0, 0.0),
        p(9.0, 0.0, 0.0),
        p(9.0, 9.0, 0.0),
        p(0.0, 9.0, 0.0),
    ];
    let rings = [
        [0, 1, 2, 3],
        [7, 6, 5, 4],
        [0, 4, 5, 1],
        [1, 5, 6, 2],
        [2, 6, 7, 3],
        [3, 7, 4, 0],
    ];
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let block = scx_make::polyhedron(&corners, &rings, &mut cx)
        .unwrap()
        .body;
    let at = |q: Point3| {
        let mut v = block.vertices().filter(|v| (v.point() - q).length() < 1e-6);
        v.next().unwrap().id()
    };
    let between = |a: Point3, b: Point3| {
        let (a, b) = (at(a), at(b));
        let mut e = block
            .edges()
            .filter(|e| e.ends() == [a, b] || e.ends() == [b, a]);
        e.next().unwrap().id()
    };
    let face = |on: &dyn Fn(Point3) -> bool| {
        let mut f = block.faces().filter(|f| {
            f.uses()
                .flat_map(|u| block.edge(u.record().edge).unwrap().ends())
                .all(|v| on(block.vertex(v).unwrap().point()))
        });
        f.next().unwrap().id()
    };
    let pair = [
        between(corners[0], corners[1]),
        between(corners[0], corners[3]),
    ];
    let asks = [BlendAsk {
        edges: pair.to_vec(),
        size: Size::Radius(Length::from_mm(2.0)),
        section: Section::Circle,
    }];
    let used = UsedUp {
        wall: between(corners[0], corners[4]),
        pair,
        radius: 2.0,
        // the wall the mitre's foot lies on stands for the end face
        end: face(&|p| p.x < 1e-6),
        plane: face(&|p| p.z > 9.0 - 1e-6),
        vertex: at(corners[0]),
        past: Past::Mitre,
    };
    let far = face(&|p| p.x > 9.0 - 1e-6);
    (
        blend_once(&block, &asks, &BlendOptions::default(), &mut cx).unwrap(),
        used,
        far,
    )
}

/// The mitre comes from the wall edge beside what it came from, in the one sorted entry it has.
#[test]
fn a_mitre_keeps_its_place_and_its_origins_in_the_history() {
    let (first, used, _) = rounded();
    let mut changes = first.done.changes.clone();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let read = FirstPass::read(&changes, &first.made, &mut budget, &stop).unwrap();
    let found = mitre(&used, &first.done.body, &read, &mut budget, &stop).unwrap();
    let from = |c: &Changes| {
        let mut all = c.edges.created.iter().filter(|(e, _)| *e == found);
        let one = all.next().map(|(_, o)| o.as_slice().to_vec());
        assert!(all.next().is_none(), "one entry");
        one.unwrap_or_default()
    };
    let before = from(&changes);
    stands_for(&mut changes, found, &used);
    let after = from(&changes);
    for of in [Origin::Edge(used.wall), Origin::Vertex(used.vertex)] {
        assert!(after.contains(&of), "{after:?}");
    }
    let kept = |o: &&Origin| **o != Origin::Free;
    assert!(
        before.iter().filter(kept).all(|o| after.contains(o)),
        "{before:?}, {after:?}"
    );
    let ids: Vec<EdgeId> = changes.edges.created.iter().map(|(e, _)| *e).collect();
    assert!(ids.is_sorted_by(|a, b| a < b), "{ids:?}");
}

/// `walk` at every grant under its cost, at it, and stopped.
fn paid_for<T>(what: &str, walk: impl Fn(&mut Budget, &Stop) -> Result<T, InsertError>) {
    let mut all = Budget::unlimited();
    let hits = walk(&mut all, &Stop::new()).err().map(|e| e.name());
    let cost = all.used();
    assert!(cost > 0, "{what}");
    let halted = |budget: &mut Budget, stop: &Stop| match walk(budget, stop) {
        Ok(_) => panic!("{what}: finished"),
        Err(e) => e.kind(),
    };
    for grant in (0..cost)
        .step_by((cost as usize / 200).max(1))
        .chain([cost - 1])
    {
        let kind = halted(&mut Budget::new(grant), &Stop::new());
        assert_eq!(kind, ErrorKind::Exhausted, "{what}: {grant} of {cost}");
    }
    let exact = walk(&mut Budget::new(cost), &Stop::new());
    assert_eq!(exact.err().map(|e| e.name()), hits, "{what}");
    let stop = Stop::new();
    stop.set();
    let kind = halted(&mut Budget::unlimited(), &stop);
    assert_eq!(kind, ErrorKind::Cancelled, "{what}");
}

/// Every walk is paid for by the item and polls the stop with each, the misses too.
#[test]
fn the_walks_are_paid_for() {
    let (first, used, far) = rounded();
    let body = &first.done.body;
    let changes = &first.done.changes;
    let free = || (Budget::unlimited(), Stop::new());
    let many: Vec<MadeFace> = first.made.iter().cycle().take(1000).cloned().collect();
    paid_for("the lists of the first pass", |b, s| {
        FirstPass::read(changes, &many, b, s)
    });
    let (mut b, s) = free();
    FirstPass::read(changes, &many, &mut b, &s).unwrap();
    assert!(b.used() >= 1000);

    let read = FirstPass::read(changes, &first.made, &mut b, &s).unwrap();
    paid_for("the mitre", |b, s| mitre(&used, body, &read, b, s));
    // the mitre is looked at last thing: its foot is not on this end face
    let miss = UsedUp {
        end: far,
        ..used.clone()
    };
    let (mut b, s) = free();
    let refused = mitre(&miss, body, &read, &mut b, &s).unwrap_err();
    assert!(matches!(
        refused,
        InsertError::RollRefused {
            why: RollRefusedWhy::NoArc,
            ..
        }
    ));
    paid_for("no mitre", |b, s| mitre(&miss, body, &read, b, s));

    let all: BTreeSet<VertexId> = body.vertices().map(scx_brep::Vertex::id).collect();
    let (mut b, s) = free();
    assert_eq!(joints(body, &all, &mut b, &s).unwrap(), []);
    assert!(b.used() as usize > all.len());
    paid_for("no joint", |b, s| joints(body, &all, b, s));

    let corners: Vec<UsedUp> = (0..1000)
        .map(|_| UsedUp {
            past: Past::Wedge([Point3::new(0.0, 0.0, 0.0); 8]),
            ..used.clone()
        })
        .collect();
    paid_for("corners without a mitre", |b, s| {
        UsedUp::mitres(&corners, b, s)
    });
}
