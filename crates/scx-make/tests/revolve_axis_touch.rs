// Written for solidcorex. Apache-2.0.
//! A revolved arc whose circle touches the axis inside the arc (PF1273 part 2): scx splits it
//! at the touch, which is a pole vertex of both halves, as every scx pole is (a vertex with
//! each face's own collapsed edge there).
//!
//! **The pin.** It turns the arc to one horn-torus wall holding the pole inside its face:
//! `[faces, edges, vertices]` of the half disc below are `[2, 4, 2]` for a whole turn and
//! `[5, 8, 5]` for a quarter turn. scx gives `[3, 7, 3]` and `[5, 10, 5]`: the same solid,
//! with the pole a vertex (ruled 12-06 a representation difference, not adopted).
//!
//! **Truth.** Pappus: the half disc of radius 2 about `(2, 0)` left of `x = 2` has area
//! `2 pi` and centroid `x = 2 - 8 / (3 pi)`. A box through the pole meets it, and the union
//! and the intersection hold the two volumes between them.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
// The closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, Finding, Scope};
use scx_make::{Turn, Wall, block, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_testkit::bodies::check::{Tolerance, violations};

fn frame() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The half disc of radius 2 about `(2, 0)` left of `x = 2`, its arc through the axis at the
/// origin, drawn either way round.
fn half_disc(sense: Sense) -> Region {
    let p = Point2::new;
    let (top, bottom) = (p(2.0, 2.0), p(2.0, -2.0));
    let segs = if sense == Sense::Forward {
        vec![
            Segment::arc(p(2.0, 0.0), top, bottom, Sense::Forward),
            Segment::line(bottom, top),
        ]
    } else {
        vec![
            Segment::line(top, bottom),
            Segment::arc(p(2.0, 0.0), bottom, top, Sense::Reversed),
        ]
    };
    Region::new(segs, vec![], Document::default().resolution()).unwrap()
}

/// Sound: the contract passes (a pinch at a pole is a contact it allows, as a horn torus's,
/// `scx-check` tests/horn.rs), the oracle finds nothing, and the check names nothing but the
/// pinch at the pole, if the body still has it.
fn clean(b: &Brep) {
    let doc = Document::default();
    scx_check::contract(b, &mut PlainCx::new().cx(&doc), Contacts::Refused)
        .unwrap_or_else(|e| panic!("contract {e:?}"));
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.undecided.is_empty(), "{found:?}");
    for f in &found.list {
        let Finding::VertexNotManifold { vertex, pieces: 2 } = *f else {
            panic!("{found:?}");
        };
        assert!(
            b.vertex(vertex).unwrap().point().distance(Point3::ORIGIN) <= 1e-12,
            "{f:?}"
        );
    }
    let bad = violations(&b.edit(), Tolerance::default());
    assert!(bad.is_empty(), "{bad:?}");
}

fn volume(b: &Brep) -> f64 {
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

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().len()]
}

/// The half disc turned by `angle` (Pappus).
fn pappus(angle: f64) -> f64 {
    angle * (2.0 - 8.0 / (3.0 * PI)) * TAU
}

#[test]
fn an_arc_touching_the_axis_inside_itself_is_split_at_the_pole() {
    let quarter = Turn::Partial {
        from: 0.0,
        to: FRAC_PI_2,
    };
    for sense in [Sense::Forward, Sense::Reversed] {
        for (turn, angle, want) in [
            (Turn::Full, TAU, [3, 7, 3]),
            (quarter, FRAC_PI_2, [5, 10, 5]),
        ] {
            let m = revolve(
                &half_disc(sense),
                &frame(),
                turn,
                &mut PlainCx::new().cx(&Document::default()),
            )
            .unwrap();
            clean(&m.body);
            assert_eq!(counts(&m.body), want, "{sense:?} {turn:?}");
            let v = volume(&m.body);
            let truth = pappus(angle);
            assert!((v - truth).abs() <= 1e-9 * truth, "{v} against {truth}");
            // the arc's wall is split, the line's is one face
            let walls = &m.faces.walls[0];
            assert_eq!(
                walls
                    .iter()
                    .filter(|w| matches!(w, Wall::Split { .. }))
                    .count(),
                1,
                "{walls:?}"
            );
            assert!(
                m.body
                    .vertices()
                    .any(|v| v.point().distance(Point3::ORIGIN) <= 1e-12),
                "a vertex at the pole"
            );
        }
    }
}

/// A box through the pole: the union and the intersection are sound and hold the two volumes
/// between them, and the box takes the pole's neighbourhood out of the difference.
#[test]
fn a_box_through_the_pole_meets_the_split_walls() {
    let doc = Document::default();
    let turned = revolve(
        &half_disc(Sense::Forward),
        &frame(),
        Turn::Full,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let corner = Frame::new(
        Point3::new(-0.5, -0.5, -0.5),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let cube = block(
        &corner,
        [Length::from_mm(1.0); 3],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let run = |op| {
        let b = boolean(&turned, &cube, op, &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|e| panic!("{op:?}: {e:?}"))
            .body;
        clean(&b);
        volume(&b)
    };
    let (union, common, cut) = (
        run(BooleanOp::Union),
        run(BooleanOp::Intersect),
        run(BooleanOp::Subtract),
    );
    let (a, b) = (pappus(TAU), 1.0);
    assert!(
        (union + common - a - b).abs() <= 1e-8 * a,
        "{union} + {common} against {a} + {b}"
    );
    assert!(
        (cut + common - a).abs() <= 1e-8 * a,
        "{cut} + {common} against {a}"
    );
    assert!(common > 0.0 && common < b);
}
