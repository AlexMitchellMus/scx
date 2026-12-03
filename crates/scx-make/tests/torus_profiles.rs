// Written for solidcorex. Apache-2.0.
//! A torus's tube profiled as one circle or as two arcs is one body (research 74 MR1r): a
//! half torus less a torus cavity gives the same result either way, held to Pappus's volume
//! and area, the check, and equal record bytes on a rerun.
//!
//! The two-arc profile gives each torus face a second seam edge (or a face pair split along
//! the tube), the shape `half-torus-open-ends` in the shell bench reaches.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use scx_brep::op::PlainCx;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Turn, revolve};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The tube's centre circle's radius.
const BIG: f64 = 6.0;

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

#[derive(Clone, Copy, Debug)]
enum Profile {
    Circle,
    TwoArcs,
}

/// The tube of radius `r` about the circle of radius [`BIG`], turned by `turn`.
fn tube(r: f64, profile: Profile, turn: Turn) -> Brep {
    let c = Point2::new(BIG, 0.0);
    let (a, b) = (Point2::new(BIG + r, 0.0), Point2::new(BIG - r, 0.0));
    let segs = match profile {
        Profile::Circle => vec![Segment::circle(c, r, Sense::Forward)],
        Profile::TwoArcs => vec![
            Segment::arc(c, a, b, Sense::Forward),
            Segment::arc(c, b, a, Sense::Forward),
        ],
    };
    let region = Region::new(segs, vec![], Document::default().resolution()).unwrap();
    revolve(
        &region,
        &plain(),
        turn,
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn surface(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    area(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

/// The half torus (tube 2) less the cavity (tube 3/2) turned by `cavity`, which runs past
/// both of the body's ends: half of `2 pi 6 * pi (4 - 9/4)` and, by Pappus, the two tubes'
/// halves plus two annular ends.
fn hollowed(body: Profile, tool: Profile, cavity: Turn) -> Brep {
    let half = Turn::Partial { from: 0.0, to: PI };
    let b = tube(2.0, body, half);
    let t = tube(1.5, tool, cavity);
    let run = || {
        with_cx(|cx| boolean(&b, &t, BooleanOp::Subtract, cx))
            .unwrap_or_else(|e| panic!("{body:?} less {tool:?} {cavity:?}: {e:?}"))
            .body
    };
    let r = run();
    close(vol(&r), BIG * PI * PI * (4.0 - 2.25));
    close(
        surface(&r),
        2.0 * PI * PI * BIG * (2.0 + 1.5) + 2.0 * PI * (4.0 - 2.25),
    );
    let class = with_cx(|cx| scx_check::check(&r, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid, "{body:?} less {tool:?} {cavity:?}");
    let bytes = |b: &Brep| scx_record::encode(b).unwrap();
    assert_eq!(bytes(&r), bytes(&run()));
    r
}

/// Faces, edges and vertices.
fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().len(), b.edges().len(), b.vertices().count()]
}

#[test]
fn a_half_torus_less_a_torus_cavity_whatever_its_tubes_profile() {
    // The cavity whole, and turned past both of the body's ends by a quarter of the rest.
    let past = Turn::Partial {
        from: -PI / 4.0,
        to: PI * 1.25,
    };
    for cavity in [Turn::Full, past] {
        let one = counts(&hollowed(Profile::Circle, Profile::Circle, cavity));
        // The two end rings, the tube's two faces, each with one seam; a vertex on each
        // ring circle.
        assert_eq!(one, [4, 6, 4]);
        for body in [Profile::Circle, Profile::TwoArcs] {
            for tool in [Profile::Circle, Profile::TwoArcs] {
                let r = hollowed(body, tool, cavity);
                assert_eq!(counts(&r), one, "{body:?} less {tool:?} {cavity:?}");
            }
        }
    }
}
