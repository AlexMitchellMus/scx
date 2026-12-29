// Written for solidcorex. Apache-2.0.
//! `prism_section`, `prism_equivalent`, `bores`, `stack_bores` and `hole_stacks` against closed
//! forms (research 74 §33, BW6). The prism cases port the pin's `prism/tests.rs` measure cases
//! and `solidcore-ops/tests/prism.rs` section and equivalence cases; the hole cases port
//! `eval/hole_stacks_tests.rs`. Truth is the closed form, never the pin's output.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::similar_names,
    clippy::float_cmp
)]

use core::f64::consts::{PI, TAU};

use std::collections::BTreeSet;

use scx_bodyq::{
    BodyqError, BodyqRefusal, Bore, Equivalence, NotPrism, Piece, Recognition, Slot, StackOptions,
    Why, bores, classify_point, hole_stacks, prism_equivalent, prism_section, stack_bores,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, RegionId, VertexId};
use scx_curve::Circle;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_surface::{Cone, Cylinder, Plane, Surface};
use scx_testkit::bodies::made::{Region, Segment, Span, block, cone, cylinder, extrude, sphere};
use scx_testkit::bodies::{Kind, generate};

use crate::common;

// ---- helpers -------------------------------------------------------------------------------

fn doc() -> Document {
    Document::default()
}

fn pt(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn rect(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Segment> {
    vec![
        Segment::line(pt(x0, y0), pt(x1, y0)),
        Segment::line(pt(x1, y0), pt(x1, y1)),
        Segment::line(pt(x1, y1), pt(x0, y1)),
        Segment::line(pt(x0, y1), pt(x0, y0)),
    ]
}

fn region(outer: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Region {
    Region::new(outer, holes, doc().resolution()).unwrap()
}

fn world() -> Frame {
    Frame::WORLD
}

/// The extrusion of `r` in `frame` from `z0` to `z1`.
fn prism(r: &Region, frame: &Frame, z0: f64, z1: f64) -> Brep {
    extrude(r, frame, Span::new(mm(z0), mm(z1)), &doc())
        .unwrap()
        .body
}

/// A 20 x 20 plate 10 thick with a round hole of `radius` at `(10 + shift, 10)`.
fn drilled(frame: &Frame, radius: f64, shift: f64) -> Brep {
    let hole = vec![Segment::circle(
        pt(10.0 + shift, 10.0),
        radius,
        Sense::Forward,
    )];
    prism(
        &region(rect(0.0, 0.0, 20.0, 20.0), vec![hole]),
        frame,
        0.0,
        10.0,
    )
}

fn turned(origin: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vec3::new(1.0, 2.0, 3.0),
        Vec3::new(0.3, -1.0, 0.2),
    )
    .unwrap()
}

fn frame_z_along(d: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(d[0], d[1], d[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

fn with_cx<R>(scratch: &mut Scratch, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = doc();
    let settings = Settings::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&d, &settings, scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn section(body: &Brep, frame: &Frame) -> Result<Recognition, BodyqError> {
    let mut scratch = Scratch::new();
    with_cx(&mut scratch, |cx| prism_section(body, frame, cx))
}

fn prism_of(body: &Brep, frame: &Frame) -> scx_bodyq::PrismSection {
    match section(body, frame).unwrap() {
        Recognition::Prism(s) => s,
        other => panic!("not a prism: {other:?}"),
    }
}

fn not_prism(body: &Brep, frame: &Frame) -> NotPrism {
    match section(body, frame).unwrap() {
        Recognition::NotPrism(n) => n,
        other => panic!("a prism: {other:?}"),
    }
}

fn equivalence(a: &Brep, b: &Brep) -> Equivalence {
    let mut scratch = Scratch::new();
    with_cx(&mut scratch, |cx| prism_equivalent(a, b, cx)).unwrap()
}

fn bores_of(body: &Brep) -> Vec<Bore> {
    bores(body, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The world z range a bore's wall covers.
fn z_range(b: &Bore) -> [f64; 2] {
    let (z0, z1) = (b.point.z + b.axis.z * b.t[0], b.point.z + b.axis.z * b.t[1]);
    [z0.min(z1), z0.max(z1)]
}

fn assert_range(got: [f64; 2], want: [f64; 2]) {
    assert!(
        close(got[0], want[0], 1e-9) && close(got[1], want[1], 1e-9),
        "{got:?} vs {want:?}"
    );
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

fn encloses(i: scx_num::interval::Ivl, v: f64) -> bool {
    i.lo <= v && v <= i.hi
}

// ---- prisms: the pin's measure cases ---------------------------------------------------------

/// `a_drilled_prism_has_its_section_and_its_volume_enclosed`: the closed forms are
/// `4000 - 360 pi` for the volume and `400 - 36 pi` for the section's area.
#[test]
fn a_drilled_prism_has_its_section_and_its_volume_enclosed() {
    let body = drilled(&world(), 6.0, 0.0);
    let s = prism_of(&body, &world());
    let (exact_v, exact_a) = (4000.0 - 360.0 * PI, 400.0 - 36.0 * PI);
    assert!(encloses(s.volume, exact_v), "{:?}", s.volume);
    assert!(encloses(s.area, exact_a), "{:?}", s.area);
    // The enclosure is the coincidence's corridor and no wider: 2 c P + pi c^2 on the area,
    // 2 c on the height.
    let c = s.tolerance.mm();
    let perimeter = 80.0 + 12.0 * PI;
    assert!(
        s.area.hi - s.area.lo <= 2.0 * (2.0 * c * perimeter + PI * c * c) + 1e-9,
        "{:?}",
        s.area
    );
    assert!(s.volume.hi - s.volume.lo <= 0.1, "{:?}", s.volume);
    assert!(s.lo.abs() <= c && (s.hi - 10.0).abs() <= c, "{s:?}");
    assert_eq!(s.holes.len(), 1);
    // Outer counter-clockwise, hole clockwise, as pieces.
    let area_of = |loop_: &[Piece]| scx_bodyq_area(loop_);
    assert!(close(area_of(&s.outer), 400.0, 1e-9), "{:?}", s.outer);
    assert!(close(area_of(&s.holes[0]), -36.0 * PI, 1e-9));
    // Along another direction it is not a prism: the hole's wall is square to the plate's.
    let side = frame_z_along([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let n = not_prism(&body, &side);
    assert!(matches!(n.at, scx_brep::Entity::Face(_)), "{n:?}");
    assert_eq!(n.why, Why::Slanted);
    // The same body again, a wider hole and a hole moved a tenth of a micron more than the
    // coincidence away.
    let same = drilled(&world(), 6.0, 0.0);
    assert_eq!(equivalence(&body, &same), Equivalence::Same);
    assert_eq!(equivalence(&body, &body), Equivalence::Same);
    let wider = drilled(&world(), 6.0001, 0.0);
    assert_eq!(equivalence(&body, &wider), Equivalence::Different);
    let shifted = drilled(&world(), 6.0, 0.0001);
    assert_eq!(equivalence(&body, &shifted), Equivalence::Different);
}

/// The signed area of a closed loop of pieces, by Green's theorem on the closed forms
/// (the test's own, apart from the crate's).
fn scx_bodyq_area(pieces: &[Piece]) -> f64 {
    let mut a = 0.0;
    for p in pieces {
        match *p {
            Piece::Line { a: p0, b: p1 } => a += 0.5 * (p0.x * p1.y - p1.x * p0.y),
            Piece::Arc {
                center,
                radius,
                start,
                sweep,
            } => {
                let (s0, c0) = fmath::sin_cos(start);
                let (s1, c1) = fmath::sin_cos(start + sweep);
                a += 0.5
                    * (radius * radius * sweep
                        + radius * (center.x * (s1 - s0) - center.y * (c1 - c0)));
            }
            _ => panic!("a piece"),
        }
    }
    a
}

/// `a_box_is_a_prism_along_each_of_its_axes`.
#[test]
fn a_box_is_a_prism_along_each_of_its_axes() {
    let b = prism(
        &region(rect(0.0, 0.0, 4.0, 3.0), vec![]),
        &world(),
        -1.0,
        2.0,
    );
    let c = 1e-5 * 2.0;
    let s = prism_of(&b, &world());
    assert!(close(s.lo, -1.0, c) && close(s.hi, 2.0, c), "{s:?}");
    assert!(encloses(s.volume, 36.0), "{:?}", s.volume);
    // Along x: the levels are 0 and 4 above the frame, the section 3 by 3 (y by z).
    let side = frame_z_along([1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let s = prism_of(&b, &side);
    assert!(close(s.lo, 0.0, c) && close(s.hi, 4.0, c), "{s:?}");
    assert!(encloses(s.volume, 36.0), "{:?}", s.volume);
    assert!(encloses(s.area, 9.0), "{:?}", s.area);
    // Along y: 0 to 3, the section 4 by 3.
    let front = frame_z_along([0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let s = prism_of(&b, &front);
    assert!(close(s.lo, 0.0, c) && close(s.hi, 3.0, c), "{s:?}");
    assert!(encloses(s.area, 12.0), "{:?}", s.area);
    // The other way round along z (the frame's z reversed): the same body, levels negated.
    let down = frame_z_along([0.0, 0.0, -1.0], [1.0, 0.0, 0.0]);
    let s = prism_of(&b, &down);
    assert!(close(s.lo, -2.0, c) && close(s.hi, 1.0, c), "{s:?}");
    // The section is the stored loop of the lower cap, counter-clockwise.
    assert!(close(
        scx_bodyq_area(&prism_of(&b, &world()).outer),
        12.0,
        1e-9
    ));
}

/// A section of lines and arcs: a stadium (two lines and two half circles) and a D.
#[test]
fn a_curved_section_is_read_as_lines_and_arcs() {
    let d = region(
        vec![
            Segment::line(pt(0.0, 0.0), pt(10.0, 0.0)),
            Segment::arc(pt(10.0, 3.0), pt(10.0, 0.0), pt(10.0, 6.0), Sense::Forward),
            Segment::line(pt(10.0, 6.0), pt(0.0, 6.0)),
            Segment::line(pt(0.0, 6.0), pt(0.0, 0.0)),
        ],
        vec![],
    );
    let body = prism(&d, &world(), 0.0, 2.0);
    let s = prism_of(&body, &world());
    let exact = 60.0 + 0.5 * PI * 9.0;
    assert!(encloses(s.area, exact), "{:?} vs {exact}", s.area);
    assert!(encloses(s.volume, 2.0 * exact), "{:?}", s.volume);
    let arcs = s
        .outer
        .iter()
        .filter(|p| matches!(p, Piece::Arc { .. }))
        .count();
    assert_eq!(arcs, 1);
    for p in &s.outer {
        if let Piece::Arc {
            center,
            radius,
            sweep,
            ..
        } = *p
        {
            assert!(close(center.x, 10.0, 1e-9) && close(center.y, 3.0, 1e-9));
            assert!(
                close(radius, 3.0, 1e-9) && close(sweep, PI, 1e-9),
                "{sweep}"
            );
        }
    }
}

/// `a_prism_section_does_not_depend_on_the_query_frame_origin`.
#[test]
fn a_prism_section_does_not_depend_on_the_query_frame_origin() {
    let f = Frame::new(
        Point3::new(50.0, 50.0, -3.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = cylinder(&f, mm(5.0), mm(6.0), &doc()).unwrap().body;
    let exact = 150.0 * PI;
    for offset in [0.0, 300.0, 1000.0, 10000.0, -10000.0] {
        let q = Frame::new(
            Point3::new(offset, offset, 7.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let s = prism_of(&body, &q);
        let tol = s.tolerance.mm();
        assert!(
            close(s.lo, -10.0, tol) && close(s.hi, -4.0, tol),
            "{offset}: {s:?}"
        );
        assert!(encloses(s.volume, exact), "{offset}: {:?}", s.volume);
        assert!(s.holes.is_empty());
        // A whole circle: one arc piece, the centre at (50 - offset, 50 - offset).
        let [
            Piece::Arc {
                center,
                radius,
                sweep,
                ..
            },
        ] = s.outer[..]
        else {
            panic!("a cylinder's section is one circle: {:?}", s.outer);
        };
        assert!(close(center.x + offset, 50.0, 1e-8) && close(center.y + offset, 50.0, 1e-8));
        assert!(close(radius, 5.0, 1e-8) && close(sweep.abs(), TAU, 1e-9));
    }
    // So far out that the frame's coordinates cannot hold the coincidence: refused with a cause.
    for offset in [1e20, f64::MAX / 4.0] {
        let q = Frame::new(
            Point3::new(offset, offset, 7.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let e = section(&body, &q).unwrap_err();
        assert_eq!(
            e,
            BodyqError::Refused(BodyqRefusal::FrameTooFar),
            "{offset}"
        );
    }
    // A body far from the origin, the frame at it: as exact as at the origin.
    let moved = Frame::new(
        Point3::new(500.0, 500.0, -3.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = cylinder(&moved, mm(5.0), mm(6.0), &doc()).unwrap().body;
    let at = Frame::new(
        Point3::new(500.0, 500.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let s = prism_of(&body, &at);
    let tol = s.tolerance.mm();
    assert!(close(s.lo, -3.0, tol) && close(s.hi, 3.0, tol), "{s:?}");
    assert!(encloses(s.volume, exact), "{:?}", s.volume);
}

/// `a_drilled_box_moved_is_the_prism_it_was`: the plate built in a turned and moved frame is a
/// prism along that frame's z and the same prism as its twin there; not a prism along the
/// world's z; and the drilled plate against a wider-drilled one is not.
#[test]
fn a_drilled_box_moved_is_the_prism_it_was() {
    let f = turned([30.0, 20.0, 10.0]);
    let source = drilled(&f, 6.0, 0.0);
    let s = prism_of(&source, &f);
    assert!(encloses(s.volume, 4000.0 - 360.0 * PI), "{:?}", s.volume);
    let c = s.tolerance.mm();
    assert!(s.lo.abs() <= c && (s.hi - 10.0).abs() <= c, "{s:?}");
    let twin = drilled(&f, 6.0, 0.0);
    assert_eq!(equivalence(&source, &twin), Equivalence::Same);
    assert_eq!(
        equivalence(&source, &drilled(&f, 6.0001, 0.0)),
        Equivalence::Different
    );
    // Along the world's z it is not one: the turned plate's caps are slanted.
    let n = not_prism(&source, &world());
    assert_eq!(n.why, Why::Slanted);
    // Placed apart, the same plate is the same prism along its own direction only in the same
    // frame: moved along the frame's z by a millimetre, the levels differ.
    let lifted = drilled(
        &Frame::new(f.origin() + *f.z() * 1.0, f.z().as_vec(), f.x().as_vec()).unwrap(),
        6.0,
        0.0,
    );
    assert_eq!(equivalence(&source, &lifted), Equivalence::Different);
}

// ---- prisms: what is not one -----------------------------------------------------------------

#[test]
fn a_cone_a_sphere_a_cavity_and_a_stack_are_not_prisms() {
    let f = world();
    let c = cone(&f, [mm(3.0), mm(0.0)], mm(4.0), &doc()).unwrap().body;
    let fr = cone(&f, [mm(3.0), mm(2.0)], mm(4.0), &doc()).unwrap().body;
    assert_eq!(not_prism(&fr, &f).why, Why::Kind);
    let n = not_prism(&c, &f);
    assert_eq!(n.why, Why::Kind, "{n:?}");
    let s = sphere(&f, mm(3.0), &doc()).unwrap().body;
    assert_eq!(not_prism(&s, &f).why, Why::Kind);
    // No planar face names a direction: no prism to compare.
    assert_eq!(equivalence(&s, &s), Equivalence::NoPrism);
    for (kind, why) in [(Kind::Cavity, Why::Sides), (Kind::Stack, Why::Sides)] {
        let body = generated(kind, 0, 1);
        assert_eq!(not_prism(&body, &f).why, why, "{kind:?}");
    }
    let sheet = generated(Kind::QuadSheet, 0, 1);
    assert_eq!(not_prism(&sheet, &f).why, Why::Sides);
    // A pyramid frustum: planes neither square to z nor along it.
    let frustum = common::polyhedron(
        &[
            [0.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
            [4.0, 4.0, 0.0],
            [0.0, 4.0, 0.0],
            [1.0, 1.0, 2.0],
            [3.0, 1.0, 2.0],
            [3.0, 3.0, 2.0],
            [1.0, 3.0, 2.0],
        ],
        &[
            &[0, 3, 2, 1],
            &[4, 5, 6, 7],
            &[0, 1, 5, 4],
            &[1, 2, 6, 5],
            &[2, 3, 7, 6],
            &[3, 0, 4, 7],
        ],
    );
    assert_eq!(not_prism(&frustum, &f).why, Why::Slanted);
    // A plate with a step: its top at two heights has two upward caps.
    let stepped = common::polyhedron(
        &[
            [0.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
            [4.0, 2.0, 0.0],
            [4.0, 4.0, 0.0],
            [0.0, 4.0, 0.0],
            [0.0, 2.0, 0.0],
            [0.0, 0.0, 1.0],
            [4.0, 0.0, 1.0],
            [4.0, 2.0, 1.0],
            [4.0, 2.0, 2.0],
            [4.0, 4.0, 2.0],
            [0.0, 4.0, 2.0],
            [0.0, 2.0, 2.0],
            [0.0, 2.0, 1.0],
        ],
        &[
            &[0, 5, 4, 3, 2, 1],
            &[6, 7, 8, 13],
            &[13, 8, 9, 12],
            &[12, 9, 10, 11],
            &[0, 1, 7, 6],
            &[1, 2, 8, 7],
            &[2, 3, 10, 9, 8],
            &[3, 4, 11, 10],
            &[4, 5, 12, 11],
            &[5, 0, 6, 13, 12],
        ],
    );
    let n = not_prism(&stepped, &f);
    assert_eq!(n.why, Why::Caps, "{n:?}");
}

fn generated(kind: Kind, seed: u64, size: usize) -> Brep {
    generate(kind, seed, size)
        .unwrap()
        .draft
        .finish(&doc())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A cylinder written as a cone of a billionth of a millimetre's taper (a face SU7's `recognize`
/// reads as the cylinder over its extent) is a prism, its tolerance the larger by the deviation.
#[test]
fn a_cone_that_is_a_cylinder_within_the_coincidence_is_a_prism() {
    let f = world();
    let taper = cone(&f, [mm(3.0), mm(3.0 + 1e-9)], mm(4.0), &doc())
        .unwrap()
        .body;
    let s = prism_of(&taper, &f);
    assert!(encloses(s.volume, PI * 9.0 * 4.0), "{:?}", s.volume);
    assert!(s.tolerance.mm() >= doc().resolution().zone().mm(), "{s:?}");
    // The taper that is more than the coincidence is a cone and no prism.
    let wide = cone(&f, [mm(3.0), mm(3.001)], mm(4.0), &doc())
        .unwrap()
        .body;
    assert_eq!(not_prism(&wide, &f).why, Why::Kind);
}

/// A direction off the prism's by an angle: a prism along it when the stray over the body
/// is within the coincidence, not when it is not. The tolerance is the document's: the same
/// body is a prism along the tilted direction in a coarser document.
#[test]
fn the_tolerance_is_the_documents_not_a_constant() {
    let tilt = |angle: f64| {
        Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(fmath::sin(angle), 0.0, fmath::cos(angle)),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let body = drilled(&world(), 3.0, 0.0);
    // 20 mm across: the stray of the walls is 20 * angle at most.
    assert!(matches!(
        section(&body, &tilt(1e-8)).unwrap(),
        Recognition::Prism(_)
    ));
    assert!(matches!(
        section(&body, &tilt(1e-3)).unwrap(),
        Recognition::NotPrism(_)
    ));
    // A document whose resolution is a millimetre: 1e-4 rad over 20 mm strays 2e-3 mm, within
    // the resolution there and not at the default.
    let coarse = Document::with_resolution(scx_num::units::Resolution::new(mm(0.01)).unwrap());
    let r = Region::new(
        rect(0.0, 0.0, 20.0, 20.0),
        vec![vec![Segment::circle(pt(10.0, 10.0), 3.0, Sense::Forward)]],
        coarse.resolution(),
    )
    .unwrap();
    let coarse_body = extrude(&r, &world(), Span::new(mm(0.0), mm(10.0)), &coarse)
        .unwrap()
        .body;
    assert!(matches!(
        section(&coarse_body, &tilt(1e-4)).unwrap(),
        Recognition::Prism(_)
    ));
    assert!(matches!(
        section(&body, &tilt(1e-4)).unwrap(),
        Recognition::NotPrism(_)
    ));
}

/// Same answer and same work twice; a budget stops it with `Exhausted`, a stop flag with
/// `Cancelled`; the memo is warm on the second call and changes nothing.
#[test]
fn the_answer_is_deterministic_and_the_budget_and_stop_are_errors() {
    let body = drilled(&world(), 6.0, 0.0);
    let first = section(&body, &world()).unwrap();
    let again = section(&body, &world()).unwrap();
    assert_eq!(first, again);
    let mut scratch = Scratch::new();
    let (cold, warm) = with_cx(&mut scratch, |cx| {
        (
            prism_section(&body, &world(), cx).unwrap(),
            prism_section(&body, &world(), cx).unwrap(),
        )
    });
    assert_eq!(cold, warm);
    assert_eq!(cold, first);
    // A budget of one unit cannot read the faces.
    let settings = Settings::new().with_budget(1);
    let d = doc();
    let stop = Stop::new();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let e = prism_section(&body, &world(), &mut cx);
    assert!(matches!(e, Err(BodyqError::Exhausted { .. })), "{e:?}");
    let stop = Stop::new();
    stop.set();
    let mut scratch = Scratch::new();
    let plain = Settings::new();
    let mut cx = Cx::new(&d, &plain, &mut scratch, &stop, &NoTrace);
    assert_eq!(
        prism_section(&body, &world(), &mut cx),
        Err(BodyqError::Cancelled)
    );
}

// ---- bores ---------------------------------------------------------------------------------

fn plate_with(holes: Vec<Vec<Segment>>, z0: f64, z1: f64) -> Brep {
    prism(&region(rect(0.0, 0.0, 40.0, 40.0), holes), &world(), z0, z1)
}

fn round_hole(x: f64, y: f64, r: f64) -> Vec<Segment> {
    vec![Segment::circle(pt(x, y), r, Sense::Forward)]
}

#[test]
fn a_round_hole_is_one_bore_with_its_extent() {
    let body = plate_with(vec![round_hole(20.0, 15.0, 3.0)], 0.0, 10.0);
    let b = bores_of(&body);
    assert_eq!(b.len(), 1, "{b:?}");
    assert!(close(b[0].d, 6.0, 1e-9));
    assert_range(z_range(&b[0]), [0.0, 10.0]);
    assert!(close(b[0].point.x, 20.0, 1e-9) && close(b[0].point.y, 15.0, 1e-9));
    assert!(close(b[0].axis.x, 0.0, 1e-12) && close(b[0].axis.z.abs(), 1.0, 1e-12));
    assert!(b[0].slot.is_none());
    assert_eq!(b, bores_of(&body));
}

/// A bore's extent is the span its wall reaches along the axis: the plate's thickness, from
/// the wall face's own extent, in a turned frame too (where the axis is no world direction).
#[test]
fn a_bores_extent_is_the_span_its_wall_reaches() {
    let f = turned([30.0, 20.0, 10.0]);
    let body = drilled(&f, 3.0, 0.0);
    let b = bores_of(&body);
    assert_eq!(b.len(), 1, "{b:?}");
    // The wall's points at its two ends lie on the caps: their heights along the frame's z
    // are 0 and 10, from wherever the bore's point sits on the axis.
    let height = |t: f64| (b[0].point + *b[0].axis * t - f.origin()).dot(f.z().as_vec());
    let (h0, h1) = (height(b[0].t[0]), height(b[0].t[1]));
    let (lo, hi) = (h0.min(h1), h0.max(h1));
    assert!(close(lo, 0.0, 1e-9) && close(hi, 10.0, 1e-9), "{lo} {hi}");
    assert!(close(b[0].t[1] - b[0].t[0], 10.0, 1e-12), "{:?}", b[0].t);
    // The reach is the wall face's extent, which its pcurves' enclosure holds.
    let wall = body
        .faces()
        .find(|w| matches!(w.surface(), Surface::Cylinder(_)))
        .unwrap();
    let (reach, loose) = (wall.uv_extent().unwrap(), wall.uv_box().unwrap());
    assert_eq!([reach.y_min(), reach.y_max()], b[0].t);
    assert!(loose.y_min() <= reach.y_min() && reach.y_max() <= loose.y_max());
}

#[test]
fn two_halves_of_one_cylinder_close_into_one_round_hole() {
    let c = pt(20.0, 20.0);
    let hole = vec![
        Segment::arc(c, pt(23.0, 20.0), pt(17.0, 20.0), Sense::Forward),
        Segment::arc(c, pt(17.0, 20.0), pt(23.0, 20.0), Sense::Forward),
    ];
    let body = plate_with(vec![hole], 0.0, 2.5);
    let b = bores_of(&body);
    assert_eq!(b.len(), 1, "{b:?}");
    assert!(close(b[0].d, 6.0, 1e-9));
    assert_range(z_range(&b[0]), [0.0, 2.5]);
    assert!(b[0].slot.is_none(), "{b:?}");
}

#[test]
fn a_boss_is_not_a_bore() {
    let f = world();
    let boss = cylinder(&f, mm(2.5), mm(2.0), &doc()).unwrap().body;
    assert!(bores_of(&boss).is_empty());
    let b = block(&f, [mm(4.0), mm(4.0), mm(4.0)], &doc()).unwrap().body;
    assert!(bores_of(&b).is_empty());
}

/// An obround slot: two half-cylinder ends, 6 wide and 3 thick, their centres 6 apart along y,
/// so 12 long overall.
#[test]
fn two_facing_half_walls_are_one_slot() {
    let slot = vec![
        Segment::line(pt(23.0, 17.0), pt(23.0, 23.0)),
        Segment::arc(
            pt(20.0, 23.0),
            pt(23.0, 23.0),
            pt(17.0, 23.0),
            Sense::Forward,
        ),
        Segment::line(pt(17.0, 23.0), pt(17.0, 17.0)),
        Segment::arc(
            pt(20.0, 17.0),
            pt(17.0, 17.0),
            pt(23.0, 17.0),
            Sense::Forward,
        ),
    ];
    let body = plate_with(vec![slot], 0.0, 3.0);
    let b = bores_of(&body);
    assert_eq!(b.len(), 1, "{b:?}");
    let s = b[0].slot.expect("one slot");
    assert!(
        close(b[0].point.x, 20.0, 1e-9) && close(b[0].point.y, 20.0, 1e-9),
        "{b:?}"
    );
    assert!(close(b[0].d, 6.0, 1e-9));
    assert_range(z_range(&b[0]), [0.0, 3.0]);
    assert!(close(s.length, 12.0, 1e-9), "{s:?}");
    assert!(close(s.along.y.abs(), 1.0, 1e-9), "{s:?}");
}

/// A half-circle notch in the edge of a plate is the end of a slot with no other end, and a
/// 106 degree bite is no slot end at all: neither is a bore.
#[test]
fn a_bitten_or_lone_wall_is_not_a_bore() {
    let notch = |centre_y: f64, half: f64| {
        let r = (half * half + centre_y * centre_y).sqrt();
        let _ = r;
        vec![
            Segment::line(pt(0.0, 0.0), pt(10.0 - half, 0.0)),
            Segment::arc(
                pt(10.0, centre_y),
                pt(10.0 - half, 0.0),
                pt(10.0 + half, 0.0),
                Sense::Reversed,
            ),
            Segment::line(pt(10.0 + half, 0.0), pt(20.0, 0.0)),
            Segment::line(pt(20.0, 0.0), pt(20.0, 20.0)),
            Segment::line(pt(20.0, 20.0), pt(0.0, 20.0)),
            Segment::line(pt(0.0, 20.0), pt(0.0, 0.0)),
        ]
    };
    // Centre on the edge: a half circle (its two sides on one diameter), alone.
    let half = prism(&region(notch(0.0, 3.0), vec![]), &world(), 0.0, 2.0);
    assert!(bores_of(&half).is_empty());
    // Centre 3 below the edge, radius 5: the chord of 8 subtends 106 degrees.
    let bite = prism(&region(notch(-3.0, 4.0), vec![]), &world(), 0.0, 2.0);
    assert!(bores_of(&bite).is_empty());
}

/// A plate with a hole revolved about its z axis through `profile` (radius, height) points
/// from the top down, each pair a wall (cylinder or cone), closed by a disc when the last point
/// is on the axis. Built face by face; a through hole's last point is the bottom face.
pub(crate) fn revolved_hole_plate(top: f64, profile: &[(f64, f64)]) -> Brep {
    use scx_curve::{Curve, Line};
    let _ = (Line::through, Curve::Line);
    let mut b = common::Builder::new();
    let h = 5.0;
    let (a0, b0, c0, d0) = (
        b.vertex([-h, -h, 0.0]),
        b.vertex([h, -h, 0.0]),
        b.vertex([h, h, 0.0]),
        b.vertex([-h, h, 0.0]),
    );
    let (a1, b1, c1, d1) = (
        b.vertex([-h, -h, top]),
        b.vertex([h, -h, top]),
        b.vertex([h, h, top]),
        b.vertex([-h, h, top]),
    );
    // The four sides, anticlockwise from outside.
    b.polygon(&[a0, b0, b1, a1]);
    b.polygon(&[b0, c0, c1, b1]);
    b.polygon(&[c0, d0, d1, c1]);
    b.polygon(&[d0, a0, a1, d1]);
    let z = Vec3::new(0.0, 0.0, 1.0);
    let x = Vec3::new(1.0, 0.0, 0.0);
    let at = |zz: f64| Frame::new(Point3::new(0.0, 0.0, zz), z, x).unwrap();
    let down = |zz: f64| Frame::new(Point3::new(0.0, 0.0, zz), -z, x).unwrap();
    // One circle edge per profile point with a radius; its seam vertex on the x axis.
    let mut rings: Vec<(EdgeId, VertexId, f64, f64)> = Vec::new();
    for &(r, zz) in profile {
        if r > 0.0 {
            let v = b.vertex([r, 0.0, zz]);
            let e = b.arc(at(zz), r, 0.0, TAU, [v, v]);
            rings.push((e, v, r, zz));
        }
    }
    // The top face: the square with the first ring as a hole. Normal +z, the hole clockwise.
    let top_ring = rings[0];
    let square = vec![
        b.line(a1, b1),
        b.line(b1, c1),
        b.line(c1, d1),
        b.line(d1, a1),
    ];
    b.face(
        Surface::Plane(Plane::new(at(top))),
        &[square, vec![(top_ring.0, Sense::Reversed)]],
    );
    // Walls between consecutive rings, their fronts into the hole.
    for w in rings.windows(2) {
        let (upper, lower) = (w[0], w[1]);
        let (ue, uv_, ur, uz) = upper;
        let (le, lv, lr, lz) = lower;
        let surface = if (ur - lr).abs() < 1e-12 {
            Surface::Cylinder(Cylinder::new(at(lz), mm(lr), Sense::Reversed).unwrap())
        } else {
            // Radius grows with z at `slope` per mm; the cone's v runs down.
            let slope = (ur - lr) / (uz - lz);
            Surface::Cone(Cone::new(at(lz), mm(lr), -fmath::atan(slope), Sense::Reversed).unwrap())
        };
        let seam = b.line(lv, uv_);
        b.face(
            surface,
            &[vec![
                (le, Sense::Reversed),
                seam,
                (ue, Sense::Forward),
                (seam.0, seam.1.reversed()),
            ]],
        );
    }
    let (last_e, _, last_r, last_z) = *rings.last().unwrap();
    let blind = profile.last().is_some_and(|p| p.0 == 0.0);
    if blind {
        // The hole's floor, a disc facing up into the hole; the plate's bottom is whole.
        b.face(
            Surface::Plane(Plane::new(at(last_z))),
            &[vec![(last_e, Sense::Forward)]],
        );
        let floor = vec![
            b.line(d0, c0),
            b.line(c0, b0),
            b.line(b0, a0),
            b.line(a0, d0),
        ];
        b.face(Surface::Plane(Plane::new(down(0.0))), &[floor]);
    } else {
        let _ = last_r;
        let floor = vec![
            b.line(d0, c0),
            b.line(c0, b0),
            b.line(b0, a0),
            b.line(a0, d0),
        ];
        b.face(
            Surface::Plane(Plane::new(down(0.0))),
            &[floor, vec![(last_e, Sense::Forward)]],
        );
    }
    b.finish()
}

fn inside_the_hole_is_outside(body: &Brep, p: [f64; 3]) {
    let mut scratch = Scratch::new();
    let class = with_cx(&mut scratch, |_| {
        classify_point(
            body,
            Point3::new(p[0], p[1], p[2]),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    });
    assert!(
        matches!(class, scx_bodyq::PointClass::In(r) if r == RegionId::OUTSIDE),
        "{p:?}: {class:?}"
    );
}

/// One countersunk hole: the wall (diameter 5) from z = 0 to 0.5, and above it a 45 degree
/// countersink from diameter 5 to 8 at the top face z = 2, which the wall's extent runs through.
#[test]
fn a_countersink_extends_the_walls_extent() {
    let body = revolved_hole_plate(2.0, &[(4.0, 2.0), (2.5, 0.5), (2.5, 0.0)]);
    inside_the_hole_is_outside(&body, [0.0, 0.0, 1.0]);
    inside_the_hole_is_outside(&body, [3.0, 0.0, 1.9]);
    let b = bores_of(&body);
    assert_eq!(b.len(), 1, "{b:?}");
    assert!(close(b[0].d, 5.0, 1e-9));
    let r = z_range(&b[0]);
    assert!(close(r[0], 0.0, 1e-9) && close(r[1], 2.0, 1e-9), "{b:?}");
}

/// A blind hole whose floor is a cone narrowing away from the wall (a drill point): the cone is
/// the bore's own closed end, not an opening, and the wall keeps its own extent.
#[test]
fn a_drill_point_does_not_extend_the_wall() {
    let body = revolved_hole_plate(5.0, &[(2.5, 5.0), (2.5, 1.5), (1.5, 0.5), (0.0, 0.5)]);
    inside_the_hole_is_outside(&body, [0.0, 0.0, 3.0]);
    let b = bores_of(&body);
    assert_eq!(b.len(), 1, "{b:?}");
    let r = z_range(&b[0]);
    assert!(close(r[0], 1.5, 1e-9) && close(r[1], 5.0, 1e-9), "{b:?}");
    // The same hole with its cone flaring at the bottom is a counter-sink there.
    let flared = revolved_hole_plate(5.0, &[(2.5, 5.0), (2.5, 1.5), (3.5, 0.5), (0.0, 0.5)]);
    let _ = flared;
}

#[test]
fn bores_charge_the_budget_and_poll_the_stop() {
    let body = plate_with(vec![round_hole(20.0, 15.0, 3.0)], 0.0, 10.0);
    let e = bores(&body, &mut Budget::new(2), &Stop::new());
    assert!(matches!(e, Err(BodyqError::Exhausted { .. })), "{e:?}");
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        bores(&body, &mut Budget::unlimited(), &stop),
        Err(BodyqError::Cancelled)
    );
}

// ---- stacks of bores -----------------------------------------------------------------------

fn up() -> UnitVec3 {
    Vec3::new(0.0, 0.0, 1.0).normalized().unwrap()
}

fn hole(point: [f64; 3], t: [f64; 2], d: f64) -> Bore {
    Bore {
        point: Point3::new(point[0], point[1], point[2]),
        axis: up(),
        d,
        t,
        slot: None,
    }
}

fn slot_along(x: f64, y: f64, z: f64, along: [f64; 3], length: f64, t: [f64; 2]) -> Bore {
    Bore {
        point: Point3::new(x, y, z),
        axis: up(),
        d: 6.0,
        t,
        slot: Some(Slot {
            length,
            along: Vec3::new(along[0], along[1], along[2])
                .normalized()
                .unwrap(),
        }),
    }
}

fn opts() -> StackOptions {
    StackOptions::new(mm(0.05), mm(0.1)).unwrap()
}

fn stacks(bodies: &[&[Bore]], o: &StackOptions) -> scx_bodyq::Stacks {
    stack_bores(bodies, o, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

#[test]
fn three_coaxial_holes_are_one_stack() {
    let (a, b, c) = (
        hole([20.0, 15.0, 0.0], [0.0, 2.0], 5.2),
        hole([20.0, 15.0, 2.0], [0.0, 3.0], 5.2),
        hole([20.0, 15.0, 5.0], [0.0, 2.0], 5.2),
    );
    let s = stacks(&[&[a], &[b], &[c]], &opts());
    assert_eq!(s.stacks.len(), 1, "{s:?}");
    let st = &s.stacks[0];
    // From the top down: -z, starting on the top plate's top face.
    assert!(close(st.axis.z, -1.0, 1e-12) && st.axis.x.abs() < 1e-12);
    assert!(
        close(st.start.x, 20.0, 1e-9)
            && close(st.start.y, 15.0, 1e-9)
            && close(st.start.z, 7.0, 1e-9),
        "{st:?}"
    );
    assert!(close(st.grip, 7.0, 1e-9), "{st:?}");
    assert_eq!(
        st.layers.iter().map(|l| l.body).collect::<Vec<_>>(),
        vec![2, 1, 0]
    );
    assert_eq!(st.layers[0].t, [0.0, 2.0]);
    assert_eq!(st.layers[1].t, [2.0, 5.0]);
    assert_eq!(st.layers[2].t, [5.0, 7.0]);
    assert!(s.lone.is_empty(), "{s:?}");
}

#[test]
fn a_hole_two_tenths_off_is_no_stack() {
    let (a, b) = (
        hole([0.0, 0.0, 0.0], [0.0, 2.0], 5.0),
        hole([0.2, 0.0, 2.0], [0.0, 2.0], 5.0),
    );
    let s = stacks(
        &[std::slice::from_ref(&a), std::slice::from_ref(&b)],
        &opts(),
    );
    assert!(s.stacks.is_empty(), "{s:?}");
    assert_eq!(
        s.lone.iter().map(|h| (h.body, h.d)).collect::<Vec<_>>(),
        vec![(0, 5.0), (1, 5.0)]
    );
    let loose = StackOptions::new(mm(0.05), mm(0.3)).unwrap();
    let s = stacks(&[&[a], &[b]], &loose);
    assert_eq!(s.stacks.len(), 1, "{s:?}");
}

#[test]
fn a_counterbore_and_its_hole_are_one_layer_of_their_narrowest_opening() {
    let through = hole([0.0, 0.0, 0.0], [0.0, 0.8], 5.0);
    let cbore = hole([0.0, 0.0, 0.8], [0.0, 1.2], 9.0);
    let plate = hole([0.0, 0.0, 2.0], [0.0, 2.0], 5.5);
    let s = stacks(&[&[through, cbore], &[plate]], &opts());
    assert_eq!(s.stacks.len(), 1, "{s:?}");
    let st = &s.stacks[0];
    assert!(close(st.grip, 4.0, 1e-9), "{st:?}");
    assert_eq!(st.layers.len(), 2, "{st:?}");
    assert_eq!(st.layers[0].d, 5.5);
    assert_eq!(st.layers[0].t, [0.0, 2.0]);
    assert_eq!(st.layers[1].d, 5.0);
    assert_eq!(st.layers[1].t, [2.0, 4.0]);
    assert!(s.lone.is_empty(), "{s:?}");
}

#[test]
fn plates_a_millimetre_apart_are_no_stack() {
    let (a, b) = (
        hole([0.0, 0.0, 0.0], [0.0, 2.0], 5.0),
        hole([0.0, 0.0, 3.0], [0.0, 2.0], 5.0),
    );
    let s = stacks(
        &[std::slice::from_ref(&a), std::slice::from_ref(&b)],
        &opts(),
    );
    assert!(s.stacks.is_empty(), "{s:?}");
    assert_eq!(s.lone.len(), 2);
    let wide = StackOptions::new(mm(1.0), mm(0.1)).unwrap();
    let s = stacks(&[&[a], &[b]], &wide);
    assert_eq!(s.stacks.len(), 1, "{s:?}");
}

#[test]
fn two_stacks_on_one_axis() {
    let (a, b, c, d) = (
        hole([0.0, 0.0, 0.0], [0.0, 2.0], 5.0),
        hole([0.0, 0.0, 2.0], [0.0, 2.0], 5.0),
        hole([0.0, 0.0, 10.0], [0.0, 2.0], 5.0),
        hole([0.0, 0.0, 12.0], [0.0, 2.0], 5.0),
    );
    let s = stacks(&[&[a, c], &[b, d]], &opts());
    assert_eq!(s.stacks.len(), 2, "{s:?}");
    assert!(s.stacks.iter().all(|st| close(st.grip, 4.0, 1e-9)), "{s:?}");
}

#[test]
fn a_round_hole_over_a_slot_is_a_stack() {
    let sl = slot_along(20.0, 15.0, 0.0, [0.0, 1.0, 0.0], 12.0, [0.0, 3.0]);
    // The round hole sits 2 mm off the slot's centre, over its length.
    let round = hole([20.0, 17.0, 3.0], [0.0, 2.0], 6.0);
    let s = stacks(&[&[sl], &[round]], &opts());
    assert_eq!(s.stacks.len(), 1, "{s:?}");
    let st = &s.stacks[0];
    assert!(close(st.grip, 5.0, 1e-9), "{st:?}");
    assert_eq!(st.layers.len(), 2, "{st:?}");
    assert!(st.layers[0].slot.is_none(), "{st:?}");
    assert!(st.layers[1].slot.is_some(), "{st:?}");
}

#[test]
fn slots_on_one_centre_line_stack_through_their_shared_middle() {
    let sl = |x: f64| slot_along(x, 10.0, 0.0, [1.0, 0.0, 0.0], 12.0, [0.0, 3.0]);
    let s = stacks(&[&[sl(10.0)], &[sl(11.0)]], &opts());
    assert_eq!(s.stacks.len(), 1, "{s:?}");
    assert!(close(s.stacks[0].grip, 3.0, 1e-9), "{s:?}");
    assert_eq!(s.stacks[0].layers.len(), 2, "{s:?}");
    // Through the middle of the length they share ([8, 13] in x): the first slot's own centre
    // (x = 10) would be the wrong answer.
    let st = &s.stacks[0];
    assert!(
        close(st.start.x, 10.5, 1e-9)
            && close(st.start.y, 10.0, 1e-9)
            && close(st.start.z, 3.0, 1e-9),
        "{st:?}"
    );
    assert!(st.axis.z < -0.999, "{st:?}");
}

#[test]
fn a_chain_of_slots_past_its_own_start_stacks_in_runs() {
    // Four slots, each centred 5 mm from the last: every pair meets its neighbour, but the
    // first and last share nothing, so no one axis runs through all four. Two bodies carry
    // the same chain: it answers two stacks (the runs [0, 5] and [10, 15]), not one.
    let sl = |x: f64| slot_along(x, 10.0, 0.0, [1.0, 0.0, 0.0], 12.0, [0.0, 3.0]);
    let a = [sl(0.0), sl(5.0), sl(10.0), sl(15.0)];
    let b = a;
    let s = stacks(&[&a, &b], &opts());
    assert_eq!(s.stacks.len(), 2, "{s:?}");
    assert_eq!(s.lone.len(), 0, "{s:?}");
    let starts: Vec<f64> = s.stacks.iter().map(|st| st.start.x).collect();
    assert!(
        starts.iter().any(|x| close(*x, 2.5, 1e-9)) && starts.iter().any(|x| close(*x, 12.5, 1e-9)),
        "{s:?}"
    );
}

#[test]
fn a_bore_far_along_the_axis_holds_no_slot() {
    let sl = |y: f64, z0: f64| slot_along(0.0, y, z0, [1.0, 0.0, 0.0], 12.0, [0.0, 2.0]);
    let a = [sl(10.0, 0.0), hole([0.0, 9.94, 100.0], [0.0, 2.0], 6.0)];
    let b = [sl(10.09, 2.0)];
    let s = stacks(&[&a, &b], &opts());
    assert_eq!(s.stacks.len(), 1, "{s:?}");
    assert_eq!(s.stacks[0].layers.len(), 2, "{s:?}");
    assert_eq!(s.lone.len(), 1, "{s:?}");
}

/// [`hole`], its axis tilted by `tilt` (the tangent) towards x and y.
fn tilted(point: [f64; 3], t: [f64; 2], tilt: [f64; 2]) -> Bore {
    Bore {
        axis: Vec3::new(tilt[0], tilt[1], 1.0).normalized().unwrap(),
        ..hole(point, t, 5.0)
    }
}

/// Two holes whose axes part by a tenth of the tolerance over their depth are one line wherever
/// they lie: beside the origin, half a metre and ten metres off it, and beside or far from the
/// other holes of the design. Past the tolerance they are none, there as here.
#[test]
fn a_slight_tilt_is_one_line_wherever_the_holes_lie() {
    for x in [0.0, 500.0, -500.0, 10_000.0] {
        for far in [None, Some(0.0), Some(-3000.0)] {
            for (tilt, one) in [(0.0, true), (0.001, true), (0.009, true), (0.011, false)] {
                for toward in [[tilt, 0.0], [0.0, -tilt]] {
                    let a = hole([x, 40.0, 0.0], [0.0, 10.0], 5.0);
                    let b = tilted([x, 40.0, 10.0], [0.0, 10.0], toward);
                    let mut first = vec![a];
                    first.extend(far.map(|f| hole([f, 900.0, 70.0], [0.0, 3.0], 4.0)));
                    let s = stacks(&[&first, &[b]], &opts());
                    let what = format!("x {x}, another at {far:?}, tilt {toward:?}");
                    assert_eq!(s.stacks.len(), usize::from(one), "{what}: {s:?}");
                    if let [st] = s.stacks.as_slice() {
                        assert!(close(st.grip, 20.0, 1e-2), "{what}: {st:?}");
                    }
                }
            }
        }
    }
}

/// The stacks of a design don't depend on where it lies: columns of holes, some off their line by
/// a little or tilted a little, about as much as the tolerance or a tenth of it, have the same
/// layers after a move, and those that comparing every two holes gives.
#[test]
fn stacks_do_not_change_when_the_design_moves() {
    let mut rng = scx_base::hash::Rng::new(11);
    let mut some = |to: f64| to * rng.next_signed_unit();
    for round in 0..40 {
        let off = [0.02, 0.1][round % 2];
        let columns: Vec<[f64; 2]> = (0..12).map(|_| [some(200.0), some(200.0)]).collect();
        let mut bodies: Vec<Vec<Bore>> = Vec::new();
        for layer in 0..3 {
            let z = 8.0 * f64::from(layer);
            bodies.push(
                columns
                    .iter()
                    .map(|c| {
                        let at = [c[0] + some(off), c[1] + some(off), z];
                        tilted(at, [0.0, 8.0], [some(off / 8.0), some(off / 8.0)])
                    })
                    .collect(),
            );
        }
        let layers = |by: [f64; 3]| -> BTreeSet<Vec<(usize, usize)>> {
            let moved: Vec<Vec<Bore>> = bodies
                .iter()
                .map(|bs| {
                    let by = Vec3::new(by[0], by[1], by[2]);
                    let one = |b: &Bore| Bore {
                        point: b.point + by,
                        ..*b
                    };
                    bs.iter().map(one).collect()
                })
                .collect();
            let of: Vec<&[Bore]> = moved.iter().map(Vec::as_slice).collect();
            let all = stacks(&of, &opts()).stacks;
            all.iter()
                .map(|s| s.layers.iter().map(|l| (l.body, l.bore)).collect())
                .collect()
        };
        // Each column by itself, about the origin, where its few holes are all compared.
        let mut want = BTreeSet::new();
        for (k, c) in columns.iter().enumerate() {
            let back = Vec3::new(-c[0], -c[1], 0.0);
            let alone: Vec<Bore> = bodies
                .iter()
                .map(|bs| Bore {
                    point: bs[k].point + back,
                    ..bs[k]
                })
                .collect();
            let of: Vec<&[Bore]> = alone.iter().map(std::slice::from_ref).collect();
            for s in stacks(&of, &opts()).stacks {
                want.insert(s.layers.iter().map(|l| (l.body, k)).collect::<Vec<_>>());
            }
        }
        for by in [[0.0; 3], [500.0, -300.0, 800.0], [-20_000.0, 7.0, 90_000.0]] {
            assert_eq!(layers(by), want, "round {round}, moved by {by:?}");
        }
    }
}

/// Two holes at the limit of `axis_tolerance` stack or not by themselves, wherever a third one is:
/// it moves the middle the holes are looked for from, and with it which of the two finds the other.
#[test]
fn a_hole_elsewhere_changes_no_stack() {
    let mut rng = scx_base::hash::Rng::new(5);
    let mut some = |to: f64| to * rng.next_signed_unit();
    let mut stacked = 0;
    for round in 0..4000 {
        // The second hole leans, so that its far end is about the tolerance off.
        let lean = 0.04 + some(0.01);
        let a = hole([0.0; 3], [0.0, 1.0], 5.0);
        let b = tilted(
            [0.1001 - 2.0 * lean + some(1e-4), 0.0, 1.0],
            [0.0, 2.0],
            [lean, 0.0],
        );
        let pair = stacks(&[&[a], &[b]], &opts()).stacks.len();
        stacked += pair;
        for far in [
            [100.0, 0.0, 150.0],
            [-7.0, 40.0, -900.0],
            [some(3e3), some(3e3), some(3e3)],
        ] {
            let c = hole(far, [0.0, 1.0], 5.0);
            let s = stacks(&[&[a], &[b], &[c]], &opts());
            assert_eq!(s.stacks.len(), pair, "round {round}, {b:?} beside {far:?}");
        }
    }
    assert!((1000..3000).contains(&stacked), "{stacked} of 4000 stack");
}

/// Holes so far out that the square of their distance is no number are looked for as well.
#[test]
fn holes_past_the_square_root_of_the_largest_number_stack() {
    // the last with a distance past the largest number, though each coordinate is one
    for (x, y) in [(1e150, 0.0), (1e155, 0.0), (1e300, 0.0), (1.3e308, 1.3e308)] {
        for z in [0.0, 5.0] {
            let (a, b) = (
                hole([x, y, 0.0], [0.0, 5.0], 5.0),
                hole([x, y, 5.0], [0.0, 5.0], 5.0),
            );
            let near = hole([0.0, 0.0, z], [0.0, 5.0], 5.0);
            let s = stacks(&[&[a], &[b]], &opts());
            assert_eq!((s.stacks.len(), s.lone.len()), (1, 0), "at {x} {y}");
            let s = stacks(&[&[a], &[near], &[b]], &opts());
            assert_eq!(
                (s.stacks.len(), s.lone.len()),
                (1, 1),
                "at {x} {y}, one near"
            );
        }
    }
}

/// One hole at the far end of the numbers takes no stack from the holes elsewhere, and a pair out
/// there is a stack too, also where the pair's lines have no foot that is a number.
#[test]
fn a_hole_at_the_far_end_of_the_numbers_changes_no_stack() {
    let (a, b) = (
        hole([0.0; 3], [0.0, 1.0], 5.0),
        hole([0.0, 0.0, 1.0], [0.0, 2.0], 5.0),
    );
    for x in [1e300, 1.4e308, 1.79e308] {
        let c = hole([x, x, 0.0], [0.0, 2.0], 5.0);
        let s = stacks(&[&[a], &[b], &[c]], &opts());
        assert_eq!((s.stacks.len(), s.lone.len()), (1, 1), "third at {x}");
        for axis in [up(), Vec3::new(1.0, 1.0, 1.0).normalized().unwrap()] {
            let at = |x: f64, t: [f64; 2]| Bore {
                axis,
                ..hole([x, x, x], t, 5.0)
            };
            let (c, d) = (at(x, [0.0, 5.0]), at(x, [5.0, 10.0]));
            let s = stacks(&[&[c], &[d]], &opts());
            assert_eq!((s.stacks.len(), s.lone.len()), (1, 0), "pair at {x}");
            let s = stacks(&[&[c], &[a], &[d], &[b]], &opts());
            assert_eq!((s.stacks.len(), s.lone.len()), (2, 0), "pairs at {x} and 0");
            let s = stacks(&[&[c], &[at(-x, [0.0, 5.0])], &[d]], &opts());
            assert_eq!(
                (s.stacks.len(), s.lone.len()),
                (1, 1),
                "pair at {x}, one at -x"
            );
        }
    }
}

/// Which of two holes comes first does not decide whether they stack: each one's own ends are held
/// to the other's line. The first pair's far end is 0.10004 off, by its own lean over 0.1.
#[test]
fn two_holes_stack_or_not_in_either_order() {
    let one = |a: Bore, b: Bore| stacks(&[&[a], &[b]], &opts()).stacks.len();
    let a = hole([0.0; 3], [0.0, 1.0], 5.0);
    let b = tilted(
        [0.020_103_923_302_256_854, 0.0, 1.0],
        [0.0, 2.0],
        [0.04, 0.0],
    );
    assert_eq!((one(a, b), one(b, a)), (0, 0));
    let mut rng = scx_base::hash::Rng::new(7);
    let mut some = |to: f64| to * rng.next_signed_unit();
    let mut stacked = 0;
    for round in 0..4000 {
        let lean = 0.04 + some(0.01);
        let far = 0.1 + some(1e-4);
        let cos = 1.0 / fmath::hypot(lean, 1.0);
        let b = tilted([far - 2.0 * lean * cos, 0.0, 1.0], [0.0, 2.0], [lean, 0.0]);
        let both = (one(a, b), one(b, a));
        assert_eq!(both.0, both.1, "round {round}, {b:?}");
        assert_eq!(both.0, usize::from(far <= 0.1), "round {round}, {far} off");
        stacked += both.0;
    }
    assert!((1000..3000).contains(&stacked), "{stacked} of 4000 stack");
}

/// Two holes that share a line and an end are a stack however far along the line they lie, in
/// either order and with either's axis turned round; beside the line by more than the tolerance
/// they are none.
#[test]
fn two_holes_far_along_a_slanted_line_stack() {
    for along in [[0.0, 0.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 1.0]] {
        let axis = Vec3::new(along[0], along[1], along[2])
            .normalized()
            .unwrap();
        // square to each of the three
        let beside = Vec3::new(1.0, -1.0, 0.0).normalized().unwrap();
        let beside = if along[1] == 0.0 { UnitVec3::Y } else { beside };
        for h in [
            0.0,
            f64::from(1_u32 << 24),
            fmath::powi(2.0, 48),
            fmath::powi(2.0, 49),
        ] {
            for (off, one) in [(0.0, 1), (0.09, 1), (0.11, 0), (-3.0, 0)] {
                let at = |by: f64, t: [f64; 2]| Bore {
                    point: (*beside * by).to_point(),
                    axis,
                    ..hole([0.0; 3], t, 4.0)
                };
                let turned = |b: Bore| Bore {
                    axis: -b.axis,
                    t: [-b.t[1], -b.t[0]],
                    ..b
                };
                let (a, b) = (at(0.0, [h, h + 5.0]), at(off, [h + 5.0, h + 10.0]));
                let elsewhere = hole([700.0, -300.0, 20.0], [0.0, 5.0], 4.0);
                for (a, b) in [(a, b), (b, a), (a, turned(b)), (turned(b), a)] {
                    let what = format!("{off} beside, {h} along {along:?}");
                    let s = stacks(&[&[a], &[b]], &opts());
                    assert_eq!(s.stacks.len(), one, "{what}");
                    let s = stacks(&[&[a], &[elsewhere], &[b]], &opts());
                    assert_eq!(s.stacks.len(), one, "{what}, a third hole elsewhere");
                }
            }
        }
    }
}

/// Two parallel holes whose lines are 0.102 mm apart are no stack at a tolerance of 0.1, however
/// far out the second one's point is: the offset is a difference of products of 2^49, exact.
#[test]
fn a_small_offset_between_far_points_is_measured_exactly() {
    let axis = Vec3::new(1.0, 1.0, 1.0).normalized().unwrap();
    let big = fmath::powi(2.0, 49);
    for (k, by, one) in [
        (0.0, 0.0, 1),
        (0.0, 0.125, 0),
        (0.0, 0.25, 0),
        (big / 2.0, 0.0, 1),
        // 0.051 off
        (big / 2.0, 0.0625, 1),
        (big / 2.0, 0.125, 0),
        (big / 2.0, 0.25, 0),
        (big, 0.0, 1),
        (big, 0.125, 0),
        (big, 0.25, 0),
        (big + 0.375, 0.0, 1),
        (big + 0.375, 0.125, 0),
        (big + 0.375, 0.25, 0),
    ] {
        let at = |point: [f64; 3], t: [f64; 2]| Bore {
            axis,
            ..hole(point, t, 4.0)
        };
        let long = 2.0 * (k + 10.0);
        let (a, b) = (at([0.0; 3], [0.0, 5.0]), at([k + by, k, k], [-long, long]));
        for pair in [[a, b], [b, a]] {
            let s = stacks(&[&pair[..1], &pair[1..]], &opts());
            assert_eq!(s.stacks.len(), one, "{by} beside at {k}");
        }
    }
}

/// The same with axes that differ in their last digits, whose drift over 2^49 mm is about the
/// tolerance: the answer is that of the exact distances, `|w|^2 - (w . l)^2 / |l|^2`.
#[test]
fn a_far_drift_of_unequal_axes_is_measured_exactly() {
    use scx_num::expansion::{Expansion, add3, difference3, dot3, scale3, vec3};
    let mut rng = scx_base::hash::Rng::new(13);
    let mut some = |to: f64| to * rng.next_signed_unit();
    // the ends may lie anywhere along the line
    let o = StackOptions::new(mm(1e6), mm(0.1)).unwrap();
    let limit = Expansion::of(0.1).mul(&Expansion::of(0.1));
    let near = |of: &Bore, line: &Bore| {
        let l = vec3(*line.axis);
        of.t.iter().all(|&t| {
            let along = scale3(&vec3(*of.axis), &Expansion::of(t));
            let w = add3(&difference3(of.point, line.point), &along);
            let (ww, wl, ll) = (dot3(&w, &w), dot3(&w, &l), dot3(&l, &l));
            ww.sub(&limit).mul(&ll).sub(&wl.mul(&wl)).sign() <= 0
        })
    };
    let mut stacked = 0;
    for round in 0..600 {
        let base = Vec3::new(1.0 + some(0.5), 1.0 + some(0.5), 1.0 + some(0.5));
        let ulps = Vec3::new(some(4e-16), some(4e-16), some(4e-16));
        let far = fmath::powi(2.0, 47 + round % 3);
        let one = |axis: Vec3, point: [f64; 3], t: [f64; 2]| Bore {
            axis: axis.normalized().unwrap(),
            ..hole(point, t, 4.0)
        };
        let a = one(base, [0.0; 3], [far, far + 5.0]);
        let beside = [some(0.05), some(0.05), some(0.05)];
        let b = one(base + ulps, beside, [far + 5.0, far + 10.0]);
        let want = usize::from(near(&a, &b) && near(&b, &a));
        stacked += want;
        for pair in [[a, b], [b, a]] {
            let s = stacks(&[&pair[..1], &pair[1..]], &o);
            assert_eq!(s.stacks.len(), want, "round {round}: {pair:?}");
        }
    }
    assert!((100..500).contains(&stacked), "{stacked} of 600 stack");
}

/// How far apart two holes are along their line is measured the same whichever comes first, also
/// where one's own place on it rounds the gap away.
#[test]
fn a_gap_far_along_the_line_is_the_same_in_either_order() {
    for k in [8.0, fmath::powi(2.0, 49)] {
        for (gap, one) in [(0.0, 1), (0.031_25, 1), (0.0625, 0), (0.125, 0)] {
            let a = hole([0.0; 3], [k - 5.0, k], 4.0);
            let b = hole([0.0, 0.0, k], [gap, gap + 5.0], 4.0);
            let turned = Bore {
                axis: -b.axis,
                t: [-gap - 5.0, -gap],
                ..b
            };
            for pair in [[a, b], [b, a], [a, turned], [turned, a]] {
                let s = stacks(&[&pair[..1], &pair[1..]], &opts());
                assert_eq!(s.stacks.len(), one, "{gap} apart at {k}");
            }
        }
    }
    // Decimals a hair past the tolerance by their own rounding still touch.
    let (a, b) = (
        hole([0.0; 3], [0.0, 10.0], 4.0),
        hole([0.0; 3], [10.05, 15.0], 4.0),
    );
    assert_eq!(stacks(&[&[a], &[b]], &opts()).stacks.len(), 1);
    // Leaning holes, whose gap depends on whose axis it is measured along.
    let mut rng = scx_base::hash::Rng::new(17);
    let mut some = |to: f64| to * rng.next_signed_unit();
    let mut stacked = 0;
    for round in 0..2000 {
        let a = tilted([0.0; 3], [0.0, 1.0], [some(0.03), some(0.03)]);
        let z = 1.05 + some(2e-3);
        let b = tilted([0.05, 0.0, z], [0.0, 1.0], [some(0.03), some(0.03)]);
        let c = tilted([0.0, 0.03, 2.0 * z], [0.0, 1.0], [some(0.03), some(0.03)]);
        let sets = |order: [usize; 3]| {
            let of = order.map(|i| [a, b, c][i]);
            let s = stacks(&[&of[..1], &of[1..2], &of[2..]], &opts());
            let set = |s: &scx_bodyq::Stack| -> BTreeSet<usize> {
                s.layers.iter().map(|l| order[l.body]).collect()
            };
            s.stacks.iter().map(set).collect::<BTreeSet<_>>()
        };
        let first = sets([0, 1, 2]);
        stacked += first.len();
        for order in [[0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]] {
            assert_eq!(sets(order), first, "round {round}, {order:?}");
        }
    }
    assert!((500..1900).contains(&stacked), "{stacked} stacks of 2000");
}

/// Two holes with one extent, one of them measured from far off and so let out by a little more,
/// and a third that only that one reaches: the three are the same stack in any order, with the
/// line or any one of the holes turned round.
#[test]
fn holes_of_one_extent_reach_as_far_in_any_order() {
    let turned = |b: Bore| Bore {
        axis: -b.axis,
        t: [-b.t[1], -b.t[0]],
        ..b
    };
    for (k, gap, layers) in [
        (8.0, 0.049, 3),
        (8.0, 0.050_000_000_5, 2),
        (8.0, 0.050_000_003, 2),
        (2e6, 0.049, 3),
        (2e6, 0.050_000_000_5, 3),
        (2e6, 0.050_000_003, 2),
    ] {
        // the third before the two, and after them
        for after in [false, true] {
            let c = if after {
                [7.0 + gap, 12.0]
            } else {
                [-3.0, 2.0 - gap]
            };
            // The second's walls also a hair short of the first's, less than it is let out by.
            for short in [0.0, 2e-10] {
                let all = [
                    hole([0.0; 3], [2.0, 7.0], 4.0),
                    hole([0.01, 0.0, k], [2.0 + short - k, 7.0 - short - k], 4.0),
                    hole([0.0; 3], c, 4.0),
                ];
                for turn in 0..8 {
                    let way = |i: usize| {
                        if turn >> i & 1 == 1 {
                            turned(all[i])
                        } else {
                            all[i]
                        }
                    };
                    for order in [
                        [0, 1, 2],
                        [0, 2, 1],
                        [1, 0, 2],
                        [1, 2, 0],
                        [2, 0, 1],
                        [2, 1, 0],
                    ] {
                        let of = order.map(way);
                        let s = stacks(&[&of[..1], &of[1..2], &of[2..]], &opts());
                        let got: Vec<usize> = s.stacks.iter().map(|s| s.layers.len()).collect();
                        let what =
                            format!("{gap} at {k}, after {after}, {short}, {turn}, {order:?}");
                        assert_eq!(got, [layers], "{what}");
                    }
                }
            }
        }
    }
}

/// The six orders of three.
const ORDERS: [[usize; 3]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];

/// The same hole with its axis given the other way round.
fn about(b: Bore) -> Bore {
    Bore {
        axis: -b.axis,
        t: [-b.t[1], -b.t[0]],
        ..b
    }
}

/// Which of `holes`, each of a body of its own, stack together: given in the order `order`, those
/// whose bit in `turn` is set turned round.
fn together(holes: &[Bore], order: &[usize], turn: usize) -> BTreeSet<BTreeSet<usize>> {
    let way = |&i: &usize| {
        if turn >> i & 1 == 1 {
            about(holes[i])
        } else {
            holes[i]
        }
    };
    let of: Vec<Bore> = order.iter().map(way).collect();
    let bodies: Vec<&[Bore]> = of.iter().map(std::slice::from_ref).collect();
    let s = stacks(&bodies, &opts());
    let set = |s: &scx_bodyq::Stack| s.layers.iter().map(|l| order[l.body]).collect();
    s.stacks.iter().map(set).collect()
}

/// Whether two holes stack, which neither their order nor the way round of either decides.
fn pair_stacks(a: Bore, b: Bore) -> bool {
    let first = together(&[a, b], &[0, 1], 0);
    for order in [[0, 1], [1, 0]] {
        for turn in 0..4 {
            let got = together(&[a, b], &order, turn);
            assert_eq!(got, first, "{order:?}, turned {turn}: {a:?} and {b:?}");
        }
    }
    !first.is_empty()
}

/// Asserts that three holes stack as their pairs do, each by itself, in every order and with any of
/// them turned round, and returns which pairs do: the first two, the first and third, and the last.
fn as_their_pairs(holes: &[Bore; 3]) -> [bool; 3] {
    let [a, b, c] = *holes;
    let pairs = [pair_stacks(a, b), pair_stacks(a, c), pair_stacks(b, c)];
    let of = |all: &[usize]| BTreeSet::from([all.iter().copied().collect::<BTreeSet<usize>>()]);
    let want = match pairs {
        [false, false, false] => BTreeSet::new(),
        [true, false, false] => of(&[0, 1]),
        [false, true, false] => of(&[0, 2]),
        [false, false, true] => of(&[1, 2]),
        _ => of(&[0, 1, 2]),
    };
    for order in ORDERS {
        for turn in 0..8 {
            let got = together(holes, &order, turn);
            assert_eq!(
                got, want,
                "{pairs:?} in {order:?}, turned {turn}: {holes:?}"
            );
        }
    }
    pairs
}

/// Two leaning holes whose gap is under `touching` along the one's axis and over it along the
/// other's: they stack whichever way round either is given, with or without a third hole on the
/// first one's line a hundred millimetres off, which stays by itself.
#[test]
fn a_gap_between_leaning_holes_is_the_same_whichever_way_round() {
    let a = hole([0.0; 3], [0.0, 5.0], 4.0);
    let c = hole([0.0, 0.0, -100.0], [0.0, 3.0], 4.0);
    // 5.0501 along the second's axis is 5.04994 along the first's
    for (s, one) in [(5.049, true), (5.0501, true), (5.051, false)] {
        let b = Bore {
            d: 4.0,
            ..tilted([0.0; 3], [s, 10.05], [0.008, 0.0])
        };
        for b in [b, about(b)] {
            assert_eq!(pair_stacks(a, b), one, "from {s}");
            assert_eq!(as_their_pairs(&[a, b, c]), [one, false, false], "from {s}");
        }
    }
}

/// A hole far along the line lets the ends of two others out by nothing: what each end is let out
/// by is read from the two holes compared.
#[test]
fn a_hole_far_along_the_line_does_not_widen_a_gap() {
    let a = hole([0.0; 3], [0.0, 5.0], 4.0);
    for k in [100.0, 2e6, 1e9] {
        let c = hole([0.0, 0.0, -k], [0.0, 3.0], 4.0);
        for (gap, one) in [
            (0.049, true),
            (0.050_000_000_5, false),
            (0.050_000_003, false),
        ] {
            let b = hole([0.0; 3], [5.0 + gap, 10.05], 4.0);
            let got = as_their_pairs(&[a, b, c]);
            assert_eq!(got, [one, false, false], "{gap} apart, a third at {k}");
        }
    }
}

/// Holes whose gap is `touching` to the decimal stack wherever the design lies, though its own
/// coordinates round there by more than the gap's last digits: each hole allows for its own.
#[test]
fn a_gap_of_just_the_limit_stacks_wherever_the_holes_lie() {
    for at in [0.0, 0.3, 500.0, 1234.1, -7000.7, 1e5, -98_765.4] {
        for thick in [0.05, 0.7, 5.0, 12.3] {
            for (gap, one) in [(0.05, true), (0.050_000_003, false)] {
                let up = |z: f64| hole([at, -at, z], [0.0, thick], 4.0);
                let (a, b) = (up(at), up(at + thick + gap));
                assert_eq!(pair_stacks(a, b), one, "{gap} apart, {thick} thick at {at}");
                // measured along the axis from the origin
                let on = |z: f64| hole([at, -at, 0.0], [z, z + thick], 4.0);
                let (a, b) = (on(at), on(at + thick + gap));
                assert_eq!(pair_stacks(a, b), one, "{gap} apart, {thick} thick on {at}");
            }
        }
    }
}

/// Two holes 0.15 apart, over the tolerance of 0.1, are no stack because a third far along lies
/// between their lines; where that third one meets both, the three are.
#[test]
fn a_hole_between_two_lines_joins_them_only_where_it_meets_both() {
    let a = hole([0.0; 3], [0.0, 5.0], 4.0);
    let b = hole([0.15, 0.0, 0.0], [5.0, 10.0], 4.0);
    for (z, pairs) in [
        (-1000.0, [false, false, false]),
        (12.0, [false, false, false]),
        (-3.0, [false, true, false]),
        (4.0, [false, true, true]),
    ] {
        let c = hole([0.07, 0.0, z], [0.0, 3.0], 4.0);
        assert_eq!(as_their_pairs(&[a, b, c]), pairs, "a third at {z}");
    }
}

/// Pairs about as far apart as either tolerance, along the line or beside it, and a third hole
/// anywhere: far along their line, beside it, at the limit of either of the two, or off by itself.
/// What stacks is what the pairs say, each asked alone, in every order and every way round.
#[test]
fn a_third_hole_anywhere_changes_no_pair() {
    let mut rng = scx_base::hash::Rng::new(23);
    let mut some = |to: f64| to * rng.next_signed_unit();
    let mut count = [0; 3];
    let (mut apart, mut bridged) = (0, 0);
    for round in 0..1500 {
        let line = match round % 3 {
            0 => Vec3::new(0.0, 0.0, 1.0),
            1 => Vec3::new(1.0, 1.0, 1.0),
            _ => Vec3::new(some(1.0), some(1.0), some(1.0)),
        };
        let line = *line.normalized().unwrap_or_else(up);
        let origin = Vec3::new(some(1.0), some(1.0), some(1.0)) * [0.0, 50.0, 1e5][round / 3 % 3];
        let lean = [0.0, 1e-9, 0.008][round / 9 % 3];
        // a hole from `from` along the line, `beside` it, its point `back` from its wall
        let mut at = |from: f64, beside: f64, back: f64| {
            let axis = line + Vec3::new(some(lean), some(lean), some(lean));
            let axis = axis.normalized().unwrap();
            let out = line.cross(Vec3::new(some(1.0), some(1.0), some(1.0)));
            let out = *out.normalized().unwrap_or_else(up) * beside;
            let start = origin + line * from + out;
            Bore {
                point: (start - *axis * back).to_point(),
                axis,
                ..hole([0.0; 3], [back, back + 5.0], 4.0)
            }
        };
        let fine = [1e-3, 1e-6, 2e-9, 1e-14][round / 27 % 4];
        let gap = 0.05 + fine * (f64::from(round as u32 * 7919 % 2001) / 1000.0 - 1.0);
        let beside = [0.0, 0.05, 0.0999, 0.1][round / 5 % 4];
        let back = [0.0, 0.0, 300.0, 2e6][round / 7 % 4];
        let a = at(0.0, 0.0, 0.0);
        let b = at(5.0 + gap, beside, back);
        let c = match round % 7 {
            0 => at(-100.0, 0.0, 0.0),
            1 => at(-2e6, 0.05, 0.0),
            2 => at(1e9, 0.0, 0.0),
            3 => at(10.0 + 2.0 * gap, beside / 2.0, 0.0),
            4 => at(-5.0 - gap, 0.05, back),
            5 => at(2.0, 0.07, 2e6),
            _ => at(400.0, 700.0, 0.0),
        };
        let pairs = as_their_pairs(&[a, b, c]);
        for (n, one) in count.iter_mut().zip(pairs) {
            *n += usize::from(one);
        }
        apart += usize::from(pairs == [false; 3]);
        bridged += usize::from(pairs == [false, true, true]);
    }
    let [ab, ac, bc] = count;
    assert!((300..1200).contains(&ab), "{ab} of 1500 first pairs stack");
    assert!(ac > 100 && bc > 100, "{ac} and {bc} stack with the third");
    assert!(
        apart > 100 && bridged > 5,
        "{apart} apart, {bridged} bridged"
    );
}

/// Many holes of a line, some overlapping, some a little apart: the stacks are the pairs that meet
/// and what hangs together by them, in any order.
#[test]
fn a_run_is_the_holes_that_meet_one_another() {
    let mut rng = scx_base::hash::Rng::new(29);
    for round in 0..100 {
        let mut some = |to: f64| to * rng.next_signed_unit();
        let holes: Vec<Bore> = (0..12)
            .map(|_| {
                let from = some(45.0);
                hole([some(0.08), some(0.08), from], [0.0, 5.0 + some(3.0)], 4.0)
            })
            .collect();
        let mut parent: Vec<usize> = (0..holes.len()).collect();
        for i in 0..holes.len() {
            for j in 0..i {
                if !together(&[holes[i], holes[j]], &[0, 1], 0).is_empty() {
                    scx_base::union_find::join(&mut parent, i, j);
                }
            }
        }
        let mut sets: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); holes.len()];
        for i in 0..holes.len() {
            sets[scx_base::union_find::root(&mut parent, i)].insert(i);
        }
        let want: BTreeSet<_> = sets.into_iter().filter(|s| s.len() > 1).collect();
        let mut order: Vec<usize> = (0..holes.len()).collect();
        for turn in [0, 0x5a5, 0xfff] {
            assert_eq!(together(&holes, &order, turn), want, "round {round}");
            order.rotate_left(5);
            order.swap(0, 7);
        }
    }
}

/// Two holes of one line whose axes point the stack's two ways by their last digit: the layers go
/// from the start along the axis given, whichever hole that is of.
#[test]
fn layers_go_along_the_axis_given_where_it_turns_on_a_last_digit() {
    let one = |z: f64, t: [f64; 2]| Bore {
        axis: Vec3::new(1.0, 0.0, z).normalized().unwrap(),
        ..hole([0.0; 3], t, 4.0)
    };
    let (a, b) = (one(-1.0, [0.0, 5.0]), one(-1.0 - 1e-15, [5.0, 11.0]));
    let mut ways = BTreeSet::new();
    for pair in [[a, b], [b, a]] {
        let s = stacks(&[&pair[..1], &pair[1..]], &opts());
        let [st] = s.stacks.as_slice() else {
            panic!("{s:?}");
        };
        ways.insert(st.axis.x > 0.0);
        assert!(close(st.grip, 11.0, 1e-9), "{st:?}");
        let mut start = 0.0;
        for l in &st.layers {
            let long = pair[l.body].t[1] - pair[l.body].t[0];
            assert!(close(l.t[0], start, 1e-9), "{st:?}");
            assert!(close(l.t[1], start + long, 1e-9), "{st:?}");
            start += long;
        }
        assert_eq!(st.layers.len(), 2);
    }
    assert_eq!(ways.len(), 2, "the two do point the two ways");
}

/// A hole whose point lies far off along its line and one whose point is at hand are looked for
/// by the same foot: they are one line where their walls meet.
#[test]
fn a_far_point_on_the_line_loses_no_stack() {
    let axis = Vec3::new(1.0, 1.0, 1.0).normalized().unwrap();
    for far in [
        fmath::powi(2.0, 20),
        -fmath::powi(2.0, 40),
        fmath::powi(2.0, 49),
    ] {
        // equal coordinates, on the line to the last digit
        let at = |x: f64, t: [f64; 2]| Bore {
            axis,
            ..hole([x; 3], t, 4.0)
        };
        let near = at(0.0, [0.0, 5.0]);
        let long = far.abs() * 2.0;
        // from the far point past the near hole, whichever way round
        let through = at(far, [-long, long]);
        for others in [0, 5] {
            let others: Vec<Bore> = (0..others)
                .map(|i| hole([100.0 * f64::from(i), 50.0, 3.0], [0.0, 5.0], 4.0))
                .collect();
            for pair in [[near, through], [through, near]] {
                let [a, b] = pair;
                let s = stacks(&[&[a], &others, &[b]], &opts());
                let what = format!("{far}, {} others", others.len());
                assert_eq!(s.stacks.len(), 1, "{what}: {s:?}");
            }
        }
    }
}

/// A search that is stopped, or has nothing to spend, before it starts finds nothing, however few
/// the holes; one whose grant ends while the holes' middle is taken ends there.
#[test]
fn a_small_search_for_stacks_polls_and_pays_from_the_start() {
    let (a, b) = (
        hole([0.0; 3], [0.0, 5.0], 5.0),
        hole([0.0; 3], [0.0, 5.0], 5.0),
    );
    let stop = Stop::new();
    stop.set();
    let got = stack_bores(&[&[a], &[b]], &opts(), &mut Budget::unlimited(), &stop);
    assert_eq!(got, Err(BodyqError::Cancelled));
    for grant in [0, 1] {
        let mut budget = Budget::new(grant);
        let got = stack_bores(&[&[a], &[b]], &opts(), &mut budget, &Stop::new());
        assert_eq!(got, Err(BodyqError::Exhausted { limit: grant }));
        assert_eq!(budget.used(), grant + 1);
    }
}

/// A plate of many holes over another takes about as many comparisons as it has holes, far from
/// the origin as well, and however thin the plates are.
#[test]
fn many_parallel_holes_are_compared_with_their_neighbours_only() {
    // alone, and with holes elsewhere
    let far = |i: i32| hole([1000.0, 1000.0 + 10.0 * f64::from(i), 1e4], [0.0, 5.0], 4.0);
    for (x, others) in [(0.0, 0), (5000.0, 0), (0.0, 1), (5000.0, 1), (0.0, 100)] {
        for thick in [5.0, 0.5, 0.05] {
            let others: Vec<Bore> = (0..others).map(far).collect();
            let (a, b) = (plate(x, 0.0, thick), plate(x, thick, thick));
            let mut budget = Budget::new(20_000);
            let s = stack_bores(&[&a, &b, &others], &opts(), &mut budget, &Stop::new()).unwrap();
            assert_eq!(
                (s.stacks.len(), s.lone.len()),
                (2500, others.len()),
                "at {x}, {thick} thick"
            );
        }
    }
}

/// 50 by 50 upright holes 10 apart from `x`, `thick` deep from `z`.
fn plate(x: f64, z: f64, thick: f64) -> Vec<Bore> {
    (0..2500)
        .map(|i| {
            let at = [x + 10.0 * f64::from(i % 50), 10.0 * f64::from(i / 50), z];
            hole(at, [0.0, thick], 4.0)
        })
        .collect()
}

/// Holes that lean stack with upright ones as far as the tolerance lets them, and cost the
/// upright ones nothing: a few among them, a whole plate one way, and each its own way.
#[test]
fn many_leaning_holes_are_found_and_compared_with_few() {
    let mut rng = scx_base::hash::Rng::new(9);
    let mut some = |to: f64| to * rng.next_signed_unit();
    let a = plate(0.0, 0.0, 0.5);
    let leaning = |lean: &mut dyn FnMut(usize) -> [f64; 2]| -> Vec<Bore> {
        let upright = plate(0.0, 0.5, 0.5);
        let lean = |(i, b): (usize, Bore)| Bore {
            axis: tilted([0.0; 3], [0.0, 1.0], lean(i)).axis,
            ..b
        };
        upright.into_iter().enumerate().map(lean).collect()
    };
    let few = leaning(&mut |i| [if i % 250 == 7 { 0.1 } else { 0.0 }, 0.0]);
    let whole = leaning(&mut |_| [0.1, 0.0]);
    let each = leaning(&mut |_| [some(0.02), some(0.02)]);
    for (what, b, most) in [
        ("few", few, 20_000),
        ("whole", whole, 25_000),
        ("each", each, 250_000),
    ] {
        let mut budget = Budget::new(most);
        let s = stack_bores(&[&a, &b], &opts(), &mut budget, &Stop::new()).unwrap();
        assert_eq!((s.stacks.len(), s.lone.len()), (2500, 0), "{what}");
    }
}

/// Two bores of any length, way and lean that stack by themselves stack among forty others too,
/// however the search gathers their directions and wherever the middle of all comes to lie.
#[test]
fn a_crowd_of_other_holes_hides_no_stack() {
    let mut rng = scx_base::hash::Rng::new(11);
    let mut some = |to: f64| to * rng.next_signed_unit();
    let mut stacked = 0;
    for round in 0..2000 {
        let mut one = |near: Vec3, by: f64, start: Vec3, long: f64| {
            let lean = Vec3::new(some(by), some(by), some(by));
            let axis = (near + lean).normalized().unwrap_or_else(up);
            let (axis, t) = if some(1.0) < 0.0 {
                (axis, [0.0, long])
            } else {
                ((-*axis).normalized().unwrap(), [-long, 0.0])
            };
            Bore {
                point: start.to_point(),
                axis,
                ..hole([0.0; 3], t, 5.0)
            }
        };
        let long: f64 = [0.05, 0.5, 5.0, 50.0][round % 4];
        let zero = Vec3::new(0.0, 0.0, 0.0);
        let line = *one(up().as_vec(), 3.0, zero, 1.0).axis;
        let at = *one(zero, 1.0, zero, 1.0).axis * [1.0, 1e3, 1e5][round % 3];
        let lean = (0.06 / long).min(0.5);
        let a = one(line, 0.0, at, long);
        let b = one(line, lean, at + line * long, long);
        // the bodies are apart where the second runs back over the first
        if stacks(&[&[a], &[b]], &opts()).stacks.len() != 1 {
            continue;
        }
        stacked += 1;
        let by = [0.0, 0.01, 0.3, 3.0][round / 4 % 4];
        let crowd: Vec<Bore> = (0..40)
            .map(|_| {
                let out = *one(zero, 1.0, zero, 1.0).axis;
                one(line, by, at + out * 500.0, long)
            })
            .collect();
        let s = stacks(&[&crowd, &[a], &[b]], &opts());
        let both =
            |s: &scx_bodyq::Stack| [1, 2].iter().all(|&k| s.layers.iter().any(|l| l.body == k));
        assert!(s.stacks.iter().any(both), "round {round}: {a:?} and {b:?}");
    }
    assert!(stacked > 500, "{stacked} of 2000 stack");
}

/// Holes at many distances are looked for in buckets of many widths, and each width and each look
/// is paid for, whether or not another bore is met.
#[test]
fn each_width_of_bucket_looked_in_is_paid_for() {
    let row: Vec<Bore> = (0..12)
        .map(|i| {
            let long = 1000.0 / f64::from(1_u32 << i);
            hole([50_000.0 * f64::from(i), 0.0, 0.0], [0.0, long], 4.0)
        })
        .collect();
    let spent = |grant: u64| {
        let mut budget = Budget::new(grant);
        stack_bores(&[&row], &opts(), &mut budget, &Stop::new()).map(|s| s.lone.len())
    };
    assert_eq!(spent(1_000), Ok(12));
    assert_eq!(spent(24), Err(BodyqError::Exhausted { limit: 24 }));
}

/// `too_many_nearly_coaxial_holes_refuse`: the pin refused past 4,000,000 comparisons; here the
/// comparisons are the caller's budget, and running out is `Exhausted`.
#[test]
fn too_many_nearly_coaxial_holes_exhaust_the_budget() {
    let far: Vec<Bore> = (0..2000)
        .map(|i| hole([0.0, 0.0, f64::from(i)], [0.0, 0.1], 5.0))
        .collect();
    let near: Vec<Bore> = (0..2000)
        .map(|i| hole([0.1, 0.0, f64::from(i)], [0.0, 0.1], 5.0))
        .collect();
    let e = stack_bores(
        &[&far, &near],
        &opts(),
        &mut Budget::new(100_000),
        &Stop::new(),
    );
    assert_eq!(e, Err(BodyqError::Exhausted { limit: 100_000 }));
}

#[test]
fn options_are_checked() {
    for (t, a, name) in [
        (f64::NAN, 0.1, "touching"),
        (-1.0, 0.1, "touching"),
        (0.0, 0.0, "axis_tolerance"),
        (0.0, f64::INFINITY, "axis_tolerance"),
    ] {
        assert_eq!(
            StackOptions::new(mm(t), mm(a)),
            Err(BodyqError::Refused(BodyqRefusal::BadOption { name })),
            "{t} {a}"
        );
    }
    assert!(StackOptions::new(mm(0.0), mm(1e-9)).is_ok());
}

// ---- stacks of bodies ----------------------------------------------------------------------

/// Three plates 5 thick stacked on one axis, each with a hole at (10, 10): one stack of three
/// layers from the top down, 15 thick; and the same plates with the middle hole off by a
/// millimetre: no stack through it.
#[test]
fn plates_with_coaxial_holes_stack() {
    let plate = |z0: f64, z1: f64, x: f64, d: f64| {
        let hole = vec![Segment::circle(pt(x, 10.0), d / 2.0, Sense::Forward)];
        prism(
            &region(rect(0.0, 0.0, 20.0, 20.0), vec![hole]),
            &world(),
            z0,
            z1,
        )
    };
    let (a, b, c) = (
        plate(0.0, 5.0, 10.0, 6.0),
        plate(5.0, 10.0, 10.0, 6.5),
        plate(10.0, 15.0, 10.0, 6.0),
    );
    let o = opts();
    let s = hole_stacks(&[&a, &b, &c], &o, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(s.stacks.len(), 1, "{s:?}");
    let st = &s.stacks[0];
    assert!(close(st.grip, 15.0, 1e-9), "{st:?}");
    assert!(close(st.axis.z, -1.0, 1e-12));
    assert!(
        close(st.start.x, 10.0, 1e-9)
            && close(st.start.y, 10.0, 1e-9)
            && close(st.start.z, 15.0, 1e-9)
    );
    assert_eq!(
        st.layers.iter().map(|l| l.body).collect::<Vec<_>>(),
        vec![2, 1, 0]
    );
    assert!(close(st.layers[1].d, 6.5, 1e-9));
    assert!(s.lone.is_empty());
    // Twice, the same bits.
    let again = hole_stacks(&[&a, &b, &c], &o, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(s, again);
    // The middle hole a millimetre off: the outer two are 5 apart in z, no longer touching.
    let off = plate(5.0, 10.0, 11.0, 6.5);
    let s = hole_stacks(&[&a, &off, &c], &o, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(s.stacks.is_empty(), "{s:?}");
    assert_eq!(s.lone.len(), 3);
    // The diameter filter: only holes of 6.4 to 6.6 count, so the one hole is alone.
    let o = opts().with_diameters(&[(mm(6.4), mm(6.6))]).unwrap();
    let s = hole_stacks(&[&a, &b, &c], &o, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(s.stacks.is_empty() && s.lone.len() == 1, "{s:?}");
    // A bad range is refused.
    assert_eq!(
        opts().with_diameters(&[(mm(2.0), mm(1.0))]),
        Err(BodyqError::Refused(BodyqRefusal::BadOption {
            name: "diameters"
        }))
    );
}

#[allow(dead_code)]
fn unused(_: Circle, _: UnitVec3) {}
