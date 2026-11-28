// Written for solidcorex. Apache-2.0.
//! The same-body shortcut (75 §7, BO20): a body with itself is answered in closed form, and
//! equal but distinct bodies (a clone, a second build) give the same answers through the
//! full pipeline. Volumes are judged against the shapes' closed forms.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder, sphere, torus};

fn frame() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

/// A body and its closed-form volume, built fresh each call.
type Maker = (&'static str, fn(&Document) -> Brep, f64);

const MAKERS: [Maker; 4] = [
    (
        "block",
        |d| {
            block(&frame(), [mm(2.0), mm(3.0), mm(4.0)], d)
                .unwrap()
                .body
        },
        24.0,
    ),
    (
        "cylinder",
        |d| cylinder(&frame(), mm(1.5), mm(4.0), d).unwrap().body,
        PI * 1.5 * 1.5 * 4.0,
    ),
    (
        "sphere",
        |d| sphere(&frame(), mm(2.0), d).unwrap().body,
        4.0 / 3.0 * PI * 8.0,
    ),
    (
        "torus",
        |d| torus(&frame(), mm(3.0), mm(1.0), d).unwrap().body,
        2.0 * PI * PI * 3.0,
    ),
];

fn run(
    a: &Brep,
    b: &Brep,
    op: BooleanOp,
    doc: Document,
) -> Result<Done<scx_boolean::NoItems>, BooleanError> {
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx)
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-8).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn is_empty(body: &Brep) -> bool {
    body.faces().len() == 0
        && body.edges().len() == 0
        && body.vertices().len() == 0
        && body.regions().all(|r| !r.is_solid())
}

fn near(got: f64, want: f64) -> bool {
    (got - want).abs() <= 1e-6 * want.abs().max(1.0)
}

#[test]
fn the_same_body_is_itself_under_union_and_intersection() {
    let doc = Document::default();
    for (name, make, vol) in MAKERS {
        let a = make(&doc);
        for op in [BooleanOp::Union, BooleanOp::Intersect] {
            let done = run(&a, &a, op, doc).unwrap();
            assert!(done.changes.is_empty(), "{name} {op:?}: ids must be kept");
            assert_eq!(done.body.faces().len(), a.faces().len(), "{name} {op:?}");
            assert_eq!(done.body.edges().len(), a.edges().len(), "{name} {op:?}");
            assert_eq!(
                done.body.vertices().len(),
                a.vertices().len(),
                "{name} {op:?}"
            );
            assert!(near(volume(&done.body), vol), "{name} {op:?}");
        }
    }
}

#[test]
fn the_same_body_minus_itself_is_empty() {
    let doc = Document::default();
    for (name, make, _) in MAKERS {
        let a = make(&doc);
        let done = run(&a, &a, BooleanOp::Subtract, doc).unwrap();
        assert!(is_empty(&done.body), "{name}");
        assert!(
            !done.changes.faces.is_empty(),
            "{name}: every face is removed"
        );
        // The operand is unchanged.
        assert!(near(volume(&a), make_volume(name)), "{name}");
    }
}

fn make_volume(name: &str) -> f64 {
    MAKERS.iter().find(|m| m.0 == name).unwrap().2
}

#[test]
fn the_shortcut_still_refuses_another_resolution() {
    let a = (MAKERS[0].1)(&Document::default());
    let other = Document::with_resolution(Resolution::new(Length::from_mm(1e-4)).unwrap());
    let err = run(&a, &a, BooleanOp::Union, &other).unwrap_err();
    assert!(matches!(
        err,
        BooleanError::Refused(BooleanRefusal::OtherDocument { .. })
    ));
}

/// A copy of a body is another operand: the pipeline runs and gives the closed-form answers
/// the shortcut gives. A clone shares its tables and a second build shares nothing; both
/// are tried.
#[test]
fn equal_but_distinct_bodies_give_the_same_results() {
    let doc = Document::default();
    for (name, make, vol) in MAKERS {
        let a = make(&doc);
        for (how, b) in [("clone", a.clone()), ("rebuilt", make(&doc))] {
            assert!(!core::ptr::eq(&raw const a, &raw const b));
            for op in [BooleanOp::Union, BooleanOp::Intersect] {
                match run(&a, &b, op, doc) {
                    Ok(done) => assert!(
                        near(volume(&done.body), vol),
                        "{name} {how} {op:?}: {}",
                        volume(&done.body)
                    ),
                    Err(e) => panic!("{name} {how} {op:?}: {e:?}"),
                }
            }
            match run(&a, &b, BooleanOp::Subtract, doc) {
                Ok(done) => assert!(is_empty(&done.body), "{name} {how} subtract"),
                Err(e) => panic!("{name} {how} subtract: {e:?}"),
            }
        }
    }
}
