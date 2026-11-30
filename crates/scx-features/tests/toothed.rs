// Written for solidcorex. Apache-2.0.
//! `gear` (`FE6c`) on involute wheels, built since `extrude` makes exact NURBS walls for
//! the cubic spans of involute flanks and root fillets (research 72 MK18): the volume is the
//! width times the planar layer's exact area of the drawn region, the body passes the
//! contract (`exit`), and the same input gives the same body. The straight-outline truths of
//! the shared builder are unit tests in `src/toothed.rs`.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_features::{FeatureError, Fill, Gear, Teeth, ToothedBody, ToothedCause, gear};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;
use scx_teeth::section::outline_loop;
use scx_teeth::{InvoluteRack, Outline};

type Out = Result<ToothedBody, FeatureError<ToothedCause>>;

const WITHIN: f64 = 1e-6;

fn run<T>(f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn plain() -> Frame {
    Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap()).with_about(Point3::ORIGIN);
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The planar layer's exact area of the outline's loop as drawn within [`WITHIN`].
fn loop_area(o: &Outline) -> f64 {
    let doc = Document::default();
    let l = outline_loop(o, 0.0, WITHIN, &mut Budget::unlimited(), &Stop::new()).unwrap();
    Region::new(l.segments, vec![], doc.resolution())
        .unwrap()
        .area()
}

fn near(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-8 * want.abs(),
        "{what}: got {got}, want {want}"
    );
}

/// The same gear twice, its volume, and that both runs give the same body.
fn twice(g: &Gear<'_>) -> f64 {
    let a: Out = run(|cx| gear(g, cx));
    let b: Out = run(|cx| gear(g, cx));
    let (a, b) = (a.unwrap(), b.unwrap());
    assert!(a.body.body.body().same_content(b.body.body.body()));
    volume(a.body.body.body())
}

/// An external involute gear (ISO 53 A, module 2, 18 teeth), solid and with a bore, and an
/// internal one in a ring: width times the area of the region each fills.
#[test]
fn involute_gears_are_their_outlines_extruded() {
    let cut = InvoluteRack::spur(2.0, 18)
        .cut(&mut Budget::unlimited(), &Stop::new())
        .unwrap();
    let outer = loop_area(&cut.outline().unwrap());
    let g = |fill| Gear {
        teeth: Teeth::External(&cut),
        fill,
        frame: plain(),
        width: 6.0,
        within: WITHIN,
    };
    near(
        twice(&g(Fill::Within { bore: None })),
        6.0 * outer,
        "external",
    );
    near(
        twice(&g(Fill::Within { bore: Some(5.0) })),
        6.0 * (outer - PI * 25.0),
        "bored",
    );
    let ring = InvoluteRack {
        tip_round: 0.1,
        addendum: 0.8,
        ..InvoluteRack::spur(2.0, 40)
    }
    .internal()
    .unwrap();
    let inner = loop_area(&ring.outline().unwrap());
    let g = Gear {
        teeth: Teeth::Internal(&ring),
        fill: Fill::Around { outer: 48.0 },
        frame: plain(),
        width: 9.0,
        within: WITHIN,
    };
    near(twice(&g), 9.0 * (PI * 48.0 * 48.0 - inner), "internal");
}
