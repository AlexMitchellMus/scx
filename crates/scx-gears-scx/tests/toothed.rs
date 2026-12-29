// Written for solidcorex. Apache-2.0.
//! `gear` (`FE6c`) on involute wheels, built since `extrude` makes exact NURBS walls for
//! the cubic spans of involute flanks and root fillets (research 72 MK18): the volume is the
//! width times the planar layer's exact area of the drawn region, the body passes the
//! contract (`Kernel::prove_made`), and the same input gives the same body. The
//! straight-outline truths of the shared builder are in `toothed_outline.rs`.
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_gears::{
    Canonical, Feature, FeatureError, Fill, Gear, GearForm, GearParams, Measure, Stage, StepName,
    Teeth, ToothedBody, ToothedCause, gear,
};
use scx_gears_scx::Scx;
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;
use scx_teeth::section::outline_loop;
use scx_teeth::{InvoluteRack, Outline, TeethError, TeethRefusal};

type Out = Result<ToothedBody<Scx>, FeatureError<Scx, ToothedCause<Scx>>>;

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
    let a: Out = run(|cx| gear::<Scx>(g, cx));
    let b: Out = run(|cx| gear::<Scx>(g, cx));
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

fn rebuild(p: &GearParams, frame: Frame) -> Brep {
    let made = run(|cx| p.build::<Scx>(frame, cx)).unwrap();
    assert_eq!(made.teeth, p.rack.teeth);
    made.body.body.into_body()
}

/// Start with the borrowed API. The cut or ring goes out of scope before the record is read.
fn original(teeth: Teeth<'_>, fill: Fill, frame: Frame) -> Brep {
    let g = Gear {
        teeth,
        fill,
        frame,
        width: 4.0,
        within: WITHIN,
    };
    run(|cx| gear::<Scx>(&g, cx)).unwrap().body.body.into_body()
}

/// Reopen in the application's original frame and again after turning the axis and first tooth.
fn edit_radius(p: GearParams, original_body: impl Fn(Frame) -> Brep, fill: Fill, delta: f64) {
    let turned = Frame::new(
        Point3::ORIGIN,
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
    )
    .unwrap();
    for frame in [plain(), turned] {
        let before = original_body(frame);
        let saved = Canonical::of(&p).unwrap();
        let mut back: GearParams = Canonical::decode(saved.bytes()).unwrap();
        assert_eq!(back, p);
        assert!(before.same_content(&rebuild(&back, frame)));

        back.fill = fill;
        let edited = Canonical::of(&back).unwrap();
        let mut reopened: GearParams = Canonical::decode(edited.bytes()).unwrap();
        assert_eq!(reopened, back);
        let after = rebuild(&reopened, frame);
        near(volume(&after) - volume(&before), delta, "radius edit");

        // Only the two caps and the circular wall change. All tooth walls stay put.
        assert_eq!(before.faces().len(), after.faces().len());
        let changed = before
            .faces()
            .zip(after.faces())
            .filter(|(a, b)| !a.same_content(*b))
            .count();
        assert_eq!(changed, 3);

        reopened.fill = p.fill;
        assert_eq!(Canonical::of(&reopened).unwrap(), saved);
        assert!(before.same_content(&rebuild(&reopened, frame)));
    }
}

#[test]
fn reopen_a_spur_gear_and_change_only_its_bore() {
    let rack = InvoluteRack::spur(2.0, 18);
    let fill = Fill::Within { bore: Some(2.0) };
    edit_radius(
        GearParams::new(rack, GearForm::External, fill, 4.0, WITHIN),
        |frame| {
            let cut = rack.cut(&mut Budget::unlimited(), &Stop::new()).unwrap();
            original(Teeth::External(&cut), fill, frame)
        },
        Fill::Within { bore: Some(3.0) },
        -20.0 * PI,
    );
}

#[test]
fn reopen_an_internal_gear_and_change_only_its_rim() {
    let rack = InvoluteRack {
        tip_round: 0.1,
        addendum: 0.8,
        ..InvoluteRack::spur(2.0, 40)
    };
    let fill = Fill::Around { outer: 48.0 };
    edit_radius(
        GearParams::new(rack, GearForm::Internal, fill, 4.0, WITHIN),
        |frame| original(Teeth::Internal(&rack.internal().unwrap()), fill, frame),
        Fill::Around { outer: 49.0 },
        388.0 * PI,
    );
}

#[test]
fn save_finite_inputs_as_given_and_refuse_them_only_at_build_time() {
    let good = GearParams::new(
        InvoluteRack::spur(2.0, 18),
        GearForm::External,
        Fill::Within { bore: None },
        4.0,
        WITHIN,
    );
    let saved = Canonical::of(&good).unwrap();
    let mut uncuttable = good;
    uncuttable.rack.thinning = 4.0; // More than the tooth thickness of π mm.
    let mut narrow = good;
    narrow.width = Document::default().resolution().zone().mm() / 2.0;
    let mut zero_bore = good;
    zero_bore.fill = Fill::Within { bore: Some(0.0) };
    for (candidate, why) in [
        (
            uncuttable,
            ToothedCause::Teeth(TeethError::Refused(TeethRefusal::ToothThickness)),
        ),
        (
            narrow,
            ToothedCause::Size {
                what: Measure::Width,
                value: narrow.width,
            },
        ),
        (
            zero_bore,
            ToothedCause::Size {
                what: Measure::Bore,
                value: 0.0,
            },
        ),
    ] {
        let bytes = Canonical::of(&candidate).unwrap();
        let back: GearParams = Canonical::decode(bytes.bytes()).unwrap();
        assert_eq!(back, candidate);
        let err = run(|cx| back.build::<Scx>(plain(), cx)).unwrap_err();
        assert_eq!(
            err,
            FeatureError::Op {
                step: StepName::new(Feature::Gear, Stage::Params),
                cause: why,
            }
        );
        assert_eq!(Canonical::of(&back).unwrap(), bytes);
    }
    let last: GearParams = Canonical::decode(saved.bytes()).unwrap();
    assert_eq!(last, good);
    assert_eq!(Canonical::of(&last).unwrap(), saved);
    rebuild(&last, plain());
}
