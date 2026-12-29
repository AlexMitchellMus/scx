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
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;
use scx_teeth::section::outline_loop;
use scx_teeth::{InvoluteRack, Outline, TeethError, TeethRefusal, TooMany, ViewError};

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

/// A frame off the origin whose axes lie along none of the world's.
fn leaning() -> Frame {
    Frame::new(
        Point3::new(30.0, -20.0, 10.0),
        Vec3::new(1.0, 2.0, 2.0),
        Vec3::new(2.0, 1.0, -2.0),
    )
    .unwrap()
}

fn cube(x: f64) -> f64 {
    x * x * x
}

/// `tan t - t` where the involute of a circle of radius `base` reaches `radius`, and `tan t`.
fn involute(base: f64, radius: f64) -> (f64, f64) {
    let t = (radius * radius - base * base).sqrt() / base;
    (t - fmath::atan(t), t)
}

/// The area within an external gear of module 2 and `z` teeth, 20 degrees, addendum and dedendum
/// one module, cut by a rack with sharp corners, and half the angle of a tooth's top. By
/// Green's theorem over half a tooth: the top, the involute, the curve the rack's corner cuts
/// (not undercut from 18 teeth on) and the root circle.
fn external_truth(z: f64) -> (f64, f64) {
    let a = 20.0_f64.to_radians();
    let (r, depth) = (z, 2.0);
    let (base, tip, root) = (r * fmath::cos(a), r + 2.0, r - depth);
    let (at_pitch, _) = involute(base, r);
    let (at_tip, t_tip) = involute(base, tip);
    let half_top = PI / (2.0 * r) + at_pitch - at_tip;
    // The corner cuts the flank's foot this far along the rack from where it cuts the root.
    let along = depth / fmath::tan(a);
    let (_, t_foot) = involute(base, fmath::hypot(root, along));
    let foot_angle = (PI / 2.0 + depth * fmath::tan(a)) / r;
    let half = tip * tip * half_top / 2.0
        + base * base * (cube(t_tip) - cube(t_foot)) / 6.0
        + (root * depth * along - cube(along) / 3.0) / (2.0 * r)
        + root * root * (PI / z - foot_angle) / 2.0;
    (2.0 * z * half, half_top)
}

/// The area of the opening of an internal gear of module 2 and `z` teeth, 20 degrees, addendum 0.8
/// and dedendum 1.25 modules, its root corners sharp, and half the angle of a space's floor.
fn internal_truth(z: f64) -> (f64, f64) {
    let a = 20.0_f64.to_radians();
    let (r, tip, root) = (z, z - 1.6, z + 2.5);
    let base = r * fmath::cos(a);
    let (at_pitch, _) = involute(base, r);
    let half_space = |(inv, _)| PI / (2.0 * r) + at_pitch - inv;
    let (at_tip, at_root) = (involute(base, tip), involute(base, root));
    let half = root * root * half_space(at_root) / 2.0
        + base * base * (cube(at_root.1) - cube(at_tip.1)) / 6.0
        + tip * tip * (PI / z - half_space(at_tip)) / 2.0;
    (2.0 * z * half, half_space(at_root))
}

/// Whether `body` has corners at `radius` and `angle` either side of the direction `x`.
fn corners_about(body: &Brep, frame: &Frame, x: f64, radius: f64, angle: f64) -> bool {
    [-angle, angle].into_iter().all(|by| {
        let at = frame.origin()
            + frame.x().as_vec() * (x * radius * fmath::cos(by))
            + frame.y().as_vec() * (radius * fmath::sin(by));
        body.vertices().any(|v| {
            let d = v.point() - at;
            d.dot(d).sqrt() < 1e-5
        })
    })
}

/// A reopened gear against closed forms, not against the code that draws it: its volume, and
/// what lies on the frame's x axis (a tooth of an external gear, a space of an internal one;
/// with an odd count the other side holds the opposite).
#[test]
fn a_reopened_gear_has_its_closed_form_volume_and_first_tooth() {
    let sharp = |teeth, addendum, dedendum| InvoluteRack {
        tip_round: 0.0,
        addendum,
        dedendum,
        ..InvoluteRack::spur(2.0, teeth)
    };
    let width = 4.0;
    for (rack, form, fill) in [
        (
            sharp(31, 1.0, 1.0),
            GearForm::External,
            Fill::Within { bore: Some(6.0) },
        ),
        (
            sharp(41, 0.8, 1.25),
            GearForm::Internal,
            Fill::Around { outer: 50.0 },
        ),
    ] {
        let z = f64::from(rack.teeth);
        let (area, half, far) = if form == GearForm::External {
            let (outer, half) = external_truth(z);
            (outer - PI * 36.0, half, z + 2.0)
        } else {
            let (opening, half) = internal_truth(z);
            (PI * 2500.0 - opening, half, z + 2.5)
        };
        let saved = Canonical::of(&GearParams::new(rack, form, fill, width, WITHIN)).unwrap();
        let back: GearParams = Canonical::decode(saved.bytes()).unwrap();
        for frame in [plain(), leaning()] {
            let body = rebuild(&back, frame);
            // Each flank and root curve is drawn within `WITHIN`, and is under 12 mm long.
            let slack = WITHIN * width * 2.0 * z * 12.0;
            let got = volume(&body);
            assert!(
                (got - width * area).abs() <= slack,
                "{form:?}: got {got}, want {}",
                width * area
            );
            assert!(corners_about(&body, &frame, 1.0, far, half), "{form:?}");
            assert!(!corners_about(&body, &frame, -1.0, far, half), "{form:?}");
        }
    }
}

/// A bore up to the root circle, and a rim down to it: a wall of 0.001 mm is built, and no
/// wall, or a circle through the teeth, is refused by the profile.
#[test]
fn a_bore_or_a_rim_at_the_root_circle() {
    let spur = InvoluteRack::spur(2.0, 18); // Root 15.5, tip 20.
    let ring = InvoluteRack {
        tip_round: 0.1,
        addendum: 0.8,
        ..InvoluteRack::spur(2.0, 40) // Tip 38.4, root 42.5.
    };
    let bored = |r| {
        let fill = Fill::Within { bore: Some(r) };
        GearParams::new(spur, GearForm::External, fill, 4.0, WITHIN)
    };
    let rimmed = |outer| {
        let fill = Fill::Around { outer };
        GearParams::new(ring, GearForm::Internal, fill, 4.0, WITHIN)
    };
    let of = |p: &GearParams| volume(&rebuild(p, plain()));
    near(
        of(&bored(2.0)) - of(&bored(15.499)),
        4.0 * PI * (15.499 * 15.499 - 4.0),
        "thin gear",
    );
    near(
        of(&rimmed(48.0)) - of(&rimmed(42.501)),
        4.0 * PI * (48.0 * 48.0 - 42.501 * 42.501),
        "thin ring",
    );
    for p in [
        bored(15.5),
        bored(17.0),
        bored(21.0),
        rimmed(42.5),
        rimmed(40.0),
        rimmed(30.0),
    ] {
        let saved = Canonical::of(&p).unwrap();
        let back: GearParams = Canonical::decode(saved.bytes()).unwrap();
        let e = run(|cx| back.build::<Scx>(plain(), cx)).unwrap_err();
        assert!(
            matches!(
                &e,
                FeatureError::Op {
                    step,
                    cause: ToothedCause::Make(_)
                } if *step == StepName::new(Feature::Gear, Stage::Make)
            ),
            "{:?}: {e:?}",
            p.fill
        );
    }
}

/// A count of teeth no wheel has is still a number: it is read as it stands, and it is refused
/// before the outline's memory is taken, by a budget that ends and by the limit on the outline
/// where the settings are the default ones, without an end.
#[test]
fn a_hostile_tooth_count_is_refused_by_name() {
    let p = |teeth| {
        GearParams::new(
            InvoluteRack::spur(1e-3, teeth),
            GearForm::External,
            Fill::Within { bore: None },
            4.0,
            1e-3,
        )
    };
    let doc = Document::default();
    let settings = Settings::new().with_budget(1_000_000);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    for form in [GearForm::External, GearForm::Internal] {
        let mut many = p(u32::MAX);
        many.form = form;
        let saved = Canonical::of(&many).unwrap();
        let back: GearParams = Canonical::decode(saved.bytes()).unwrap();
        assert_eq!(back, many);
        let e = back.build::<Scx>(plain(), &mut cx).unwrap_err();
        assert!(
            matches!(
                e,
                FeatureError::Op {
                    cause: ToothedCause::View(ViewError::Exhausted(_)),
                    ..
                }
            ),
            "{form:?}: {e:?}"
        );
        let e = run(|cx| back.build::<Scx>(plain(), cx)).unwrap_err();
        assert!(
            matches!(
                e,
                FeatureError::Op {
                    cause: ToothedCause::View(ViewError::TooMany(TooMany {
                        teeth: u32::MAX,
                        ..
                    })),
                    ..
                }
            ),
            "{form:?}, default settings: {e:?}"
        );
        assert_eq!(e.kind(), ErrorKind::Exhausted);
    }
    let e = p(0).build::<Scx>(plain(), &mut cx).unwrap_err();
    assert!(
        matches!(
            e,
            FeatureError::Op {
                cause: ToothedCause::Teeth(TeethError::Refused(TeethRefusal::OutOfRange { .. })),
                ..
            }
        ),
        "{e:?}"
    );
}
