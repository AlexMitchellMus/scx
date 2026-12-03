// Written for solidcorex. Apache-2.0.
//! Custom threads (`crate::custom`): each profile's basic dimensions at a size no standard lists, against its
//! standard's construction worked by hand; a custom thread at a listed size against its family; the canonical
//! spelling and how a designation reads back; the thread of numbers in millimetres; the refusals, each with its
//! reason; and hostile input to every public function. (What the pin's tests of the catalogue's item `Custom` check
//! beyond that, the basic groove of each side, the tap drill, the form and the standing, comes with the catalogue,
//! row `LP2-A6`.)

use scx_num::fmath;
use scx_num::units::Length;

use super::common::{HOSTILE_F64, HOSTILE_TEXT, HOSTILE_U64, failure};
use crate::custom::{self, Profile, Thread};
use crate::error::{Broken, Quantity, Sought, ThreadError};
use crate::{buttress, square, trapezoidal};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// Whether two numbers agree within `tolerance`.
fn near(a: f64, b: f64, tolerance: f64) -> bool {
    (a - b).abs() <= tolerance
}

/// The tangent of an angle in degrees.
fn tan(degrees: f64) -> f64 {
    fmath::tan(degrees.to_radians())
}

fn basic_of(designation: &str) -> custom::Basic {
    Thread::from_designation(designation)
        .unwrap_or_else(|e| panic!("{designation}: {e}"))
        .basic()
        .unwrap()
}

fn not_a_thread(why: Broken) -> ThreadError {
    ThreadError::NotAThread { why }
}

/// `Custom 10x1.5x60` is the ISO metric basic profile: H = P / (2 tan 30), the pitch diameter d - 3H/4, D1 = d -
/// 5H/4 = 8.376202 (ISO 724's D1 of M10, 8.376), both to ISO 724's six places. The V's crest and root flats follow
/// from H: P/8 and P/4.
#[test]
fn a_v60_is_the_iso_metric_basic_profile() {
    let b = basic_of("Custom 10x1.5x60");
    let h = 1.5 * 3f64.sqrt() / 2.0;
    assert!(near(b.minor_internal.mm(), 8.376202, 1e-6), "{b:?}");
    assert!(near(b.minor_internal.mm(), 10.0 - 1.25 * h, 1e-12));
    assert!(near(b.pitch_diameter.mm(), 10.0 - 0.75 * h, 1e-12));
    // ISO 724's M10: d2 = 9.026, 0.649519 P and 1.082532 P agree with 3H/4 and 5H/4 to 2.5e-7 P.
    assert!(near(b.pitch_diameter.mm(), 10.0 - 0.649519 * 1.5, 1e-6));
    assert!(near(b.minor_internal.mm(), 10.0 - 1.082532 * 1.5, 1e-6));
    assert_eq!(b.minor_external, b.minor_internal);
    assert_eq!(b.major_internal, b.major);
    assert_eq!(b.crest_clearance, None);
    assert!(near(b.thread_height.mm(), 0.625 * h, 1e-12));
}

/// A V of any angle from 20 to 90 degrees is ISO 68-1's construction at that angle: H = P / (2 tan(a/2)), the pitch
/// diameter d - 3H/4, both sides 5H/8 deep to D1 = d - 5H/4. At 90 degrees H = P/2 and the depth is 5P/16
/// (`Custom 12x2x90`: 0.625 mm, D1 = 12 - 1.25 = 10.75); the others at 20, 29.5, 47.5, 55 and 82.5 degrees.
#[test]
fn a_v_of_any_angle_is_iso_68_1s_construction() {
    let b = basic_of("Custom 12x2x90");
    assert!(near(b.minor_internal.mm(), 10.75, 1e-12), "{b:?}");
    assert!(near(b.thread_height.mm(), 0.625, 1e-12));
    assert!(near(b.pitch_diameter.mm(), 11.25, 1e-12));
    for (designation, angle, d, p) in [
        ("Custom 30x1x20", 20.0, 30.0, 1.0),
        ("Custom 20x3x29.5", 29.5, 20.0, 3.0),
        ("Custom 8x0.75x47.5", 47.5, 8.0, 0.75),
        ("Custom 14x1.25x55", 55.0, 14.0, 1.25),
        ("Custom 9x2x82.5", 82.5, 9.0, 2.0),
        ("Custom 12x2x90", 90.0, 12.0, 2.0),
    ] {
        let h = p / (2.0 * tan(angle / 2.0));
        let b = basic_of(designation);
        assert!(
            near(b.pitch_diameter.mm(), d - 0.75 * h, 1e-9),
            "{designation}"
        );
        assert!(
            near(b.minor_internal.mm(), d - 1.25 * h, 1e-9),
            "{designation}"
        );
        assert!(
            near(b.minor_external.mm(), d - 1.25 * h, 1e-9),
            "{designation}"
        );
        assert!(near(b.thread_height.mm(), 0.625 * h, 1e-9), "{designation}");
        assert_eq!((b.major.mm(), b.pitch.mm()), (d, p), "{designation}");
        assert_eq!(b.major_internal, b.major, "{designation}");
    }
}

/// `Custom Tr20x2.5`, a pitch off ISO 2902's list, by ISO 2904's design profile with the crest clearance of its
/// pitch, ac = 0.25 mm: d2 = 18.75, d3 = 20 - 2.5 - 0.5 = 17, D1 = 17.5, D4 = 20.5, h3 = 1.5. The clearance steps as
/// the trapezoidal family's rule takes any pitch: 0.15 mm up to 1.5 mm, 0.25 mm above it up to 5, 0.5 mm up to 12,
/// 1 mm above.
#[test]
fn a_custom_trapezoidal_thread_takes_the_clearance_of_its_pitch() {
    let b = basic_of("Custom Tr20x2.5");
    assert_eq!(b.crest_clearance, Some(mm(0.25)));
    assert_eq!(
        (
            b.pitch_diameter.mm(),
            b.minor_external.mm(),
            b.minor_internal.mm()
        ),
        (18.75, 17.0, 17.5)
    );
    assert_eq!((b.major_internal.mm(), b.thread_height.mm()), (20.5, 1.5));
    for (designation, ac) in [
        ("Custom Tr9x1.5", 0.15),
        ("Custom Tr9x1.75", 0.25),
        ("Custom Tr30x5", 0.25),
        ("Custom Tr30x5.5", 0.5),
        ("Custom Tr60x12", 0.5),
        ("Custom Tr60x13", 1.0),
    ] {
        let d = basic_of(designation);
        assert_eq!(d.crest_clearance, Some(mm(ac)), "{designation}");
        let (major, p) = (d.major.mm(), d.pitch.mm());
        assert!(
            near(d.minor_external.mm(), major - p - 2.0 * ac, 1e-12),
            "{designation}"
        );
        assert!(
            near(d.major_internal.mm(), major + 2.0 * ac, 1e-12),
            "{designation}"
        );
    }
}

/// `Custom Acme30x4` and `Custom Acme12x2`, sizes no Acme series lists, by the handbook's general purpose form:
/// h = P/2, and the clearance of its pitch on the diameter, 0.020 in = 0.508 mm at 6.35 threads per inch (10 and
/// coarser) and 0.010 in = 0.254 mm at 12.7 (finer): the external root at D1 - c, the internal root at d + c.
#[test]
fn a_custom_acme_thread_takes_the_clearance_of_its_pitch() {
    for (designation, d, p, c) in [
        ("Custom Acme30x4", 30.0, 4.0, 0.508),
        ("Custom Acme12x2", 12.0, 2.0, 0.254),
    ] {
        let b = basic_of(designation);
        assert!(
            near(b.pitch_diameter.mm(), d - p / 2.0, 1e-9),
            "{designation}"
        );
        assert!(near(b.minor_internal.mm(), d - p, 1e-9), "{designation}");
        assert!(
            near(b.minor_external.mm(), d - p - c, 1e-9),
            "{designation}"
        );
        assert!(near(b.major_internal.mm(), d + c, 1e-9), "{designation}");
        assert!(
            near(b.thread_height.mm(), (p + c) / 2.0, 1e-9),
            "{designation}"
        );
    }
}

/// `Custom S21x2.5`, a pitch off the metric buttress thread's list, by DIN 513's construction as the buttress
/// family builds it: d2 = d - 0.75 P, D1 = d - 1.5 P = 17.25, d3 = d - 2 x 0.86777 P = 16.66115, the internal root
/// at d.
#[test]
fn a_custom_metric_buttress_thread() {
    let b = basic_of("Custom S21x2.5");
    assert!(near(b.pitch_diameter.mm(), 21.0 - 0.75 * 2.5, 1e-12));
    assert!(near(b.minor_internal.mm(), 17.25, 1e-12));
    assert!(near(b.minor_external.mm(), 16.66115, 1e-9));
    assert_eq!(b.major_internal, b.major);
    assert!(near(b.thread_height.mm(), 0.86777 * 2.5, 1e-9));
    let own = buttress::metric_basic(mm(21.0), mm(2.5)).unwrap();
    assert_eq!(b.minor_external, own.minor_external);
}

/// `Custom Butt30x2.5` by the inch buttress form of the handbook in millimetres: h = 0.6 P, D1 = d - 1.2 P = 27,
/// Ks = d - 1.32542 P = 26.68645, Dn = d + 0.12542 P = 30.31355, the external thread hs = 0.66271 P deep.
#[test]
fn a_custom_inch_buttress_thread() {
    let p = 2.5;
    let b = basic_of("Custom Butt30x2.5");
    assert!(near(b.pitch_diameter.mm(), 30.0 - 0.6 * p, 1e-12));
    assert!(near(b.minor_internal.mm(), 27.0, 1e-12));
    assert!(near(b.minor_external.mm(), 26.68645, 1e-9));
    assert!(near(b.major_internal.mm(), 30.31355, 1e-9));
    assert!(near(b.thread_height.mm(), 0.66271 * p, 1e-12));
}

/// `Custom Square17x3`, a size the square thread's table does not list: each side half a pitch deep.
#[test]
fn a_custom_square_thread() {
    let b = basic_of("Custom Square17x3");
    assert_eq!(b.pitch_diameter.mm(), 15.5);
    assert_eq!((b.minor_external.mm(), b.minor_internal.mm()), (14.0, 14.0));
    assert_eq!((b.major_internal, b.thread_height), (b.major, mm(1.5)));
    assert_eq!(square::USUAL_DEPTH_FACTOR, 0.5);
    assert_eq!(Profile::Square.flanks(), None);
}

/// At a size its family lists, each profile has its family's dimensions: `Custom Tr40x7`'s are those of Tr 40x7,
/// `Custom S40x7`'s of S40x7, `Custom Square22x5` is the table's Sq 22x5.
#[test]
fn a_custom_thread_at_a_listed_size_is_its_familys() {
    let tr = trapezoidal::Thread::from_designation("Tr 40x7")
        .unwrap()
        .basic()
        .unwrap();
    let c = basic_of("Custom Tr40x7");
    assert!(near(c.pitch_diameter.mm(), tr.pitch_diameter.mm(), 1e-12));
    assert!(near(c.minor_internal.mm(), tr.minor_internal.mm(), 1e-12));
    assert!(near(c.minor_external.mm(), tr.minor_external.mm(), 1e-12));
    assert!(near(c.major_internal.mm(), tr.major_internal.mm(), 1e-12));
    let sq = square::Thread::from_designation("Sq 22x5").unwrap();
    let c = basic_of("Custom Square22x5");
    assert_eq!((c.major, c.pitch), (sq.basic().major, sq.basic().pitch));
}

/// The flanks of each profile.
#[test]
fn the_flanks() {
    assert_eq!(Profile::V(60_000_000).flanks(), Some((30.0, 30.0)));
    assert_eq!(Profile::V(47_500_000).flanks(), Some((23.75, 23.75)));
    assert_eq!(Profile::Trapezoidal.flanks(), Some((15.0, 15.0)));
    assert_eq!(Profile::Acme.flanks(), Some((14.5, 14.5)));
    assert_eq!(Profile::MetricButtress.flanks(), Some((3.0, 30.0)));
    assert_eq!(Profile::InchButtress.flanks(), Some((7.0, 45.0)));
}

// ---------------------------------------------------------------------------------------------------------------
// Reading and writing a designation
// ---------------------------------------------------------------------------------------------------------------

/// A custom designation is read in any case, with spaces between its parts and around the `x`, `x`, `X` or `×`, a
/// decimal point or comma and trailing zeros; its designation writes it canonically (a V's `Custom <d>x<P>x<angle>`,
/// another profile's `Custom <symbol><d>x<P>`, each number without trailing zeros), and reading that gives the same
/// thread.
#[test]
fn a_custom_designation_reads_back_as_written_canonically() {
    for (text, canonical) in [
        ("Custom 10x1.5x60", "Custom 10x1.5x60"),
        ("custom 10 x 1.5 x 60", "Custom 10x1.5x60"),
        ("  CUSTOM   10 X 1.500 X  60 ", "Custom 10x1.5x60"),
        ("Custom 10×1.5×60", "Custom 10x1.5x60"),
        ("Custom 8.000x0.750x47.50", "Custom 8x0.75x47.5"),
        ("Custom 20x3x29.123456", "Custom 20x3x29.123456"),
        ("Custom 10,5x1,25x60", "Custom 10.5x1.25x60"),
        ("Custom 12.7x1.5875x60", "Custom 12.7x1.5875x60"),
        ("Custom .5x.1x60", "Custom 0.5x0.1x60"),
        ("Custom tr20x2.5", "Custom Tr20x2.5"),
        ("Custom Tr 20x2.5", "Custom Tr20x2.5"),
        ("Custom ACME25.4x5.08", "Custom Acme25.4x5.08"),
        ("Custom s 21 x 2.5", "Custom S21x2.5"),
        ("Custom butt30x2.5", "Custom Butt30x2.5"),
        ("Custom square17x3", "Custom Square17x3"),
        ("CustomSquare17x3", "Custom Square17x3"),
    ] {
        let t = Thread::from_designation(text).unwrap_or_else(|e| panic!("{text}: {e}"));
        assert_eq!(t.designation(), canonical, "{text}");
        assert_eq!(t.to_string(), canonical, "{text}");
        assert_eq!(Thread::from_designation(canonical), Ok(t), "{text}");
        assert!(custom::is_custom(text), "{text}");
    }
    // The numbers as held: nanometres, and a V's angle in millionths of a degree.
    let t = Thread::from_designation("Custom 12.7x1.5875x47.5").unwrap();
    assert_eq!(t.profile(), Profile::V(47_500_000));
    assert_eq!((t.major().mm(), t.pitch().mm()), (12.7, 1.5875));
    let made = Thread::new(Profile::Trapezoidal, 20_000_000, 2_500_000);
    assert_eq!(
        made.map(Thread::designation),
        Ok("Custom Tr20x2.5".to_string())
    );
    for (token, profile) in [
        ("V60", Profile::V(60_000_000)),
        ("v 20", Profile::V(20_000_000)),
        ("Tr", Profile::Trapezoidal),
        ("ACME", Profile::Acme),
        ("s", Profile::MetricButtress),
        ("Butt", Profile::InchButtress),
        ("square", Profile::Square),
    ] {
        assert_eq!(Profile::from_token(token), Ok(profile), "{token}");
        assert_eq!(
            Profile::from_token(&profile.token()),
            Ok(profile),
            "{token}"
        );
        assert_eq!(profile.to_string(), profile.token());
    }
    for text in ["M10x1.5", "10x1.5x60", "", "Cust"] {
        assert!(!custom::is_custom(text), "{text}");
    }
}

/// A custom thread of a profile, a diameter and a pitch in millimetres, each held to six decimals as its designation
/// writes it: the designation reads back as the same thread, its numbers those given. A V's angle in degrees is held
/// in millionths, and an angle off 20 to 90 degrees is refused as the designation's is, as are numbers that are no
/// length above zero, a pitch above the diameter and one too coarse for it (a 60 degree V of pitch 10 on a 10 mm
/// diameter has no minor diameter: 10 - 5/4 x 10 x sqrt(3)/2 < 0).
#[test]
fn a_custom_thread_of_numbers_in_millimetres() {
    let v = |angle: f64| Profile::v(angle).unwrap();
    assert_eq!(v(60.0), Profile::V(60_000_000));
    assert_eq!(v(29.5), Profile::V(29_500_000));
    assert_eq!(v(20.0), Profile::V(20_000_000));
    assert_eq!(v(90.0), Profile::V(90_000_000));
    assert_eq!(custom::degrees(47_500_000), 47.5);
    assert_eq!(custom::degrees(60_000_000), 60.0);
    for (profile, d, p, written) in [
        (v(60.0), 10.0, 1.5, "Custom 10x1.5x60"),
        (v(29.5), 12.0, 1.75, "Custom 12x1.75x29.5"),
        (Profile::Trapezoidal, 20.0, 2.5, "Custom Tr20x2.5"),
        (Profile::Acme, 25.4, 5.08, "Custom Acme25.4x5.08"),
        (Profile::MetricButtress, 20.0, 4.0, "Custom S20x4"),
        (Profile::InchButtress, 50.8, 6.35, "Custom Butt50.8x6.35"),
        (Profile::Square, 20.0, 4.0, "Custom Square20x4"),
    ] {
        let t = Thread::of_mm(profile, mm(d), mm(p)).unwrap();
        assert_eq!(t.designation(), written, "{written}");
        assert_eq!((t.major().mm(), t.pitch().mm()), (d, p), "{written}");
        assert_eq!(Thread::from_designation(written), Ok(t), "{written}");
    }
    for angle in [19.9, 90.5, -60.0, 1e300] {
        assert_eq!(
            Profile::v(angle),
            Err(not_a_thread(Broken::VAngleOutOfRange)),
            "{angle}"
        );
    }
    assert_eq!(
        Profile::v(f64::NAN),
        Err(ThreadError::NotFinite {
            what: Quantity::IncludedAngle
        })
    );
    let sixty = v(60.0);
    for (d, p) in [
        (0.0, 1.0),
        (-10.0, 1.0),
        (10.0, 0.0),
        (10.0, 20.0),
        (f64::NAN, 1.0),
        (10.0, f64::INFINITY),
        (1e5, 1.0),
    ] {
        let refused = Thread::of_mm(sixty, mm(d), mm(p));
        let numbers = matches!(
            failure(&refused),
            Some(ThreadError::NotFinite { .. } | ThreadError::OutOfRange { .. })
        );
        assert!(numbers, "{d} {p}: {refused:?}");
    }
    assert_eq!(
        Thread::of_mm(sixty, mm(10.0), mm(10.0)),
        Err(not_a_thread(Broken::PitchTooCoarse))
    );
}

// ---------------------------------------------------------------------------------------------------------------
// Refusals
// ---------------------------------------------------------------------------------------------------------------

/// A designation that starts with `Custom` and names no thread is refused with the reason: a V's angle outside 20
/// to 90 degrees (19, 91, 19.999999, 90.000001, 0, -60; both ends are taken) or no number (none, a space inside it,
/// two points, a class after it); a pitch too coarse for the diameter (a 60 degree V of 1 mm at a pitch of 1 mm,
/// whose minor diameter 1 - 1.0825 would be below zero); more than six decimals; a text of neither form, `Custom
/// <d>x<P>x<angle>` or `Custom <symbol><d>x<P>` (a size without its pitch, no size, a V without its angle, and the
/// symbol `V` of the old `Custom V60 10x1.5`); a number that is no decimal number (`1e1`, `2 20`, a class after the
/// pitch); a diameter or pitch of zero or below, a diameter above 10 000 mm, a pitch above the diameter and a number
/// too large to hold (`OutOfRange`); a symbol of no profile of the list (`NotFound`). Text longer than 64 bytes is
/// not read.
#[test]
fn a_custom_designation_that_names_no_thread_is_refused_with_the_reason() {
    let refused = |text: &str| -> ThreadError {
        let r = Thread::from_designation(text);
        failure(&r)
            .copied()
            .unwrap_or_else(|| panic!("{text}: read as {r:?}"))
    };
    for text in [
        "Custom 10x1.5x19",
        "Custom 10x1.5x91",
        "Custom 10x1.5x19.999999",
        "Custom 10x1.5x90.000001",
        "Custom 10x1.5x0",
        "Custom 10x1.5x-60",
    ] {
        assert_eq!(
            refused(text),
            not_a_thread(Broken::VAngleOutOfRange),
            "{text}"
        );
    }
    for text in ["Custom 10x1x20", "Custom 10x1x90"] {
        assert!(Thread::from_designation(text).is_ok(), "{text}");
    }
    for text in [
        "Custom 10x1.5x",
        "Custom 10x1.5x6 0",
        "Custom 10x1.5x60.5.5",
        "Custom 10x1.5x60-6g",
    ] {
        assert_eq!(
            refused(text),
            not_a_thread(Broken::AngleNotANumber),
            "{text}"
        );
    }
    assert_eq!(
        refused("Custom 1x1x60"),
        not_a_thread(Broken::PitchTooCoarse)
    );
    assert_eq!(
        refused("Custom 3x1x20"),
        not_a_thread(Broken::PitchTooCoarse)
    );
    for text in ["Custom 10x1.5000001x60", "Custom 10x1.5x60.0000001"] {
        assert_eq!(
            refused(text),
            not_a_thread(Broken::TooManyDecimals),
            "{text}"
        );
    }
    for text in [
        "Custom 10",
        "Custom Tr20",
        "Custom",
        "Custom Square",
        "Custom 10x1.5",
        "Custom V60 10x1.5",
        "Custom V 10x1.5",
    ] {
        assert_eq!(refused(text), not_a_thread(Broken::CustomForm), "{text}");
    }
    for (text, why) in [
        ("Custom 10xx60", Broken::PitchNotDecimal),
        ("Custom Tr ax2.5", Broken::DiameterNotDecimal),
        ("Custom 10x1.5.5x60", Broken::PitchNotDecimal),
        ("Custom 1e1x1x60", Broken::DiameterNotDecimal),
        ("Custom Tr2 20x2.5", Broken::DiameterNotDecimal),
        ("Custom Tr20x2.5-7e", Broken::PitchNotDecimal),
    ] {
        assert_eq!(refused(text), not_a_thread(why), "{text}");
    }
    for (text, what) in [
        ("Custom 0x1.5x60", Quantity::Diameter),
        ("Custom -10x1.5x60", Quantity::Diameter),
        ("Custom 0.000x1.5x60", Quantity::Diameter),
        ("Custom 10x0x60", Quantity::Pitch),
        ("Custom 10x-1.5x60", Quantity::Pitch),
        ("Custom Tr20x-2.5", Quantity::Pitch),
        ("Custom 10001x2x60", Quantity::Diameter),
        ("Custom 10x12x60", Quantity::Pitch),
        (
            "Custom 99999999999999999999999999999999x1x60",
            Quantity::Diameter,
        ),
    ] {
        assert!(
            matches!(refused(text), ThreadError::OutOfRange { what: w, .. } if w == what),
            "{text}"
        );
    }
    for text in [
        "Custom Foo10x1.5",
        "Custom Trapezoid20x2.5",
        "Custom Vx10x1.5",
    ] {
        assert_eq!(
            refused(text),
            ThreadError::NotFound {
                what: Sought::CustomProfile
            },
            "{text}"
        );
    }
    // A hostile length: the family does not read text longer than 64 bytes.
    let long = format!("Custom {}x1.5x60", "1".repeat(60));
    assert!(long.len() > crate::types::MAX_DESIGNATION_BYTES);
    let not_read = ThreadError::NotFound {
        what: Sought::CustomDesignation,
    };
    assert_eq!(refused(&long), not_read);
    assert_eq!(
        Profile::from_token(&format!("V{}", "6".repeat(70))),
        Err(ThreadError::NotFound {
            what: Sought::CustomProfile
        })
    );
    // Not a custom designation: the family's reader does not take it.
    for text in ["M10x1.5", "10x1.5x60", ""] {
        assert_eq!(refused(text), not_read, "{text}");
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Hostile input
// ---------------------------------------------------------------------------------------------------------------

/// Every profile (hostile angles among the V's) at every pair of hostile numbers, the exact constructor over hostile
/// whole numbers of nanometres, the readers over hostile text and the custom designations with a character removed or
/// doubled, and every method of every thread they read, whose designation must read back: an `Err`, `None` or a
/// finite answer in order, never a panic.
#[test]
fn hostile_input_never_panics() {
    let mut profiles = vec![
        Profile::Trapezoidal,
        Profile::Acme,
        Profile::MetricButtress,
        Profile::InchButtress,
        Profile::Square,
        Profile::V(20_000_000),
        Profile::V(60_000_000),
        Profile::V(90_000_000),
    ];
    profiles.extend(
        HOSTILE_U64
            .iter()
            .filter_map(|&n| u32::try_from(n).ok())
            .map(Profile::V),
    );
    for &p in &profiles {
        assert!(!p.token().is_empty());
        let _ = p.flanks();
        for &d in &HOSTILE_F64 {
            for &q in &HOSTILE_F64 {
                if let Ok(b) = custom::basic(p, mm(d), mm(q)) {
                    let all = [
                        b.major,
                        b.pitch,
                        b.pitch_diameter,
                        b.minor_external,
                        b.minor_internal,
                        b.major_internal,
                        b.thread_height,
                    ];
                    assert!(
                        all.iter().all(|x| x.mm().is_finite() && x.mm() > 0.0),
                        "{p:?} {d} {q}"
                    );
                    assert!(
                        b.minor_external.mm() < b.pitch_diameter.mm()
                            && b.pitch_diameter.mm() < b.major.mm()
                    );
                    if let Ok(t) = Thread::of_mm(p, mm(d), mm(q)) {
                        assert_eq!(Thread::from_designation(&t.designation()), Ok(t));
                    }
                }
            }
        }
    }
    let lengths: Vec<u64> = HOSTILE_U64
        .iter()
        .copied()
        .chain([
            1_500_000,
            2_540_000,
            10_000_000,
            10_000_000_000,
            10_000_000_001,
        ])
        .collect();
    for &p in &profiles {
        for &d in &lengths {
            for &q in &lengths {
                let _ = Thread::new(p, d, q);
            }
        }
    }
    for &a in &HOSTILE_F64 {
        if let Ok(v) = Profile::v(a) {
            assert!(matches!(v, Profile::V(_)));
        }
    }
    for &n in &HOSTILE_U64 {
        if let Ok(m) = u32::try_from(n) {
            assert!(custom::degrees(m).is_finite());
        }
    }
    let examples = [
        "Custom 10x1.5x60",
        "Custom 20x3x29.5",
        "Custom 12.7x1.5875x47.5",
        "Custom Tr20x2.5",
        "Custom Acme25.4x5.08",
        "Custom S21x2.5",
        "Custom Butt30x2.5",
        "Custom Square17x3",
    ];
    let mut read = 0;
    for ex in examples {
        let mut texts = vec![ex.to_string()];
        // The text with each character removed, and with each doubled.
        for (i, c) in ex.char_indices() {
            let mut cut = ex.to_string();
            cut.remove(i);
            texts.push(cut);
            let mut twice = ex.to_string();
            twice.insert(i, c);
            texts.push(twice);
        }
        for s in HOSTILE_TEXT {
            texts.push(s.to_string());
            texts.push(format!("Custom {s}"));
            texts.push(format!("Custom Tr{s}x2.5"));
            texts.push(format!("Custom 10x1.5x{s}"));
        }
        for t in texts {
            let _ = Profile::from_token(&t);
            if let Ok(thread) = Thread::from_designation(&t) {
                read += 1;
                assert_eq!(
                    Thread::from_designation(&thread.designation()),
                    Ok(thread),
                    "{t}"
                );
                assert!(thread.basic().is_ok(), "{t}");
                assert!(thread.major().mm().is_finite() && thread.pitch().mm().is_finite());
            }
        }
    }
    assert!(read >= examples.len());
}
