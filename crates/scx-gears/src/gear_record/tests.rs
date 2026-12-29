// Written for solidcorex. Apache-2.0.
//! The saved fields have a fixed order. Only building a wheel needs its frame or its outline.
#![allow(clippy::indexing_slicing, clippy::unwrap_used)]

use scx_record::{FORMAT_VERSION, ReadCause, ReadError, WriteCause, WriteError};
use scx_teeth::InvoluteRack;

use crate::{Canonical, Feature, Fill, GearForm, GearParams, ParamError};

const FEATURE: usize = 6; // SCXG and the format version.
const FORM: usize = FEATURE + 1 + 7 * 8 + 4; // Seven doubles and a tooth count.
const FILL: usize = FORM + 1;
const RADIUS: usize = FILL + 1;

fn wheel(form: GearForm, fill: Fill) -> GearParams {
    let rack = InvoluteRack {
        module: 2.5,
        teeth: 31,
        pressure_angle: 0.35,
        addendum: 0.85,
        dedendum: 1.15,
        shift: -0.125,
        tip_round: 0.2,
        thinning: -0.0,
    };
    GearParams::new(rack, form, fill, 4.5, 1e-6)
}

#[test]
fn original_rack_and_independent_form_and_fill() {
    for (form, code) in [(GearForm::External, 0), (GearForm::Internal, 1)] {
        for (fill, kind, radius) in [
            (Fill::Within { bore: None }, 0, 0.0_f64),
            (Fill::Within { bore: Some(0.0) }, 1, 0.0),
            (Fill::Within { bore: Some(2.0) }, 1, 2.0),
            (Fill::Around { outer: 48.0 }, 2, 48.0),
        ] {
            let p = wheel(form, fill);
            let saved = Canonical::of(&p).unwrap();
            let mut expected = b"SCXG".to_vec();
            expected.extend(FORMAT_VERSION.to_le_bytes());
            expected.push(1);
            expected.extend(2.5_f64.to_le_bytes());
            expected.extend(31_u32.to_le_bytes());
            for v in [0.35_f64, 0.85, 1.15, -0.125, 0.2, -0.0] {
                expected.extend(v.to_le_bytes());
            }
            expected.extend([code, kind]);
            for v in [radius, 4.5, 1e-6] {
                expected.extend(v.to_le_bytes());
            }
            assert_eq!(saved.bytes(), expected);
            assert_eq!(Canonical::feature(&expected), Ok(Feature::Gear));
            let back: GearParams = Canonical::decode(&expected).unwrap();
            assert_eq!(back, p);
            assert_eq!(Canonical::of(&back).unwrap(), saved);
            // A single changed payload bit is either refused or retained on the next save.
            for i in FEATURE + 1..expected.len() {
                for bit in 0..8 {
                    let mut changed = expected.clone();
                    changed[i] ^= 1 << bit;
                    if let Ok(other) = Canonical::decode::<GearParams>(&changed) {
                        assert_eq!(Canonical::of(&other).unwrap().bytes(), changed);
                    }
                }
            }
        }
    }
}

fn refused(bytes: &[u8], at: usize, cause: ReadCause) {
    assert_eq!(
        Canonical::decode::<GearParams>(bytes),
        Err(ParamError::Read(ReadError::new(at, cause)))
    );
}

#[test]
fn no_bore_has_only_one_spelling() {
    let p = wheel(GearForm::External, Fill::Within { bore: None });
    let saved = Canonical::of(&p).unwrap();
    let mut bytes = saved.bytes().to_vec();
    for radius in [-0.0_f64, 2.0] {
        bytes[RADIUS..RADIUS + 8].copy_from_slice(&radius.to_le_bytes());
        refused(
            &bytes,
            RADIUS,
            ReadCause::NonCanonical {
                record: "gear_fill",
            },
        );
    }
    bytes[RADIUS..RADIUS + 8].copy_from_slice(&f64::INFINITY.to_le_bytes());
    refused(&bytes, RADIUS, ReadCause::NonFinite);
}

#[test]
fn refuse_bad_records_without_replacing_the_saved_gear() {
    let mut p = wheel(GearForm::Internal, Fill::Around { outer: 48.0 });
    let saved = Canonical::of(&p).unwrap();
    for (at, record) in [
        (FEATURE, "feature"),
        (FORM, "gear_form"),
        (FILL, "gear_fill"),
    ] {
        let mut bytes = saved.bytes().to_vec();
        bytes[at] = 255;
        refused(&bytes, at, ReadCause::BadTag { record, found: 255 });
    }
    let mut bytes = saved.bytes().to_vec();
    bytes[FEATURE] = 0;
    assert_eq!(
        Canonical::decode::<GearParams>(&bytes),
        Err(ParamError::Feature {
            found: Feature::ShaftSpline,
            expected: Feature::Gear,
        })
    );
    let mut bytes = saved.bytes().to_vec();
    bytes[4..FEATURE].copy_from_slice(&u16::MAX.to_le_bytes());
    refused(&bytes, 4, ReadCause::BadVersion { found: u16::MAX });
    let mut bytes = saved.bytes().to_vec();
    for end in 0..bytes.len() {
        assert!(Canonical::decode::<GearParams>(&bytes[..end]).is_err());
    }
    bytes.push(0);
    refused(&bytes, saved.bytes().len(), ReadCause::Trailing);
    let back: GearParams = Canonical::decode(saved.bytes()).unwrap();
    assert_eq!(back, p);
    p.rack.module = f64::NAN;
    assert_eq!(
        Canonical::of(&p),
        Err(ParamError::Write(WriteError::new(
            FEATURE + 1,
            WriteCause::NonFinite
        )))
    );
    assert_eq!(Canonical::of(&back).unwrap(), saved);
}

/// Every number that is not finite is refused where it stands.
#[test]
fn a_number_that_is_not_finite_is_refused_at_its_place() {
    let p = wheel(GearForm::External, Fill::Within { bore: Some(2.0) });
    let saved = Canonical::of(&p).unwrap();
    let rack = FEATURE + 1;
    // The module, then past the tooth count the other six; the radius, the width, the aim.
    let after = rack + 8 + 4;
    let places = [rack]
        .into_iter()
        .chain((0..6).map(|i| after + 8 * i))
        .chain((0..3).map(|i| RADIUS + 8 * i));
    for at in places {
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut bytes = saved.bytes().to_vec();
            bytes[at..at + 8].copy_from_slice(&v.to_le_bytes());
            refused(&bytes, at, ReadCause::NonFinite);
        }
    }
}

/// A gear saved in format 37, the first that holds one, byte for byte. It is read by every
/// later version: do not write these bytes again, give a new field its own version instead.
#[test]
fn a_gear_saved_in_the_first_version_is_still_read() {
    #[rustfmt::skip]
    let bytes = [
        b'S', b'C', b'X', b'G', 37, 0, 1,
        0, 0, 0, 0, 0, 0, 0x04, 0x40, // The module, 2.5.
        31, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0xd8, 0x3f, // The pressure angle, 0.375.
        0, 0, 0, 0, 0, 0, 0xf0, 0x3f, // The addendum, 1.
        0, 0, 0, 0, 0, 0, 0xf4, 0x3f, // The dedendum, 1.25.
        0, 0, 0, 0, 0, 0, 0xc0, 0xbf, // The shift, -0.125.
        0, 0, 0, 0, 0, 0, 0xd0, 0x3f, // The tip round, 0.25.
        0, 0, 0, 0, 0, 0, 0xb0, 0x3f, // The thinning, 0.0625.
        1, 2,
        0, 0, 0, 0, 0, 0, 0x48, 0x40, // The rim, 48.
        0, 0, 0, 0, 0, 0, 0x12, 0x40, // The width, 4.5.
        0, 0, 0, 0, 0, 0, 0x50, 0x3f, // The aim, 2^-10.
    ];
    let rack = InvoluteRack {
        module: 2.5,
        teeth: 31,
        pressure_angle: 0.375,
        addendum: 1.0,
        dedendum: 1.25,
        shift: -0.125,
        tip_round: 0.25,
        thinning: 0.0625,
    };
    let fill = Fill::Around { outer: 48.0 };
    let want = GearParams::new(rack, GearForm::Internal, fill, 4.5, 0.000_976_562_5);
    assert_eq!(Canonical::decode::<GearParams>(&bytes), Ok(want));
}
