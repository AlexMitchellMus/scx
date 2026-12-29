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
