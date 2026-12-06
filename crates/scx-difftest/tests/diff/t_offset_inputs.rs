// Written for solidcorex. Apache-2.0.
//! Offsets of bodies made once with the pin (`tests/data/offset-inputs`).
//!
//! `nurbs_lens`: the cylinder of radius 10 and height 20 less a degree-2 loft through three
//! circles about the vertical through (-30, 0) (radius 11 at z = -1, 15 at 11, 23 at 23): a
//! lens on the loft's rational spline off the top rim, its material outside (PF1651, the NURBS
//! half of PF1265). Shelled closed by `d`, the pin builds every `d`; from `d = 1` on the moved
//! rim keeps more than `d` from the loft (by about 0.0088 at `d = 1`), the lens's offset is
//! empty and the shell is the body less the moved cylinder (`scx_offset::lens`'s NURBS lens,
//! decided up front and proved on the offset by a certified lower bound on the distance).

use std::io::Read as _;

use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_offset::Join;

/// The body of `tests/data/offset-inputs/<name>.json.gz` (the pin's record), opened by scx.
fn opened(name: &str) -> Brep {
    let path = format!(
        "{}/tests/data/offset-inputs/{name}.json.gz",
        env!("CARGO_MANIFEST_DIR")
    );
    let gz = std::fs::File::open(&path).unwrap();
    let mut text = String::new();
    flate2::read::GzDecoder::new(gz)
        .read_to_string(&mut text)
        .unwrap();
    let j: serde_json::Value = serde_json::from_str(&text).unwrap();
    let tree = super::pin_record::tree(&j["b0"]).unwrap();
    let r = scx_import_sc::record::Brep::from_value(&tree).unwrap();
    let doc = Document::default();
    scx_import_sc::open(&r, scx_import_sc::Trust::Heal, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn vol(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let (scratch, budget) = (&mut scx_brep::op::Scratch::new(), &mut Budget::unlimited());
    volume(b, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

fn shell(b: &Brep, d: f64) -> Brep {
    let doc = Document::default();
    scx_offset::shell(
        b,
        &[],
        Length::from_mm(-d),
        Join::Extend,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// PF1651: past where the lens's offset goes the shell is the body less the moved cylinder
/// (seven faces), at the pin's volumes (1702.305517137 at 1, 2159.502067784 at 1.31,
/// 3065.756728795 at 2, 3632.028804604 at 2.5, 4127.615045708 at 3) and the closed form;
/// short of it (0.5) the face-by-face offset as before (895.773567403, which scx's meets
/// read 1.7e-9 of it apart, as on main; that bar is 2e-9). Refused
/// `TopologyChanges` from `d = 1` on main.
#[test]
fn a_nurbs_lens_with_its_material_outside_shelled_past_its_offset_goes() {
    let body = opened("nurbs_lens");
    assert_eq!(body.faces().len(), 4);
    let whole = vol(&body);
    let doc = Document::default();
    for (d, pin, bar, faces) in [
        (0.5, 895.773567403, 2e-9, None),
        (1.0, 1702.305517137, 1e-9, Some(7)),
        (1.31, 2159.502067784, 1e-9, Some(7)),
        (2.0, 3065.756728795, 1e-9, Some(7)),
        (2.5, 3632.028804604, 1e-9, Some(7)),
        (3.0, 4127.615045708, 1e-9, Some(7)),
    ] {
        let done = shell(&body, d);
        let v = vol(&done);
        assert!(
            (v - pin).abs() <= bar * pin,
            "{d}: {v} against the pin's {pin}"
        );
        if let Some(n) = faces {
            let cavity = core::f64::consts::PI * (10.0 - d) * (10.0 - d) * (20.0 - 2.0 * d);
            assert!(
                (v - (whole - cavity)).abs() <= 1e-9 * whole,
                "{d}: {v} against the closed form"
            );
            assert_eq!(done.faces().len(), n, "{d}");
        }
        let class = scx_check::check(&done, &mut PlainCx::new().cx(&doc), Scope::Import)
            .unwrap()
            .class;
        assert_eq!(class, Class::Solid, "{d}");
        assert_eq!(
            scx_record::encode(&done).unwrap(),
            scx_record::encode(&shell(&body, d)).unwrap(),
            "{d}: the same bytes twice"
        );
    }
}
