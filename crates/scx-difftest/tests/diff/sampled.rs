// Written for solidcorex. Apache-2.0.
//! The Sampled tier in the count files (04 §1, 12-01; research 80 `UK1`): a body built by a
//! ported pin method scx has not certified carries `Basis::Sampled { owed }` records, and its
//! count line says `built sampled owed=<Kind>`. Such a build is still judged: it must meet the
//! case's truth (its closed form) or, where there is none, the pin's mass, or the run fails, so
//! a wrong body is blocked whatever its tier.

use scx_brep::Brep;
use scx_brep::op::sampled_warnings;
use scx_num::cert::Owed;

/// The relative volume difference within which a Sampled build matches the pin's mass, where
/// the case has no closed form (the booleans count's `built pin` rule).
pub const PIN_REL: f64 = 1e-6;

/// The least proof `body` owes, `None` where nothing in it is Sampled.
pub fn owed(body: &Brep) -> Option<Owed> {
    sampled_warnings(body)
        .into_iter()
        .filter_map(|w| match w.kind {
            scx_brep::op::WarningKind::Sampled { owed } => Some(owed),
            _ => None,
        })
        .min()
}

/// The words a count line gives a Sampled build: `sampled owed=<Kind>` after `built`.
pub fn words(owed: Owed) -> String {
    format!("sampled owed={owed}")
}

/// Whether a Sampled build passes: its truth, where the case has one, decides alone;
/// otherwise its volume must be the pin's within [`PIN_REL`]. Neither known fails.
pub fn passes(truth_met: Option<bool>, scx_volume: Option<f64>, pin_volume: Option<f64>) -> bool {
    match (truth_met, scx_volume, pin_volume) {
        (Some(met), _, _) => met,
        (None, Some(v), Some(p)) => (v - p).abs() <= PIN_REL * p.abs().max(1.0),
        _ => false,
    }
}

#[test]
fn a_sampled_build_passes_only_on_its_truth_or_the_pin_s_mass() {
    assert!(passes(Some(true), None, None));
    assert!(!passes(Some(false), Some(1.0), Some(1.0)), "truth decides");
    assert!(passes(None, Some(100.0), Some(100.0 + 5e-5)));
    assert!(!passes(None, Some(100.0), Some(100.1)));
    assert!(!passes(None, Some(100.0), None), "nothing to judge by");
    assert!(!passes(None, None, Some(100.0)));
    assert_eq!(words(Owed::RibTrace), "sampled owed=RibTrace");
}
