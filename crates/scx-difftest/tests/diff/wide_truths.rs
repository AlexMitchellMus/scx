// Written for solidcorex. Apache-2.0.
//! Which volume truths are too wide to call a result right (docs/02 section 3).
//!
//! A case states its volume with a tolerance, or as a range. Where the full width of what it
//! accepts (twice a symmetric tolerance) is above [`LIMIT`] of the volume, a body that passes has
//! passed a coarse volume condition and no more: the suites count it `bounded`, never `truth`.
//! A tighter independent reference (`t_fillets` `TRUTHS`, `t_rig` `RESULT_TRUTHS`) lifts that.
//! A width below the limit proves nothing by itself.
//!
//! `wide_truths.txt` names the cases that were wide when the rule came. They keep the word
//! `truth` until row `PF11372` has looked at each: the list only gets shorter. A new case is
//! never added to it.

use serde_json::Value as Json;

/// The widest a truth may be, relative to its volume, for a result meeting it to count as right.
pub const LIMIT: f64 = 1e-4;
/// The relative tolerance the suites judge a volume to where its case names none.
pub const DEFAULT_REL: f64 = 1e-3;
/// The cases not looked at yet, one name per line, sorted.
const LISTED: &str = include_str!("wide_truths.txt");

/// The full width of the volumes a case accepts, relative to the volume: `volume` a number with
/// its `tolerance`, or a pair `[lo, hi]`. None where it states no volume.
pub fn width(volume: &Json, tolerance: &Json) -> Option<f64> {
    if let [lo, hi] = volume.as_array().map_or(&[][..], Vec::as_slice) {
        let (lo, hi) = (lo.as_f64()?, hi.as_f64()?);
        return Some((hi - lo) / lo.abs().max(hi.abs()));
    }
    let v = volume.as_f64()?.abs();
    Some(match tolerance["abs_mm"].as_f64() {
        Some(a) => 2.0 * a / v,
        None => 2.0 * tolerance["rel"].as_f64().unwrap_or(DEFAULT_REL),
    })
}

/// Whether meeting this truth of the case `name` (its file's name, without area) only bounds
/// the result: the truth is wide and the case is not one of the old ones still to be looked at.
pub fn only_bounds(name: &str, volume: &Json, tolerance: &Json) -> bool {
    width(volume, tolerance).is_some_and(|w| w > LIMIT) && !LISTED.lines().any(|l| l == name)
}

#[test]
fn a_truth_s_width_is_the_whole_of_what_it_accepts() {
    let width = |v: Json, t: Json| width(&v, &t);
    let near = |got: Option<f64>, want: f64| (got.unwrap() - want).abs() < 1e-15;
    let json = |s: &str| serde_json::from_str::<Json>(s).unwrap();
    assert!(near(width(json("200.0"), json("{\"rel\":1e-6}")), 2e-6));
    assert!(near(width(json("200.0"), json("{\"abs_mm\":0.01}")), 1e-4));
    assert!(near(width(json("200.0"), Json::Null), 2e-3), "none named");
    assert!(near(width(json("[199.0,200.0]"), Json::Null), 5e-3));
    assert_eq!(width(Json::Null, Json::Null), None);
}

#[test]
fn a_wide_truth_only_bounds_unless_its_case_is_listed() {
    let v = serde_json::json!(200.0);
    let rel = |r: f64| serde_json::json!({ "rel": r });
    assert!(only_bounds("a new case", &v, &Json::Null));
    assert!(only_bounds("a new case", &v, &rel(6e-5)));
    assert!(!only_bounds("a new case", &v, &rel(4e-5)));
    let listed = LISTED.lines().next().unwrap();
    assert!(!only_bounds(listed, &v, &Json::Null));
}

/// The list is sorted, names each case once, and names only cases that are there and wide.
#[test]
fn the_listed_wide_truths_are_there_and_wide() {
    let mut wide = std::collections::BTreeSet::new();
    let mut dirs = vec![
        crate::pin_cases::kernel_cases(),
        crate::pin_cases::blend_track(),
    ];
    while let Some(dir) = dirs.pop() {
        if !dir.is_dir() {
            return; // no corpus in this copy: nothing to compare the list with
        }
        for e in std::fs::read_dir(&dir).unwrap() {
            let p = e.unwrap().path();
            let name = p.file_name().unwrap().to_string_lossy().into_owned();
            if p.is_dir() {
                dirs.push(p);
            } else if name.ends_with(".json") && !name.ends_with(".bodies.json") {
                let case: Json =
                    serde_json::from_str(&std::fs::read_to_string(&p).unwrap()).unwrap();
                let e = &case["expected"];
                if width(&e["volume_mm3"], &e["tolerance"]).is_some_and(|w| w > LIMIT) {
                    wide.insert(name.trim_end_matches(".json").to_owned());
                }
            }
        }
    }
    let listed: Vec<&str> = LISTED.lines().collect();
    assert!(listed.is_sorted_by(|a, b| a < b), "sorted, each name once");
    let gone: Vec<&&str> = listed.iter().filter(|n| !wide.contains(**n)).collect();
    assert!(gone.is_empty(), "not there or no longer wide: {gone:?}");
}
