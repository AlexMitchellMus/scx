// Written for solidcorex. Apache-2.0.
//! Which volume truths are too wide to call a result right (docs/02 section 3).
//!
//! A case states its volume with a tolerance, or as a range. Where the full width of what it
//! accepts (twice a symmetric tolerance) is above [`LIMIT`] of the volume, a body that passes has
//! passed a coarse volume condition and no more: the suites count it `bounded`, never `truth`.
//! A tighter independent reference (`t_fillets` `TRUTHS`, `t_rig` `RESULT_TRUTHS`) lifts that.
//! A width below the limit proves nothing by itself.
//!
//! **The list.** `wide_truths.txt` names every wide case, and a test holds it to the cases both
//! ways: a listed case that is gone or no longer wide fails, and so does a wide one not listed.
//! A plain name was wide before the rule: it keeps the word `truth` until row `PF11372` has looked
//! at it. A name followed by ` bounded` has the rule's word. `SCX_BLESS_WIDE_TRUTHS=1` rewrites
//! the list, a new case always as ` bounded`.

use std::collections::BTreeMap;

use serde_json::Value as Json;

/// The widest a truth may be, relative to its volume, for a result meeting it to count as right.
const LIMIT: f64 = 1e-4;
/// The relative tolerance the suites judge a volume to where its case names none.
const DEFAULT_REL: f64 = 1e-3;
const LISTED: &str = include_str!("wide_truths.txt");
const BLESS: &str = "SCX_BLESS_WIDE_TRUTHS";

/// How far a volume may lie from the one a case states.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Tolerance {
    /// In mm³, whatever the case's key says.
    Abs(f64),
    Rel(f64),
}

impl Tolerance {
    /// A case's `tolerance`: `{"abs_mm": x}`, `{"rel": x}`, a bare number (relative), or none.
    /// Any other spelling fails, so that no case falls back to the default unseen.
    #[expect(
        clippy::panic,
        reason = "a test helper: a tolerance no suite can read fails the test"
    )]
    pub fn read(tolerance: &Json) -> Self {
        let held = |k: &str| tolerance.get(k).and_then(Json::as_f64);
        match (tolerance, held("abs_mm"), held("rel")) {
            (Json::Null, ..) => Self::Rel(DEFAULT_REL),
            (_, Some(a), None) => Self::Abs(a),
            (_, None, Some(r)) => Self::Rel(r),
            (Json::Number(n), ..) if let Some(r) = n.as_f64() => Self::Rel(r),
            _ => panic!("a tolerance no suite reads: {tolerance}"),
        }
    }

    /// In mm³, about the volume `want`.
    fn about(self, want: f64) -> f64 {
        match self {
            Self::Abs(a) => a,
            Self::Rel(r) => r * want.abs(),
        }
    }
}

/// Whether the volume `got` is the stated one `want` within its case's `tolerance`.
pub fn within(got: f64, want: f64, tolerance: &Json) -> bool {
    (got - want).abs() <= Tolerance::read(tolerance).about(want)
}

/// The full width of the volumes a case accepts, relative to the volume: `volume` a number with
/// its `tolerance`, or a pair `[lo, hi]`. None where it states no volume.
fn width(volume: &Json, tolerance: &Json) -> Option<f64> {
    if let [lo, hi] = volume.as_array().map_or(&[][..], Vec::as_slice) {
        let (lo, hi) = (lo.as_f64()?, hi.as_f64()?);
        return Some((hi - lo) / lo.abs().max(hi.abs()));
    }
    let v = volume.as_f64()?;
    Some(match Tolerance::read(tolerance) {
        Tolerance::Abs(a) => 2.0 * a / v.abs(),
        Tolerance::Rel(r) => 2.0 * r,
    })
}

fn wide(volume: &Json, tolerance: &Json) -> bool {
    width(volume, tolerance).is_some_and(|w| w > LIMIT)
}

/// Whether meeting this truth of the case `name` (its file's name, without area) only bounds
/// the result: the truth is wide and the case is not one of the old ones still to be looked at.
pub fn only_bounds(name: &str, volume: &Json, tolerance: &Json) -> bool {
    wide(volume, tolerance) && !LISTED.lines().any(|l| l == name)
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
    let old = LISTED.lines().find(|l| !l.contains(' ')).unwrap();
    assert!(!only_bounds(old, &v, &Json::Null));
    assert!(only_bounds("013-corner-setback", &v, &Json::Null));
}

#[test]
fn a_tolerance_is_read_as_spelt_or_refused() {
    let read = |s: &str| Tolerance::read(&serde_json::from_str(s).unwrap());
    assert_eq!(read("1e-6"), Tolerance::Rel(1e-6), "a bare number");
    assert_eq!(read("{\"rel\":1e-6}"), Tolerance::Rel(1e-6));
    assert_eq!(read("{\"abs_mm\":0.5}"), Tolerance::Abs(0.5));
    assert_eq!(read("null"), Tolerance::Rel(DEFAULT_REL));
    for s in [
        "{}",
        "\"1e-6\"",
        "{\"relative\":1e-6}",
        "{\"rel\":null}",
        "{\"rel\":1e-6,\"abs_mm\":1.0}",
    ] {
        assert!(std::panic::catch_unwind(|| read(s)).is_err(), "{s}");
    }
}

/// The list `held` brought up to the `wide` cases: names gone from them dropped, marks kept, a
/// new name marked ` bounded`.
fn brought_up(held: &str, wide: &[String]) -> String {
    let marks: BTreeMap<&str, &str> = held
        .lines()
        .map(|l| (l.split(' ').next().unwrap_or(l), l))
        .collect();
    let line = |n: &String| match marks.get(n.as_str()) {
        Some(l) => format!("{l}\n"),
        None => format!("{n} bounded\n"),
    };
    wide.iter().map(line).collect()
}

#[test]
fn a_new_wide_case_enters_the_list_as_bounded() {
    let names = ["a", "b", "d"].map(String::from);
    assert_eq!(
        brought_up("a\nb bounded\nc\n", &names),
        "a\nb bounded\nd bounded\n"
    );
}

/// The list holds the wide cases of the corpora, all of them and no other, sorted, each once.
#[test]
fn the_list_holds_every_wide_case_and_no_other() {
    let mut found = Vec::new();
    let mut dirs = vec![
        crate::pin_cases::kernel_cases(),
        crate::pin_cases::pin_tests(),
        crate::pin_cases::blend_track(),
    ];
    while let Some(dir) = dirs.pop() {
        for e in std::fs::read_dir(&dir).unwrap() {
            let p = e.unwrap().path();
            let name = p.file_name().unwrap().to_string_lossy().into_owned();
            if p.is_dir() {
                dirs.push(p);
            } else if name.ends_with(".json") && !name.ends_with(".bodies.json") {
                let case: Json =
                    serde_json::from_str(&std::fs::read_to_string(&p).unwrap()).unwrap();
                let e = &case["expected"];
                if wide(&e["volume_mm3"], &e["tolerance"]) {
                    found.push(name.trim_end_matches(".json").to_owned());
                }
            }
        }
    }
    found.sort();
    let want = brought_up(LISTED, &found);
    if std::env::var_os(BLESS).is_some() {
        let at = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/diff/wide_truths.txt");
        std::fs::write(at, want).unwrap();
        return;
    }
    let (held, found): (Vec<&str>, Vec<&str>) = (LISTED.lines().collect(), want.lines().collect());
    let gone: Vec<_> = held.iter().filter(|l| !found.contains(l)).collect();
    let new: Vec<_> = found.iter().filter(|l| !held.contains(l)).collect();
    assert!(
        held == found,
        "gone or no longer wide {gone:?}; wide and not listed {new:?}: give it a tighter \
         reference, or run with {BLESS}=1 and its results count as bounded"
    );
}
