// Written for solidcorex. Apache-2.0.
//! Every result the corpora build, checked as SolidCraft checks it (PF2058): SolidCraft
//! refuses a feature whose result fails `scx_check::check` at `Scope::Full`, read by the
//! swap's rule ([`scx_rig::check::verdict`]: a definite finding fails; undecided, out of
//! budget, or a non-manifold vertex alone passes with a warning). [`checked`] is the one site
//! where a difftest result is checked: the rig's replay (`t_rig`) calls it for each case's
//! results, and the suites reach it through [`boundaries::look`](super::boundaries::look),
//! which hands each body a suite builds to [`look`] under the case the thread runs.
//!
//! A failing body whose suite, case and kinds are not in [`KNOWN`] fails its suite (at
//! [`settle`], through `boundaries::settle`), and so does a listed case that ran and no
//! longer fails so: its fix takes the line off. A case on the slow list (`checks_slow.txt`,
//! `<suite>:<case> <row>: <why>`, a check of 10 s or more: the budget does not bound its
//! time, PF2125) is not checked unless `SCX_CHECKS_SLOW=1` (SD217: unchecked by default); a check of 10 s or more is named
//! on stderr. `SCX_CHECKS=1` prints every failing body's findings' kinds as they come.
//! Each suite's census line, `<suite> checks: ...`, gives the bodies checked, how they read,
//! the checks' summed time and the slowest.

use std::collections::{BTreeMap, BTreeSet};
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::sync::Mutex;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_rig::check::Verdict;

/// Each result check's budget: a check that runs out reads as undecided, passing with a
/// warning (the swap's rule), so this bounds the time spent, not what fails.
pub const CHECK_BUDGET: u64 = 1 << 24;

/// A body known to fail the check, kept out of the gate by name: the failure is expected
/// exactly as written (the same kinds) until its row mends it.
struct Known {
    /// `<suite>:<case>`.
    case: &'static str,
    /// The failing kinds, sorted, each once, comma-joined as [`Verdict::Fails`] gives them.
    kinds: &'static str,
    /// The row filed for it.
    row: &'static str,
}

/// The bodies known to fail the check.
const KNOWN: &[Known] = &[
    Known {
        case: "blend:blend.rs::the_volume_is_continuous_where_the_side_edge_stops_reaching_the_rail#bulge48.1",
        kinds: "TrimShape:Sharp",
        row: "PF2137",
    },
    Known {
        case: "booleans:booleans/307-tangent-hole-contacts-ring-against-grid#6",
        kinds: "EdgesWithinCoincidence",
        row: "PF2119",
    },
    Known {
        case: "booleans:ladder/06-threads/017-external-m10-chamfered-tip#6",
        kinds: "CurveShape:StartPoles,TrimShape:Sharp",
        row: "PF2118",
    },
    Known {
        case: "booleans:ladder/06-threads/027-external-m10-chamfered-start#6",
        kinds: "CurveShape:StartPoles,TrimShape:Sharp",
        row: "PF2118",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-0a77922038bcab23#0",
        kinds: "FacesCross",
        row: "PF2248",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-1168360e2b48bbde#0",
        kinds: "CurveShape:EndPoles,CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-2532d34ab2df9fd3#0",
        kinds: "CurveShape:EndPoles,CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-29f5d3d7b945ada1#0",
        kinds: "EdgesWithinCoincidence",
        row: "PF2119",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-2f5c27f5929edd7d#0",
        kinds: "ShellsTouch,VerticesWithinCoincidence",
        row: "PF2249",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-3120b7cfb391f75f#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-3a0081acf089aa75#0",
        kinds: "FacesCross",
        row: "PF2248",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-3f4d5097ba5b681d#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-43244034a2a4937a#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-4d62d2a7227958ad#0",
        kinds: "CurveShape:EndPoles,CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-502478d018f78597#0",
        kinds: "CurveShape:EndPoles,CurveShape:InnerPoles,CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-511d9b21a96d1f12#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-53d3b336e0faab60#0",
        kinds: "CurveShape:InnerPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-58115ce62314cd34#0",
        kinds: "CurveShape:EndPoles,CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-613001cb1c36a840#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-6259e9f4a382cb6d#0",
        kinds: "CurveShape:EndPoles,CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-63673edbe0274d3e#0",
        kinds: "LoopsCross",
        row: "PF2250",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-64f6470e8a8569c0#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-6ca2424b22cd8ad5#0",
        kinds: "FacesCross",
        row: "PF2248",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-7ee2f7520715f428#0",
        kinds: "EdgesWithinCoincidence",
        row: "PF2119",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-83948e54b6854dd8#0",
        kinds: "ShellsTouch,VerticesWithinCoincidence",
        row: "PF2249",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-8a6683ab1d1e8c46#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-8ec4be732b75016d#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-8f99631baf9fdf77#0",
        kinds: "FacesCross",
        row: "PF2248",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-94450c048be15c36#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-9c19f36768014df7#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-a36e4810be3a74c2#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-a71c18a1c5ecb756#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-b3ba3cc356aa4326#0",
        kinds: "FacesCross",
        row: "PF2248",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-c5192122ad6d3167#0",
        kinds: "CurveShape:EndPoles,CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-c883c8017492030a#0",
        kinds: "EdgesWithinCoincidence",
        row: "PF2119",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-cb7c30eaf8ab9745#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-d0c1b872bc75d682#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-d47e0671e1b91fe1#0",
        kinds: "EdgesWithinCoincidence",
        row: "PF2119",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-dc102e433564da72#0",
        kinds: "FacesCross",
        row: "PF2248",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-def55c5d0b2efbbc#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-e3b8ba4b776e5d7e#0",
        kinds: "FacesCross",
        row: "PF2248",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-e8d94a282b86bd83#0",
        kinds: "EdgesWithinCoincidence",
        row: "PF2119",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-ecf33cd2271a5893#0",
        kinds: "CurveShape:Radius,TrimShape:Sharp",
        row: "PF2251",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-f2061158ed5e4ea8#0",
        kinds: "FacesCross,LoopsCross,RadialOrder",
        row: "PF2248",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-fa401199e2a07f04#0",
        kinds: "CurveShape:StartPoles",
        row: "PF2247",
    },
    Known {
        case: "booleans_pin_tests:pin_tests/pt-fb7205c3721bc004#0",
        kinds: "FacesCross",
        row: "PF2248",
    },
    Known {
        case: "defeature:feature_executive/generated::single_face_fillet1019_3",
        kinds: "CurveShape:Radius,TrimShape:Sharp",
        row: "PF2144",
    },
    Known {
        case: "defeature:feature_executive/generated::single_face_fillet1019_8",
        kinds: "CurveShape:Radius",
        row: "PF2144",
    },
    Known {
        case: "defeature:issue_3218_defeature_limits.rs::a_feature_per_fillet_of_fillet1019_takes_off_the_bottom_fillet",
        kinds: "CurveShape:Radius,TrimShape:Sharp",
        row: "PF2144",
    },
    Known {
        case: "defeature:issue_3218_defeature_limits.rs::a_fillet_ending_on_a_tangent_fillet_comes_off_to_the_rolling_ball_body",
        kinds: "CurveShape:Radius,TrimShape:Sharp",
        row: "PF2144",
    },
    Known {
        case: "defeature:issue_3218_defeature_limits.rs::a_top_fillet_ending_on_a_tangent_fillet_comes_off_to_the_rolling_ball_body",
        kinds: "CurveShape:Radius",
        row: "PF2144",
    },
    Known {
        case: "fillets:14283-chamfer-tangent-bore-edges#3",
        kinds: "SurfaceFlaw:SidesOverlap",
        row: "PF2121",
    },
    Known {
        case: "fillets:16654-fillet-drum-rim-beside-a-boss-flush-with-its-top-r0-5#12",
        kinds: "VerticesWithinCoincidence",
        row: "PF2120",
    },
    Known {
        case: "fillets:18823-chain-and-wall-window-s1p65-top5p2-d0p3881-bands-apart#3",
        kinds: "CurveShape:Kink",
        row: "PF2117",
    },
    Known {
        case: "fillets:22151-fillet-wing-cusps-tangent-chain-r2#5",
        kinds: "SurfaceFlaw:NearlySingular",
        row: "PF2122",
    },
    Known {
        case: "fillets:24512-round-end-misses-tangency-by-1e-4-rad#5",
        kinds: "CurveShape:Radius,TrimShape:Sharp",
        row: "PF2147",
    },
    Known {
        case: "fillets_pin_tests:pt-009540615f8725b1#0",
        kinds: "CurveShape:Kink",
        row: "PF2117",
    },
    Known {
        case: "fillets_pin_tests:pt-503e5099bde2e3e6#0",
        kinds: "CurveShape:Kink",
        row: "PF2117",
    },
    Known {
        case: "fillets_pin_tests:pt-5a5cbcbba9bb4480#0",
        kinds: "CurveShape:Kink",
        row: "PF2117",
    },
    Known {
        case: "fillets_pin_tests:pt-5b3b0eddc1937785#0",
        kinds: "SurfaceFlaw:NearlySingular",
        row: "PF2122",
    },
    Known {
        case: "fillets_pin_tests:pt-5cba2cbe32c758ab#0",
        kinds: "CurveShape:InnerPoles",
        row: "PF2139",
    },
    Known {
        case: "fillets_pin_tests:pt-75ea6b53e39feb0e#0",
        kinds: "CurveShape:Kink",
        row: "PF2117",
    },
    Known {
        case: "fillets_pin_tests:pt-877f051f11dac03a#0",
        kinds: "CurveShape:Kink",
        row: "PF2117",
    },
    Known {
        case: "fillets_pin_tests:pt-940c46a7b9dee13d#0",
        kinds: "CurveShape:Kink",
        row: "PF2117",
    },
    Known {
        case: "fillets_pin_tests:pt-98ed21e074eb3200#0",
        kinds: "CurveShape:InnerPoles",
        row: "PF2139",
    },
    Known {
        case: "fillets_pin_tests:pt-9972ef444af579b4#0",
        kinds: "SurfaceFlaw:NearlySingular",
        row: "PF2122",
    },
    Known {
        case: "fillets_pin_tests:pt-a0537c98ef42b37e#0",
        kinds: "WideEdge",
        row: "PF2140",
    },
    Known {
        case: "fillets_pin_tests:pt-b8454cf8d65fc3db#0",
        kinds: "CurveShape:Kink",
        row: "PF2117",
    },
    Known {
        case: "fillets_pin_tests:pt-bb740b7d2ccb6979#0",
        kinds: "CurveShape:Kink",
        row: "PF2117",
    },
    Known {
        case: "fillets_pin_tests:pt-dc456489be4d7775#0",
        kinds: "CurveShape:Kink",
        row: "PF2117",
    },
    Known {
        case: "fillets_pin_tests:pt-e80367ff40f5f541#0",
        kinds: "SurfaceFlaw:InternalPole,TrimShape:Sharp",
        row: "PF2141",
    },
];

/// The check's slow list: `<suite>:<case> <row>: <why>` per line.
const SLOW_LIST: &str = include_str!("checks_slow.txt");
const SLOW: &str = "SCX_CHECKS_SLOW";
const FULL: &str = "SCX_CHECKS";

/// `body` checked as SolidCraft checks it, in `doc`, under [`CHECK_BUDGET`]: the one site
/// where a difftest result is checked. A check that panics or errs reads as failing, named
/// `check_panicked` or by its error.
pub fn checked(body: &Brep, doc: &Document) -> Verdict {
    let settings = Settings::new().with_budget(CHECK_BUDGET);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(doc, &settings, &mut scratch, &stop, &NoTrace);
    match catch_unwind(AssertUnwindSafe(|| scx_rig::check::verdict(body, &mut cx))) {
        Ok(Ok(v)) => v,
        Ok(Err(e)) => Verdict::Fails(vec![format!("check_{}", e.name())]),
        Err(_) => Verdict::Fails(vec!["check_panicked".to_owned()]),
    }
}

/// What checking one suite's bodies came to.
#[derive(Default)]
struct Seen {
    /// The cases that handed over a body.
    entered: BTreeSet<String>,
    /// Bodies checked.
    bodies: usize,
    /// Bodies of slow-listed cases, not checked.
    skipped: usize,
    clean: usize,
    /// Passed with a warning: undecided items, out of budget, or non-manifold vertices alone.
    warned: usize,
    /// Failing: `(case, kinds)` and how many bodies.
    fails: BTreeMap<(String, String), usize>,
    /// The checks' wall time, summed over the threads (the census line's cost figure only).
    secs: f64,
    /// The slowest checks: (seconds, case), the five slowest kept.
    slowest: Vec<(f64, String)>,
}

static SEEN: Mutex<BTreeMap<&'static str, Seen>> = Mutex::new(BTreeMap::new());

fn slow_listed(suite: &str, case: &str) -> bool {
    SLOW_LIST
        .lines()
        .filter_map(|l| l.split_whitespace().next())
        .any(|k| k.split_once(':') == Some((suite, case)))
}

/// Checks a body suite `suite` built in case `case`, keeping how it reads for [`settle`].
#[allow(clippy::disallowed_types)] // the census and slow-check lines read the wall clock; no verdict depends on them
pub fn look(suite: &'static str, case: &str, body: &Brep) {
    if slow_listed(suite, case) && std::env::var_os(SLOW).is_none() {
        let mut all = SEEN.lock().unwrap();
        let seen = all.entry(suite).or_default();
        seen.entered.insert(case.to_owned());
        seen.skipped += 1;
        return;
    }
    let doc = Document::with_resolution(body.resolution());
    let t = std::time::Instant::now();
    let v = checked(body, &doc);
    let secs = t.elapsed().as_secs_f64();
    if secs >= 10.0 {
        eprintln!("checks: slow check {suite}:{case}: {secs:.0} s");
    }
    let mut all = SEEN.lock().unwrap();
    let seen = all.entry(suite).or_default();
    seen.entered.insert(case.to_owned());
    seen.bodies += 1;
    seen.secs += secs;
    seen.slowest.push((secs, case.to_owned()));
    seen.slowest
        .sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
    seen.slowest.truncate(5);
    match v {
        Verdict::Clean => seen.clean += 1,
        Verdict::Warned { .. } => seen.warned += 1,
        Verdict::Fails(kinds) => {
            let kinds = kinds.join(",");
            if std::env::var_os(FULL).is_some() {
                eprintln!("CHECK {suite}:{case} fails {kinds}");
            }
            *seen.fails.entry((case.to_owned(), kinds)).or_default() += 1;
        }
    }
}

/// The suite's failures, after it prints what its checks came to.
pub fn settle(suite: &'static str) -> Vec<String> {
    let all = SEEN.lock().unwrap();
    let Some(seen) = all.get(suite) else {
        return Vec::new();
    };
    eprintln!(
        "{suite} checks: {} bodies ({} slow-listed, not checked; {:.0} s; slowest {:?}): {} clean, {} warned, {} fail; failing {:?}",
        seen.bodies,
        seen.skipped,
        seen.secs,
        seen.slowest,
        seen.clean,
        seen.warned,
        seen.fails.values().sum::<usize>(),
        seen.fails
    );
    judged(suite, seen, KNOWN)
}

/// What `seen` fails against `known`: each failure not listed, and each listed case that ran
/// (checked: not slow-listed, or `SCX_CHECKS_SLOW` set) and no longer fails so.
fn judged(suite: &str, seen: &Seen, known: &[Known]) -> Vec<String> {
    let listed = |case: &str, kinds: &str| {
        known
            .iter()
            .any(|k| k.case.split_once(':') == Some((suite, case)) && k.kinds == kinds)
    };
    let new = seen
        .fails
        .keys()
        .filter(|(case, kinds)| !listed(case, kinds))
        .map(|(case, kinds)| {
            format!("{case}: a result fails SolidCraft's check ({kinds}): file a row and list it in checks::KNOWN")
        });
    let gone = known.iter().filter_map(|k| {
        let (kinds, row) = (k.kinds, k.row);
        let (_, case) = k.case.split_once(':').filter(|(s, _)| *s == suite)?;
        let checked = !slow_listed(suite, case) || std::env::var_os(SLOW).is_some();
        let ran = seen.entered.contains(case) && checked;
        let fails = seen.fails.keys().any(|(c, w)| c == case && w == kinds);
        (ran && !fails).then(|| {
            format!("{case}: no longer fails the check ({kinds}, {row}): take it off checks::KNOWN")
        })
    });
    new.chain(gone).collect()
}

/// The suites that hand their bodies to [`look`] and settle them.
const SUITES: &[&str] = &[
    "blend",
    "booleans",
    "booleans_pin_tests",
    "defeature",
    "fillets",
    "fillets_pin_tests",
    "offset",
];

/// Each slow-list line and each known failure names a suite that settles, a case once, and a
/// row; the slow list cites only the check's cost rows.
#[test]
fn the_lists_name_settled_suites_and_their_rows() {
    let mut seen = BTreeSet::new();
    for l in SLOW_LIST.lines() {
        let mut w = l.split_whitespace();
        let (key, row) = (w.next().unwrap(), w.next().unwrap());
        let (suite, _) = key.split_once(':').unwrap();
        assert!(SUITES.contains(&suite), "{l}");
        assert!(matches!(row, "PF2125:" | "PF2126:"), "{l}");
        assert!(seen.insert(key), "{key} twice");
    }
    let mut known = BTreeSet::new();
    for k in KNOWN {
        let (suite, _) = k.case.split_once(':').unwrap();
        assert!(SUITES.contains(&suite), "{}", k.case);
        assert!(k.row.starts_with("PF") && !k.kinds.is_empty(), "{}", k.case);
        assert!(known.insert((k.case, k.kinds)), "{} twice", k.case);
    }
}

/// A failure not listed fails its suite, and a listed case that ran clean must leave the list.
#[test]
fn a_new_failure_or_a_mended_known_one_fails_the_suite() {
    let known = [Known {
        case: "selftest:b",
        kinds: "CurveShape:Kink",
        row: "PF0",
    }];
    let mut seen = Seen::default();
    seen.entered.insert("a".into());
    seen.entered.insert("b".into());
    seen.fails.insert(("a".into(), "CurveShape:Kink".into()), 1);
    let found = judged("selftest", &seen, &known);
    assert_eq!(found.len(), 2, "{found:?}");
    assert!(found[0].starts_with("a: a result fails"), "{found:?}");
    assert!(found[1].starts_with("b: no longer fails"), "{found:?}");
    seen.fails.insert(("b".into(), "CurveShape:Kink".into()), 1);
    seen.fails
        .remove(&("a".to_owned(), "CurveShape:Kink".to_owned()));
    assert!(judged("selftest", &seen, &known).is_empty());
    // the same case failing by other kinds is a new failure, and the listed one is gone
    seen.fails.clear();
    seen.fails.insert(("b".into(), "LoopsCross".into()), 1);
    assert_eq!(judged("selftest", &seen, &known).len(), 2);
}
