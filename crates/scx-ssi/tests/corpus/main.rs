// Written for solidcorex. Apache-2.0.
//! The ssi-corpus scorer (research 73 §16, row SM10): runs `scx_ssi::intersect` on the
//! corpus's cases and scores each against its stored truth.
//!
//! The corpus (jyviko/ssi-corpus, MIT OR Apache-2.0) is not in this repository. Point
//! `SCX_SSI_CORPUS` at a checkout's folder (the one holding `cases/`, each case a `.json` or
//! `.json.gz`; `gzip` must be on the path), then:
//!
//! ```text
//! SCX_SSI_CORPUS=<dir> cargo test -p scx-ssi --test corpus -- --ignored --nocapture score_corpus
//! ```
//!
//! prints one table (deterministic: no timings), the totals, and the timings after it.
//! `SCX_SSI_TIMES=1` adds a time column. `SCX_SSI_CASES=a,b` limits the run to those ids.
//! The tests that run by default use no corpus file: they check the scorer on inline cases
//! and, when `SCX_SSI_CORPUS` is set, a small subset of the corpus.

#![allow(
    dead_code,
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::collapsible_if,
    clippy::or_fun_call,
    clippy::redundant_guards,
    // `Instant`: the time column (the clippy.toml reason reads "tests only").
    clippy::disallowed_types
)]

mod case;
mod json;
mod score;
mod table;

use case::{Case, YANG_DATA};
use score::{Row, Verdict, judge, run_case};

/// The cases the default (smoke) run takes from a corpus: closed-form pairs and one refusal.
const SMOKE: [&str; 4] = [
    "c1_plane_sphere_circle",
    "c1_cone_plane_ellipse",
    "c1n_cylN_plane_ellipse",
    "c4_steinmetz",
];

fn scored_files(dir: &std::path::Path) -> Vec<(String, std::path::PathBuf)> {
    let only: Option<Vec<String>> = std::env::var("SCX_SSI_CASES")
        .ok()
        .map(|s| s.split(',').map(str::to_string).collect());
    case::case_files(dir)
        .unwrap()
        .into_iter()
        .filter(|(id, _)| !YANG_DATA.contains(&id.as_str()))
        .filter(|(id, _)| only.as_ref().is_none_or(|o| o.contains(id)))
        .collect()
}

fn score_files(files: &[(String, std::path::PathBuf)]) -> Vec<Row> {
    files
        .iter()
        .map(|(id, path)| match case::load(path) {
            Ok(c) => run_case(&c),
            Err(e) => {
                eprintln!("{id}: {e}");
                Row {
                    id: id.clone(),
                    verdict: Verdict::Setup,
                    truth: [0; 3],
                    out: None,
                    h_out: None,
                    h_tru: None,
                    certs: (0, 0),
                    surf: None,
                    ms: 0.0,
                }
            }
        })
        .collect()
}

#[test]
#[ignore = "the full corpus run; needs SCX_SSI_CORPUS (see the module docs)"]
fn score_corpus() {
    let Some(dir) = case::corpus_dir() else {
        panic!("set SCX_SSI_CORPUS to the ssi-corpus folder");
    };
    let rows = score_files(&scored_files(&dir));
    let times = std::env::var_os("SCX_SSI_TIMES").is_some();
    let text = table::render(&rows, times);
    println!("{text}");
    println!("{}", table::timings(&rows));
    if let Some(out) = std::env::var_os("SCX_SSI_OUT") {
        std::fs::write(out, text).unwrap();
    }
    // Every case must be set up: a surface the loader cannot build is a scorer bug.
    assert!(
        rows.iter().all(|r| r.verdict != Verdict::Setup),
        "a case could not be set up"
    );
}

#[test]
fn smoke_corpus_subset() {
    let Some(dir) = case::corpus_dir() else {
        eprintln!("SCX_SSI_CORPUS is not set: the corpus smoke test is skipped");
        return;
    };
    let files: Vec<_> = case::case_files(&dir)
        .unwrap()
        .into_iter()
        .filter(|(id, _)| SMOKE.contains(&id.as_str()))
        .collect();
    assert_eq!(
        files.len(),
        SMOKE.len(),
        "the smoke cases are in the corpus"
    );
    for r in score_files(&files) {
        // The built surfaces hold the truth's points (the loader's conventions are right).
        let fit = r.surf.unwrap();
        assert!(fit < 1e-6, "{}: truth is {fit:e} from a surface", r.id);
        match r.verdict {
            Verdict::Pass | Verdict::Refused(_) => {}
            ref v => panic!("{}: {}", r.id, v.label()),
        }
    }
}

#[test]
fn excluded_cases_are_the_six_yang_data_cases() {
    assert_eq!(YANG_DATA.len(), 6);
    let Some(dir) = case::corpus_dir() else {
        return;
    };
    let files = case::case_files(&dir).unwrap();
    for id in YANG_DATA {
        assert!(files.iter().any(|(f, _)| f == id), "{id} is in the corpus");
    }
    assert_eq!(scored_files(&dir).len(), files.len() - 6);
}

// ---------------------------------------------------------------- the scorer on inline cases

/// Two planes, z = 0 (u, v = x, y over [-2, 2]) and x = 0 (u, v = y, z): they meet along the
/// y axis from -1 to 1 inside both extents' overlap in y.
const TWO_PLANES: &str = r#"{
 "id": "inline_planes", "cov_tol": 0.001,
 "surfaces": [
  {"type":"plane","origin":[0,0,0],"xaxis":[1,0,0],"yaxis":[0,1,0],"u":[-2,2],"v":[-1,1]},
  {"type":"plane","origin":[0,0,0],"xaxis":[0,1,0],"yaxis":[0,0,1],"u":[-1,1],"v":[-2,2]}],
 "truth": [{"kind":"plane"},{"kind":"plane"}],
 "expected": {"branches":[{"closed":false,"kind":"crossing","points":[[0,-1,0],[0,-0.5,0],[0,0,0],[0,0.5,0],[0,1,0]]}],
  "isolated_points":[],"singular_points":[],"coincident_regions":[]}
}"#;

fn planes() -> Case {
    Case::from_text(TWO_PLANES).unwrap()
}

fn line(a: [f64; 3], b: [f64; 3], n: usize) -> Vec<[f64; 3]> {
    (0..=n)
        .map(|i| {
            let t = i as f64 / n as f64;
            [0, 1, 2].map(|k| a[k] + t * (b[k] - a[k]))
        })
        .collect()
}

fn out_of(curves: Vec<Vec<[f64; 3]>>, points: Vec<[f64; 3]>) -> score::Output {
    score::Output {
        counts: [curves.len(), 0, points.len()],
        curves,
        points,
        ..score::Output::default()
    }
}

#[test]
fn closed_forms_answer_two_planes_and_pass() {
    let row = run_case(&planes());
    assert_eq!(row.verdict, Verdict::Pass, "{row:?}");
    assert!(row.surf.unwrap() < 1e-9);
}

impl std::fmt::Debug for Row {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} {} {:?} {:?}",
            self.id,
            self.verdict.label(),
            self.h_out,
            self.h_tru
        )
    }
}

#[test]
fn verdicts_follow_the_truth() {
    let c = planes();
    let exact = line([0.0, -1.0, 0.0], [0.0, 1.0, 0.0], 40);
    let v = |o| judge(&c, &o).verdict;
    assert_eq!(v(out_of(vec![exact.clone()], vec![])), Verdict::Pass);
    // Two arcs meeting at an interior point are one curve.
    let halves = vec![
        line([0.0, -1.0, 0.0], [0.0, 0.2, 0.0], 20),
        line([0.0, 0.2, 0.0], [0.0, 1.0, 0.0], 20),
    ];
    assert_eq!(v(out_of(halves, vec![])), Verdict::Pass);
    // Nothing for a curve owed.
    assert_eq!(v(out_of(vec![], vec![])), Verdict::Incomplete);
    // Short of the end.
    let short = line([0.0, -1.0, 0.0], [0.0, 0.5, 0.0], 20);
    assert_eq!(v(out_of(vec![short], vec![])), Verdict::Incomplete);
    // Off the true curve: the truth is uncovered (the more severe verdict).
    let off = line([0.0, -1.0, 0.1], [0.0, 1.0, 0.1], 20);
    assert_eq!(v(out_of(vec![off], vec![])), Verdict::Incomplete);
    // A gap in the middle: two components, one owed.
    let gap = vec![
        line([0.0, -1.0, 0.0], [0.0, -0.2, 0.0], 20),
        line([0.0, 0.2, 0.0], [0.0, 1.0, 0.0], 20),
    ];
    assert_eq!(v(out_of(gap, vec![])), Verdict::Incomplete);
    // An extra curve far from the truth.
    let extra = vec![exact.clone(), line([5.0, 5.0, 0.0], [6.0, 5.0, 0.0], 5)];
    assert_eq!(v(out_of(extra, vec![])), Verdict::WrongTopology);
    // Off by more than the accuracy but within the coverage: INACCURATE.
    let near = line([0.0, -1.0, 2e-4], [0.0, 1.0, 2e-4], 20);
    assert_eq!(v(out_of(vec![near], vec![])), Verdict::Inaccurate);
    // Nothing owed and nothing returned.
    let mut none = planes();
    none.branches.clear();
    assert_eq!(judge(&none, &out_of(vec![], vec![])).verdict, Verdict::Pass);
    // A coincident answer where the truth has no region: its pieces are held to the truth,
    // so one along the curve (a piece of no width) is right and one elsewhere is wrong.
    let mut o = out_of(vec![], vec![]);
    o.coincident = true;
    o.regions = vec![exact.clone()];
    assert_eq!(v(o), Verdict::Pass);
    let mut o = out_of(vec![exact.clone()], vec![]);
    o.coincident = true;
    o.regions = vec![line([3.0, 0.0, 0.0], [3.0, 1.0, 0.0], 4)];
    assert_eq!(v(o), Verdict::WrongTopology);
}

#[test]
fn a_certificate_that_claims_too_much_is_bad() {
    let c = planes();
    let exact = line([0.0, -1.0, 0.0], [0.0, 1.0, 0.0], 40);
    let shifted = line([0.0, -1.0, 2e-6], [0.0, 1.0, 2e-6], 40);
    let cert = |samples: Vec<[f64; 3]>, claim: f64| score::BranchCert {
        samples,
        to_intersection: claim,
        residual: [(0.0, None), (0.0, None)],
        to_surfaces_seen: None,
    };
    let with = |curve: Vec<[f64; 3]>, bc| {
        let mut o = out_of(vec![curve], vec![]);
        o.certs.push(bc);
        judge(&c, &o)
    };
    // The curve is 2e-6 off and says 1e-5: sound.
    let r = with(shifted.clone(), cert(shifted.clone(), 1e-5));
    assert_eq!((r.verdict, r.certs), (Verdict::Pass, (1, 1)));
    // It says 1e-9: a lie.
    let r = with(shifted.clone(), cert(shifted.clone(), 1e-9));
    assert_eq!((r.verdict, r.certs), (Verdict::BadCert, (0, 1)));
    // A pcurve residual above its claim is a lie too.
    let mut bad = cert(exact.clone(), 1e-5);
    bad.residual[1] = (1e-6, Some(1e-8));
    assert_eq!(with(exact, bad).verdict, Verdict::BadCert);
    // A touch claims only to lie within its bound of each surface: held to what was seen of
    // the surfaces, not to the truth's curve 2e-6 away.
    let mut touch = cert(shifted.clone(), 1e-9);
    touch.to_surfaces_seen = Some(1e-10);
    let r = with(shifted.clone(), touch);
    assert_eq!((r.verdict, r.certs), (Verdict::Pass, (1, 1)));
    let mut touch = cert(shifted.clone(), 1e-9);
    touch.to_surfaces_seen = Some(1e-6);
    assert_eq!(with(shifted, touch).verdict, Verdict::BadCert);
}

#[test]
fn a_refusal_is_scored_by_kind_and_is_no_failure() {
    // A general pair: the NURBS patch `z = x^2 y` and the plane `z = 0`, which it touches
    // along the line `x = 0`, crossed there by the line `y = 0`: a contact line through a
    // node, which the field path refuses.
    let text = r#"{
     "id": "inline_nurbs_contact", "cov_tol": 0.001,
     "surfaces": [
      {"type":"plane","origin":[0,0,0],"xaxis":[1,0,0],"yaxis":[0,1,0],"u":[-2,2],"v":[-2,2]},
      {"type":"nurbs","degree":[2,1],"knots_u":[0,0,0,1,1,1],"knots_v":[0,0,1,1],"nu":3,"nv":2,
       "points":[[-1,-1,-1],[-1,1,1],[0,-1,1],[0,1,-1],[1,-1,-1],[1,1,1]],"weights":[1,1,1,1,1,1]}],
     "truth": [{"kind":"plane"},{"kind":"param"}],
     "expected": {"branches":[{"closed":false,"kind":"crossing","points":[[0,-1,0],[0,1,0]]},
       {"closed":false,"kind":"crossing","points":[[-1,0,0],[1,0,0]]}],
      "isolated_points":[],"singular_points":[[0,0,0]],"coincident_regions":[]}
    }"#;
    let c = Case::from_text(text).unwrap();
    let row = run_case(&c);
    assert!(matches!(row.verdict, Verdict::Refused(_)), "{row:?}");
    let t = table::render(&[row], false);
    assert!(t.contains("REFUSED ssi_"), "{t}");
}

#[test]
fn the_table_is_deterministic_and_totals_exclude_refusals_from_failures() {
    let rows = vec![
        run_case(&planes()),
        Row {
            id: "x_refused".into(),
            verdict: Verdict::Refused("ssi_unresolved".into()),
            truth: [1, 0, 0],
            out: None,
            h_out: None,
            h_tru: None,
            certs: (0, 0),
            surf: None,
            ms: 3.0,
        },
    ];
    let a = table::render(&rows, false);
    assert_eq!(a, table::render(&rows, false));
    assert!(a.contains("pass 1 of 2"), "{a}");
    assert!(a.contains("refused 1 (ssi_unresolved 1)"), "{a}");
    assert!(a.contains("failed 0"), "{a}");
}

/// Two unit spheres 1 apart: SM0's exact circle (`ssi_truth::sphere_sphere`) judges the
/// answer, the corpus truth being a coarse polygon of it.
#[test]
fn two_spheres_are_judged_by_the_closed_form_truth() {
    let sphere = |x: f64| {
        format!(
            r#"{{"type":"sphere","center":[{x},0,0],"xaxis":[1,0,0],"yaxis":[0,1,0],"radius":1,"lon":[0,360],"lat":[-90,90]}}"#
        )
    };
    let n = 16;
    let pts: Vec<String> = (0..=n)
        .map(|i| {
            let t = core::f64::consts::TAU * f64::from(i) / f64::from(n);
            format!(
                "[0.5,{},{}]",
                0.75f64.sqrt() * scx_num::fmath::cos(t),
                0.75f64.sqrt() * scx_num::fmath::sin(t)
            )
        })
        .collect();
    let text = format!(
        r#"{{"id":"inline_spheres","cov_tol":0.001,"surfaces":[{},{}],"truth":[],
        "expected":{{"branches":[{{"closed":true,"kind":"crossing","points":[{}]}}],
        "isolated_points":[],"singular_points":[],"coincident_regions":[]}}}}"#,
        sphere(0.0),
        sphere(1.0),
        pts.join(",")
    );
    let c = Case::from_text(&text).unwrap();
    let row = run_case(&c);
    // The corpus's polygon has chord error 0.75 (1 - cos(pi/16)) ~ 1.4e-2 against the circle,
    // which the exact truth does not have: the closed-form answer is within 1e-6 of it.
    assert_eq!(row.verdict, Verdict::Pass, "{row:?}");
    assert!(row.h_out.unwrap() < 1e-6, "{row:?}");
}

/// Two spheroid patches tangent along an arc of the equator (the corpus's
/// `y23_t6_ex2_tangential_arc`, its truth thinned to 41 points), answered on the Sampled
/// tier against a fitted form. The contact's curve wanders past the fitted patch's side by
/// as much as the square root of the tolerance; its claim must hold of the patch, not only
/// of the form's zero set, which runs on past it.
#[test]
fn a_curve_traced_against_a_fitted_form_claims_its_distance_from_the_patch() {
    let text = r#"{"id":"inline_spheroids_tangent_arc","cov_tol":0.01,"surfaces":[{"type":"nurbs","degree":[2,2],"knots_u":[0.0,0.0,0.0,0.5,0.5,1.0,1.0,1.0],"knots_v":[0.0,0.0,0.0,1.0,1.0,1.0],"nu":5,"nv":3,"points":[[0.5215950933222815,-0.7563775302235786,-0.9423],[0.6001589070370864,-0.8703047970696891,-0.17343189756341587],[0.5473494837037982,-0.7937245881974335,0.6334],[0.9274161531740763,-0.4765248572826267,-0.9423],[1.0671056380386317,-0.5483000917457594,-0.17343189756341587],[0.9732084506108386,-0.5000538500934743,0.6334],[0.9186407897913723,0.01635570042778964,-0.9423],[1.0570085098945163,0.01881923242422671,-0.17343189756341587],[0.9639997930173737,0.017163282974430212,0.6334],[0.9098654264086683,0.509236258138206,-0.9423],[1.046911381750401,0.5859385565942129,-0.17343189756341587],[0.9547911354239089,0.5343804160423348,0.6334],[0.49433959817508916,0.7744654745571886,-0.9423],[0.568798128556399,0.8911171878317695,-0.17343189756341587],[0.5187482154252075,0.8127056467215927,0.6334]],"weights":[1.0,0.94369025077641,1.0,0.8811797083636657,0.8315606999647914,0.8811797083636657,1.0,0.94369025077641,1.0,0.8811797083636657,0.8315606999647914,0.8811797083636657,1.0,0.94369025077641,1.0]},{"type":"nurbs","degree":[2,2],"knots_u":[0.0,0.0,0.0,0.5,0.5,1.0,1.0,1.0],"knots_v":[0.0,0.0,0.0,1.0,1.0,1.0],"nu":5,"nv":3,"points":[[0.3932845954214366,-0.5667061839076728,-0.6575],[0.6939547600831543,-0.9999589571258686,-0.20119366018777085],[0.5135069319835135,-0.7399413992370472,0.39459999999999995],[0.6982968637569787,-0.3550327807276192,-0.6575000000000001],[1.2321520806987603,-0.6264590351103818,-0.20119366018777085],[0.9117577558238904,-0.46356200092112226,0.39459999999999995],[0.6896147147653499,0.016131244654563337,-0.6575],[1.2168323384799333,0.028463749011334905,-0.20119366018777085],[0.9004215790612646,0.021062370731210096,0.39459999999999995],[0.6809325657737209,0.38729527003674585,-0.6575000000000001],[1.2015125962611062,0.6833865331330516,-0.20119366018777085],[0.8890854022986387,0.5056867423835425,0.39459999999999995],[0.3663565261662207,0.5844754636513148,-0.6575],[0.6464399017412418,1.0313130360928715,-0.20119366018777085],[0.4783472781642025,0.763142532540874,0.39459999999999995]],"weights":[1.0,0.8083010620796468,1.0,0.8805600841002325,0.711757651203161,0.8805600841002325,1.0,0.8083010620796468,1.0,0.8805600841002325,0.711757651203161,0.8805600841002325,1.0,0.8083010620796468,1.0]}],"truth":[{"kind":"ellipsoid","center":[0.0,0.0,0.0],"axes":[[1.0,0.0,0.0],[0.0,1.0,0.0],[0.0,0.0,1.0]],"abc":[1.0,1.0,2.387049580131443]},{"kind":"ellipsoid","center":[0.0,0.0,0.0],"axes":[[1.0,0.0,0.0],[0.0,1.0,0.0],[0.0,0.0,1.0]],"abc":[1.0,1.0,0.9081532183729996]}],"expected":{"branches":[{"closed":false,"kind":"tangent","points":[[0.570140158357588,-0.8215474422259401,0.0],[0.6098305273811211,-0.7925318465992794,0.0],[0.6480467956474791,-0.7616005190721934,0.0],[0.6846965856395352,-0.7288282277831744,0.0],[0.7196913063787272,-0.6942941909038854,0.0],[0.7529463675698461,-0.6580818851506051,0.0],[0.7843813840752499,-0.6202788440017887,0.0],[0.8139203702242452,-0.5809764461095024,0.0],[0.8414919234879435,-0.5402696944161878,0.0],[0.8670293970756093,-0.49825698651068145,0.0],[0.890471061035294,-0.4550398767785934,0.0],[0.9117602514693397,-0.4107228309219813,0.0],[0.9308455075040617,-0.36541297344170187,0.0],[0.9476806956825264,-0.31921982869283466,0.0],[0.9622251214797362,-0.2722550561391047,0.0],[0.9744436276706623,-0.22463218044625705,0.0],[0.9843066793133515,-0.17646631706680782,0.0],[0.9917904351416785,-0.12787389397949817,0.0],[0.9968768051951746,-0.07897237025606989,0.0],[0.9995534945466257,-0.029879952135651824,0.0],[0.9998140330217412,0.019284692706928976,0.0],[0.9976577908390554,0.06840272200823257,0.0],[0.9930899801322538,0.1173554061853128,0.0],[0.9861216423512461,0.16602441533244783,0.0],[0.9767696215724404,0.21429210525176032,0.0],[0.9650565237827335,0.26204180182632375,0.0],[0.9510106622356366,0.309158083048359,0.0],[0.9346659890116246,0.35552705802079504,0.0],[0.9160620129481426,0.401036642257783,0.0],[0.8952437041376513,0.4455768286186991,0.0],[0.872261385224562,0.48903995322072447,0.0],[0.847170609763822,0.5313209556872326,0.0],[0.8200320279351848,0.5723176331029022,0.0],[0.790911239937765,0.6119308870616903,0.0],[0.7598786374192563,0.650064963210489,0.0],[0.7270092333231173,0.6866276827094384,0.0],[0.6923824805650197,0.7215306650494004,0.0],[0.6560820799768626,0.7546895416879934,0.0],[0.618195777982595,0.7860241599877794,0.0],[0.5788151544949117,0.8154587769636374,0.0],[0.5380354015455252,0.8429222423709944,0.0]]}],"isolated_points":[],"singular_points":[],"coincident_regions":[]}}"#;
    let c = Case::from_text(text).unwrap();
    let [a, b] = &c.sides;
    let tol = scx_num::units::Length::from_mm(c.tol());
    let acc = scx_num::units::Accuracy::new(tol).map(|a| [a, a]).unwrap();
    let res = scx_num::units::Resolution::new(tol).unwrap();
    let stop = scx_num::budget::Stop::new();
    let mut budget = scx_num::budget::Budget::new(score::BUDGET);
    let (t, owed) = scx_ssi::general::intersect_sampled(
        &a.surface,
        &a.extent,
        &b.surface,
        &b.extent,
        acc,
        res,
        res.approx(),
        &mut budget,
        &stop,
    )
    .unwrap();
    assert_eq!(owed, Some(scx_num::cert::Owed::FittedForm));
    assert!(!t.branches.is_empty());
    for br in &t.branches {
        let claim = br.certificate.curve.to_surfaces().mm();
        let d = br.curve.domain();
        for i in 0..=64 {
            let s = d.min() + (d.max() - d.min()) * f64::from(i) / 64.0;
            let [x, y, z] = br.curve.point(s, scx_nurbs::Approach::Above).unwrap();
            let q = scx_num::vector3d::Point3::new(x, y, z);
            for side in [a, b] {
                let mut budget = scx_num::budget::Budget::new(score::BUDGET);
                let foot = side
                    .surface
                    .invert(q, None, Some(&side.extent), &mut budget, &stop);
                let seen = foot.unwrap().foot().distance;
                assert!(seen <= claim * (1.0 + 1e-9), "{s}: {seen} > {claim}");
            }
        }
    }
}
