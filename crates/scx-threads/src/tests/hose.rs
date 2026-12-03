// Written for solidcorex. Apache-2.0.
//! The hose coupling threads against the database: every row of `all/limits-hose.csv`, the handbook's table as
//! `all/tables-all.csv` holds it (a cross-check), the kept cell by name, the series and designations, the
//! handbook's worked rules, and hostile input to every public function. (The NPSH rows of `catalogue/threads.csv`
//! come with the catalogue, row `LP2-A6`.)

use super::common::{
    Comparison, Covered, HOSTILE_F64, HOSTILE_TEXT, HOSTILE_U64, compare, failure, read_csv,
};
use crate::error::{Broken, Sought, ThreadError};
use crate::hose::{
    self, Angle, Class, CouplingBasic, HoseSize, NIPPLE_MINOR_MAX_KEPT, Nipple, Series, Service,
    TABLE_X2, Thread, oracle,
};
use crate::pipe::{Size, Spelling};
use crate::types::{Inches, Provenance, Side};

fn inches(x: f64) -> Inches {
    Inches::new(x)
}

fn hs(text: &str) -> HoseSize {
    HoseSize::parse(text).unwrap()
}

fn not_found<T>(r: &crate::Result<T>, what: Sought) -> bool {
    failure(r) == Some(&ThreadError::NotFound { what })
}

/// Every record and every column of `all/limits-hose.csv`: the numbers exactly (inches and millimetres), the ids,
/// designation, class and side exactly, and the columns `hose_sizes` and `note` exactly as text (the first is the
/// handbook's column 1 and 3 by a rule, the second one fixed sentence).
#[test]
fn limits_file_every_row() {
    let table = read_csv("all/limits-hose.csv");
    let rows = oracle::limits_file_rows().unwrap();
    let covered = compare(
        &table,
        &rows,
        &Comparison {
            selects: &|_, _| true,
            key_columns: &["designation", "side"],
            not_compared: &[],
            in_order: true,
        },
    );
    assert_eq!(table.header.len(), 21);
    assert_eq!(
        covered,
        Covered {
            rows: 36,
            cells: 36 * 21
        }
    );
}

fn parse_row(text: &str) -> Vec<(String, String)> {
    text.split(" | ")
        .map(|kv| {
            let (k, v) = kv.split_once(": ").unwrap();
            (k.to_string(), v.to_string())
        })
        .collect()
}

/// Cross-check: the handbook's tables X.2, X.3 and X.6 as `all/tables-all.csv` holds them (`hose /
/// hose_coupling_limits`, the reading of `h28_pipe.HOSE_COUPLING`), every one of the 17 rows and 18 columns from the
/// library: the inputs, the ten printed limits, the tolerance and the deviations in lead and half angle.
#[test]
fn the_handbooks_table_as_read() {
    let table = read_csv("all/tables-all.csv");
    let mut rows = 0;
    let mut cells = 0;
    let mut produced = TABLE_X2.iter();
    for r in table
        .records
        .iter()
        .filter(|r| table.cell(r, "table") == "hose_coupling_limits")
    {
        let row = produced.next().unwrap();
        let cols = parse_row(table.cell(r, "row"));
        let threads: Vec<(Thread, _)> = oracle::database_threads()
            .into_iter()
            .filter(|(_, x)| *x == row)
            .collect();
        let t = threads.first().unwrap().0;
        let n = t.limits(Class::Nipple).unwrap().limits;
        let c = t.limits(Class::Coupling).unwrap().limits;
        let tol = t.tolerances().unwrap();
        let names: Vec<String> = threads
            .iter()
            .map(|(t, _)| oracle::designation(*t))
            .collect();
        for (k, v) in &cols {
            let num = |x: f64| assert_eq!(v.parse::<f64>().unwrap(), x, "{t} {k}");
            let limit = |x: Option<Inches>| x.unwrap().inches();
            match k.as_str() {
                "hose size and service" => assert_eq!(*v, oracle::hose_sizes_text(row)),
                "symbol" => assert_eq!(*v, t.series().name()),
                "threads per inch" => num(t.tpi()),
                "allowance" => num(tol.allowance.inches()),
                "pitch diameter tolerance" => num(tol.pitch_diameter.inches()),
                "deviation in lead" => num(tol.lead_deviation.inches()),
                "deviation in half angle" => {
                    let a = tol.half_angle_deviation;
                    assert_eq!(*v, format!("{} deg {} min", a.degrees, a.minutes), "{t}");
                }
                "nipple major max" => num(limit(n.major_max)),
                "nipple major min" => num(limit(n.major_min)),
                "nipple pitch max" => num(limit(n.pitch_max)),
                "nipple pitch min" => num(limit(n.pitch_min)),
                "nipple minor max" => num(limit(n.minor_max)),
                "coupling minor min" => num(limit(c.minor_min)),
                "coupling minor max" => num(limit(c.minor_max)),
                "coupling pitch min" => num(limit(c.pitch_min)),
                "coupling pitch max" => num(limit(c.pitch_max)),
                "coupling major min" => num(limit(c.major_min)),
                "threads of the list" => assert_eq!(*v, names.join("; ")),
                other => panic!("column {other} not checked"),
            }
            cells += 1;
        }
        rows += 1;
    }
    assert!(produced.next().is_none());
    assert_eq!((rows, cells), (17, 17 * 18));
}

/// The handbook's rules as `all/tables-all.csv` states them (`hose / hose_coupling_rules`, primary source): the
/// form (60 degrees, h = 0.649519 p, flat p/8), 11/9 h = 0.7939 p, twice the pitch diameter tolerance on the major
/// of the nipple and the minor of the coupling, and the coupling's smallest sizes the nipple's largest plus the
/// allowance, each held by the constants and by every thread's limits.
#[test]
fn the_handbooks_rules() {
    let table = read_csv("all/tables-all.csv");
    let rules: Vec<String> = table
        .records
        .iter()
        .filter(|r| table.cell(r, "table") == "hose_coupling_rules")
        .map(|r| table.cell(r, "row").to_string())
        .collect();
    assert_eq!(rules.len(), 4);
    let text = rules.join("\n");
    assert!(text.contains("basic height h = 0.649519 p, basic flat p/8"));
    assert!(text.contains("(0.7939 p), a root flat of p/24"));
    assert!(text.contains("twice the pitch diameter tolerance"));
    // h = 0.649519 p is the 60 degree V of height 0.866025 p with a flat of p/8 at crest and root.
    let v = 3f64.sqrt() / 2.0;
    let h = v - 2.0 * (1.0 / 8.0) / 2.0 * 3f64.sqrt();
    assert_eq!((h * 1e6).round(), hose::HEIGHT_FACTOR_MILLIONTHS as f64);
    // 11/9 h is 0.7939 p, and the flat that leaves at the root is p/24.
    let (num, den) = hose::ROOT_FACTOR;
    assert_eq!(
        (num as f64 / den as f64 * h * 1e4).round(),
        7939.0,
        "11/9 h = 0.7939 p"
    );
    // The diameter reaches 11/9 h below the pitch limit, a depth of 11/18 h; the groove there is p/2 less two
    // flanks at 30 degrees from the radial line.
    let flat_at_root = 0.5 - 2.0 * (num as f64 / den as f64 / 2.0 * h) / 3f64.sqrt();
    assert!((flat_at_root - 1.0 / 24.0).abs() < 1e-5, "{flat_at_root}");
    assert_eq!(hose::MAJOR_MINOR_TOLERANCE_FACTOR, 2);
    for t in hose::all_threads()
        .into_iter()
        .filter(|t| !t.classes().is_empty())
    {
        let (n, c) = (
            t.limits(Class::Nipple).unwrap(),
            t.limits(Class::Coupling).unwrap(),
        );
        let (nl, cl) = (n.limits, c.limits);
        let d = |x: Option<Inches>, y: Option<Inches>| x.unwrap().inches() - y.unwrap().inches();
        // The tolerance on the nipple's major and the coupling's minor is twice that on the pitch diameter.
        assert!((d(nl.major_max, nl.major_min) - 2.0 * n.pitch_tolerance.inches()).abs() < 1e-9);
        assert!((d(cl.minor_max, cl.minor_min) - 2.0 * n.pitch_tolerance.inches()).abs() < 1e-9);
        // The same tolerance for nipple and coupling.
        assert_eq!(n.pitch_tolerance, c.pitch_tolerance);
        assert!((d(nl.pitch_max, nl.pitch_min) - n.pitch_tolerance.inches()).abs() < 1e-9);
        assert!((d(cl.pitch_max, cl.pitch_min) - n.pitch_tolerance.inches()).abs() < 1e-9);
        // The root limits: 11/9 h = 0.7939 p from the pitch limits (to the rounding of four places).
        let p = 1.0 / t.tpi();
        let root_nipple = d(nl.pitch_min, nl.minor_min);
        let root_coupling = d(cl.major_max, cl.pitch_max);
        assert!((root_nipple - 0.7939 * p).abs() < 1.1e-4, "{t}");
        assert!((root_coupling - 0.7939 * p).abs() < 1.1e-4, "{t}");
    }
}

/// The cell kept as printed, by name: 1 1/2-9NH nipple largest minor 1.8457 (the rule of the other rows gives
/// 1.8456), and the coupling's minor limits follow from it (1.8457 + 0.012 = 1.8577, + 0.0222 = 1.8799).
#[test]
fn the_kept_cell() {
    let t = Thread::from_designation("1 1/2-9NH").unwrap();
    let (_, _, kept) = NIPPLE_MINOR_MAX_KEPT;
    let n = t.limits(Class::Nipple).unwrap();
    assert_eq!(n.limits.minor_max, Some(inches(1.8457)));
    assert_eq!(kept.printed, "1.8457");
    assert_eq!(kept.value, 1.8457);
    assert_eq!(kept.construction, 1.8456);
    assert_eq!(n.kept_as_printed, Some(kept));
    let c = t.limits(Class::Coupling).unwrap();
    assert_eq!(
        (c.limits.minor_min, c.limits.minor_max),
        (Some(inches(1.8577)), Some(inches(1.8799)))
    );
    assert_eq!(c.kept_as_printed, Some(kept));
    assert_eq!(t.basic().unwrap().minor, inches(1.8457));
    // No other thread keeps a cell.
    let others = hose::all_threads()
        .into_iter()
        .filter(|x| *x != t && !x.classes().is_empty());
    for x in others {
        assert_eq!(
            x.limits(Class::Nipple).unwrap().kept_as_printed,
            None,
            "{x}"
        );
    }
    // The free construction gives the rule's value for the same inputs.
    let free = hose::limits(inches(1.99), 9.0, inches(0.012), Class::Nipple).unwrap();
    assert_eq!(free.limits.minor_max, Some(inches(1.8456)));
    assert_eq!(free.provenance, Provenance::HandbookConstruction);
    assert_eq!(free.kept_as_printed, None);
    assert_eq!(n.provenance, Provenance::HandbookTable);
}

/// The NPSH rows hang on the NPT E1: 1 in, E1 = 1.23863 (table VII.2, five places) gives 1.2386, D = 1.2386 +
/// 0.05648 = 1.2951 (the collection had another figure and `apply_primary.py` corrected it to E1).
#[test]
fn npsh_takes_the_npt_e1() {
    let t = Thread::from_designation("1-11 1/2NPSH").unwrap();
    let b = t.basic().unwrap();
    assert_eq!(
        (b.pitch_diameter, b.major, b.minor),
        (inches(1.2386), inches(1.2951), inches(1.1821))
    );
    assert_eq!(b.allowance, Some(inches(0.01)));
    assert_eq!(
        b.coupling_basic,
        Some(CouplingBasic {
            minor: inches(1.1921),
            pitch_diameter: inches(1.2486),
            major: inches(1.3051)
        })
    );
    // Above 2 in: basic diameters by the same rule, no allowance, no limits.
    let big = Thread::from_designation("4-8NPSH").unwrap();
    let b = big.basic().unwrap();
    assert_eq!(
        (b.pitch_diameter, b.major),
        (inches(4.3871), inches(4.4683))
    );
    assert_eq!((b.allowance, b.coupling_basic), (None, None));
    assert!(not_found(&big.limits(Class::Nipple), Sought::HoseLimits));
    assert!(not_found(&big.tolerances(), Sought::HoseTolerances));
    assert!(big.classes().is_empty());
    // An allowance of one's own gives limits by the construction.
    let l = hose::npsh_limits(Size::parse("4").unwrap(), inches(0.015), Class::Coupling).unwrap();
    assert_eq!(l.limits.pitch_min, Some(inches(4.4021)));
    assert_eq!(l.pitch_tolerance, inches(0.0111));
    assert!(not_found(
        &hose::npsh_limits(Size::parse("1/8").unwrap(), inches(0.01), Class::Nipple),
        Sought::HoseTolerancePitch
    ));
    assert!(not_found(
        &hose::npsh_limits(Size::sixteenths(100), inches(0.01), Class::Nipple),
        Sought::NptSize
    ));
}

/// The series and their threads: NPSH has the ten NPT sizes 1/2 to 4 in, NH the 13 hose sizes of its 10 rows
/// (the garden hose thread three, the booster thread two), NH(SPL) one.
#[test]
fn series_and_designations() {
    let npsh: Vec<String> = Series::Npsh
        .threads()
        .iter()
        .map(|t| t.designation())
        .collect();
    assert_eq!(npsh.len(), 10);
    assert_eq!(npsh.first().unwrap(), "1/2-14NPSH");
    assert_eq!(npsh.get(3).unwrap(), "1 1/4-11 1/2NPSH");
    assert_eq!(npsh.last().unwrap(), "4-8NPSH");
    assert_eq!(Series::Nh.threads().len(), 13);
    assert_eq!(Series::NhSpecial.threads().len(), 1);
    assert_eq!(hose::all_threads().len(), 24);
    for t in hose::all_threads() {
        assert_eq!(Thread::from_designation(&t.designation()), Ok(t));
        assert_eq!(
            Thread::from_designation(&oracle::designation(t)),
            Ok(t),
            "{}",
            oracle::designation(t)
        );
        assert_eq!(hose::find(t.hose_size().inches(), t.tpi()), Ok(t));
        assert_eq!(t.to_string(), t.designation());
        // What a thread is for and where its nipple starts from follow from its row.
        if let Some(row) = t.table_row() {
            assert_eq!(t.service(), row.service, "{t}");
            assert_eq!(row.nipple == Nipple::PipeE1, t.series() == Series::Npsh);
        } else {
            assert_eq!(t.series(), Series::Npsh, "{t}");
            assert_eq!(t.service(), Service::PipeConnections);
        }
        assert_eq!(
            t.pipe_size().map(Size::in_sixteenths),
            (t.series() == Series::Npsh).then(|| t.hose_size().in_sixteenths())
        );
    }
    for s in Series::ALL {
        assert_eq!(Series::from_name(s.name()), Some(s));
        assert_eq!(s.to_string(), s.name());
    }
    for c in Class::ALL {
        assert_eq!(Class::from_name(c.name()), Some(c));
        assert_eq!(c.to_string(), c.name());
    }
    assert_eq!(Class::Nipple.side(), Side::External);
    assert_eq!(Class::Coupling.side(), Side::Internal);
    assert_eq!(
        hose::limits(inches(1.0), 8.0, inches(0.01), Class::Coupling)
            .unwrap()
            .side(),
        Side::Internal
    );
    // The hose size, not a diameter: three threads for 3/4 in hose.
    let three: Vec<Thread> = hose::all_threads()
        .into_iter()
        .filter(|t| t.hose_size() == hs("3/4"))
        .collect();
    assert_eq!(three.len(), 3);
    assert_eq!(
        hose::find(inches(0.75), 11.5).unwrap().service(),
        Service::GardenHose
    );
    assert_eq!(
        hose::find(inches(0.75), 8.0).unwrap().service(),
        Service::ChemicalEngineAndBoosterHose
    );
    assert_eq!(
        hose::find(inches(0.75), 14.0).unwrap().series(),
        Series::Npsh
    );
    assert_eq!(
        hose::find(inches(0.625), 11.5).unwrap().designation(),
        "5/8-11 1/2NH"
    );
    assert_eq!(
        hose::find(inches(4.0), 6.0).unwrap().designation(),
        "4-6NH(SPL)"
    );
    assert!(not_found(
        &hose::find(inches(1.0625), 11.5),
        Sought::HoseThreadBySizeAndTpi
    ));
    assert!(not_found(
        &hose::find(inches(1.0), 11.25),
        Sought::HoseThreadsPerInch
    ));
    // Usual spellings.
    for text in ["3/4-8NH", "3/4-8 NH", ".75-8NST", "0.75-8nh", "1-8NST"] {
        assert_eq!(Thread::from_designation(text).unwrap().tpi(), 8.0, "{text}");
    }
    for text in [
        "1-1/4-11-1/2 NPSH",
        "1 1/4-11 1/2NPSH",
        "1.25-11.5NPSH",
        "1 1/4--11 1/2NPSH",
    ] {
        assert_eq!(
            Thread::from_designation(text).unwrap().designation(),
            "1 1/4-11 1/2NPSH",
            "{text}"
        );
    }
    for text in [
        "4-6NH", "3/4-14NH", "2-11.5NH", "1/2-8NH", "1/2-14", "NPSH", "-14NPSH",
    ] {
        assert!(
            not_found(&Thread::from_designation(text), Sought::HoseDesignation),
            "{text}"
        );
    }
    assert_eq!(hs("1-1/4").label(Spelling::Hyphenated), "1-1/4");
    assert_eq!(hs("1.25").to_string(), "1 1/4");
    assert_eq!(oracle::decimal_nominal(hs("4 1/2")), "4.5");
    assert_eq!(hs("1/2").inches(), inches(0.5));
    assert_eq!(hs("2").as_pipe_size(), Size::sixteenths(32));
    // Hose sizes the sixteenths do not hold, and zero, are not hose sizes.
    for text in ["0", "0.0", "1/32", "0.03", "1.0625001", "4097", "1e1", "-1"] {
        assert_eq!(HoseSize::parse(text), None, "{text}");
    }
}

/// The printed text of the hose size and the threads per inch read back to the same thread: every thread's two
/// spellings (the handbook's and the database's) and the services and symbols they name.
#[test]
fn spellings_read_back() {
    for t in hose::all_threads() {
        for text in [t.designation(), oracle::designation(t)] {
            let back = Thread::from_designation(&text).unwrap();
            assert_eq!(back, t, "{text}");
            assert_eq!(back.service(), t.service(), "{text}");
        }
        assert_eq!(
            HoseSize::parse(&t.hose_size().label(Spelling::Spaced)),
            Some(t.hose_size())
        );
        assert_eq!(
            HoseSize::parse(&t.hose_size().label(Spelling::Hyphenated)),
            Some(t.hose_size())
        );
        assert_eq!(
            HoseSize::parse(&oracle::decimal_nominal(t.hose_size())),
            Some(t.hose_size())
        );
    }
}

/// Table X.6's deviations in lead and half angle, by name: 4 threads per inch, T = 0.025, lead 0.0072, half angle
/// 1 deg 55 min; 7 1/2: 0.0046 and 2 deg 17 min (the largest minutes, 137.44).
#[test]
fn tolerances_by_name() {
    let t = hose::tolerances(4.0, inches(0.025)).unwrap();
    assert_eq!(
        (
            t.pitch_diameter,
            t.lead_deviation,
            t.major_nipple_minor_coupling
        ),
        (inches(0.025), inches(0.0072), inches(0.05))
    );
    assert_eq!(
        t.half_angle_deviation,
        Angle {
            degrees: 1,
            minutes: 55
        }
    );
    assert_eq!(t.half_angle_deviation.to_string(), "1\u{b0} 55'");
    let t = hose::tolerances(7.5, inches(0.015)).unwrap();
    assert_eq!(
        (t.lead_deviation, t.half_angle_deviation),
        (
            inches(0.0046),
            Angle {
                degrees: 2,
                minutes: 17
            }
        )
    );
    assert!(not_found(
        &hose::tolerances(10.0, inches(0.01)),
        Sought::HoseTolerancePitch
    ));
    assert!(not_found(
        &hose::tolerances(10.25, inches(0.01)),
        Sought::HoseThreadsPerInch
    ));
}

/// A sweep of ordinary and odd numbers through the free construction: every answer is ordered and finite.
#[test]
fn sweep_of_sizes() {
    let mut answered = 0;
    for d10 in 1..=120 {
        let d = f64::from(d10) / 10.0;
        for tpi in [4.0, 6.0, 7.5, 8.0, 9.0, 11.5, 14.0, 10.0, 27.0] {
            for a in [0.0, 0.0075, 0.025, 1.0] {
                for c in Class::ALL {
                    match hose::limits(inches(d), tpi, inches(a), c) {
                        Ok(l) => {
                            answered += 1;
                            let v = l.limits;
                            assert!(v.major_min.unwrap() < v.major_max.unwrap());
                            assert!(v.pitch_min.unwrap() < v.pitch_max.unwrap());
                            assert!(v.minor_min.unwrap() < v.minor_max.unwrap());
                            assert!(
                                v.minor_max.unwrap() < v.pitch_max.unwrap()
                                    && v.pitch_max.unwrap() < v.major_max.unwrap()
                            );
                        }
                        Err(e) => assert!(!e.to_string().is_empty()),
                    }
                }
            }
        }
    }
    assert!(answered > 5000);
    for t in hose::all_threads() {
        assert!(
            t.basic().unwrap().major.inches() > t.hose_size().inches().inches() * 0.9,
            "{t}"
        );
    }
}

#[test]
fn hostile_numbers_never_panic() {
    let mut answered = 0;
    let finite_positive = |l: &hose::ClassLimits| {
        l.limits
            .named()
            .iter()
            .all(|(_, v)| v.is_some_and(|x| x.inches().is_finite() && x.inches() > 0.0))
    };
    for &a in &HOSTILE_F64 {
        for &b in &HOSTILE_F64 {
            let _ = hose::find(inches(a), b);
            let _ = hose::tolerances(a, inches(b));
            for c in Class::ALL {
                if let Ok(l) = hose::npsh_limits(Size::parse("1").unwrap(), inches(a), c) {
                    assert!(finite_positive(&l));
                }
                for &x in &[0.0, 0.01, f64::NAN, 1.0, -0.0, 5e-324] {
                    match hose::limits(inches(a), b, inches(x), c) {
                        Ok(l) => {
                            answered += 1;
                            assert!(finite_positive(&l));
                        }
                        Err(e) => assert!(!e.to_string().is_empty()),
                    }
                    if let Ok(l) = hose::limits(inches(a), 8.0, inches(x), c) {
                        answered += 1;
                        assert!(finite_positive(&l));
                    }
                    let _ = hose::limits(inches(2.0), a, inches(b), c);
                }
            }
        }
    }
    assert!(answered > 0);
    assert!(matches!(
        failure(&hose::find(inches(f64::NAN), 8.0)),
        Some(ThreadError::NotFinite { .. })
    ));
    assert_eq!(
        failure(&hose::limits(
            inches(1.0),
            8.0,
            inches(-0.01),
            Class::Nipple
        )),
        Some(&ThreadError::NotAThread {
            why: Broken::AllowanceNegative
        })
    );
    assert_eq!(
        failure(&hose::limits(inches(0.1), 4.0, inches(0.0), Class::Nipple)),
        Some(&ThreadError::NotAThread {
            why: Broken::PitchTooCoarseForDiameter
        })
    );
}

#[test]
fn hostile_integers_never_panic() {
    for n in HOSTILE_U64 {
        if let Ok(v) = u32::try_from(n) {
            if let Some(h) = HoseSize::sixteenths(v) {
                let _ = h.inches();
                let _ = h.label(Spelling::Spaced);
                for s in Series::ALL {
                    for halves in [0, 1, 8, 23, v, u32::MAX] {
                        if let Some(t) = Thread::new(s, h, halves) {
                            let _ = t.basic().unwrap();
                        }
                    }
                }
            }
            if let Some(t) = HoseSize::sixteenths(16).and_then(|h| Thread::new(Series::Nh, h, v)) {
                let _ = t.limits(Class::Nipple).unwrap();
            }
            let _ = hose::npsh_limits(Size::sixteenths(v), inches(0.01), Class::Nipple);
        }
    }
    assert_eq!(HoseSize::sixteenths(0), None);
}

#[test]
fn hostile_text_never_panics() {
    for text in HOSTILE_TEXT {
        for t in [
            text.to_string(),
            format!("{text}NH"),
            format!("{text}-8NH"),
            format!("3/4-{text}NH"),
            format!("{text} NPSH"),
        ] {
            if let Ok(th) = Thread::from_designation(&t) {
                assert!(th.limits(Class::Nipple).is_ok() || th.classes().is_empty());
            }
            let _ = HoseSize::parse(&t);
            let _ = Series::from_name(&t);
            let _ = Class::from_name(&t);
        }
    }
    assert!(Thread::from_designation(&"1-".repeat(10_000)).is_err());
}

/// The pin's sweep of the hose family (`hostile::hose`): every public function of `hose.rs` and its oracle is
/// called with hostile values under `catch_unwind`, and no answer is a number that is not finite, limits of size
/// pass [`Limits::checked_as_thread`] unchanged and the basic diameters are in order; a call that answers with an
/// error answers with words. Every public function of the two files must have been called, but the oracle's
/// generators of a whole file (`*_rows`), which the oracle tests call.
#[test]
fn sweep_calls_every_public_function() {
    use crate::types::{Limits, checked_basic_in_order};
    use std::collections::BTreeSet;
    use std::fmt::Debug;
    use std::panic::{AssertUnwindSafe, catch_unwind};

    #[derive(Default)]
    struct Sweep {
        called: BTreeSet<String>,
        problems: Vec<String>,
    }
    fn not_finite(text: &str) -> bool {
        text.split(|c: char| !(c.is_alphanumeric() || c == '_'))
            .any(|t| t == "NaN" || t == "inf")
    }
    impl Sweep {
        fn val<T: Debug>(&mut self, key: &str, f: impl FnOnce() -> T) -> Option<T> {
            self.called.insert(key.to_string());
            match catch_unwind(AssertUnwindSafe(f)) {
                Err(_) => {
                    self.problems.push(format!("PANIC {key}"));
                    None
                }
                Ok(v) => {
                    if not_finite(&format!("{v:?}")) {
                        self.problems.push(format!("NOT FINITE {key}: {v:?}"));
                    }
                    Some(v)
                }
            }
        }
        fn result<T: Debug>(
            &mut self,
            key: &str,
            f: impl FnOnce() -> crate::Result<T>,
        ) -> Option<T> {
            match self.val(key, f)? {
                Ok(v) => Some(v),
                Err(e) => {
                    if e.to_string().is_empty() {
                        self.problems.push(format!("ERROR WITHOUT WORDS {key}"));
                    }
                    None
                }
            }
        }
        fn limits(&mut self, key: &str, l: &Limits<Inches>) {
            if l.checked_as_thread() != Ok(*l) {
                self.problems.push(format!("NOT A THREAD {key}: {l:?}"));
            }
        }
    }

    let numbers: Vec<f64> = HOSTILE_F64
        .iter()
        .copied()
        .chain([0.25, 0.5, 1.0, 2.0, 4.0, 8.0])
        .collect();
    let few: Vec<f64> = [f64::NAN, 0.0, -1.0, 0.01, 0.75, 1.0, 8.0, 1e9].to_vec();
    let mut s = Sweep::default();
    for &d in &numbers {
        for &n in &numbers {
            s.result("find", || hose::find(inches(d), n));
            s.result("tolerances", || hose::tolerances(d, inches(n)));
        }
    }
    for &d in &few {
        for &n in &few {
            for &a in &few {
                for c in Class::ALL {
                    if let Some(l) = s.result("limits", || hose::limits(inches(d), n, inches(a), c))
                    {
                        s.limits("limits", &l.limits);
                    }
                }
            }
        }
    }
    for series in Series::ALL {
        s.val("Series::name", || series.name());
        s.val("Series::threads", || series.threads().len());
    }
    for c in Class::ALL {
        s.val("Class::name", || c.name());
        s.val("Class::side", || c.side());
    }
    let whole: Vec<u32> = HOSTILE_U64
        .iter()
        .filter_map(|&u| u32::try_from(u).ok())
        .chain([16, 32])
        .collect();
    for &u in &whole {
        let ps = Size::sixteenths(u);
        for &a in &few {
            for c in Class::ALL {
                if let Some(l) = s.result("npsh_limits", || hose::npsh_limits(ps, inches(a), c)) {
                    s.limits("npsh_limits", &l.limits);
                }
            }
        }
        if let Some(Some(h)) = s.val("HoseSize::sixteenths", || HoseSize::sixteenths(u)) {
            s.val("HoseSize::in_sixteenths", || h.in_sixteenths());
            s.val("HoseSize::inches", || h.inches());
            s.val("HoseSize::as_pipe_size", || h.as_pipe_size());
            s.val("HoseSize::label", || h.label(Spelling::Hyphenated));
            s.val("oracle::decimal_nominal", || oracle::decimal_nominal(h));
            for &v in &whole {
                for series in Series::ALL {
                    s.val("Thread::new", || Thread::new(series, h, v));
                }
            }
        }
    }
    let all = hose::all_threads();
    s.val("all_threads", || all.len());
    s.val("oracle::database_threads", || {
        oracle::database_threads().len()
    });
    for t in &all {
        for text in HOSTILE_TEXT
            .iter()
            .map(|x| (*x).to_string())
            .chain([t.designation()])
        {
            s.result("Thread::from_designation", || {
                Thread::from_designation(&text)
            });
            s.val("HoseSize::parse", || HoseSize::parse(&text));
            s.val("Series::from_name", || Series::from_name(&text));
            s.val("Class::from_name", || Class::from_name(&text));
        }
    }
    for &t in &all {
        s.val("Thread::series", || t.series());
        s.val("Thread::hose_size", || t.hose_size());
        s.val("Thread::tpi", || t.tpi());
        s.val("Thread::tpi_halves", || t.tpi_halves());
        s.val("Thread::pipe_size", || t.pipe_size());
        s.val("Thread::designation", || t.designation());
        s.val("oracle::series_id", || oracle::series_id(t));
        s.val("oracle::designation", || oracle::designation(t));
        if let Some(Some(row)) = s.val("Thread::table_row", || t.table_row()) {
            s.val("oracle::database_hose_sizes", || {
                oracle::database_hose_sizes(row)
            });
            s.val("oracle::hose_sizes_text", || oracle::hose_sizes_text(row));
        }
        if let Some(service) = s.val("Thread::service", || t.service()) {
            s.val("Service::words", || service.words());
        }
        s.result("Thread::tolerances", || t.tolerances());
        if let Some(b) = s.result("Thread::basic", || t.basic())
            && checked_basic_in_order(
                [b.minor.inches(), b.minor.inches()],
                b.pitch_diameter.inches(),
                b.major.inches(),
                None,
            )
            .is_err()
        {
            s.problems.push(format!("BASIC {t}: {b:?}"));
        }
        for c in s.val("Thread::classes", || t.classes()).unwrap_or_default() {
            if let Some(l) = s.result("Thread::limits", || t.limits(c)) {
                s.limits("Thread::limits", &l.limits);
                s.val("ClassLimits::side", || l.side());
            }
        }
    }
    assert!(s.problems.is_empty(), "{:#?}", s.problems);

    // Every public function of the two files has been called.
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    let mut public: BTreeSet<String> = BTreeSet::new();
    for (file, prefix) in [("hose.rs", ""), ("hose/oracle.rs", "oracle::")] {
        let text = std::fs::read_to_string(dir.join(file)).unwrap();
        let mut owner: Option<String> = None;
        for line in text.lines() {
            if line.starts_with("#[cfg(test)]") && file == "hose.rs" {
                break;
            }
            if let Some(rest) = line.strip_prefix("impl ") {
                owner = (!rest.contains(" for ")).then(|| {
                    rest.split(|c: char| !(c.is_alphanumeric() || c == '_'))
                        .next()
                        .unwrap_or("")
                        .to_string()
                });
                continue;
            }
            let (method, rest) = match (line.strip_prefix("    pub "), line.strip_prefix("pub ")) {
                (Some(r), _) => (true, r),
                (None, Some(r)) => (false, r),
                _ => continue,
            };
            let Some(rest) = rest
                .strip_prefix("const fn ")
                .or_else(|| rest.strip_prefix("fn "))
            else {
                continue;
            };
            let name: String = rest
                .chars()
                .take_while(|c| c.is_alphanumeric() || *c == '_')
                .collect();
            if name.ends_with("_rows") {
                continue;
            }
            match (&owner, method) {
                (Some(t), true) => public.insert(format!("{prefix}{t}::{name}")),
                (_, false) => public.insert(format!("{prefix}{name}")),
                (None, true) => panic!("{file}: method {name} outside an inherent impl"),
            };
        }
    }
    let missing: Vec<&String> = public.iter().filter(|p| !s.called.contains(*p)).collect();
    assert!(
        missing.is_empty(),
        "public functions the sweep does not call: {missing:?}"
    );
}
