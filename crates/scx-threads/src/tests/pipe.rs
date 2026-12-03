// Written for solidcorex. Apache-2.0.
//! The pipe threads against the database: every row of `all/limits-pipe-g.csv`, `all/limits-pipe-r.csv`,
//! `all/limits-pipe-npt.csv` and `all/limits-pipe-straight.csv`, the ties
//! and the kept cells by name, the source checks, and hostile input to every public function.

use super::common::{
    Comparison, Covered, HOSTILE_F64, HOSTILE_TEXT, HOSTILE_U64, compare, failure, read_csv,
};
use crate::error::{Broken, ThreadError};
use crate::pipe::american::{self, AngleOn, GaugePlane, NPSF_MAX_KEPT, NPTF_HEIGHT_MAX_KEPT};
use crate::pipe::iso::{self, TD2_KEPT_AS_PRINTED, Turns};
use crate::pipe::{
    self, Basic, Class, Series, Size, Spelling, Taper, Thread, ThreadLimits, oracle,
};
use crate::ratio::{Ratio, Tie};
use crate::types::{Inches, Side};
use scx_num::units::Length;

fn inches(x: f64) -> Inches {
    Inches::new(x)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn iso_limits(t: Thread, c: Class) -> pipe::ClassLimits<Length> {
    match t.limits(c).unwrap() {
        ThreadLimits::Iso(l) => l,
        ThreadLimits::American(_) => panic!("{t} has inch limits"),
    }
}

fn american_limits(t: Thread, c: Class) -> pipe::ClassLimits<Inches> {
    match t.limits(c).unwrap() {
        ThreadLimits::American(l) => l,
        ThreadLimits::Iso(_) => panic!("{t} has millimetre limits"),
    }
}

fn size(text: &str) -> Size {
    Size::parse(text).unwrap()
}

fn thread(series: Series, text: &str) -> Thread {
    Thread::new(series, size(text)).unwrap()
}

/// Every record and every column of `all/limits-pipe-g.csv`: the numbers exactly, the ids, designation, class and
/// side exactly, and the note, which is one of two fixed sentences, exactly.
#[test]
fn limits_g_every_row() {
    let table = read_csv("all/limits-pipe-g.csv");
    let rows = oracle::limits_g_rows().unwrap();
    let covered = compare(
        &table,
        &rows,
        &Comparison {
            selects: &|_, _| true,
            key_columns: &["designation", "class", "side"],
            not_compared: &[],
            in_order: true,
        },
    );
    assert_eq!(
        covered,
        Covered {
            rows: 72,
            cells: 72 * 12
        }
    );
}

/// Every record and every column of `all/limits-pipe-r.csv`: the numbers exactly, the turns of thread as the
/// standard writes them (`1 1/4`), the ids, threads, forms and notes exactly.
#[test]
fn limits_r_every_row() {
    let table = read_csv("all/limits-pipe-r.csv");
    let rows = oracle::limits_r_rows().unwrap();
    let covered = compare(
        &table,
        &rows,
        &Comparison {
            selects: &|_, _| true,
            key_columns: &["designation", "thread"],
            not_compared: &[],
            in_order: true,
        },
    );
    assert_eq!(
        covered,
        Covered {
            rows: 45,
            cells: 45 * 25
        }
    );
}

/// Every record and every column of `all/limits-pipe-npt.csv`: the numbers exactly, the texts (where the gauge is
/// read, what the pitch limits are, what the angle tolerance is on, the lead notes) exactly.
#[test]
fn limits_npt_every_row() {
    let table = read_csv("all/limits-pipe-npt.csv");
    let rows = oracle::limits_npt_rows().unwrap();
    let covered = compare(
        &table,
        &rows,
        &Comparison {
            selects: &|_, _| true,
            key_columns: &["series", "designation", "side"],
            not_compared: &[],
            in_order: true,
        },
    );
    assert_eq!(
        covered,
        Covered {
            rows: 72,
            cells: 72 * 31
        }
    );
}

/// Every record and every column of `all/limits-pipe-straight.csv`.
#[test]
fn limits_straight_every_row() {
    let table = read_csv("all/limits-pipe-straight.csv");
    let rows = oracle::limits_straight_rows().unwrap();
    let covered = compare(
        &table,
        &rows,
        &Comparison {
            selects: &|_, _| true,
            key_columns: &["series", "designation", "side"],
            not_compared: &[],
            in_order: true,
        },
    );
    assert_eq!(
        covered,
        Covered {
            rows: 93,
            cells: 93 * 19
        }
    );
}

/// The tables print the G sizes' own figures to three places: G 1/16 d2 = 7,142.
#[test]
fn the_tables_own_figures_are_three_place() {
    assert_eq!(
        iso::basic(size("1/16")).unwrap().pitch_diameter,
        Length::from_mm(7.142)
    );
}

// ---------------------------------------------------------------------------------------------------------------
// Ties and kept cells
// ---------------------------------------------------------------------------------------------------------------

/// E0 of 3 in is the tie 3.340625: the even digit, 3.34062, as the handbook prints it (not half up); E0 of 4 in,
/// 4.334375, is printed 4.33438 (not half down).
#[test]
fn npt_ties_go_to_the_even_digit() {
    let b = american::npt_basic(size("3")).unwrap();
    assert_eq!(b.e0, inches(3.34062));
    assert_eq!(
        b.e0_exact.round(5, Tie::Up).unwrap().to_f64(),
        Some(3.34063)
    );
    let b = american::npt_basic(size("4")).unwrap();
    assert_eq!(b.e0_exact, Ratio::parse("4.334375").unwrap());
    assert_eq!(b.e0, inches(4.33438));
}

/// ISO 7-1 rounds a tie half up: the fitting allowance of 1 in, 2 3/4 x 25.4/11 = 6.35 mm exactly, is 6.4.
#[test]
fn iso_ties_go_up() {
    let t = Thread::new(Series::R, size("1"))
        .unwrap()
        .taper(Class::External)
        .unwrap();
    let Taper::Iso(t) = t else { panic!() };
    assert_eq!(t.fitting_allowance, Some(Turns::quarters(11)));
    assert_eq!(t.fitting_allowance_mm, Some(mm(6.4)));
}

/// NPSL 1/4-18: the internal smallest pitch diameter is the one exact tie of its column, 0.50725, printed 0.5073
/// (half up, against the even rule of table VII.2).
#[test]
fn the_npsl_tie_goes_up() {
    let l = american_limits(thread(Series::Npsl, "1/4"), Class::Internal);
    assert_eq!(l.limits.pitch_min, Some(inches(0.5073)));
}

/// Every cell kept as printed, by name, with the rule's value beside it.
#[test]
fn kept_cells_by_name() {
    // ISO 228-1: TD2 0,217 for sizes 2 1/4 to 6 (ten sizes), where the sentence gives 0,216.
    let kept: Vec<Thread> = Series::G
        .threads()
        .into_iter()
        .filter(|t| !iso_limits(*t, Class::Internal).kept_as_printed.is_empty())
        .collect();
    assert_eq!(kept.len(), 10);
    assert_eq!(kept.first().unwrap().size(), size("2 1/4"));
    assert_eq!(
        (TD2_KEPT_AS_PRINTED.value, TD2_KEPT_AS_PRINTED.construction),
        (0.217, 0.216)
    );
    let l = iso_limits(thread(Series::G, "3"), Class::B);
    assert_eq!(l.limits.pitch_min, Some(mm(86.405 - 0.434)));
    assert_eq!(l.kept_as_printed, vec![TD2_KEPT_AS_PRINTED]);
    // The same tolerance by ISO 7-1's diametral tolerance of R 3 is the construction's 0,216.
    assert_eq!(
        iso_limits(thread(Series::Rp, "3"), Class::Internal).diametral_tolerance,
        Some(mm(0.216))
    );

    // NPTF 14 threads per inch: largest height 0.05500 printed, 0.05493 by the rule.
    let Taper::American(t) = thread(Series::Nptf, "1/2").taper(Class::External).unwrap() else {
        panic!()
    };
    assert_eq!(t.form.thread_height_max, inches(0.055));
    assert_eq!(t.form.kept_as_printed, Some(NPTF_HEIGHT_MAX_KEPT));
    assert_eq!(american::nptf_form(36).unwrap().kept_as_printed, None);

    // NPSF: three largest pitch diameters as printed; the smallest follows the printed one for 1/4 and 1/2 and the
    // rule's for 1 in.
    assert_eq!(NPSF_MAX_KEPT.len(), 3);
    for (nom, printed, rule, min) in [
        ("1/4", 0.4904, 0.4903, 0.4852),
        ("1/2", 0.7767, 0.7768, 0.77),
        ("1", 1.2365, 1.2366, 1.2284),
    ] {
        let l = american_limits(thread(Series::Npsf, nom), Class::Internal);
        assert_eq!(l.limits.pitch_max, Some(inches(printed)), "{nom}");
        assert_eq!(l.limits.pitch_min, Some(inches(min)), "{nom}");
        let k = l.kept_as_printed.first().unwrap();
        assert_eq!((k.value, k.construction), (printed, rule));
    }
    let others = Series::Npsf
        .threads()
        .into_iter()
        .filter(|t| {
            !american_limits(*t, Class::Internal)
                .kept_as_printed
                .is_empty()
        })
        .count();
    assert_eq!(others, 3);
}

// ---------------------------------------------------------------------------------------------------------------
// The library's own answers
// ---------------------------------------------------------------------------------------------------------------

#[test]
fn designations_round_trip() {
    let all = pipe::all_threads();
    assert_eq!(all.len(), 24 + 15 * 3 + 24 + 12 + 15 + 18 + 13 + 7 + 7);
    for t in &all {
        assert_eq!(
            Thread::from_designation(&t.designation()).unwrap(),
            *t,
            "{t}"
        );
        assert_eq!(
            Thread::from_designation(&oracle::designation(*t)).unwrap(),
            *t,
            "{t}"
        );
        assert_eq!(Thread::new(t.series(), t.size()), Some(*t));
        assert_eq!(
            pipe::find(t.series(), t.size().inches(), t.tpi()).unwrap(),
            *t
        );
        assert_eq!(
            Size::parse(&t.size().label(Spelling::Spaced)),
            Some(t.size())
        );
        assert_eq!(
            Size::parse(&t.size().label(Spelling::Hyphenated)),
            Some(t.size())
        );
        assert!(t.basic().is_ok());
    }
    assert_eq!(
        thread(Series::Npsm, "1 1/4").designation(),
        "1-1/4-11 1/2 NPSM"
    );
    assert_eq!(thread(Series::G, "1 1/2").designation(), "G 1 1/2");
    assert_eq!(
        Thread::from_designation("1/8-27 DRYSEAL NPTF").unwrap(),
        thread(Series::Nptf, "1/8")
    );
    assert_eq!(
        Thread::from_designation("1/2 NPT").unwrap(),
        thread(Series::Npt, "1/2")
    );
    assert_eq!(
        Thread::from_designation("G1/2").unwrap(),
        thread(Series::G, "1/2")
    );
    assert_eq!(
        Thread::from_designation("1 1/4-11.5 NPT").unwrap(),
        thread(Series::Npt, "1 1/4")
    );
    assert!(Thread::from_designation("Rp 5/8").is_err());
    assert!(Thread::from_designation("4-8 NPTF").is_err());
    assert!(Thread::from_designation("1/2-18 NPT").is_err());
    assert!(pipe::find(Series::Npt, inches(0.5), 18.0).is_err());
    assert!(pipe::find(Series::G, inches(0.51), 14.0).is_err());
    for s in Series::ALL {
        assert_eq!(Series::from_name(s.name()), Some(s));
        assert_eq!(s.to_string(), s.name());
    }
    for c in Class::ALL {
        assert_eq!(Class::from_name(c.name()), Some(c));
    }
}

/// The handbook writes a designation with no space before the symbol (section VII par. 3: `3/8--18NPT`; par. 4:
/// `1/8--27NPSC`; the scan's `--` is the dash). Such a spelling names the thread of the spaced one, only with the
/// size's own threads per inch, and the designation keeps its space.
#[test]
fn the_handbook_spelling_without_a_space_is_read() {
    for (text, series, nominal) in [
        ("1/8-27NPSC", Series::Npsc, "1/8"),
        ("3/8-18NPT", Series::Npt, "3/8"),
        ("1-11 1/2NPSM", Series::Npsm, "1"),
        ("1-1/4-11.5NPSL", Series::Npsl, "1 1/4"),
        ("2-1/2-8NPTF", Series::Nptf, "2 1/2"),
        ("1/2-14NPSF", Series::Npsf, "1/2"),
        ("1-11-1/2NPSI", Series::Npsi, "1"),
    ] {
        assert_eq!(
            Thread::from_designation(text).unwrap(),
            thread(series, nominal),
            "{text}"
        );
    }
    assert_eq!(thread(Series::Npsc, "1/8").designation(), "1/8-27 NPSC");
    assert_eq!(thread(Series::Npt, "3/8").designation(), "3/8-18 NPT");
    for t in pipe::all_threads() {
        if t.series().is_iso() {
            continue;
        }
        let symbol = t.series().name();
        let glued = t.designation().replace(&format!(" {symbol}"), symbol);
        assert_eq!(Thread::from_designation(&glued).unwrap(), t, "{glued}");
    }
    for text in ["1/8-18NPSC", "1/8-18 NPSC", "3-11.5NPT", "1-14NPSM"] {
        assert!(Thread::from_designation(text).is_err(), "{text}");
    }
}

#[test]
fn classes_and_kinds() {
    assert!(matches!(
        failure(&thread(Series::Npt, "1").limits(Class::External)),
        Some(ThreadError::NotAThread {
            why: Broken::TaperHasNoLimits
        })
    ));
    assert!(matches!(
        failure(&thread(Series::G, "1").taper(Class::A)),
        Some(ThreadError::NotAThread {
            why: Broken::ParallelHasNoTaper
        })
    ));
    assert!(matches!(
        failure(&thread(Series::G, "1").limits(Class::A2)),
        Some(ThreadError::NotFound { .. })
    ));
    let Taper::American(t) = thread(Series::Npt, "1/16").taper(Class::Internal).unwrap() else {
        panic!()
    };
    assert_eq!(t.gauged_at, GaugePlane::EndOfFitting);
    assert_eq!(
        (t.pitch_basic, t.pitch_max, t.pitch_min),
        (inches(0.28118), inches(0.28349), inches(0.27887))
    );
    assert_eq!(t.form.angle_on, AngleOn::Angle60);
    let Taper::Iso(t) = thread(Series::Rc, "1/2").taper(Class::Internal).unwrap() else {
        panic!()
    };
    assert_eq!(t.tolerance, Turns::quarters(5));
    assert_eq!(t.tolerance_mm, mm(2.3));
    assert!(t.gauge_length.is_none());
    let l = american_limits(thread(Series::Npsm, "1/8"), Class::A2);
    assert_eq!(
        (l.allowance, l.limits.major_max, l.limits.major_min),
        (
            Some(inches(0.0011)),
            Some(inches(0.397)),
            Some(inches(0.39))
        )
    );
    let Basic::American(b) = thread(Series::Npsc, "1").basic().unwrap() else {
        panic!()
    };
    assert_eq!(b.e1, inches(1.23863));
    let Basic::Iso(b) = thread(Series::Rp, "1").basic().unwrap() else {
        panic!()
    };
    assert_eq!(
        (b.pitch, b.height, b.major),
        (mm(2.309), mm(1.479), mm(33.249))
    );
    for t in pipe::all_threads() {
        for c in Class::ALL {
            let in_classes = t.classes().contains(&c);
            let l = t.limits(c);
            let k = t.taper(c);
            assert_eq!(in_classes, l.is_ok() || k.is_ok(), "{t} {c}");
            assert!(!(l.is_ok() && k.is_ok()));
            match l {
                Ok(ThreadLimits::Iso(l)) => {
                    assert_eq!(l.side(), c.side());
                    for (_, v) in l.limits.named() {
                        assert!(v.is_none_or(|x| x.mm().is_finite() && x.mm() > 0.0));
                    }
                    if let (Some(lo), Some(hi)) = (l.limits.pitch_min, l.limits.pitch_max) {
                        assert!(lo < hi, "{t} {c}");
                    }
                }
                Ok(ThreadLimits::American(l)) => {
                    assert_eq!(l.side(), c.side());
                    for (_, v) in l.limits.named() {
                        assert!(v.is_none_or(|x| x.inches().is_finite() && x.inches() > 0.0));
                    }
                    if let (Some(lo), Some(hi)) = (l.limits.pitch_min, l.limits.pitch_max) {
                        assert!(lo < hi, "{t} {c}");
                    }
                }
                Err(_) => {}
            }
        }
    }
}

/// The NPT basic dimensions the hose coupling threads build on: E1 of the 1/2 to 2 in sizes, exact and as
/// printed, and the same by the free function from the inputs.
#[test]
fn npt_basic_for_other_families() {
    let b = american::npt_basic(size("1/2")).unwrap();
    assert_eq!(
        (b.outside_diameter, b.tpi, b.l1, b.e0, b.e1),
        (
            inches(0.84),
            14.0,
            inches(0.32),
            inches(0.75843),
            inches(0.77843)
        )
    );
    assert_eq!(
        b.e1_exact.round(4, Tie::Even).unwrap().to_f64(),
        Some(0.7784)
    );
    let free = american::taper_basic(inches(0.84), 14.0, inches(0.32)).unwrap();
    assert_eq!(free, b);
    assert_eq!(
        american::npt_basic(size("24")).unwrap().e1,
        inches(23.86094)
    );
    assert!(american::npt_basic(size("7")).is_err());
    assert!(matches!(
        failure(&american::taper_basic(inches(0.1), 1.0, inches(0.1))),
        Some(ThreadError::NotAThread {
            why: Broken::E0NotPositive
        })
    ));
}

// ---------------------------------------------------------------------------------------------------------------
// The source against the database
// ---------------------------------------------------------------------------------------------------------------

/// The cells of ISO 228-1:2000 table 1 and ISO 7-1:1994 table 1 that the sample pages print legibly in their text
/// layer (`downloads/iso-previews/ISO-228-1-2000-sample.txt` lines 272 to 318, `ISO-7-1-1994-sample.txt` lines 227
/// to 241), checked against the library: d, d2, d1 and the four tolerances of G, and the diametral tolerances of Rp.
#[test]
fn the_sample_pages_print_these_figures() {
    // (size, d, d2, d1, TD2, class B / Td, TD1) of ISO 228-1, as printed.
    let g = [
        ("1/16", 7.723, 7.142, 6.561, 0.107, 0.214, 0.282),
        ("1/4", 13.157, 12.301, 11.445, 0.125, 0.250, 0.445),
        ("7/8", 30.201, 29.039, 27.877, 0.142, 0.284, 0.541),
        ("2", 59.614, 58.135, 56.656, 0.180, 0.360, 0.640),
        ("2 1/4", 65.710, 64.231, 62.752, 0.217, 0.434, 0.640),
        ("6", 163.830, 162.351, 160.872, 0.217, 0.434, 0.640),
    ];
    for (s, d, d2, d1, td2, b, td1) in g {
        let i = iso_limits(thread(Series::G, s), Class::Internal).limits;
        let e = iso_limits(thread(Series::G, s), Class::B).limits;
        assert_eq!(
            (i.major_min, i.pitch_min, i.minor_min),
            (Some(mm(d)), Some(mm(d2)), Some(mm(d1))),
            "G {s}"
        );
        let micrometres = |x: f64| (x * 1000.0).round();
        assert_eq!(
            micrometres(i.pitch_max.unwrap().mm() - d2),
            micrometres(td2),
            "G {s}"
        );
        assert_eq!(
            micrometres(d2 - e.pitch_min.unwrap().mm()),
            micrometres(b),
            "G {s}"
        );
        assert_eq!(
            micrometres(d - e.major_min.unwrap().mm()),
            micrometres(b),
            "G {s}"
        );
        assert_eq!(
            micrometres(i.minor_max.unwrap().mm() - d1),
            micrometres(td1),
            "G {s}"
        );
    }
    // ISO 7-1 column 20, the diametral tolerance on parallel internal threads: 0,071 0,104 0,142 0,180 0,216.
    for (s, a) in [
        ("1/16", 0.071),
        ("3/8", 0.104),
        ("3/4", 0.142),
        ("2", 0.180),
        ("2 1/2", 0.216),
        ("6", 0.216),
    ] {
        assert_eq!(
            iso_limits(thread(Series::Rp, s), Class::Internal).diametral_tolerance,
            Some(mm(a)),
            "Rp {s}"
        );
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Hostile input
// ---------------------------------------------------------------------------------------------------------------

#[test]
fn hostile_numbers_never_panic() {
    let mut answered = 0;
    for &a in &HOSTILE_F64 {
        for &b in &HOSTILE_F64 {
            for s in Series::ALL {
                let _ = pipe::find(s, inches(a), b);
            }
            for &c in &[0.16, f64::NAN, 0.0, -1.0, 1e300, 1000.0, 1000.0001, 5e-324] {
                match american::taper_basic(inches(a), b, inches(c)) {
                    Ok(x) => {
                        answered += 1;
                        assert!(
                            x.e0.inches().is_finite()
                                && x.e1.inches().is_finite()
                                && x.l2.inches().is_finite()
                                && x.e0.inches() > 0.0
                        );
                    }
                    Err(e) => assert!(!e.to_string().is_empty()),
                }
            }
        }
        let _ = Ratio::from_f64_repr(a);
    }
    assert!(answered > 0);
    assert!(matches!(
        failure(&american::taper_basic(inches(f64::NAN), 14.0, inches(0.3))),
        Some(ThreadError::NotFinite { .. })
    ));
    assert!(matches!(
        failure(&american::taper_basic(inches(1.0), 0.0, inches(0.3))),
        Some(ThreadError::OutOfRange { .. })
    ));
    assert!(matches!(
        failure(&pipe::find(Series::G, inches(f64::INFINITY), 14.0)),
        Some(ThreadError::NotFinite { .. })
    ));
}

#[test]
fn hostile_integers_never_panic() {
    for n in HOSTILE_U64 {
        if let Ok(n) = u32::try_from(n) {
            let s = Size::sixteenths(n);
            let _ = s.label(Spelling::Spaced);
            let _ = s.label(Spelling::Hyphenated);
            let _ = s.inches();
            let _ = american::tpi_halves(s);
            let _ = american::tpi_label(n);
            let _ = american::npt_form(n);
            let _ = american::nptf_form(n);
            let _ = iso::basic(s);
            let _ = iso::t2_turns(s);
            for series in Series::ALL {
                let _ = iso::taper(series, s);
                let _ = american::basic(series, s);
                for side in [Side::External, Side::Internal] {
                    let _ = american::taper(series, s, side);
                }
                for c in Class::ALL {
                    let _ = american::straight_limits(series, s, c);
                    if let Ok(l) = american::straight_limits_by_rule(series, s, c) {
                        assert_eq!(l.limits.checked_as_thread(), Ok(l.limits));
                    }
                    let _ = iso::g_limits(s, c);
                    let _ = iso::rp_limits(s);
                }
                if let Some(t) = Thread::new(series, s) {
                    for c in Class::ALL {
                        let _ = t.limits(c);
                        let _ = t.taper(c);
                    }
                }
            }
        }
        if let Ok(n) = u8::try_from(n) {
            let t = Turns::quarters(n);
            assert!(!t.label().is_empty());
            assert!(t.value().is_finite());
        }
        if let Ok(n) = i64::try_from(n) {
            let r = Ratio::int(n);
            let _ = r.round(30, Tie::Even);
            let _ = r
                .checked_mul(r)
                .and_then(|x| x.checked_mul(x))
                .and_then(|x| x.checked_mul(x));
        }
    }
    for (a, b) in [
        (i128::MAX, 1),
        (i128::MIN, 1),
        (1, i128::MIN),
        (i128::MIN, -1),
        (0, 0),
        (7, -3),
    ] {
        if let Some(r) = Ratio::new(a, b) {
            let _ = r.checked_add(r);
            let _ = r.checked_sub(Ratio::int(-1));
            let _ = r.checked_div(r);
            let _ = r.round(5, Tie::Up);
            let _ = r.to_f64();
            let _ = r.cmp(&Ratio::int(3));
            let _ = r.to_string();
        }
    }
}

#[test]
fn hostile_text_never_panics() {
    for s in HOSTILE_TEXT {
        assert!(Thread::from_designation(s).is_err(), "{s:?}");
        let _ = Size::parse(s);
        let _ = Series::from_name(s);
        let _ = Class::from_name(s);
        let _ = Ratio::parse(s);
    }
    for s in [
        "G 1/2 A",
        "1/2-18NPT",
        "NPT",
        "G",
        "R 0",
        "99999999999999999999999 NPT",
        "1 1 1/2 NPT",
        "1--1/2 NPT",
    ] {
        assert!(Thread::from_designation(s).is_err(), "{s:?}");
    }
    assert_eq!(Size::parse("6/16"), None);
    assert_eq!(Size::parse("1-1/4"), Some(Size::sixteenths(20)));
    assert_eq!(
        Size::sixteenths(u32::MAX).label(Spelling::Hyphenated),
        format!("{}-15/16", u32::MAX / 16)
    );
}

/// A sweep of ordinary and odd taper thread inputs through the free function.
#[test]
fn sweep_never_panics() {
    let mut d = 0.05;
    while d < 900.0 {
        for n in [0.5, 1.0, 4.0, 8.0, 11.5, 14.0, 27.0, 80.0, 999.0] {
            for l1 in [0.01, 0.1615, 1.0, 50.0] {
                if let Ok(b) = american::taper_basic(inches(d), n, inches(l1)) {
                    assert!(b.e1 > b.e0);
                }
            }
        }
        d *= 1.37;
    }
}

/// A slip the consolidation found: `Thread::tpi` gave 0.0 for a size without threads per inch. A thread now holds
/// its threads per inch, so every thread has them.
#[test]
fn every_pipe_thread_has_its_threads_per_inch() {
    for t in pipe::all_threads() {
        assert!(t.tpi() > 0.0 && (t.tpi() * 2.0).fract() == 0.0, "{t}");
        assert_eq!(Thread::new(t.series(), t.size()), Some(t));
    }
}

/// The values the database's rule gives for the straight pipe threads beyond their tables (`all/rule-predictions.csv`,
/// module `rule_uspipe`: NPSC 5 and 6 in, NPSF and NPSI 1 1/4, 1 1/2 and 2 in, both pitch diameter limits of each).
/// `american::straight_limits_by_rule` gives every one exactly, and none of these sizes is a thread of its series.
/// Within the tables the rule gives the series' limits, except where NPSF keeps a printed largest pitch diameter.
#[test]
fn predictions_beyond_the_tables() {
    let table = read_csv("all/rule-predictions.csv");
    let mut n = 0;
    for r in table
        .records
        .iter()
        .filter(|r| table.cell(r, "module") == "rule_uspipe")
    {
        let cell = table.cell(r, "cell");
        let (des, what) = cell.split_once(" internal ").unwrap();
        let (name, series) = des.rsplit_once(' ').unwrap();
        let series = Series::from_name(series).unwrap();
        assert_eq!(
            table.cell(r, "table"),
            format!("uspipe_{}", series.name().to_lowercase()),
            "{cell}"
        );
        let (size_text, tpi) = name.rsplit_once('-').unwrap();
        let s = size(size_text);
        assert_eq!(
            american::tpi_halves(s).map(|h| f64::from(h) / 2.0),
            Some(tpi.parse::<f64>().unwrap()),
            "{cell}"
        );
        assert!(
            Thread::new(series, s).is_none() && !american::has(series, s),
            "{cell}"
        );
        assert!(
            american::straight_limits(series, s, Class::Internal).is_err(),
            "{cell}"
        );
        let l = american::straight_limits_by_rule(series, s, Class::Internal).unwrap();
        assert!(l.kept_as_printed.is_empty());
        let v = match what {
            "pitch_min_in" => l.limits.pitch_min,
            "pitch_max_in" => l.limits.pitch_max,
            other => panic!("unknown prediction {other}"),
        };
        assert_eq!(
            Some(table.cell(r, "value").parse::<f64>().unwrap()),
            v.map(Inches::inches),
            "{cell}"
        );
        n += 1;
    }
    assert_eq!(n, 16);
    for series in [Series::Npsc, Series::Npsf, Series::Npsi] {
        for s in series.sizes() {
            let table = american::straight_limits(series, s, Class::Internal).unwrap();
            let rule = american::straight_limits_by_rule(series, s, Class::Internal).unwrap();
            if table.kept_as_printed.is_empty() {
                assert_eq!(table, rule, "{series} {s:?}");
            } else {
                assert_ne!(table.limits, rule.limits, "{series} {s:?}");
            }
        }
    }
    assert!(american::straight_limits_by_rule(Series::Npsm, size("1/2"), Class::B2).is_err());
    assert!(american::straight_limits_by_rule(Series::Npsc, size("5"), Class::External).is_err());
    assert!(
        american::straight_limits_by_rule(Series::Npsc, Size::sixteenths(3), Class::Internal)
            .is_err()
    );
}

/// Turns of thread as numbers, and how far the gauge plane of Rc lies behind the face: half the exact pitch
/// 25.4/n mm (ISO 7-1).
#[test]
fn turns_and_the_rc_gauge_plane() {
    for (q, v, label) in [
        (4, 1.0, "1"),
        (5, 1.25, "1 1/4"),
        (6, 1.5, "1 1/2"),
        (11, 2.75, "2 3/4"),
        (3, 0.75, "3/4"),
    ] {
        let t = Turns::quarters(q);
        assert_eq!(
            (t.value(), t.label().as_str(), t.in_quarters()),
            (v, label, q)
        );
    }
    let mut n = 0;
    for s in Series::Rc.sizes() {
        let t = iso::taper(Series::Rc, s).unwrap();
        let half = t.gauge_plane_behind_face.unwrap();
        let tpi = f64::from(t.gauge_diameters.tpi);
        assert!((half.mm() - 25.4 / tpi / 2.0).abs() < 1e-12, "{s:?}");
        assert_eq!(half.mm(), t.gauge_diameters.pitch_exact.mm() / 2.0);
        n += 1;
    }
    assert_eq!(n, Series::Rc.sizes().len());
    assert!(n > 0);
    assert_eq!(
        iso::taper(Series::R, size("1/2"))
            .unwrap()
            .gauge_plane_behind_face,
        None
    );
}

/// The standards' worked values: ISO 7-1 table 1 and ISO 228-1 table 1 for 1/2 (14 threads per inch: pitch 1,814,
/// diameters 20,955, 19,793 and 18,631, gauge length 8,2 with T1/2 of 1 turn = 1,8 mm), and the federal handbook's
/// table VII.2 for NPT (E0 and E1 of 1/16, 1/8, 1/2 and 1 in; L2 of 1/2 in is 0.5337).
#[test]
fn the_standards_worked_values() {
    for series in [Series::G, Series::R] {
        let Basic::Iso(b) = thread(series, "1/2").basic().unwrap() else {
            panic!()
        };
        assert_eq!(
            (b.tpi, b.pitch, b.major, b.pitch_diameter, b.minor),
            (14, mm(1.814), mm(20.955), mm(19.793), mm(18.631)),
            "{series}"
        );
    }
    let Taper::Iso(r) = thread(Series::R, "1/2").taper(Class::External).unwrap() else {
        panic!()
    };
    let g = r.gauge_length.unwrap();
    assert_eq!(
        (g.nominal, g.max, g.min, r.tolerance, r.tolerance_mm),
        (mm(8.2), mm(10.0), mm(6.4), Turns::quarters(4), mm(1.8))
    );
    for (nominal, e0, e1) in [
        ("1/16", 0.27118, 0.28118),
        ("1/8", 0.36351, 0.3736),
        ("1/2", 0.75843, 0.77843),
        ("1", 1.21363, 1.23863),
    ] {
        let b = american::npt_basic(size(nominal)).unwrap();
        assert_eq!((b.e0, b.e1), (inches(e0), inches(e1)), "{nominal}");
    }
    assert_eq!(american::npt_basic(size("1/2")).unwrap().l2, inches(0.5337));
}
