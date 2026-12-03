// Written for solidcorex. Apache-2.0.
//! The Pg family against the database: the depth and radius the collection keeps in `all/threads-all.csv` and the
//! largest diameters of the male limits table in `all/tables-all.csv` as cross-checks, the depth factor's interval,
//! the sizes and designations by name, and hostile input to every public function. (The Pg rows of
//! `catalogue/threads.csv`, their selection and their grade come with the catalogue, row `LP2-A6`.)

use std::collections::HashMap;

use scx_num::units::Length;

use super::common::{HOSTILE_F64, HOSTILE_TEXT, HOSTILE_U64, read_csv};
use crate::error::{Quantity, Sought, ThreadError};
use crate::pg::{self, Basis, Series, Thread, oracle};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The depth H1 and the radius the collection keeps in the column `extra` of `all/threads-all.csv` (20 cells) are the
/// library's, and `pitch_as_collected_mm` is the printed 1.41 that the stored 1.41111 replaced.
#[test]
fn threads_all_depth_and_radius() {
    let table = read_csv("all/threads-all.csv");
    let mut n = 0;
    for r in table.records.iter().filter(|r| {
        table.cell(r, "family_id") == oracle::FAMILY_ID
            && table.cell(r, "series") == oracle::series_id(Series::Pg)
    }) {
        let t = Thread::from_designation(table.cell(r, "designation")).unwrap();
        let b = t.basic().unwrap();
        let extra = table.cell(r, "extra");
        let field = |name: &str| -> Option<f64> {
            let at = extra.find(&format!("\"{name}\": "))? + name.len() + 4;
            extra
                .get(at..)?
                .split([',', '}'])
                .next()?
                .trim()
                .parse()
                .ok()
        };
        assert_eq!(
            field("thread_height_H1_mm"),
            Some(b.thread_depth.mm()),
            "{t}"
        );
        assert_eq!(field("thread_radius_mm"), Some(b.radius.mm()), "{t}");
        if let Some(p) = field("pitch_as_collected_mm") {
            assert_eq!((t.tpi(), p), (18, 1.41), "{t}");
        }
        n += 1;
    }
    assert_eq!(n, 10);
}

/// Every Pg row of `all/threads-all.csv` is a size of the library, with its diameter, its threads per inch and its
/// stored pitch, and the library has no other size: the file's 10 rows are the 10 threads.
#[test]
fn threads_all_has_the_ten_sizes() {
    let table = read_csv("all/threads-all.csv");
    let rows: Vec<&Vec<String>> = table
        .records
        .iter()
        .filter(|r| {
            table.cell(r, "family_id") == oracle::FAMILY_ID
                && table.cell(r, "series") == oracle::series_id(Series::Pg)
        })
        .collect();
    assert_eq!(rows.len(), 10);
    let mut seen = Vec::new();
    for r in rows {
        let t = Thread::from_designation(table.cell(r, "designation")).unwrap();
        let d: f64 = table.cell(r, "major_diameter_mm").parse().unwrap();
        let tpi: f64 = table.cell(r, "tpi").parse().unwrap();
        let p: f64 = table.cell(r, "pitch_mm").parse().unwrap();
        assert_eq!(d, t.diameter().mm(), "{t}");
        assert_eq!(tpi, f64::from(t.tpi()), "{t}");
        assert_eq!(p, oracle::stored_pitch(t).unwrap(), "{t}");
        seen.push(t);
    }
    seen.sort();
    assert_eq!(seen, Series::Pg.threads());
}

/// The largest pitch and minor diameters of the male limits table in `all/tables-all.csv` are the basic ones, and
/// its largest major diameter is d (30 cells). The smallest values (a tolerance per band) are not part of the
/// library: it offers no class.
#[test]
fn tables_all_male_limits_largest_values() {
    let table = read_csv("all/tables-all.csv");
    let mut n = 0;
    for r in table
        .records
        .iter()
        .filter(|r| table.cell(r, "table") == "pg_male_limits")
    {
        let cells: HashMap<&str, &str> = table
            .cell(r, "row")
            .split(" | ")
            .filter_map(|kv| kv.split_once(": "))
            .collect();
        let t = Thread::from_designation(cells["PG"]).unwrap();
        let b = t.basic().unwrap();
        assert_eq!(
            cells["male d max"].parse::<f64>().unwrap(),
            b.major.mm(),
            "{t}"
        );
        assert_eq!(
            cells["male d2 max"].parse::<f64>().unwrap(),
            b.pitch_diameter.mm(),
            "{t}"
        );
        assert_eq!(
            cells["male d1 max"].parse::<f64>().unwrap(),
            b.minor_diameter.mm(),
            "{t}"
        );
        n += 1;
    }
    assert_eq!(n, 10);
}

/// Every depth factor in the interval (RULES.md's [0.47638, 0.47835), its ends exact) gives the same ten depths as
/// 0.477, and the radius factor 0.107 the printed radii; the depths by band are 0.61, 0.67 and 0.76 mm.
#[test]
fn the_depth_factor_interval() {
    let (lo, hi) = pg::DEPTH_FACTOR_INTERVAL;
    for t in Series::Pg.threads() {
        let want = t.depth_hundredths().unwrap();
        for i in 0..100 {
            let k = lo + (hi - lo) * f64::from(i) / 100.0;
            let h = (k * t.pitch().mm() * 100.0 + 0.5).floor();
            assert_eq!(h, f64::from(want), "{t} k {k}");
        }
    }
    let depth = |n: u16| Thread::new(n).unwrap().basic().unwrap().thread_depth.mm();
    assert_eq!((depth(70), depth(90), depth(210)), (0.61, 0.67, 0.76));
    let radius = |n: u16| Thread::new(n).unwrap().basic().unwrap().radius.mm();
    assert_eq!((radius(70), radius(160), radius(480)), (0.14, 0.15, 0.17));
}

/// The ten sizes by name, their bands, and the stored pitches.
#[test]
fn sizes_by_name() {
    let got: Vec<(String, f64, u8, f64)> = Series::Pg
        .threads()
        .into_iter()
        .map(|t| {
            (
                t.designation(),
                t.diameter().mm(),
                t.tpi(),
                oracle::stored_pitch(t).unwrap(),
            )
        })
        .collect();
    let want = [
        ("Pg 7", 12.5, 20, 1.27),
        ("Pg 9", 15.2, 18, 1.41111),
        ("Pg 11", 18.6, 18, 1.41111),
        ("Pg 13.5", 20.4, 18, 1.41111),
        ("Pg 16", 22.5, 18, 1.41111),
        ("Pg 21", 28.3, 16, 1.588),
        ("Pg 29", 37.0, 16, 1.588),
        ("Pg 36", 47.0, 16, 1.588),
        ("Pg 42", 54.0, 16, 1.588),
        ("Pg 48", 59.3, 16, 1.588),
    ];
    assert_eq!(got.len(), want.len());
    for (g, w) in got.iter().zip(want) {
        assert_eq!((g.0.as_str(), g.1, g.2, g.3), w);
    }
    let b = Thread::new(135).unwrap().basic().unwrap();
    assert_eq!(
        (
            b.pitch_diameter.mm(),
            b.minor_diameter.mm(),
            b.tap_drill.mm()
        ),
        (19.73, 19.06, 19.1)
    );
}

/// The sizes are a true input and the dimensions inferred.
#[test]
fn the_standing() {
    for t in Series::Pg.threads() {
        assert_eq!(t.standing().sizes, Basis::NoRuleATrueInput);
        assert_eq!(t.standing().dimensions, Some(Basis::InferredFromTheNumbers));
        assert_eq!(t.basic().unwrap().standing, t.standing());
    }
}

/// Designations: every thread round-trips, the database's and the usual spellings parse.
#[test]
fn designations() {
    for t in Series::Pg.threads() {
        assert_eq!(Thread::from_designation(&t.designation()), Ok(t));
        assert_eq!(Thread::from_designation(&oracle::designation(t)), Ok(t));
        assert_eq!(t.to_string(), t.designation());
        assert_eq!(pg::find(t.diameter(), f64::from(t.tpi())), Ok(t));
    }
    let p135 = Thread::new(135).unwrap();
    for s in ["Pg 13.5", "PG13,5", "pg 13 .5", "PG 13.5"] {
        assert_eq!(Thread::from_designation(s), Ok(p135), "{s}");
    }
    assert_eq!(
        Thread::from_designation("PG 7.0"),
        Ok(Thread::new(70).unwrap())
    );
    for s in ["Pg 13", "Pg 13.55", "Pg 8", "Pg", "Pg .5", "Pg 7.", "M20"] {
        assert_eq!(
            Thread::from_designation(s),
            Err(ThreadError::NotFound {
                what: Sought::PgDesignation
            }),
            "{s}"
        );
    }
    assert_eq!(
        pg::find(mm(12.5), 18.0),
        Err(ThreadError::NotFound {
            what: Sought::PgThread
        })
    );
    assert!(matches!(
        pg::find(mm(f64::NAN), 18.0),
        Err(ThreadError::NotFinite {
            what: Quantity::Diameter
        })
    ));
    assert_eq!(Series::from_name("PG"), Some(Series::Pg));
    assert_eq!(Series::Pg.to_string(), "Pg");
}

/// Hostile input to every public function: an `Err`, `None` or a finite answer, never a panic.
#[test]
fn hostile_input_never_panics() {
    for &a in &HOSTILE_F64 {
        for &b in &HOSTILE_F64 {
            if let Ok(t) = pg::find(mm(a), b) {
                assert!(t.basic().is_ok());
            }
        }
    }
    for &n in &HOSTILE_U64 {
        if let Some(t) = u16::try_from(n).ok().and_then(Thread::new) {
            assert!(t.basic().unwrap().minor_diameter.mm().is_finite());
        }
    }
    for v in 0..=u16::MAX {
        if let Some(t) = Thread::new(v) {
            let b = t.basic().unwrap();
            assert!(b.minor_diameter.mm() > 0.0 && b.tap_drill.mm().is_finite());
        }
    }
    for s in HOSTILE_TEXT {
        let _ = Thread::from_designation(s);
        let _ = Thread::from_designation(&format!("Pg {s}"));
        let _ = Thread::from_designation(&format!("Pg 13{s}"));
        let _ = Series::from_name(s);
    }
}

/// The interval's ends are where a printed depth changes: at the lower end and just below the upper end every
/// size has its printed depth, and just below the lower end or at the upper end (which is not in the interval)
/// some size does not.
#[test]
fn the_depth_factor_interval_ends_where_a_depth_changes() {
    let (lo, hi) = pg::DEPTH_FACTOR_INTERVAL;
    let all_printed = |k: f64| {
        Series::Pg.threads().iter().all(|t| {
            let h = (k * t.pitch().mm() * 100.0 + 0.5).floor();
            h == f64::from(t.depth_hundredths().unwrap())
        })
    };
    assert!(all_printed(lo + 1e-12) && all_printed(hi - 1e-12));
    assert!(!all_printed(lo - 1e-12) && !all_printed(hi + 1e-12));
    assert!(all_printed(f64::from(pg::DEPTH_FACTOR) / 1000.0));
    // RULES.md's ends to five places: the lower is inside, the upper 3.5e-6 above the true end.
    assert!(lo < 0.47638 && all_printed(0.47638));
    assert!(hi < 0.47835 && !all_printed(0.478349));
}
