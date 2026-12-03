// Written for solidcorex. Apache-2.0.
//! The square family against the database: the encyclopedia table as `add_gap_families.py` transcribed it, the plan
//! lines it takes its pitches from, the sizes in `all/threads-all.csv`, designations, and hostile input to every
//! public function. (The Square rows of `catalogue/threads.csv` come with the catalogue, row `LP2-A6`.)

use scx_num::units::Length;

use super::common::{HOSTILE_F64, HOSTILE_TEXT, HOSTILE_U64, read_csv};
use crate::error::{Sought, ThreadError};
use crate::square::{self, Basis, Series, Thread, oracle};
use crate::trapezoidal;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The Square rows of `all/threads-all.csv` are the 22 threads, each with its diameter and pitch.
#[test]
fn threads_all_has_the_22_sizes() {
    let table = read_csv("all/threads-all.csv");
    let mut seen = Vec::new();
    for r in table.records.iter().filter(|r| {
        table.cell(r, "family_id") == oracle::FAMILY_ID
            && table.cell(r, "series") == oracle::series_id(Series::Square)
    }) {
        let d: f64 = table.cell(r, "major_diameter_mm").parse().unwrap();
        let p: f64 = table.cell(r, "pitch_mm").parse().unwrap();
        let t = square::find(mm(d), mm(p)).unwrap();
        assert_eq!(t.designation(), table.cell(r, "designation"), "{t}");
        seen.push(t);
    }
    seen.sort();
    let mut all = Series::Square.threads();
    all.sort();
    assert_eq!(seen, all);
    assert_eq!(all.len(), 22);
}

/// The table as `add_gap_families.py` transcribed it (`square`: pitch to diameters), which the rule reproduces.
#[test]
fn the_transcribed_table() {
    let table: [(u16, &[u16]); 7] = [
        (5, &[22, 24, 26, 28]),
        (6, &[30, 32, 36]),
        (7, &[40, 44]),
        (8, &[48, 50, 52]),
        (9, &[55, 60]),
        (10, &[65, 70, 75, 80]),
        (12, &[85, 90, 95, 100]),
    ];
    let mut want: Vec<(u16, u32)> = table
        .iter()
        .flat_map(|&(p, ds)| ds.iter().map(move |&d| (d, u32::from(p) * 1000)))
        .collect();
    want.sort_unstable();
    let got: Vec<(u16, u32)> = Series::Square
        .threads()
        .iter()
        .map(|t| (t.diameter_mm(), t.pitch().um()))
        .collect();
    assert_eq!(got, want);
}

/// RULES.md `series_square` and `noformula_square_pitches`: the plan's diameters from 22 to 100 mm (22 to 52 by 2,
/// 55 to 100 by 5) less 34, 38, 42 and 46, each with the middle of its line's three pitches, which is the line's
/// preferred pitch.
#[test]
fn the_rule_against_the_plan() {
    let mut stated: Vec<u16> = (22..=52).step_by(2).collect();
    stated.extend((55..=100).step_by(5));
    stated.retain(|d| !square::LEFT_OUT_MM.contains(d));
    let got: Vec<u16> = Series::Square
        .threads()
        .iter()
        .map(|t| t.diameter_mm())
        .collect();
    assert_eq!(got, stated);
    let in_range: Vec<trapezoidal::PlanLine> = trapezoidal::plan()
        .into_iter()
        .filter(|l| (22..=100).contains(&l.diameter_mm))
        .collect();
    assert_eq!(in_range.len(), 26);
    for line in in_range {
        assert_eq!(line.pitches().len(), 3, "{}", line.diameter_mm);
        if let Some(t) = Thread::new(line.diameter_mm) {
            assert_eq!(Some(t.pitch()), line.middle);
            assert_eq!(t.pitch(), line.preferred());
        } else {
            assert!(square::LEFT_OUT_MM.contains(&line.diameter_mm));
        }
    }
}

/// No dimensions; the sizes are inferred from the numbers; the usual depth is half the pitch.
#[test]
fn the_standing() {
    for t in Series::Square.threads() {
        assert_eq!(t.standing().sizes, Basis::InferredFromTheNumbers);
        assert_eq!(t.standing().dimensions, None);
        assert_eq!(t.basic().standing, t.standing());
        assert_eq!(t.usual_depth().mm(), t.pitch().mm() / 2.0);
    }
}

/// Designations: every thread round-trips and the usual spellings parse.
#[test]
fn designations() {
    for t in Series::Square.threads() {
        assert_eq!(Thread::from_designation(&t.designation()), Ok(t));
        assert_eq!(t.to_string(), t.designation());
        assert_eq!(square::find(t.diameter(), t.pitch().length()), Ok(t));
        assert_eq!(t.basic().major, t.diameter());
        assert_eq!(t.basic().pitch, t.pitch().length());
    }
    let sq40 = Thread::new(40).unwrap();
    for s in ["Sq 40x7", "SQ40X7", "sq 40 × 7", "Sq 40"] {
        assert_eq!(Thread::from_designation(s), Ok(sq40), "{s}");
    }
    for s in [
        "Sq 40x10", "Sq 34x6", "Sq 20x4", "Tr 40x7", "Sq 40x", "Sq x7",
    ] {
        assert_eq!(
            Thread::from_designation(s),
            Err(ThreadError::NotFound {
                what: Sought::SquareDesignation
            }),
            "{s}"
        );
    }
    assert_eq!(
        square::find(mm(40.0), mm(10.0)),
        Err(ThreadError::NotFound {
            what: Sought::SquareThread
        })
    );
    assert_eq!(Series::from_name("square"), Some(Series::Square));
    assert_eq!(Series::from_name("Sq"), Some(Series::Square));
}

/// Hostile input to every public function: an `Err`, `None` or a finite answer, never a panic.
#[test]
fn hostile_input_never_panics() {
    for &a in &HOSTILE_F64 {
        for &b in &HOSTILE_F64 {
            if let Ok(t) = square::find(mm(a), mm(b)) {
                assert!(t.basic().pitch.mm().is_finite());
            }
        }
    }
    for &n in &HOSTILE_U64 {
        if let Ok(v) = u16::try_from(n) {
            let _ = Thread::new(v);
        }
    }
    let mut n = 0;
    for v in 0..=u16::MAX {
        if let Some(t) = Thread::new(v) {
            assert!(t.basic().major.mm().is_finite());
            n += 1;
        }
    }
    assert_eq!(n, 22);
    for s in HOSTILE_TEXT {
        let _ = Thread::from_designation(s);
        let _ = Thread::from_designation(&format!("Sq {s}"));
        let _ = Thread::from_designation(&format!("Sq 40x{s}"));
        let _ = Series::from_name(s);
    }
}
