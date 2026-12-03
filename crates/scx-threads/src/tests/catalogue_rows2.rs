// Written for solidcorex. Apache-2.0.
//! The catalogue's rows of the Pg, square and tap drill families against `catalogue/threads.csv`: the
//! selection of each family's item, its rows cell for cell, what the rows rest on, and the three tap drill
//! columns of every catalogue row.

use super::common::{Comparison, Covered, Table, compare, read_csv};
use crate::oracle::{Cell, Row};
use crate::{pg, square, tap_drills};

fn is_pg(t: &Table, r: &[String]) -> bool {
    t.cell(r, "source_family") == pg::oracle::FAMILY_ID && t.cell(r, "series") == "pg"
}

/// The records selected by family and series are exactly the catalogue's item `Pg`.
#[test]
fn catalogue_selection_is_the_pg_item() {
    let table = read_csv("catalogue/threads.csv");
    for r in &table.records {
        assert_eq!(
            table.cell(r, "item") == pg::oracle::CATALOGUE_ITEM,
            is_pg(&table, r),
            "{}",
            table.cell(r, "designation")
        );
    }
}

/// The 10 Pg rows of `catalogue/threads.csv`, in order, 26 of 29 columns. The pitch diameter, minor diameter and
/// tap drill the catalogue took from the publishers' table are the library's rule, cell for cell; the pitch is the
/// stored per-band precision; the labels are the database's.
#[test]
fn catalogue_pg_rows() {
    let table = read_csv("catalogue/threads.csv");
    let rows = pg::oracle::catalogue_rows().unwrap();
    let covered = compare(
        &table,
        &rows,
        &Comparison {
            selects: &is_pg,
            key_columns: &["item", "designation"],
            not_compared: &[
                (
                    "grade",
                    "the collection's evidence for the size (which sources list it), not a property of the thread",
                ),
                (
                    "evidence",
                    "the collection's evidence for the size, free text",
                ),
                (
                    "publishers",
                    "the collection's sources, not a property of the thread",
                ),
            ],
            in_order: true,
        },
    );
    assert_eq!(
        covered,
        Covered {
            rows: 10,
            cells: 10 * 26
        }
    );
}

/// Every row is graded B on two or more publishers. (Not generated; pinned.)
#[test]
fn catalogue_pg_rows_rest_on_publishers() {
    let table = read_csv("catalogue/threads.csv");
    let rows: Vec<&Vec<String>> = table.records.iter().filter(|r| is_pg(&table, r)).collect();
    assert_eq!(rows.len(), 10);
    assert!(rows.iter().all(|r| table.cell(r, "grade") == "B"));
    assert!(
        rows.iter()
            .all(|r| table.cell(r, "evidence") == "two or more publishers")
    );
    assert!(
        rows.iter()
            .all(|r| table.cell(r, "publishers") == "gewinde-normen.de; heyco.com; norres.com")
    );
}

fn is_square(t: &Table, r: &[String]) -> bool {
    t.cell(r, "source_family") == square::oracle::FAMILY_ID && t.cell(r, "series") == "square"
}

/// The records selected by family and series are exactly the catalogue's item `Square`.
#[test]
fn catalogue_selection_is_the_square_item() {
    let table = read_csv("catalogue/threads.csv");
    for r in &table.records {
        assert_eq!(
            table.cell(r, "item") == square::oracle::CATALOGUE_ITEM,
            is_square(&table, r),
            "{}",
            table.cell(r, "designation")
        );
    }
}

/// The 22 Square rows of `catalogue/threads.csv`, in order, 26 of 29 columns (diameter and pitch; every dimension
/// column empty, as the database has no formula for the family).
#[test]
fn catalogue_square_rows() {
    let table = read_csv("catalogue/threads.csv");
    let rows = square::oracle::catalogue_rows().unwrap();
    let covered = compare(
        &table,
        &rows,
        &Comparison {
            selects: &is_square,
            key_columns: &["item", "designation"],
            not_compared: &[
                (
                    "grade",
                    "the collection's evidence for the size (which sources list it), not a property of the thread",
                ),
                (
                    "evidence",
                    "the collection's evidence for the size, free text",
                ),
                (
                    "publishers",
                    "the collection's sources, not a property of the thread",
                ),
            ],
            in_order: true,
        },
    );
    assert_eq!(
        covered,
        Covered {
            rows: 22,
            cells: 22 * 26
        }
    );
}

/// Every row is graded C on one encyclopedia table. (Not generated; pinned.)
#[test]
fn catalogue_square_rows_rest_on_one_table() {
    let table = read_csv("catalogue/threads.csv");
    let rows: Vec<&Vec<String>> = table
        .records
        .iter()
        .filter(|r| is_square(&table, r))
        .collect();
    assert_eq!(rows.len(), 22);
    assert!(rows.iter().all(|r| table.cell(r, "grade") == "C"));
    assert!(
        rows.iter()
            .all(|r| table.cell(r, "evidence") == "one publisher")
    );
    assert!(
        rows.iter()
            .all(|r| table.cell(r, "publishers") == "en.wikipedia.org")
    );
}

/// The catalogue's columns other than the three tap drill columns: every other family's output.
const OTHER_COLUMNS: [&str; 26] = [
    "group",
    "item",
    "designation",
    "nominal",
    "major_diameter_mm",
    "pitch_mm",
    "tpi",
    "pitch_diameter_mm",
    "minor_diameter_internal_mm",
    "root_diameter_external_mm",
    "minor_diameter_mm",
    "major_diameter_internal_mm",
    "thread_depth_mm",
    "crest_clearance_mm",
    "root_radius_external_min_mm",
    "root_radius_external_max_mm",
    "pitch_diameter_at_small_end_E0_mm",
    "effective_thread_length_L2_mm",
    "thread_height_mm",
    "dimensions_from",
    "grade",
    "evidence",
    "class_limits_in",
    "publishers",
    "source_family",
    "series",
];

fn others_not_compared() -> Vec<(&'static str, &'static str)> {
    OTHER_COLUMNS
        .iter()
        .map(|c| {
            (
                *c,
                "the thread's own family generates and compares this column",
            )
        })
        .collect()
}

/// Whether the row's drill is a publisher's figure the collection holds and the library does not give: it says
/// `collected`, and its item is not one whose drill a family's rule gives (Pg, which the database labels
/// `collected` too).
fn collected(t: &Table, r: &[String]) -> bool {
    t.cell(r, "tap_drill_from") == tap_drills::oracle::FROM_COLLECTED
        && !tap_drills::oracle::ITEMS_WITH_A_RULE_DRILL.contains(&t.cell(r, "item"))
}

/// The three tap drill columns of every catalogue row whose drill is not a collected publisher's figure, pinned:
/// 1844 rows. They are the 1329 rows of the families written first (the ISO 2306 drill on the metric and G rows
/// exactly, `ISO 2306:1972` beside it, the drill files that list the thread, and empty cells elsewhere), and the
/// 515 rows of the buttress, hose (NPSH), knuckle, Pg and square families: on the 505 rows of buttress, NPSH,
/// knuckle and square the collection holds no drill and neither drill file lists the thread, so all three cells
/// are empty; on the 10 Pg rows the drill is the Pg rule's (d1 rounded half up to 0.1 mm, `rule_noformula.t_pg_sizes`)
/// and `tap_drill_from` is the database's label `collected`.
#[test]
fn catalogue_tap_drill_columns() {
    let table = read_csv("catalogue/threads.csv");
    let rows = tap_drills::oracle::catalogue_rows().unwrap();
    let not_compared = others_not_compared();
    let ours: Vec<Row> = {
        let keys: std::collections::HashSet<String> = table
            .records
            .iter()
            .filter(|r| !collected(&table, r))
            .map(|r| format!("{}|{}", table.cell(r, "item"), table.cell(r, "designation")))
            .collect();
        rows.iter()
            .filter(|r| keys.contains(&r.key))
            .cloned()
            .collect()
    };
    let covered = compare(
        &table,
        &ours,
        &Comparison {
            selects: &|t, r| !collected(t, r),
            key_columns: &["item", "designation"],
            not_compared: &not_compared,
            in_order: true,
        },
    );
    assert_eq!(
        covered,
        Covered {
            rows: 1844,
            cells: 1844 * 3
        }
    );
}

/// The rows whose drill the collection holds (`tap_drill_from` is `collected`): a publisher's figure copied
/// unchanged by `build_catalogue.py` ("a figure collected from a publisher's chart, not checked against either
/// table"), not a rule and not a standard's value, so the drill and its `collected` are not compared. The library
/// gives no drill for any of them (so it would not have put one there), and `tap_drills_in` is compared. Pinned:
/// 332 rows, all of the families written first; none of the buttress, hose, knuckle, Pg or square rows is one.
#[test]
fn catalogue_collected_rows() {
    let table = read_csv("catalogue/threads.csv");
    let rows = tap_drills::oracle::catalogue_rows().unwrap();
    let keys: std::collections::HashSet<String> = table
        .records
        .iter()
        .filter(|r| collected(&table, r))
        .map(|r| format!("{}|{}", table.cell(r, "item"), table.cell(r, "designation")))
        .collect();
    let mut ours: Vec<Row> = Vec::new();
    for r in rows.iter().filter(|r| keys.contains(&r.key)) {
        assert_eq!(r.get("tap_drill_mm"), Some(&Cell::Empty), "{}", r.key);
        let mut x = Row::new(r.key.clone());
        x.push("tap_drills_in", r.get("tap_drills_in").unwrap().clone());
        ours.push(x);
    }
    let mut not_compared = others_not_compared();
    not_compared.push((
        "tap_drill_mm",
        "a publisher's figure the collection holds, copied unchanged: not a rule and not a standard's value",
    ));
    not_compared.push((
        "tap_drill_from",
        "says `collected`: it follows the collected figure",
    ));
    let covered = compare(
        &table,
        &ours,
        &Comparison {
            selects: &|t, r| collected(t, r),
            key_columns: &["item", "designation"],
            not_compared: &not_compared,
            in_order: true,
        },
    );
    assert_eq!(
        covered,
        Covered {
            rows: 332,
            cells: 332
        }
    );
}

/// No catalogue row is left out: every one is compared (1844) or has its collected drill named (332), 2176 in all.
/// The 515 rows of the buttress, hose, knuckle, Pg and square families, which the tap drill columns were once not
/// generated for, are all among the compared ones: none names a tap drill file, and the only drills among them
/// are Pg's 10, which the database labels `collected` and the Pg rule gives. The library generates a row for every
/// row of the catalogue, and no more.
#[test]
fn catalogue_rows_none_left_out() {
    let table = read_csv("catalogue/threads.csv");
    let compared = table
        .records
        .iter()
        .filter(|r| !collected(&table, r))
        .count();
    let named = table
        .records
        .iter()
        .filter(|r| collected(&table, r))
        .count();
    assert_eq!(
        (compared, named, table.records.len() - compared - named),
        (1844, 332, 0)
    );
    assert_eq!(table.records.len(), 1844 + 332);
    let late: Vec<&Vec<String>> = table
        .records
        .iter()
        .filter(|r| {
            [
                "NPSH",
                "Pg",
                "Square",
                "Buttress, metric (DIN 513)",
                "Buttress, inch (ANSI B1.9)",
                "Knuckle (Rd, DIN 405)",
            ]
            .contains(&table.cell(r, "item"))
        })
        .collect();
    assert_eq!(late.len(), 515);
    assert!(
        late.iter()
            .all(|r| table.cell(r, "tap_drills_in").is_empty())
    );
    assert_eq!(
        late.iter()
            .filter(|r| table.cell(r, "tap_drill_from") == tap_drills::oracle::FROM_COLLECTED)
            .count(),
        10
    );
    assert!(late.iter().all(|r| !collected(&table, r)));
    assert_eq!(
        tap_drills::oracle::catalogue_rows().unwrap().len(),
        table.records.len()
    );
}
