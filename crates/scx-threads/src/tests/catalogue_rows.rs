// Written for solidcorex. Apache-2.0.
//! The families' rows of `catalogue/threads.csv`: each family's test-only `catalogue_rows`, compared with the
//! file's rows of its items, cell by cell, on the columns the family gives. (The whole file, every row and every
//! column, chained in order, is the catalogue test's.)

use super::common::{Comparison, Covered, compare, read_csv};
use crate::oracle::Row;

/// The columns a family's rows do not give to this comparison: the tap drill columns (the tap drill family gives
/// them for every row), the evidence columns (the collection's) and whatever the family leaves empty.
const NOT_HERE: [&str; 6] = [
    "tap_drill_mm",
    "tap_drill_from",
    "tap_drills_in",
    "grade",
    "evidence",
    "publishers",
];

/// Compares `rows` with the records of the file whose item is one of `items`, on the columns the rows have; every
/// other column is named as not compared. Gives what was covered.
fn against_file(items: &[&str], rows: &[Row]) -> Covered {
    let table = read_csv("catalogue/threads.csv");
    let produced: Vec<Row> = rows
        .iter()
        .map(|r| Row {
            key: r.key.clone(),
            cells: r
                .cells
                .iter()
                .filter(|(c, _)| !NOT_HERE.contains(c))
                .cloned()
                .collect(),
        })
        .collect();
    let given: Vec<&str> = produced
        .first()
        .map_or_else(Vec::new, |r| r.cells.iter().map(|(c, _)| *c).collect());
    let names: Vec<(&str, &str)> = table
        .header
        .iter()
        .filter(|h| !given.contains(&h.as_str()))
        .map(|h| (h.as_str(), "not given by the family's catalogue rows"))
        .collect();
    compare(
        &table,
        &produced,
        &Comparison {
            selects: &|t, r| items.contains(&t.cell(r, "item")),
            key_columns: &["item", "designation"],
            not_compared: &names,
            in_order: true,
        },
    )
}

#[test]
fn acme_rows() {
    let rows = crate::acme::oracle::catalogue_rows().unwrap();
    assert_eq!(against_file(&["Acme", "Stub Acme"], &rows).rows, rows.len());
}

#[test]
fn buttress_rows() {
    let rows = crate::buttress::oracle::catalogue_rows().unwrap();
    let items = ["Buttress, metric (DIN 513)", "Buttress, inch (ANSI B1.9)"];
    assert_eq!(against_file(&items, &rows).rows, rows.len());
}

#[test]
fn hose_rows() {
    let rows = crate::hose::oracle::catalogue_rows().unwrap();
    assert_eq!(against_file(&["NPSH"], &rows).rows, rows.len());
}

#[test]
fn knuckle_rows() {
    let rows = crate::knuckle::oracle::catalogue_rows().unwrap();
    assert_eq!(against_file(&["Knuckle (Rd, DIN 405)"], &rows).rows, 62);
}

#[test]
fn metric_rows() {
    let rows = crate::metric::oracle::catalogue_rows().unwrap();
    let items = ["ISO metric coarse (M)", "ISO metric fine (M)", "MJ"];
    assert_eq!(against_file(&items, &rows).rows, rows.len());
}

#[test]
fn pipe_rows() {
    let rows = crate::pipe::oracle::catalogue_rows().unwrap();
    let items = [
        "NPT",
        "NPTF",
        "NPSM",
        "NPSL",
        "BSPP (G)",
        "BSPT (R, Rp, Rc)",
    ];
    assert_eq!(against_file(&items, &rows).rows, rows.len());
}

#[test]
fn sti_rows() {
    let rows = crate::sti::oracle::catalogue_rows().unwrap();
    assert_eq!(
        against_file(&["STI, inch", "STI, metric"], &rows).rows,
        rows.len()
    );
}

#[test]
fn trapezoidal_rows() {
    let rows = crate::trapezoidal::oracle::catalogue_rows().unwrap();
    assert_eq!(against_file(&["Trapezoidal (Tr)"], &rows).rows, rows.len());
}

#[test]
fn unified_rows() {
    let rows = crate::unified::oracle::catalogue_rows().unwrap();
    let items = [
        "UNC",
        "UNF",
        "UNEF",
        "UN constant pitch",
        "UNS special sizes",
    ];
    assert_eq!(against_file(&items, &rows).rows, rows.len());
}

#[test]
fn unj_rows() {
    let rows = crate::unj::oracle::catalogue_rows().unwrap();
    assert_eq!(against_file(&["UNJ"], &rows).rows, rows.len());
}

#[test]
fn whitworth_rows() {
    let rows = crate::whitworth::oracle::catalogue_rows().unwrap();
    let items = ["Whitworth BSW", "Whitworth BSF", "BA"];
    assert_eq!(against_file(&items, &rows).rows, rows.len());
}
