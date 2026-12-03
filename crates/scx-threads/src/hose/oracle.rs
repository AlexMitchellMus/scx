// Written for solidcorex. Apache-2.0.
//! What exists only to reproduce the database's file `all/limits-hose.csv`: its rows, the database's spellings of
//! the designations, its ids, its words for the hose sizes, and which threads it lists. (The NPSH rows of
//! `catalogue/threads.csv` come with the catalogue, row `LP2-A6`.)

use scx_num::units::Length;

use super::{Class, HoseSize, Series, Service, TABLE_X2, TableRow, Thread};
use crate::oracle::{Cell, Row};
use crate::pipe::Spelling;
use crate::types::Inches;

/// The database's `family_id` of every hose thread.
pub const FAMILY_ID: &str = "hose";

/// The note of every row of `all/limits-hose.csv`.
pub const NOTE: &str =
    "the first figure of the designation is the hose size, not a diameter of the thread";

/// The database lists the garden hose thread once, under its largest hose size, 3/4 in (`.75-11.5NH`), and the
/// booster thread under both of its sizes (`.75-8NST`, `1-8NST`): which hose sizes of a row the database has.
pub fn database_hose_sizes(row: &TableRow) -> &'static [u32] {
    match row.service {
        Service::GardenHose => &[12],
        _ => row.hose_sizes,
    }
}

/// The database's `series` id of a thread: `garden_hose_nh`, `nh_nst_fire_hose`, `npsh_straight_hose`,
/// `other_nh` (the Navy's special thread).
pub fn series_id(t: Thread) -> &'static str {
    match (t.series(), t.service()) {
        (Series::Npsh, _) => "npsh_straight_hose",
        (Series::NhSpecial, _) => "other_nh",
        (Series::Nh, Service::GardenHose) => "garden_hose_nh",
        (Series::Nh, _) => "nh_nst_fire_hose",
    }
}

/// A number of sixteenths as the database writes a nominal size: a decimal without a leading zero (`.5`, `.75`,
/// `1`, `1.25`, `4.5`).
pub fn decimal_nominal(size: HoseSize) -> String {
    let n = size.in_sixteenths();
    let (whole, rest) = (n / 16, n % 16);
    let w = if whole == 0 {
        String::new()
    } else {
        whole.to_string()
    };
    if rest == 0 {
        return w;
    }
    // rest/16 = rest * 625 ten-thousandths, four digits with the trailing zeros dropped.
    let digits = format!("{:04}", rest * 625);
    format!("{w}.{}", digits.trim_end_matches('0'))
}

/// The database's designation, which follows its collection: the hose size and the threads per inch as decimals
/// and the symbol without a space (`.75-11.5NH`, `1.25-11.5NPSH`), the booster thread spelled `NST` (`.75-8NST`),
/// the Navy's thread `4-6NH (SPL)`.
pub fn designation(t: Thread) -> String {
    let halves = t.tpi_halves();
    let tpi = if halves % 2 == 1 {
        format!("{}.5", halves / 2)
    } else {
        (halves / 2).to_string()
    };
    let symbol = match (t.series(), t.service()) {
        (Series::Npsh, _) => "NPSH",
        (Series::NhSpecial, _) => "NH (SPL)",
        (Series::Nh, Service::ChemicalEngineAndBoosterHose) => "NST",
        (Series::Nh, _) => "NH",
    };
    format!("{}-{tpi}{symbol}", decimal_nominal(t.hose_size()))
}

/// The database's column `hose_sizes`: the sizes of the row as the handbook writes them, and for an NH row the
/// service in brackets (`1/2, 5/8, 3/4 (garden hose)`, `4 (fire hose, the Navy's special thread)`, `1 1/4`).
pub fn hose_sizes_text(row: &TableRow) -> String {
    let sizes: Vec<String> = row
        .hose_sizes
        .iter()
        .filter_map(|&s| HoseSize::sixteenths(s))
        .map(|s| s.label(Spelling::Spaced))
        .collect();
    let sizes = sizes.join(", ");
    match (row.series, row.service) {
        (Series::Npsh, _) => sizes,
        (Series::NhSpecial, _) => format!("{sizes} (fire hose, the Navy's special thread)"),
        (_, s) => format!("{sizes} ({})", s.words()),
    }
}

/// The threads the database lists in `all/limits-hose.csv`, in its order (the order of table X.2), each with its
/// row of the table.
pub fn database_threads() -> Vec<(Thread, &'static TableRow)> {
    let mut out = Vec::new();
    for row in &TABLE_X2 {
        for &s in database_hose_sizes(row) {
            if let Some(t) =
                HoseSize::sixteenths(s).and_then(|h| Thread::new(row.series, h, row.tpi_halves))
            {
                out.push((t, row));
            }
        }
    }
    out
}

/// Every row of `all/limits-hose.csv`: for each thread the nipple (external) and then the coupling (internal). The
/// inch columns are the limits; the millimetre columns are the inch values as the database writes them
/// (`round(v * 25.4, 4)`). Key: designation, side.
pub fn limits_file_rows() -> crate::Result<Vec<Row>> {
    let mut out = Vec::new();
    for (t, row) in database_threads() {
        let des = designation(t);
        for class in Class::ALL {
            let l = t.limits(class)?;
            let side = l.side().as_csv();
            let mut r = Row::new(format!("{des}|{side}"));
            r.push("family_id", Cell::text(FAMILY_ID));
            r.push("series", Cell::text(series_id(t)));
            r.push("designation", Cell::text(des.clone()));
            r.push("class", Cell::Empty);
            r.push("side", Cell::text(side));
            r.push(
                "allowance_in",
                if class == Class::Nipple {
                    Cell::Number(l.allowance.inches())
                } else {
                    Cell::Empty
                },
            );
            for (stem, v) in l.limits.named() {
                r.push(column_in(stem), Cell::number(v.map(Inches::inches)));
            }
            for (stem, v) in l.limits.to_mm_as_written()?.named() {
                r.push(column_mm(stem), Cell::number(v.map(Length::mm)));
            }
            r.push("length_of_engagement_basis", Cell::Empty);
            r.push("hose_sizes", Cell::text(hose_sizes_text(row)));
            r.push("note", Cell::text(NOTE));
            out.push(r);
        }
    }
    Ok(out)
}

fn column_in(stem: &str) -> &'static str {
    match stem {
        "major_max" => "major_max_in",
        "major_min" => "major_min_in",
        "pitch_max" => "pitch_max_in",
        "pitch_min" => "pitch_min_in",
        "minor_max" => "minor_max_in",
        _ => "minor_min_in",
    }
}

fn column_mm(stem: &str) -> &'static str {
    match stem {
        "major_max" => "major_max_mm",
        "major_min" => "major_min_mm",
        "pitch_max" => "pitch_max_mm",
        "pitch_min" => "pitch_min_mm",
        "minor_max" => "minor_max_mm",
        _ => "minor_min_mm",
    }
}
