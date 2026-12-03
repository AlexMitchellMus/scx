// Written for solidcorex. Apache-2.0.
//! The UNJ family's rows of the database's file `all/limits-unj.csv`, for the oracle tests.
//! (The UNJ rows of `catalogue/threads.csv` come with the catalogue, row `LP2-A6`.)
//!
//! Compiled for the tests only: what is here exists only because of how the database wrote its
//! files (which rows it collected before it read the specification, the spelling and series id
//! of a row). A program that uses the library has no need of it.

use super::{ClassLimits, Series, Thread, tpi_text};
use crate::error::{Quantity, ThreadError};
use crate::num::mm_as_written;
use crate::oracle::{Cell, Row};
use crate::types::{Inches, Provenance};
use crate::unified::Spelling;
use crate::unified::oracle::{self as unified_oracle, inch_cell, push_limit_columns};

/// The database's family id of every UNJ row.
pub const FAMILY_ID: &str = "controlled_root";

/// The database's id of a series (`mil_unj.SERIES_ID`): `unjc`, `unjf`, `unjef`, `unj_8`,
/// `unj_12`, `unj_16`.
pub const fn series_id(series: Series) -> &'static str {
    match series {
        Series::Unjc => "unjc",
        Series::Unjf => "unjf",
        Series::Unjef => "unjef",
        Series::Unj8 => "unj_8",
        Series::Unj12 => "unj_12",
        Series::Unj16 => "unj_16",
    }
}

/// Whether the collection held the thread before the specification was read (the rows with
/// sources 1 and 2 of `threads-master.json` that `mil_unj.py` found in their own series): every
/// UNJC fractional size up to 1 in and every UNJF fractional size. These rows stand first in
/// their series. The eight threads the collection had filed under "UNJ other sizes" (13/16-16
/// and seven 12-thread sizes) are added rows: `mil_unj.py` moves them into the series of the
/// table that prints them as it adds every other row of the tables.
pub fn collected(t: Thread) -> bool {
    let fractional = t.size.number_size().is_none();
    match t.series {
        Series::Unjc => fractional && t.size.ten_thousandths() <= 10_000,
        Series::Unjf => fractional,
        _ => false,
    }
}

/// The nominal size as the database writes it: `1/4`, `1-1/16`, `#1`, `2`.
pub fn nominal(t: Thread) -> String {
    t.size.label(Spelling::Hyphenated)
}

/// The designation as the database writes it: the size as a fraction spelled with a hyphen or a
/// number size, the threads per inch as `%g` writes them, the symbol (`1/4-20 UNJC`,
/// `1-1/8-7 UNJC`, `2-4.5 UNJC`, `#1-64 UNJC`, `1-1/16-8 UNJ`).
pub fn designation(t: Thread) -> String {
    format!("{}-{} {}", nominal(t), tpi_text(t.tpi), t.series.symbol())
}

/// The text of the column `length_of_engagement_basis` (the unified series' own).
pub fn engagement_basis(l: &ClassLimits) -> Option<String> {
    unified_oracle::engagement_basis(l.engagement)
}

/// The threads of `all/limits-unj.csv`, in its order: the series as `threads-master.json` lists
/// them, in each the collected rows before the ones added from the specification, each part in
/// ascending size.
pub fn limits_file_threads() -> Vec<Thread> {
    let mut out = Vec::new();
    for series in Series::ALL {
        let mut threads: Vec<Thread> = series.threads();
        threads.sort_by_key(|t| (!collected(*t), t.size, t.tpi));
        out.extend(threads);
    }
    out
}

/// The column `limits_from` as the database writes it: the library's own provenance.
pub fn limits_from(l: &ClassLimits) -> Provenance {
    l.provenance
}

/// The rows of `all/limits-unj.csv`, one per thread and class, as `build_limits.unj_rows`
/// writes them. Key: `series|designation|class`. The column `note` is free text and is given as
/// [`Cell::Present`]: a row has a note exactly when a cell of its class is kept as printed or a
/// misprint in it is not followed.
pub fn limits_file_rows() -> Result<Vec<Row>, ThreadError> {
    let mm = |v: Option<Inches>| -> Result<Cell, ThreadError> {
        let v = v
            .map(|x| {
                mm_as_written(x.inches()).ok_or(ThreadError::Arithmetic {
                    what: Quantity::RootRadius,
                })
            })
            .transpose()?;
        Ok(Cell::number(v))
    };
    let mut rows = Vec::new();
    for t in limits_file_threads() {
        let designation = designation(t);
        let sid = series_id(t.series);
        for class in t.classes() {
            let l = t.limits(class)?;
            let mut r = Row::new(format!("{sid}|{designation}|{}", class.name()));
            r.push("family_id", Cell::text(FAMILY_ID));
            r.push("series", Cell::text(sid));
            r.push("designation", Cell::text(designation.clone()));
            r.push("class", Cell::text(class.name()));
            r.push("side", Cell::text(l.side.as_csv()));
            r.push("allowance_in", inch_cell(l.allowance));
            push_limit_columns(&mut r, &l.limits)?;
            let basis = engagement_basis(&l).ok_or(ThreadError::Arithmetic {
                what: Quantity::LengthOfEngagement,
            })?;
            r.push("length_of_engagement_basis", Cell::Text(basis));
            r.push("root_radius_min_in", inch_cell(l.root_radius_min));
            r.push("root_radius_max_in", inch_cell(l.root_radius_max));
            r.push("root_radius_min_mm", mm(l.root_radius_min)?);
            r.push("root_radius_max_mm", mm(l.root_radius_max)?);
            r.push("limits_from", Cell::Provenance(limits_from(&l)));
            r.push(
                "note",
                Cell::Present(
                    !l.kept_as_printed.is_empty() || !l.misprints_not_followed.is_empty(),
                ),
            );
            rows.push(r);
        }
    }
    Ok(rows)
}
