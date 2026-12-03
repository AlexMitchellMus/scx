// Written for solidcorex. Apache-2.0.
//! The STI family's rows of the database's file `all/limits-sti.csv`, for the oracle tests.
//! (The STI rows of `catalogue/threads.csv` come with the catalogue, row `LP2-A6`.)
//!
//! Compiled for the tests only: what is here exists only because of how the database wrote its
//! files (its series ids and its order). A program that uses the library has no need of it.

use super::{Series, Thread, all_threads};
use crate::error::ThreadError;
use crate::oracle::{Cell, Row};
use crate::unified::oracle::push_limit_columns;

/// The database's family id (`thread_inserts`).
pub const FAMILY_ID: &str = "thread_inserts";

/// The database's series id (column `series`).
pub const fn series_id(series: Series) -> &'static str {
    match series {
        Series::InchCoarse => "sti_unified_coarse",
        Series::InchFine => "sti_unified_fine",
        Series::InchOther => "sti_unified_other",
        Series::MetricCoarse => "sti_metric_coarse",
        Series::MetricFine => "sti_metric_fine",
    }
}

/// The threads of `all/limits-sti.csv`, in its order: the sheet's columns (`mil_sti.TABLE_IV`),
/// which stand by nominal size and then threads per inch, across the three inch series.
pub fn limits_file_threads() -> Vec<Thread> {
    let mut out: Vec<Thread> = all_threads()
        .into_iter()
        .filter(|t| t.series.is_inch())
        .collect();
    out.sort_by_key(|t| t.size);
    out
}

/// The rows of `all/limits-sti.csv`, one per thread and class, as `build_limits.sti_rows`
/// writes them. Key: `designation|class`. The file has no allowance and no length of
/// engagement for these holes: both columns are empty.
pub fn limits_file_rows() -> Result<Vec<Row>, ThreadError> {
    let mut rows = Vec::new();
    for t in limits_file_threads() {
        let designation = t.designation();
        for class in t.classes() {
            let l = t.limits(class)?;
            let mut r = Row::new(format!("{designation}|{}", class.name()));
            r.push("family_id", Cell::text(FAMILY_ID));
            r.push("series", Cell::text(series_id(t.series)));
            r.push("designation", Cell::text(designation.clone()));
            r.push("class", Cell::text(class.name()));
            r.push("side", Cell::text(l.side.as_csv()));
            r.push("allowance_in", Cell::Empty);
            push_limit_columns(&mut r, &l.limits)?;
            r.push("length_of_engagement_basis", Cell::Empty);
            rows.push(r);
        }
    }
    Ok(rows)
}
