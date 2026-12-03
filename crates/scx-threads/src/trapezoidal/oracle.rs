// Written for solidcorex. Apache-2.0.
//! The trapezoidal family's rows of the database's file `all/limits-trapezoidal.csv`, for the oracle tests. (The Tr
//! rows of `catalogue/threads.csv` come with the catalogue, row `LP2-A6`.)
//!
//! Compiled for the tests only: what is here exists only because of how the database wrote its file (in what order it
//! lists the threads, its ids, its note). A program that uses the library has no need of it.

use super::{Class, ClassLimits, Pitch, Series, Source, Thread};
use crate::error::{Sought, ThreadError};
use crate::oracle::{Cell, Row};
use crate::types::Side;

/// The database's family id.
pub const FAMILY_ID: &str = "trapezoidal";

/// The database's series id (column `series`) for the one series.
pub const fn series_id(series: Series) -> &'static str {
    match series {
        Series::Tr => "all_pitches",
    }
}

/// The two threads of the plan the collection lacked, which the database added from ISO 2902's sample. They stand
/// after the collected rows. (mm, µm)
pub const PLAN_SIZES_ADDED: [(u16, u32); 2] = [(16, 4000), (160, 6000)];

fn added_threads() -> crate::Result<Vec<Thread>> {
    PLAN_SIZES_ADDED
        .iter()
        .map(|&(d, um)| {
            Pitch::from_um(um)
                .and_then(|pitch| Thread::new(d, pitch))
                .ok_or(ThreadError::NotFound {
                    what: Sought::TrapezoidalPlanThread,
                })
        })
        .collect()
}

/// The threads of `all/limits-trapezoidal.csv`, in its order: the threads of ISO 2902's plan, which are the
/// trapezoidal sizes of the collection that are not rejected. First the collected rows (the plan without
/// [`PLAN_SIZES_ADDED`]) by ascending diameter and pitch, then [`PLAN_SIZES_ADDED`].
pub fn limits_file_threads() -> crate::Result<Vec<Thread>> {
    let added = added_threads()?;
    let mut threads: Vec<Thread> = Series::Tr
        .threads()
        .into_iter()
        .filter(|t| !added.contains(t))
        .collect();
    threads.sort();
    threads.extend(added);
    Ok(threads)
}

/// The note the database writes on a row: a nut row whose TD2 is ISO 965-1's value rather than the chart's. The one
/// cell that gives it ([`super::TOLERANCE_CELLS`], 180 to 355 mm, P 4) holds no thread of the plan, so no row of the
/// file has a note.
pub fn has_note(l: &ClassLimits) -> bool {
    l.side == Side::Internal && l.pitch_tolerance_from == Source::Iso965InsteadOfChart
}

/// The rows of `all/limits-trapezoidal.csv`, one per thread and class: every class of [`Class::ALL`] whose range
/// holds the diameter and whose tolerances a free page gives. Key: `series|designation|class`. The column `note` is
/// free text and is given as [`Cell::Present`].
pub fn limits_file_rows() -> crate::Result<Vec<Row>> {
    let mut rows = Vec::new();
    for t in limits_file_threads()? {
        let designation = t.designation();
        for class in Class::ALL {
            let (low, high) = class.diameters();
            if t.diameter_mm() < low || t.diameter_mm() > high {
                continue;
            }
            let l = match t.limits(class) {
                Ok(l) => l,
                Err(ThreadError::NotFound { .. }) => continue,
                Err(e) => return Err(e),
            };
            let mut r = Row::new(format!(
                "{}|{}|{}",
                series_id(Series::Tr),
                designation,
                class.name()
            ));
            r.push("family_id", Cell::text(FAMILY_ID));
            r.push("series", Cell::text(series_id(Series::Tr)));
            r.push("designation", Cell::text(designation.clone()));
            r.push("class", Cell::text(class.name()));
            r.push("side", Cell::text(l.side.as_csv()));
            for (name, v) in l.limits.named() {
                r.push(mm_column(name), Cell::number(v.map(scx_num::Length::mm)));
            }
            r.push("tolerances_from", Cell::Provenance(l.provenance));
            r.push("note", Cell::Present(has_note(&l)));
            rows.push(r);
        }
    }
    Ok(rows)
}

fn mm_column(name: &str) -> &'static str {
    match name {
        "major_max" => "major_max_mm",
        "major_min" => "major_min_mm",
        "pitch_max" => "pitch_max_mm",
        "pitch_min" => "pitch_min_mm",
        "minor_max" => "minor_max_mm",
        _ => "minor_min_mm",
    }
}
