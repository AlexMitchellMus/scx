// Written for solidcorex. Apache-2.0.
//! The knuckle family's rows of the database's file `all/threads-all.csv`: the 64 sizes of the chart with the
//! dimensions the database gives them, for the oracle tests.
//!
//! Compiled for the tests only: what is here exists only because of how the database wrote its files (the precision
//! the collection stored the pitch with, its ids). A program that uses the library has no need of it.

use super::{
    HELD_OUT_OF_THE_CATALOGUE, MAJOR_INTERNAL_FACTOR, MINOR_INTERNAL_FACTOR, PITCH_DIAMETER_FACTOR,
    ROOT_DIAMETER_FACTOR, Series, Thread, all_threads, in_catalogue,
};
use crate::error::{Quantity, ThreadError};
use crate::num::py_round;
use crate::oracle::{Cell, Row, catalogue_row};

/// The database's family id.
pub const FAMILY_ID: &str = "round_edison";

/// The database's series id (column `series`).
pub const fn series_id(series: Series) -> &'static str {
    match series {
        Series::One => "din405_series_1",
        Series::Two => "din405_series_2",
    }
}

/// The number of decimals the collection stored the pitch with: `round(25.4 / n, 4)` (2.54, 3.175, 4.2333, 6.35).
/// The database computes the diameters from this stored pitch, not from 25.4 / n, so Rd 40's pitch diameter is
/// 37.8834, not 37.8833.
pub const STORED_PITCH_PLACES: u32 = 4;

/// The dimensions the database gives a knuckle thread, millimetres, exactly as it writes them (each
/// `round(value, 4)`).
#[derive(Clone, Copy, Debug, PartialEq)]
#[allow(clippy::struct_field_names)] // each field is named after the database's column
pub struct CatalogueDimensions {
    /// `major_diameter_mm`: `round(d, 4)`.
    pub major_diameter_mm: f64,
    /// `pitch_mm`: `round(p, 5)` of the stored pitch.
    pub pitch_mm: f64,
    /// `pitch_diameter_mm`: `round(d - 0.5 * p, 4)`.
    pub pitch_diameter_mm: f64,
    /// `root_diameter_external_mm`: `round(d - p, 4)`.
    pub root_diameter_external_mm: f64,
    /// `minor_diameter_internal_mm`: `round(d - 0.9 * p, 4)`.
    pub minor_diameter_internal_mm: f64,
    /// `major_diameter_internal_mm`: `round(d + 0.1 * p, 4)`.
    pub major_diameter_internal_mm: f64,
}

/// The database's dimensions of a thread, in the script's float steps: d the float of the collection, p the stored
/// pitch ([`STORED_PITCH_PLACES`]).
pub fn catalogue_dimensions(t: Thread) -> crate::Result<CatalogueDimensions> {
    let fail = || ThreadError::Arithmetic {
        what: Quantity::CatalogueDimension,
    };
    let d = f64::from(t.diameter_mm());
    let p = py_round(25.4 / f64::from(t.tpi()), STORED_PITCH_PLACES).ok_or_else(fail)?;
    let r4 = |x: f64| py_round(x, 4).ok_or_else(fail);
    Ok(CatalogueDimensions {
        major_diameter_mm: r4(d)?,
        pitch_mm: py_round(p, 5).ok_or_else(fail)?,
        pitch_diameter_mm: r4(d - PITCH_DIAMETER_FACTOR * p)?,
        root_diameter_external_mm: r4(d - ROOT_DIAMETER_FACTOR * p)?,
        minor_diameter_internal_mm: r4(d - MINOR_INTERNAL_FACTOR * p)?,
        major_diameter_internal_mm: r4(d + MAJOR_INTERNAL_FACTOR * p)?,
    })
}

/// The columns of `all/threads-all.csv` the knuckle rows leave empty.
const EMPTY_COLUMNS: [&str; 9] = [
    "minor_diameter_mm",
    "tap_drill_mm",
    "thread_depth_mm",
    "root_radius_external_min_mm",
    "root_radius_external_max_mm",
    "pitch_diameter_at_small_end_E0_mm",
    "effective_thread_length_L2_mm",
    "thread_height_mm",
    "crest_clearance_mm",
];

/// The knuckle rows of `all/threads-all.csv`, one per thread of the chart, in the file's order (series 1 by
/// ascending diameter, then series 2). Key: `designation`. The column `extra` (the collection's notes, a JSON text)
/// is given as [`Cell::Present`]; the column `pitch_diameter_check` says whether a publisher's table agrees with the
/// formula, and for the two sizes held out of the catalogue what it printed ([`HELD_OUT_OF_THE_CATALOGUE`]).
pub fn chart_rows() -> crate::Result<Vec<Row>> {
    let mut threads = all_threads();
    threads.sort_by_key(|t| (t.series(), t.diameter_mm()));
    let mut rows = Vec::new();
    for t in threads {
        let c = catalogue_dimensions(t)?;
        let designation = t.designation();
        let mut r = Row::new(designation.clone());
        r.push("family_id", Cell::text(FAMILY_ID));
        r.push(
            "family",
            Cell::text("Round (knuckle) threads and Edison lamp threads"),
        );
        r.push("series", Cell::text(series_id(t.series())));
        r.push("designation", Cell::text(designation));
        r.push(
            "nominal",
            Cell::text(format!("{} x 1/{}", t.diameter_mm(), t.tpi())),
        );
        r.push("major_diameter_mm", Cell::Number(c.major_diameter_mm));
        r.push("pitch_mm", Cell::Number(c.pitch_mm));
        r.push("tpi", Cell::Number(f64::from(t.tpi())));
        r.push("starts", Cell::Number(1.0));
        r.push("pitch_diameter_mm", Cell::Number(c.pitch_diameter_mm));
        r.push("dimensions_from", Cell::text("formula"));
        let check = match HELD_OUT_OF_THE_CATALOGUE
            .iter()
            .find(|&&(d, _)| d == t.diameter_mm())
        {
            Some((_, printed)) => format!("a publisher's table says {printed}"),
            None => "a publisher's table agrees".to_string(),
        };
        r.push("pitch_diameter_check", Cell::text(check));
        r.push(
            "status_in_collection",
            Cell::text("collected; the family was spot-checked"),
        );
        r.push("publishers", Cell::text("ring-plug-thread-gages.com"));
        r.push("extra", Cell::Present(true));
        r.push(
            "minor_diameter_internal_mm",
            Cell::Number(c.minor_diameter_internal_mm),
        );
        r.push(
            "root_diameter_external_mm",
            Cell::Number(c.root_diameter_external_mm),
        );
        r.push(
            "major_diameter_internal_mm",
            Cell::Number(c.major_diameter_internal_mm),
        );
        for column in EMPTY_COLUMNS {
            r.push(column, Cell::Empty);
        }
        rows.push(r);
    }
    Ok(rows)
}

/// The catalogue's group for the knuckle threads.
pub const CATALOGUE_GROUP: &str = "4. Speciality and legacy threads";
/// The catalogue's item for the knuckle threads.
pub const CATALOGUE_ITEM: &str = "Knuckle (Rd, DIN 405)";

/// The knuckle rows of `catalogue/threads.csv`, in its order (by ascending diameter): every thread of both series
/// but [`HELD_OUT_OF_THE_CATALOGUE`]. Key: `item|designation`.
pub fn catalogue_rows() -> crate::Result<Vec<Row>> {
    let mut rows = Vec::new();
    for t in all_threads().into_iter().filter(|&t| in_catalogue(t)) {
        let c = catalogue_dimensions(t)?;
        let designation = t.designation();
        rows.push(catalogue_row(
            format!("{CATALOGUE_ITEM}|{designation}"),
            vec![
                ("group", Cell::text(CATALOGUE_GROUP)),
                ("item", Cell::text(CATALOGUE_ITEM)),
                ("designation", Cell::text(designation)),
                (
                    "nominal",
                    Cell::text(format!("{} x 1/{}", t.diameter_mm(), t.tpi())),
                ),
                ("major_diameter_mm", Cell::Number(c.major_diameter_mm)),
                ("pitch_mm", Cell::Number(c.pitch_mm)),
                ("tpi", Cell::Number(f64::from(t.tpi()))),
                ("pitch_diameter_mm", Cell::Number(c.pitch_diameter_mm)),
                (
                    "minor_diameter_internal_mm",
                    Cell::Number(c.minor_diameter_internal_mm),
                ),
                (
                    "root_diameter_external_mm",
                    Cell::Number(c.root_diameter_external_mm),
                ),
                (
                    "major_diameter_internal_mm",
                    Cell::Number(c.major_diameter_internal_mm),
                ),
                ("dimensions_from", Cell::text("formula")),
                ("source_family", Cell::text(FAMILY_ID)),
                ("series", Cell::text(series_id(t.series()))),
            ],
        ));
    }
    Ok(rows)
}
