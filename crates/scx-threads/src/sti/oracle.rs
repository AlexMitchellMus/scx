// Written for solidcorex. Apache-2.0.
//! The STI family's rows of the database's file `all/limits-sti.csv`, for the oracle tests.
//!
//! Compiled for the tests only: what is here exists only because of how the database wrote its
//! files (its series ids and its order). A program that uses the library has no need of it.

use super::{STI_RULE, Series, Thread, all_threads};
use crate::error::{Quantity, ThreadError};
use crate::metric::{K_MINOR_EXTERNAL, K_MINOR_INTERNAL, K_PITCH};
use crate::num::py_round;
use crate::oracle::{Cell, Row, fill_catalogue_row};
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

/// The dimensions the catalogue gives an STI thread, in millimetres, exactly as it writes them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CatalogueDimensions {
    /// `major_diameter_mm`, rounded to four places twice.
    pub major_diameter_mm: f64,
    /// `pitch_mm`: `round(p, 5)`.
    pub pitch_mm: f64,
    /// `tpi` (inch threads only).
    pub tpi: Option<f64>,
    /// `pitch_diameter_mm`: `round(D_mm - 0.649519 p_mm, 4)`.
    pub pitch_diameter_mm: f64,
    /// `minor_diameter_internal_mm`: `round(D_mm - 1.082532 p_mm, 4)`.
    pub minor_diameter_internal_mm: f64,
    /// `root_diameter_external_mm`: `round(D_mm - 1.226869 p_mm, 4)`.
    pub root_diameter_external_mm: f64,
}

/// The catalogue's dimensions of an STI thread. The major diameter is what the collection stored, rounded to four
/// places twice: for an inch thread the smallest major diameter of the tapped hole in inches times 25.4; for a
/// metric thread the nominal diameter plus 1.299038 P. The pitch is `round(25.4 / n, 5)` or the metric pitch, and
/// the three diameters follow from that major diameter by the 60 degree formula.
pub fn catalogue_dimensions(t: Thread) -> Result<CatalogueDimensions, ThreadError> {
    let fail = || ThreadError::Arithmetic {
        what: Quantity::CatalogueDimension,
    };
    let (major, p, tpi) = if let Some(tpi) = t.tpi() {
        let l = t.limits(super::Class::B2)?;
        let major_min_in = l.limits.major_min.ok_or_else(fail)?;
        (
            major_min_in.inches() * 25.4,
            py_round(25.4 / tpi, 5).ok_or_else(fail)?,
            Some(tpi),
        )
    } else {
        let (d, p) = t.metric_size().ok_or_else(fail)?;
        let (d, p) = (d.mm(), p.mm());
        (d + STI_RULE.0 * p, py_round(p, 5).ok_or_else(fail)?, None)
    };
    let d = py_round(py_round(major, 4).ok_or_else(fail)?, 4).ok_or_else(fail)?;
    let p = py_round(p, 5).ok_or_else(fail)?;
    Ok(CatalogueDimensions {
        major_diameter_mm: d,
        pitch_mm: p,
        tpi,
        pitch_diameter_mm: py_round(d - K_PITCH * p, 4).ok_or_else(fail)?,
        minor_diameter_internal_mm: py_round(d - K_MINOR_INTERNAL * p, 4).ok_or_else(fail)?,
        root_diameter_external_mm: py_round(d - K_MINOR_EXTERNAL * p, 4).ok_or_else(fail)?,
    })
}

/// The catalogue's group for the STI threads.
pub const CATALOGUE_GROUP: &str = "4. Speciality and legacy threads";

/// The catalogue's items and the series each holds.
pub const CATALOGUE_ITEMS: [(&str, &[Series]); 2] = [
    (
        "STI, inch",
        &[Series::InchCoarse, Series::InchFine, Series::InchOther],
    ),
    ("STI, metric", &[Series::MetricCoarse, Series::MetricFine]),
];

/// The status the collection gives a size, which the catalogue writes as its evidence: the 44 collected inch rows
/// "confirmed" by the sheet, the 8 added from it "taken", 1-14 with the sheet's note; the metric rows have one
/// publisher.
pub fn evidence(t: Thread) -> String {
    let mut s = match t.series() {
        Series::InchCoarse | Series::InchFine => {
            "tapped hole confirmed by the military standard sheet for these inserts (primary source)".to_string()
        }
        Series::InchOther => "taken from the military standard sheet for these inserts (primary source)".to_string(),
        Series::MetricCoarse | Series::MetricFine => return "one publisher".to_string(),
    };
    if t.inactive_for_new_design() {
        s.push_str("; the sheet marks this column inactive for new design after 3 March 1969");
    }
    s
}

/// The catalogue's grade: A for the inch rows (the sheet, a primary source), C for the metric rows (one publisher).
pub const fn grade(t: Thread) -> &'static str {
    if t.series().is_inch() { "A" } else { "C" }
}

/// The catalogue's publishers: the maker's table and the sheet for the collected inch rows, the sheet alone for
/// the 8 added, the tap maker's page for the metric rows.
pub const fn publishers(t: Thread) -> &'static str {
    match t.series() {
        Series::InchCoarse | Series::InchFine => "amesweb.info; everyspec.com",
        Series::InchOther => "everyspec.com",
        Series::MetricCoarse | Series::MetricFine => "d23ezng0vx028q.cloudfront.net",
    }
}

/// `tap_drill_from`: "collected" where the collection has a drill (the maker's table, the 44 collected inch rows),
/// empty elsewhere.
pub const fn tap_drill_from(t: Thread) -> &'static str {
    match t.series() {
        Series::InchCoarse | Series::InchFine => "collected",
        _ => "",
    }
}

/// The STI rows of `catalogue/threads.csv`, in its order: item by item, each by major diameter and then by pitch
/// from the coarsest. Key: `item|designation`.
pub fn catalogue_rows() -> Result<Vec<Row>, ThreadError> {
    let mut rows = Vec::new();
    for (item, series) in CATALOGUE_ITEMS {
        let mut threads: Vec<(Thread, CatalogueDimensions)> = Vec::new();
        for s in series {
            for t in s.threads() {
                threads.push((t, catalogue_dimensions(t)?));
            }
        }
        threads.sort_by(|a, b| {
            a.1.major_diameter_mm
                .total_cmp(&b.1.major_diameter_mm)
                .then(b.1.pitch_mm.total_cmp(&a.1.pitch_mm))
        });
        for (t, c) in threads {
            let designation = t.designation();
            let mut r = Row::new(format!("{item}|{designation}"));
            r.push("group", Cell::text(CATALOGUE_GROUP));
            r.push("item", Cell::text(item));
            r.push("designation", Cell::text(designation));
            r.push("nominal", Cell::text(t.nominal()));
            r.push("major_diameter_mm", Cell::Number(c.major_diameter_mm));
            r.push("pitch_mm", Cell::Number(c.pitch_mm));
            r.push("tpi", Cell::number(c.tpi));
            r.push("pitch_diameter_mm", Cell::Number(c.pitch_diameter_mm));
            r.push(
                "minor_diameter_internal_mm",
                Cell::Number(c.minor_diameter_internal_mm),
            );
            r.push(
                "root_diameter_external_mm",
                Cell::Number(c.root_diameter_external_mm),
            );
            r.push("tap_drill_from", Cell::text(tap_drill_from(t)));
            r.push("dimensions_from", Cell::text("formula"));
            r.push("grade", Cell::text(grade(t)));
            r.push("evidence", Cell::Text(evidence(t)));
            r.push(
                "class_limits_in",
                Cell::text(if t.series().is_inch() {
                    "limits-sti.csv"
                } else {
                    ""
                }),
            );
            r.push("publishers", Cell::text(publishers(t)));
            r.push("source_family", Cell::text(FAMILY_ID));
            r.push("series", Cell::text(series_id(t.series())));
            fill_catalogue_row(&mut r, &["tap_drill_mm"]);
            rows.push(r);
        }
    }
    Ok(rows)
}
