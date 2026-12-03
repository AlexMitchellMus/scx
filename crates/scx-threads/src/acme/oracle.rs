// Written for solidcorex. Apache-2.0.
//! The Acme family's rows of the database's file `all/limits-acme.csv`, for the oracle tests. (Its rows of `catalogue/threads.csv` are here too.)
//!
//! Built for the tests only: what is here exists only because of how the database wrote its files (its ids, the
//! words of its notes, the precision the collection stored a pitch with). A program that uses the library has no
//! need of it.

use super::{ACME_HEIGHT, Class, ClassLimits, STUB_HEIGHT, Series, Thread};
use crate::error::{Quantity, ThreadError};
use crate::num::py_round;
use crate::oracle::{CATALOGUE_TAP_DRILL_COLUMNS, Cell, Row, fill_catalogue_row};
use crate::types::{Inches, Limits, Side};

/// The database's family id.
pub const FAMILY_ID: &str = "acme";

/// The database's series id (column `series`): `general_purpose`, `stub`, `sanitary_fitting`.
pub const fn series_id(series: Series) -> &'static str {
    match series {
        Series::GeneralPurpose => "general_purpose",
        Series::Stub => "stub",
        Series::SanitaryFitting => "sanitary_fitting",
    }
}

/// The text of the column `length_of_engagement_basis` (`build_limits.acme_rows`): for Stub Acme "one class:
/// allowance and pitch diameter tolerance as Acme class 2G"; empty otherwise.
pub const fn engagement_basis(series: Series) -> Option<&'static str> {
    match series {
        Series::Stub => Some("one class: allowance and pitch diameter tolerance as Acme class 2G"),
        _ => None,
    }
}

/// `2C, 3C or 4C`, `3C or 4C`, `4C`.
fn class_list(classes: &[Class]) -> String {
    let names: Vec<&str> = classes.iter().map(|c| c.name()).collect();
    match names.split_last() {
        None => String::new(),
        Some((last, [])) => (*last).to_string(),
        Some((last, rest)) => format!("{} or {}", rest.join(", "), last),
    }
}

/// The note of a centralizing row (`build_limits.centralizing_rows`, `h28_power.centralizing_limits`): which
/// classes the row goes with, written from [`Class::goes_with`], then each limit kept as printed or misprint not
/// followed, in the order of the handbook's table.
pub fn centralizing_note(l: &ClassLimits) -> Option<String> {
    if !l.class.is_centralizing() {
        return None;
    }
    let mut parts = Vec::new();
    if l.class.on_reduced_diameter() {
        parts.push(
            "centralizing class made on the basic diameter B = D - 0.025 sqrt(D), below the nominal one; goes only with \
             classes 5C and 6C"
                .to_string(),
        );
    } else {
        let centralizing = |c: &Class| c.is_centralizing() && !c.on_reduced_diameter();
        let kind = match l.side {
            Side::External => {
                let m: Vec<Class> = l
                    .class
                    .internal_mates()
                    .into_iter()
                    .filter(centralizing)
                    .collect();
                let only = if m.len() == 1 { " only" } else { "" };
                format!(
                    "goes with an internal thread of class {}{only}",
                    class_list(&m)
                )
            }
            Side::Internal => {
                let m: Vec<Class> = l
                    .class
                    .external_mates()
                    .into_iter()
                    .filter(centralizing)
                    .collect();
                format!("takes an external thread of class {}", class_list(&m))
            }
        };
        parts.push(format!("centralizing class; {kind}"));
    }
    let mut cells: Vec<(u8, String)> = Vec::new();
    for m in &l.misprints_not_followed {
        cells.push((
            m.limit.table_order(l.side),
            format!(
                "the handbook's table prints {} for the {}, which cannot be meant (it lies below the major diameter of the external thread); its formulas give {:.4}",
                m.printed,
                m.limit.words(),
                m.construction
            ),
        ));
    }
    for k in &l.kept_as_printed {
        cells.push((
            k.quantity.table_order(l.side),
            format!(
                "the {} is as the handbook's table prints it; its formulas give {:.4}",
                k.quantity.words(),
                k.construction
            ),
        ));
    }
    cells.sort_by_key(|(o, _)| *o);
    parts.extend(cells.into_iter().map(|(_, t)| t));
    Some(parts.join("; "))
}

fn row(t: Thread, class: Class, side: Side) -> crate::Result<Row> {
    let l = t.limits(class, side)?;
    let mm = l.limits.to_mm_as_written()?;
    let designation = t.designation();
    let mut r = Row::new(format!(
        "{}|{}|{}|{}",
        series_id(t.series()),
        designation,
        class.name(),
        side.as_csv()
    ));
    r.push("family_id", Cell::text(FAMILY_ID));
    r.push("series", Cell::text(series_id(t.series())));
    r.push("designation", Cell::text(designation));
    r.push("class", Cell::text(class.name()));
    r.push("side", Cell::text(side.as_csv()));
    r.push(
        "allowance_in",
        Cell::number(l.allowance.map(Inches::inches)),
    );
    for ((name_in, v), (name_mm, w)) in inch_columns(&l.limits).into_iter().zip(mm_columns(&mm)) {
        r.push(name_in, Cell::number(v));
        r.push(name_mm, Cell::number(w));
    }
    r.push(
        "length_of_engagement_basis",
        engagement_basis(t.series()).map_or(Cell::Empty, Cell::text),
    );
    r.push(
        "note",
        centralizing_note(&l).map_or(Cell::Empty, Cell::Text),
    );
    Ok(r)
}

/// The rows of `all/limits-acme.csv` in its order (`build_limits.main`): the general purpose threads in classes
/// 2G, 3G, 4G; the same threads from 1/2 in up in classes 2C to 6C; the Stub Acme threads; the sanitary fitting
/// threads. Each thread and class external, then internal. Key: `series|designation|class|side`.
pub fn limits_file_rows() -> crate::Result<Vec<Row>> {
    let mut rows = Vec::new();
    let sides = [Side::External, Side::Internal];
    for t in Series::GeneralPurpose.threads() {
        for class in [Class::G2, Class::G3, Class::G4] {
            for side in sides {
                rows.push(row(t, class, side)?);
            }
        }
    }
    for t in Series::GeneralPurpose.threads() {
        for class in t.classes().into_iter().filter(|c| c.is_centralizing()) {
            for side in sides {
                rows.push(row(t, class, side)?);
            }
        }
    }
    for series in [Series::Stub, Series::SanitaryFitting] {
        for t in series.threads() {
            for class in t.classes() {
                for side in sides {
                    rows.push(row(t, class, side)?);
                }
            }
        }
    }
    Ok(rows)
}

fn inch_columns(l: &Limits<Inches>) -> [(&'static str, Option<f64>); 6] {
    let [a, b, c, d, e, f] = l.named().map(|(_, v)| v.map(Inches::inches));
    [
        ("major_max_in", a),
        ("major_min_in", b),
        ("pitch_max_in", c),
        ("pitch_min_in", d),
        ("minor_max_in", e),
        ("minor_min_in", f),
    ]
}

fn mm_columns(l: &Limits) -> [(&'static str, Option<f64>); 6] {
    let [a, b, c, d, e, f] = l.named().map(|(_, v)| v.map(scx_num::Length::mm));
    [
        ("major_max_mm", a),
        ("major_min_mm", b),
        ("pitch_max_mm", c),
        ("pitch_min_mm", d),
        ("minor_max_mm", e),
        ("minor_min_mm", f),
    ]
}

/// The number of decimals the collection stored the pitch in millimetres with (`raw/acme.json`, the general
/// purpose and Stub Acme rows: `25.4 / n` to six places). The catalogue's diameters are computed from that stored
/// pitch, and its column `pitch_mm` rounds it to five places.
pub const CATALOGUE_PITCH_PLACES: u32 = 6;

/// The dimensions the catalogue gives an Acme or Stub Acme thread, in millimetres, exactly as it writes them.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CatalogueDimensions {
    /// `major_diameter_mm`: `round(D * 25.4, 4)`.
    pub major_diameter_mm: f64,
    /// `pitch_mm`: the stored pitch to five places.
    pub pitch_mm: f64,
    /// `tpi`.
    pub tpi: f64,
    /// `pitch_diameter_mm`: `round(D_mm - h p_mm, 4)`.
    pub pitch_diameter_mm: f64,
    /// `minor_diameter_mm`: `round(D_mm - 2h p_mm, 4)` (the formulas write `d - p` and `d - 0.6 * p`).
    pub minor_diameter_mm: f64,
}

/// The catalogue's dimensions of a general purpose or Stub Acme thread.
pub fn catalogue_dimensions(t: Thread) -> crate::Result<CatalogueDimensions> {
    let fail = || ThreadError::Arithmetic {
        what: Quantity::CatalogueDimension,
    };
    let tpi = f64::from(t.tpi());
    let d = py_round(t.diameter().inches() * 25.4, 4).ok_or_else(fail)?;
    let p = py_round(25.4 / tpi, CATALOGUE_PITCH_PLACES).ok_or_else(fail)?;
    let (pitch, minor) = match t.series() {
        Series::Stub => (d - STUB_HEIGHT * p, d - 0.6 * p),
        _ => (d - ACME_HEIGHT * p, d - p),
    };
    Ok(CatalogueDimensions {
        major_diameter_mm: d,
        pitch_mm: py_round(p, 5).ok_or_else(fail)?,
        tpi,
        pitch_diameter_mm: py_round(pitch, 4).ok_or_else(fail)?,
        minor_diameter_mm: py_round(minor, 4).ok_or_else(fail)?,
    })
}

/// The catalogue's group for the Acme threads.
pub const CATALOGUE_GROUP: &str = "3. Power transmission and motion threads";

/// The catalogue's items and the series each holds (the sanitary fitting threads are in no item).
pub const CATALOGUE_ITEMS: [(&str, Series); 2] = [
    ("Acme", Series::GeneralPurpose),
    ("Stub Acme", Series::Stub),
];

/// The Acme and Stub Acme rows of `catalogue/threads.csv`, in its order (by item, each by major diameter and then
/// by pitch from the coarsest). Key: `item|designation`.
pub fn catalogue_rows() -> crate::Result<Vec<Row>> {
    let mut rows = Vec::new();
    for (item, series) in CATALOGUE_ITEMS {
        let mut threads: Vec<(Thread, CatalogueDimensions)> = Vec::new();
        for t in series.threads() {
            threads.push((t, catalogue_dimensions(t)?));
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
            r.push("tpi", Cell::Number(c.tpi));
            r.push("pitch_diameter_mm", Cell::Number(c.pitch_diameter_mm));
            r.push("minor_diameter_mm", Cell::Number(c.minor_diameter_mm));
            r.push("dimensions_from", Cell::text("formula"));
            r.push("class_limits_in", Cell::text("limits-acme.csv"));
            r.push("source_family", Cell::text(FAMILY_ID));
            r.push("series", Cell::text(series_id(series)));
            fill_catalogue_row(&mut r, &CATALOGUE_TAP_DRILL_COLUMNS);
            rows.push(r);
        }
    }
    Ok(rows)
}
