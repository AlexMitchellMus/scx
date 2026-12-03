// Written for solidcorex. Apache-2.0.
//! The Acme family's rows of the database's file `all/limits-acme.csv`, for the oracle tests. (The Acme and Stub Acme
//! rows of `catalogue/threads.csv` come with the catalogue, row `LP2-A6`.)
//!
//! Built for the tests only: what is here exists only because of how the database wrote its files (its ids, the
//! words of its notes, the precision the collection stored a pitch with). A program that uses the library has no
//! need of it.

use super::{Class, ClassLimits, Series, Thread};
use crate::oracle::{Cell, Row};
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
