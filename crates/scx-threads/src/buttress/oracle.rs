// Written for solidcorex. Apache-2.0.
//! The buttress family's rows of the database's file `all/limits-buttress.csv`, for the oracle tests. (The buttress
//! rows of `catalogue/threads.csv` come with the catalogue, row `LP2-A6`.)
//!
//! Built for the tests only: what is here exists only because of how the database wrote its files (its ids, the
//! words of its notes, a publisher's list it collected, the precision the collection stored a pitch with). A
//! program that uses the library has no need of it.

use super::{Class, ClassLimits, Series, TableValue, Thread, Tpi};
use crate::oracle::{Cell, Row};
use crate::types::{Inches, Limits, Side};

/// The database's family id.
pub const FAMILY_ID: &str = "buttress";

/// The database's series id of the handbook's preferred diameters with their suggested pitches.
pub const PREFERRED_SERIES_ID: &str = "ansi_b1_9_preferred";
/// The database's series id of the inch pairs it collected from a publisher's calculator ([`COLLECTED_INCH`]).
pub const COLLECTED_SERIES_ID: &str = "ansi_b1_9_inch";

/// The inch pairs the collection took from one publisher's calculator ("Buttress thread calculator (ANSI
/// B1.9-1973)", Amesweb, source 303 of the family; `add_gap_families.BUTT`), as (sixteenths of an inch, threads per
/// inch). Not a standard series: `apply_primary.py` notes that the handbook introduces none and that all of these
/// lie within its suggestions but 3/4-20. The limits file writes a row of this list only when the handbook's
/// preferred series does not have the thread (`build_limits.buttress_rows`), so only 3/4-20 BUTT stands there.
pub const COLLECTED_INCH: [(u16, &[u16]); 20] = [
    (8, &[12, 16, 20]),
    (10, &[12, 16, 20]),
    (12, &[12, 16, 20]),
    (14, &[10, 12, 16]),
    (16, &[10, 12, 16]),
    (20, &[8, 10, 12]),
    (22, &[8, 10, 12]),
    (24, &[8, 10, 12]),
    (28, &[6, 8, 10]),
    (32, &[4, 6, 8, 10]),
    (36, &[6, 8, 10]),
    (40, &[6, 8, 10]),
    (44, &[5, 6, 8]),
    (48, &[5, 6, 8]),
    (56, &[5, 6, 8]),
    (64, &[5, 6, 8]),
    (72, &[4, 5, 6]),
    (80, &[4, 5, 6]),
    (88, &[4, 5, 6]),
    (96, &[4, 5, 6]),
];

/// The collected threads, in the collection's order.
pub fn collected_threads() -> Vec<Thread> {
    let mut out = Vec::new();
    for (s, tpis) in COLLECTED_INCH {
        for &n in tpis {
            let t = n
                .checked_mul(4)
                .and_then(Tpi::from_quarters)
                .and_then(|tpi| Thread::inch(u32::from(s) * 625, tpi));
            if let Some(t) = t {
                out.push(t);
            }
        }
    }
    out
}

/// The text of the column `length_of_engagement_basis`: the formula's length of engagement (par. 6 (a), "If the
/// length of engagement is taken as 10p").
pub const ENGAGEMENT_BASIS: &str = "ten pitches";

/// The threads per inch as `f"{tpi:g}"` writes them (`20`, `2.5`, `1.25`): for the preferred pitches, which are
/// quarters, that is [`Tpi::label`].
pub fn tpi_g(tpi: Tpi) -> String {
    tpi.label()
}

/// The note of a row (`h28_power.buttress_tolerance`, the key `note`): the misprint not followed, or that the
/// class's table has no value (and whether the pitch is one the handbook suggests for the range), then whether
/// the allowance was worked out too. Empty when both values are the tables'.
pub fn note(l: &ClassLimits) -> String {
    let t = &l.tolerances;
    let mut parts: Vec<String> = Vec::new();
    match t.pitch_diameter_from {
        TableValue::MisprintNotFollowed(m) => parts.push(m.why.to_string()),
        TableValue::NotPrinted { suggested } => {
            let outside = if suggested {
                String::new()
            } else {
                let tpi = tpi_g(t.tpi);
                format!(
                    " ({tpi} threads per inch is not among the pitches it suggests for this range)"
                )
            };
            parts.push(format!(
                "the handbook's table of class {} tolerances has no value for this diameter range and pitch{outside}; its formula is worked out",
                l.class.name()
            ));
        }
        TableValue::Printed | TableValue::KeptAsPrinted(_) => {}
    }
    if matches!(t.allowance_from, TableValue::NotPrinted { .. }) {
        parts.push("the allowance likewise".to_string());
    }
    parts.join("; ")
}

fn row(series_id: &'static str, t: Thread, class: Class, side: Side) -> crate::Result<Row> {
    let l = t.limits(class, side)?;
    let mm = l.limits.to_mm_as_written()?;
    let designation = t.designation();
    let mut r = Row::new(format!(
        "{series_id}|{designation}|{}|{}",
        class.name(),
        side.as_csv()
    ));
    r.push("family_id", Cell::text(FAMILY_ID));
    r.push("series", Cell::text(series_id));
    r.push("designation", Cell::text(designation));
    r.push("class", Cell::text(class.name()));
    r.push("side", Cell::text(side.as_csv()));
    r.push(
        "allowance_in",
        if side == Side::External {
            Cell::Number(l.allowance().inches())
        } else {
            Cell::Empty
        },
    );
    for ((name_in, v), (name_mm, w)) in inch_columns(&l.limits).into_iter().zip(mm_columns(&mm)) {
        r.push(name_in, Cell::number(v));
        r.push(name_mm, Cell::number(w));
    }
    r.push("length_of_engagement_basis", Cell::text(ENGAGEMENT_BASIS));
    r.push("tolerances_from", Cell::Provenance(l.provenance));
    let n = note(&l);
    r.push(
        "note",
        if n.is_empty() {
            Cell::Empty
        } else {
            Cell::Text(n)
        },
    );
    Ok(r)
}

/// The rows of `all/limits-buttress.csv` in its order (`build_limits.buttress_rows`): the collected threads the
/// preferred series does not have, then the preferred series by diameter, each from the finest suggested pitch;
/// each thread in classes 1, 2, 3, each class external then internal. Key: `series|designation|class|side`.
pub fn limits_file_rows() -> crate::Result<Vec<Row>> {
    let mut rows = Vec::new();
    let preferred = Series::Inch.threads();
    let collected: Vec<Thread> = collected_threads()
        .into_iter()
        .filter(|t| !preferred.contains(t))
        .collect();
    for (series_id, threads) in [
        (COLLECTED_SERIES_ID, collected),
        (PREFERRED_SERIES_ID, preferred),
    ] {
        for t in threads {
            for class in t.classes() {
                for side in [Side::External, Side::Internal] {
                    rows.push(row(series_id, t, class, side)?);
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
