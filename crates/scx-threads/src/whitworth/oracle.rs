// Written for solidcorex. Apache-2.0.
//! The Whitworth family's rows of the database's file `all/limits-whitworth.csv`, for the oracle tests. (The BSW,
//! BSF and BA rows of `catalogue/threads.csv` come with the catalogue, row `LP2-A6`.)
//!
//! Built for the tests only: what is here exists only because of how the database wrote its files (its ids, the
//! words of its notes). A program that uses the library has no need of it.

use super::{ClassLimits, Misprint, Series, Thread};
use crate::oracle::{Cell, Row};
use crate::types::{Inches, Limits, Side};

/// The database's family id (`family_id`, `source_family`): `whitworth` for BSW and BSF, `british_association`
/// for BA.
pub const fn family_id(series: Series) -> &'static str {
    match series {
        Series::Ba => "british_association",
        _ => "whitworth",
    }
}

/// The database's series id (column `series`): `coarse`, `fine`, `ba`.
pub const fn series_id(series: Series) -> &'static str {
    match series {
        Series::Bsw => "coarse",
        Series::Bsf => "fine",
        Series::Ba => "ba",
    }
}

/// The text of the column `length_of_engagement_basis`: the tolerances are based on one diameter (footnote 1 of
/// tables 149 and 150).
pub const ENGAGEMENT_BASIS: &str = "one diameter";

/// The note of a screw row (`build_limits.whitworth_rows`, `screw`).
pub const SCREW_NOTE: &str = "minor_max is the British basic minor diameter, which the handbook gives as the largest minor diameter of the screw; \
the limits of the major diameter of the British form are not in the handbook, which tabulates the American truncated form";
/// The note of a nut row (`build_limits.whitworth_rows`, `nut`).
pub const NUT_NOTE: &str = "major_min is the basic major diameter; minor_max is the largest minor diameter of the nut, which the handbook set to \
agree with BS 84-1940; the smallest is given there for the American truncated form only";
/// Added to the note of every class 1 row (`build_limits.whitworth_rows`, `american`).
pub const CLASS_1_NOTE: &str = "; class 1 (loose) is an American class with an allowance: the handbook says it has no British equivalent";

/// What the database adds to the note of a row whose printed value is a misprint not followed
/// (`build_limits.whitworth_rows`, `misprint`), from the library's [`Misprint`]: the printed value, the limit in
/// words and the value given.
pub fn misprint_note(m: &Misprint) -> String {
    let quantity = match m.quantity {
        "pitch_max" => "largest pitch diameter".to_string(),
        other => other.replace('_', " "),
    };
    format!(
        "; the handbook's table prints {} for the {quantity} of this class, a misprint: the basic pitch diameter less the allowance is {}, which is kept",
        m.printed, m.given
    )
}

/// The column `note` as the database writes it: the screw's or the nut's text, the class 1 sentence, and the
/// misprint not followed ([`ClassLimits::misprint_not_followed`], [`misprint_note`]).
pub fn note(l: &ClassLimits) -> String {
    let mut note = match l.class.side() {
        Side::External => SCREW_NOTE,
        Side::Internal => NUT_NOTE,
    }
    .to_string();
    if l.class.fit().has_allowance() {
        note.push_str(CLASS_1_NOTE);
    }
    if let Some(m) = &l.misprint_not_followed {
        note.push_str(&misprint_note(m));
    }
    note
}

/// The threads of `all/limits-whitworth.csv`, in its order: the sizes of table 149 (BSW), then of table 150 (BSF).
pub fn limits_file_threads() -> Vec<Thread> {
    [Series::Bsw, Series::Bsf]
        .into_iter()
        .flat_map(Series::threads)
        .filter(|t| t.in_handbook_tables())
        .collect()
}

/// The rows of `all/limits-whitworth.csv`, one per thread, class and side, as `build_limits.whitworth_rows`
/// writes them. Key: `series|designation|class|side`.
pub fn limits_file_rows() -> crate::Result<Vec<Row>> {
    let mut rows = Vec::new();
    for t in limits_file_threads() {
        let designation = t.designation();
        for class in t.classes() {
            let l = t.limits(class)?;
            let mm = l.limits.to_mm_as_written()?;
            let s = series_id(t.series());
            let side = class.side().as_csv();
            let mut r = Row::new(format!("{s}|{designation}|{}|{side}", class.fit().name()));
            r.push("family_id", Cell::text(family_id(t.series())));
            r.push("series", Cell::text(s));
            r.push("designation", Cell::text(designation.clone()));
            r.push("class", Cell::text(class.fit().name()));
            r.push("side", Cell::text(side));
            r.push(
                "allowance_in",
                Cell::number(l.allowance.map(Inches::inches)),
            );
            for ((name_in, v), (name_mm, w)) in
                inch_columns(&l.limits).into_iter().zip(mm_columns(&mm))
            {
                r.push(name_in, Cell::number(v));
                r.push(name_mm, Cell::number(w));
            }
            r.push("length_of_engagement_basis", Cell::text(ENGAGEMENT_BASIS));
            r.push("note", Cell::Text(note(&l)));
            rows.push(r);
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
