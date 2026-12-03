// Written for solidcorex. Apache-2.0.
//! The unified family's rows of the database's file `all/limits-unified.csv`, for the oracle
//! tests. (The unified rows of `catalogue/threads.csv` come with the catalogue, row `LP2-A6`.)
//!
//! Compiled for the tests only: what is here exists only because of how the database wrote its
//! files (the spelling of a row, the database's ids, its order). A program that uses the
//! library has no need of it.

use super::{Class, ClassLimits, Engagement, Series, Spelling, Thread, Tpi, s16};
use crate::error::{Quantity, ThreadError};
use crate::num::format_g;
use crate::oracle::{Cell, Row};
use crate::types::{Inches, Limits, Provenance};

/// The database's series id (column `series`): `coarse`, `fine`, `extra_fine`, `un_4` to
/// `un_32`, `uns`.
pub const fn series_id(series: Series) -> &'static str {
    match series {
        Series::Unc => "coarse",
        Series::Unf => "fine",
        Series::Unef => "extra_fine",
        Series::Un4 => "un_4",
        Series::Un6 => "un_6",
        Series::Un8 => "un_8",
        Series::Un12 => "un_12",
        Series::Un16 => "un_16",
        Series::Un20 => "un_20",
        Series::Un28 => "un_28",
        Series::Un32 => "un_32",
        Series::Uns => "uns",
    }
}

/// The database's family id: `unified_coarse_fine` for UNC, UNF and UNEF,
/// `unified_constant_pitch` otherwise.
pub const fn family_id(series: Series) -> &'static str {
    match series {
        Series::Unc | Series::Unf | Series::Unef => "unified_coarse_fine",
        _ => "unified_constant_pitch",
    }
}

/// Threads the database added from its own reading of the handbook to a series whose collected
/// rows spell a size with a space (`1 1/8`): these rows are spelled with a hyphen (`1-1/8`), as
/// the handbook spells them, and stand after the collected rows. (size in ten-thousandths of an
/// inch, threads per inch)
pub const ADDED_TO_A_SPACED_SERIES: [(Series, u32, u16); 16] = [
    (Series::Unef, s16(19), 18),
    (Series::Uns, s16(7), 36),
    (Series::Uns, s16(7), 40),
    (Series::Uns, s16(8), 36),
    (Series::Uns, s16(8), 40),
    (Series::Uns, s16(9), 36),
    (Series::Uns, s16(9), 40),
    (Series::Uns, s16(10), 36),
    (Series::Uns, s16(10), 40),
    (Series::Uns, s16(12), 36),
    (Series::Uns, s16(12), 40),
    (Series::Uns, s16(14), 36),
    (Series::Uns, s16(14), 40),
    (Series::Uns, s16(16), 36),
    (Series::Uns, s16(16), 40),
    (Series::Uns, s16(22), 24),
];

fn added_to_a_spaced_series(t: Thread) -> bool {
    ADDED_TO_A_SPACED_SERIES
        .iter()
        .any(|&(s, u, n)| s == t.series && u == t.size.ten_thousandths && Tpi::whole(n) == t.tpi)
}

/// The designation as the database writes it: `1 1/8-7 UNC`, `2-4 1/2 UNC`, `1-3/16-18 UNEF`,
/// `1-1/8-12 UN`, `0.390-27 UNS`. The collected UNC, UNF and UNEF rows spell a whole and a
/// fraction with a space; the constant-pitch and special rows, and the threads in
/// [`ADDED_TO_A_SPACED_SERIES`], with a hyphen.
pub fn designation(t: Thread) -> String {
    let spelling = match t.series {
        Series::Unc | Series::Unf | Series::Unef if !added_to_a_spaced_series(t) => {
            Spelling::Spaced
        }
        _ => Spelling::Hyphenated,
    };
    t.designation_spelled(spelling)
}

/// The text of the column `length_of_engagement_basis` (`h28_unified.engagement_basis`); none
/// for a length of engagement of the caller's own, which the database never writes.
pub fn engagement_basis(e: Engagement) -> Option<String> {
    match e {
        Engagement::OneDiameter => Some("one diameter".to_string()),
        Engagement::NinePitches { based_on } => Some(format!(
            "nine pitches; tolerance based on a diameter of {} in",
            format_g(based_on.inches())?
        )),
        // The database writes no row with a length of engagement of the caller's own.
        Engagement::Given { .. } => None,
    }
}

/// The threads of `all/limits-unified.csv`, in its order: the series as the database lists
/// them, the collected rows of a series before the ones added from the handbook, each in
/// ascending size and threads per inch.
pub fn limits_file_threads() -> Vec<Thread> {
    let mut out = Vec::new();
    for s in Series::ALL {
        let mut threads = s.threads();
        threads.sort_by_key(|t| (added_to_a_spaced_series(*t), t.size, t.tpi));
        out.extend(threads);
    }
    out
}

/// A limit in inches, or an empty cell.
pub(crate) fn inch_cell(v: Option<Inches>) -> Cell {
    Cell::number(v.map(Inches::inches))
}

pub(crate) fn inch_columns(l: &Limits<Inches>) -> [(&'static str, Cell); 6] {
    [
        ("major_max_in", inch_cell(l.major_max)),
        ("major_min_in", inch_cell(l.major_min)),
        ("pitch_max_in", inch_cell(l.pitch_max)),
        ("pitch_min_in", inch_cell(l.pitch_min)),
        ("minor_max_in", inch_cell(l.minor_max)),
        ("minor_min_in", inch_cell(l.minor_min)),
    ]
}

pub(crate) fn mm_columns(l: &Limits) -> [(&'static str, Cell); 6] {
    let mm = |v: Option<scx_num::units::Length>| Cell::number(v.map(scx_num::units::Length::mm));
    [
        ("major_max_mm", mm(l.major_max)),
        ("major_min_mm", mm(l.major_min)),
        ("pitch_max_mm", mm(l.pitch_max)),
        ("pitch_min_mm", mm(l.pitch_min)),
        ("minor_max_mm", mm(l.minor_max)),
        ("minor_min_mm", mm(l.minor_min)),
    ]
}

/// The limits columns of a row, inches and millimetres alternating as the file has them.
pub(crate) fn push_limit_columns(r: &mut Row, l: &Limits<Inches>) -> Result<(), ThreadError> {
    let mm = l.to_mm_as_written()?;
    for ((name_in, v), (name_mm, w)) in inch_columns(l).into_iter().zip(mm_columns(&mm)) {
        r.push(name_in, v);
        r.push(name_mm, w);
    }
    Ok(())
}

/// The column `limits_from` as the database writes it: the library's own provenance.
///
/// The database used to count every thread of a standard series as printed in table 2.21. The
/// handbook's own text says the table leaves some sizes out
/// ([`super::OMITTED_FROM_TABLE_2_21`]); since the database's tenth lock entry (2026-11-14) its
/// `build_limits.omitted_from_table_2_21` follows that sentence, and the 152 rows of those 38
/// threads say "the handbook's construction" in the file as they do here.
pub fn limits_from(_t: Thread, _class: Class, l: &ClassLimits) -> Provenance {
    l.provenance
}

/// The rows of `all/limits-unified.csv`, one per thread and class, as
/// `build_limits.unified_rows` writes them. Key: `series|designation|class`. The column `note`
/// is free text and is given as [`Cell::Present`]: a row has a note exactly when a cell of it
/// is kept as printed or a misprint in it is not followed.
pub fn limits_file_rows() -> Result<Vec<Row>, ThreadError> {
    let mut rows = Vec::new();
    for t in limits_file_threads() {
        let designation = designation(t);
        for class in t.classes() {
            let l = t.limits(class)?;
            let mut r = Row::new(format!(
                "{}|{}|{}",
                series_id(t.series),
                designation,
                class.name()
            ));
            r.push("family_id", Cell::text(family_id(t.series)));
            r.push("series", Cell::text(series_id(t.series)));
            r.push("designation", Cell::text(designation.clone()));
            r.push("class", Cell::text(class.name()));
            r.push("side", Cell::text(l.side.as_csv()));
            r.push("allowance_in", inch_cell(l.allowance));
            push_limit_columns(&mut r, &l.limits)?;
            let basis = engagement_basis(l.engagement).ok_or(ThreadError::Arithmetic {
                what: Quantity::LengthOfEngagement,
            })?;
            r.push("length_of_engagement_basis", Cell::Text(basis));
            r.push(
                "minor_min_four_places_in",
                inch_cell(l.minor_min_four_places),
            );
            r.push(
                "minor_max_four_places_in",
                inch_cell(l.minor_max_four_places),
            );
            r.push("limits_from", Cell::Provenance(limits_from(t, class, &l)));
            r.push(
                "note",
                Cell::Present(!l.kept_as_printed.is_empty() || l.misprint_not_followed.is_some()),
            );
            rows.push(r);
        }
    }
    Ok(rows)
}
