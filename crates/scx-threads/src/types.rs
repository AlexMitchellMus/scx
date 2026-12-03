// Written for solidcorex. Apache-2.0.
//! The vocabulary the thread families share: the side of a thread, limits of size, where a
//! row's limits come from ([`Provenance`]), the values a standard prints otherwise than its
//! rule ([`KeptAsPrinted`], [`KeptLimit`]), how a rule stands for the families that rest on
//! publishers ([`Basis`], [`Standing`]), and the checks every family makes of its numbers
//! ([`checked_in_range`], [`checked_positive`], [`checked_basic_in_order`],
//! [`Limits::checked_as_thread`]).

use core::fmt;

use scx_num::units::Length;

use crate::error::{Broken, Quantity, Result, ThreadError};
use crate::num::mm_as_written;

/// Which of the two mating threads: the screw (external) or the nut (internal). They order
/// external first, as the limits files list them.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Side {
    /// The external thread (a screw, a bolt).
    External,
    /// The internal thread (a nut, a tapped hole).
    Internal,
}

impl fmt::Display for Side {
    /// `external` or `internal`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_csv())
    }
}

impl Side {
    /// The word the limits files write in their column `side`: `external` or `internal`.
    #[must_use]
    pub const fn as_csv(self) -> &'static str {
        match self {
            Self::External => "external",
            Self::Internal => "internal",
        }
    }
}

/// A length in inches, as the inch standards give their sizes and limits.
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Inches(f64);

impl Inches {
    /// `inches` inches.
    #[must_use]
    pub const fn new(inches: f64) -> Self {
        Self(inches)
    }

    /// The length in inches.
    #[must_use]
    pub const fn inches(self) -> f64 {
        self.0
    }
}

/// A deviation or tolerance in micrometres, as ISO 965 and the other metric standards print
/// them (signed: a fundamental deviation below the basic size is negative).
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Microns(f64);

impl Microns {
    /// `um` micrometres.
    #[must_use]
    pub const fn new(um: f64) -> Self {
        Self(um)
    }

    /// The value in micrometres.
    #[must_use]
    pub const fn um(self) -> f64 {
        self.0
    }

    /// The value as a [`Length`].
    #[must_use]
    pub fn length(self) -> Length {
        Length::from_mm(self.0 / 1000.0)
    }
}

/// A unit a diameter of [`Limits`] is given in: millimetres ([`Length`]) or [`Inches`].
pub trait Diameter: Copy + PartialOrd + fmt::Debug {
    /// The number in the unit.
    fn value(self) -> f64;
}

impl Diameter for Length {
    fn value(self) -> f64 {
        self.mm()
    }
}

impl Diameter for Inches {
    fn value(self) -> f64 {
        self.0
    }
}

/// Limits of size: the largest and smallest major, pitch and minor diameter, in the unit `D`
/// (millimetres unless a family's standard is in inches). A limit the standard does not give
/// for a side is `None`. Each family says in its docs which limits it gives for each side.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Limits<D: Diameter = Length> {
    /// The largest major diameter.
    pub major_max: Option<D>,
    /// The smallest major diameter.
    pub major_min: Option<D>,
    /// The largest pitch diameter.
    pub pitch_max: Option<D>,
    /// The smallest pitch diameter.
    pub pitch_min: Option<D>,
    /// The largest minor diameter.
    pub minor_max: Option<D>,
    /// The smallest minor diameter.
    pub minor_min: Option<D>,
}

impl<D: Diameter> Limits<D> {
    /// The six limits in the order of the limits files' columns, each with its column stem.
    #[must_use]
    pub fn named(&self) -> [(&'static str, Option<D>); 6] {
        [
            ("major_max", self.major_max),
            ("major_min", self.major_min),
            ("pitch_max", self.pitch_max),
            ("pitch_min", self.pitch_min),
            ("minor_max", self.minor_max),
            ("minor_min", self.minor_min),
        ]
    }

    /// Whether these limits make a thread: `Ok` with the limits themselves when they do, else
    /// [`ThreadError::NotAThread`] naming the rule they break. Every function of the crate that
    /// gives limits of size checks its result with this last, so a result is a thread or an
    /// error, never a confident `Ok` for a size the construction does not reach.
    ///
    /// The rule: at least one limit is given; every limit given is a finite number above
    /// zero; no diameter's largest limit is below its smallest; and the diameters are in
    /// order, the largest given of a smaller diameter below the smallest given of a larger
    /// (minor below pitch below major). A zone of zero width is a thread.
    ///
    /// # Errors
    ///
    /// [`ThreadError::NotAThread`] with the rule broken.
    pub fn checked_as_thread(self) -> Result<Self> {
        let invalid = |why| ThreadError::NotAThread { why };
        let given = self.named();
        if given.iter().all(|(_, v)| v.is_none()) {
            return Err(invalid(Broken::NoLimit));
        }
        if given.iter().any(|(_, v)| {
            v.is_some_and(|x| {
                let x = x.value();
                !(x.is_finite() && x > 0.0)
            })
        }) {
            return Err(invalid(Broken::LimitNotPositive));
        }
        let zones = [
            (self.minor_min, self.minor_max),
            (self.pitch_min, self.pitch_max),
            (self.major_min, self.major_max),
        ];
        if zones
            .iter()
            .any(|&(min, max)| matches!((min, max), (Some(a), Some(b)) if b < a))
        {
            return Err(invalid(Broken::ZoneReversed));
        }
        // The largest limit given of a diameter and the smallest given; `None` where the
        // family gives neither.
        let top = |(min, max): (Option<D>, Option<D>)| max.or(min);
        let bottom = |(min, max): (Option<D>, Option<D>)| min.or(max);
        for (smaller, larger) in [(0, 1), (1, 2), (0, 2)] {
            let pair = zones
                .get(smaller)
                .zip(zones.get(larger))
                .and_then(|(&lo, &hi)| top(lo).zip(bottom(hi)));
            if pair.is_some_and(|(a, b)| a >= b) {
                return Err(invalid(Broken::LimitsOutOfOrder));
            }
        }
        Ok(self)
    }
}

impl Limits<Inches> {
    /// Inch limits in millimetres, each as the limits files write it: `round(v * 25.4, 4)`
    /// ([`crate::num::mm_as_written`]).
    ///
    /// # Errors
    ///
    /// [`ThreadError::Arithmetic`] where the exact rounding cannot be done (a limit not
    /// finite, or too large).
    pub fn to_mm_as_written(&self) -> Result<Limits<Length>> {
        let mm = |v: Option<Inches>| -> Result<Option<Length>> {
            v.map(|x| {
                mm_as_written(x.0)
                    .map(Length::from_mm)
                    .ok_or(ThreadError::Arithmetic {
                        what: Quantity::LimitInMillimetres,
                    })
            })
            .transpose()
        };
        Ok(Limits {
            major_max: mm(self.major_max)?,
            major_min: mm(self.major_min)?,
            pitch_max: mm(self.pitch_max)?,
            pitch_min: mm(self.pitch_min)?,
            minor_max: mm(self.minor_max)?,
            minor_min: mm(self.minor_min)?,
        })
    }
}

/// `x` when it is a finite number above zero, as a tolerance or a thread height must be.
///
/// # Errors
///
/// [`ThreadError::NotAThread`] with `why` otherwise.
pub fn checked_positive(why: Broken, x: f64) -> Result<f64> {
    if x.is_finite() && x > 0.0 {
        Ok(x)
    } else {
        Err(ThreadError::NotAThread { why })
    }
}

/// Whether basic dimensions make a thread: `Ok` when both minor diameters are finite and
/// above zero, each strictly below the pitch diameter, the pitch diameter strictly below the
/// major and, where a family gives one, the major strictly below the internal thread's major.
/// A pitch so fine beside the diameter (a ratio below about 1e-16) that subtracting it leaves
/// the diameter unchanged would otherwise give a thread with no depth.
///
/// # Errors
///
/// [`ThreadError::NotAThread`] ([`Broken::PitchTooFine`]) otherwise.
pub fn checked_basic_in_order(
    minors: [f64; 2],
    pitch_diameter: f64,
    major: f64,
    major_internal: Option<f64>,
) -> Result<()> {
    let positive = |x: f64| x.is_finite() && x > 0.0;
    let in_order = minors.iter().all(|&m| positive(m) && m < pitch_diameter)
        && pitch_diameter < major
        && positive(major)
        && major_internal.is_none_or(|e| positive(e) && major < e);
    if in_order {
        Ok(())
    } else {
        Err(ThreadError::NotAThread {
            why: Broken::PitchTooFine,
        })
    }
}

/// The longest text a designation reader takes, bytes: a longer text is refused unread (the catalogue's and the custom
/// thread's reader).
pub(crate) const MAX_DESIGNATION_BYTES: usize = 64;

/// `x` when it is finite and `above < x <= up_to`.
///
/// # Errors
///
/// [`ThreadError::NotFinite`] or [`ThreadError::OutOfRange`], naming `what`.
pub fn checked_in_range(what: Quantity, x: f64, above: f64, up_to: f64) -> Result<f64> {
    if !x.is_finite() {
        return Err(ThreadError::NotFinite { what });
    }
    if x > above && x <= up_to {
        Ok(x)
    } else {
        Err(ThreadError::OutOfRange {
            what,
            value: x,
            above,
            up_to,
        })
    }
}

/// What a tolerance of a limits row stands on, for the provenance values that name it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum RestsOn {
    /// The pitch diameter tolerance.
    PitchDiameterTolerance,
}

impl RestsOn {
    const fn words(self) -> &'static str {
        match self {
            Self::PitchDiameterTolerance => "pitch diameter tolerance",
        }
    }

    fn from_words(text: &str) -> Option<Self> {
        match text {
            "pitch diameter tolerance" => Some(Self::PitchDiameterTolerance),
            _ => None,
        }
    }
}

/// Where the limits of a row come from: the values of the limits files' columns
/// `limits_from` and `tolerances_from`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum Provenance {
    /// `the handbook's table`: the thread and class stand in the handbook's printed tables.
    HandbookTable,
    /// `the handbook's construction`: worked out by the construction the handbook's tables
    /// follow.
    HandbookConstruction,
    /// `the specification's table`: printed in the specification's tables.
    SpecificationTable,
    /// `the specification's construction`: worked out by the specification's construction.
    SpecificationConstruction,
    /// `table`: the tolerance is printed in the handbook's table.
    Table,
    /// `formula`: the tolerance is worked out by the handbook's formula.
    Formula,
    /// `standard`: the deviation and both tolerances stand on the standard's own pages.
    Standard,
    /// `two publishers: ...`: the named tolerance is printed alike by two publishers.
    TwoPublishers(RestsOn),
    /// `reference page: ...`: the named tolerance stands on one reference page only.
    ReferencePage(RestsOn),
}

impl Provenance {
    /// The text the limits files write.
    #[must_use]
    pub fn as_csv(self) -> String {
        match self {
            Self::HandbookTable => "the handbook's table".to_string(),
            Self::HandbookConstruction => "the handbook's construction".to_string(),
            Self::SpecificationTable => "the specification's table".to_string(),
            Self::SpecificationConstruction => "the specification's construction".to_string(),
            Self::Table => "table".to_string(),
            Self::Formula => "formula".to_string(),
            Self::Standard => "standard".to_string(),
            Self::TwoPublishers(r) => format!("two publishers: {}", r.words()),
            Self::ReferencePage(r) => format!("reference page: {}", r.words()),
        }
    }

    /// The provenance a limits file's cell names; `None` for any other text.
    #[must_use]
    pub fn from_csv(text: &str) -> Option<Self> {
        match text {
            "the handbook's table" => return Some(Self::HandbookTable),
            "the handbook's construction" => return Some(Self::HandbookConstruction),
            "the specification's table" => return Some(Self::SpecificationTable),
            "the specification's construction" => return Some(Self::SpecificationConstruction),
            "table" => return Some(Self::Table),
            "formula" => return Some(Self::Formula),
            "standard" => return Some(Self::Standard),
            _ => {}
        }
        if let Some(rest) = text.strip_prefix("two publishers: ") {
            return RestsOn::from_words(rest).map(Self::TwoPublishers);
        }
        if let Some(rest) = text.strip_prefix("reference page: ") {
            return RestsOn::from_words(rest).map(Self::ReferencePage);
        }
        None
    }
}

/// A value a standard prints differently from its rule, kept as printed (the rule modules'
/// stored exceptions): what it is, the printed text, the value used and the rule's value
/// beside it. The pipe and hose families give it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KeptAsPrinted {
    /// What the value is.
    pub what: &'static str,
    /// The value as printed.
    pub printed: &'static str,
    /// The value used, the printed one.
    pub value: f64,
    /// What the rule gives instead.
    pub construction: f64,
    /// Where it stands and why it is kept.
    pub why: &'static str,
}

/// A limit of a result given as the source prints it where the construction gives another:
/// which limit (a family's own quantity `Q`), the value given and the construction's value, in
/// the unit `D` of the standard (a bare number unless the family says otherwise).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct KeptLimit<Q, D = f64> {
    /// The limit.
    pub quantity: Q,
    /// The value given (the printed one).
    pub value: D,
    /// The construction's value.
    pub construction: D,
}

/// How a rule of the database stands: the four bases of its rules ("Basis").
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Basis {
    /// *stated in a free source*: the words are in a local file.
    StatedInAFreeSource,
    /// *stated in a free source, details inferred*: the formula is stated, its rounding or
    /// constants were found from the numbers.
    StatedDetailsInferred,
    /// *inferred from the numbers*: a rule that reproduces the table but is written in no
    /// free page.
    InferredFromTheNumbers,
    /// *no rule: a true input*: a committee's choice or a measured value, held as a list.
    NoRuleATrueInput,
}

impl Basis {
    /// The words the database writes for the basis.
    #[must_use]
    pub const fn words(self) -> &'static str {
        match self {
            Self::StatedInAFreeSource => "stated in a free source",
            Self::StatedDetailsInferred => "stated in a free source, details inferred",
            Self::InferredFromTheNumbers => "inferred from the numbers",
            Self::NoRuleATrueInput => "no rule: a true input",
        }
    }
}

impl fmt::Display for Basis {
    /// The words the database writes ([`Basis::words`]).
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.words())
    }
}

/// Where the sizes and the dimensions of a family stand, for a family that rests on
/// publishers' values (the knuckle, Pg and square families).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Standing {
    /// How the list of sizes stands.
    pub sizes: Basis,
    /// How the dimensions stand; `None` where the family gives no dimensions beyond the
    /// diameter and the pitch.
    pub dimensions: Option<Basis>,
    /// The sources the values rest on, in a few words.
    pub sources: &'static str,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mm(v: [Option<f64>; 6]) -> Limits {
        let [
            major_max,
            major_min,
            pitch_max,
            pitch_min,
            minor_max,
            minor_min,
        ] = v.map(|x| x.map(Length::from_mm));
        Limits {
            major_max,
            major_min,
            pitch_max,
            pitch_min,
            minor_max,
            minor_min,
        }
    }

    fn not_a_thread<T>(r: &Result<T>) -> bool {
        matches!(r, Err(ThreadError::NotAThread { .. }))
    }

    /// Each clause of the rule refuses on its own, and the limits the families leave out take
    /// no part.
    #[test]
    fn the_rule_of_a_thread() {
        let thread = mm([
            Some(0.25),
            Some(0.2408),
            Some(0.2164),
            Some(0.2127),
            Some(0.1876),
            None,
        ]);
        assert_eq!(thread.checked_as_thread(), Ok(thread));
        let nut = mm([
            None,
            Some(0.25),
            Some(0.2224),
            Some(0.2175),
            Some(0.207),
            Some(0.196),
        ]);
        assert_eq!(nut.checked_as_thread(), Ok(nut));
        let pitch_only = mm([None, None, Some(0.2803), Some(0.2768), None, None]);
        assert_eq!(pitch_only.checked_as_thread(), Ok(pitch_only));
        let no_pitch = mm([Some(0.5), None, None, None, Some(0.4), None]);
        assert_eq!(no_pitch.checked_as_thread(), Ok(no_pitch));
        assert_eq!(
            mm([None; 6]).checked_as_thread(),
            Err(ThreadError::NotAThread {
                why: Broken::NoLimit
            })
        );
        for bad in [0.0, -0.0, -1.0, f64::NAN, f64::INFINITY] {
            let l = Limits {
                minor_max: Some(Length::from_mm(bad)),
                ..thread
            };
            assert!(not_a_thread(&l.checked_as_thread()), "{bad}");
        }
        let with = |f: fn(&mut Limits, Length), base: Limits, v: f64| {
            let mut l = base;
            f(&mut l, Length::from_mm(v));
            l.checked_as_thread()
        };
        // a pitch zone below zero width
        assert!(not_a_thread(&with(
            |l, v| l.pitch_min = Some(v),
            thread,
            0.2165
        )));
        // the minor reaches the pitch diameter
        assert!(not_a_thread(&with(
            |l, v| l.minor_max = Some(v),
            thread,
            0.2127
        )));
        // the pitch reaches the major diameter
        assert!(not_a_thread(&with(
            |l, v| l.pitch_max = Some(v),
            thread,
            0.2408
        )));
        // with no pitch limit, minor against major
        assert!(not_a_thread(&with(
            |l, v| l.minor_max = Some(v),
            no_pitch,
            0.5
        )));
        // A zone of zero width is a thread (no largest limit below its smallest).
        assert!(with(|l, v| l.pitch_min = Some(v), thread, 0.2164).is_ok());
    }

    #[test]
    fn positive() {
        assert_eq!(checked_positive(Broken::LimitNotPositive, 0.1), Ok(0.1));
        for bad in [0.0, -0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert_eq!(
                checked_positive(Broken::LimitNotPositive, bad),
                Err(ThreadError::NotAThread {
                    why: Broken::LimitNotPositive
                })
            );
        }
    }

    #[test]
    fn basic_diameters_must_be_strictly_in_order_and_above_zero() {
        assert_eq!(
            checked_basic_in_order([0.8, 0.9], 0.95, 1.0, Some(1.01)),
            Ok(())
        );
        assert_eq!(checked_basic_in_order([0.8, 0.9], 0.95, 1.0, None), Ok(()));
        for (minors, pd, major, internal) in [
            ([1.0, 1.0], 1.0, 1.0, None),
            ([0.8, 0.95], 0.95, 1.0, None),
            ([0.8, 0.9], 1.0, 1.0, None),
            ([0.8, 0.9], 0.95, 1.0, Some(1.0)),
            ([0.0, 0.9], 0.95, 1.0, None),
            ([-0.1, 0.9], 0.95, 1.0, None),
            ([f64::NAN, 0.9], 0.95, 1.0, None),
            ([0.8, 0.9], 0.95, f64::INFINITY, None),
            ([0.8, 0.9], 0.95, 1.0, Some(f64::NAN)),
        ] {
            assert!(
                not_a_thread(&checked_basic_in_order(minors, pd, major, internal)),
                "{minors:?} {pd} {major} {internal:?}"
            );
        }
    }

    /// Inch limits in millimetres as the files write them; a limit left out stays out.
    #[test]
    fn inch_limits_in_millimetres() {
        let l = Limits {
            major_max: Some(Inches::new(0.25)),
            major_min: Some(Inches::new(0.2408)),
            pitch_max: None,
            pitch_min: None,
            minor_max: None,
            minor_min: None,
        };
        let m = l.to_mm_as_written().unwrap();
        assert_eq!(m.major_max, Some(Length::from_mm(6.35)));
        assert_eq!(m.major_min, Some(Length::from_mm(6.1163)));
        assert_eq!(m.pitch_max, None);
        let bad = Limits {
            minor_min: Some(Inches::new(f64::NAN)),
            ..l
        };
        assert!(matches!(
            bad.to_mm_as_written(),
            Err(ThreadError::Arithmetic { .. })
        ));
    }
}
