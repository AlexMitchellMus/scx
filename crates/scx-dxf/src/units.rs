// Written for solidcorex. Apache-2.0.
//! [`Units`]: the drawing units a file declares (`$INSUNITS`), as the reference's table gives
//! them. Nothing is converted and nothing is assumed: a file that says nothing is
//! [`Units::Unitless`], and a code outside the table is [`Units::Unknown`].

/// The reference's `$INSUNITS` table: code, name, metres per unit.
///
/// Every value is the correctly rounded double of its exact rational (the survey units are
/// quotients of two integers, one rounding).
const TABLE: [(u8, &str, f64); 24] = [
    (1, "inch", 0.0254),
    (2, "foot", 0.3048),
    (3, "mile", 1609.344),
    (4, "millimetre", 1e-3),
    (5, "centimetre", 1e-2),
    (6, "metre", 1.0),
    (7, "kilometre", 1e3),
    (8, "microinch", 2.54e-8),
    (9, "mil", 2.54e-5),
    (10, "yard", 0.9144),
    (11, "angstrom", 1e-10),
    (12, "nanometre", 1e-9),
    (13, "micron", 1e-6),
    (14, "decimetre", 0.1),
    (15, "decametre", 10.0),
    (16, "hectometre", 100.0),
    (17, "gigametre", 1e9),
    (18, "astronomical unit", 149_597_870_700.0),
    (19, "light year", 9_460_730_472_580_800.0),
    (20, "parsec", 3.085_677_581_491_367_3e16),
    (21, "US survey foot", 1200.0 / 3937.0),
    (22, "US survey inch", 100.0 / 3937.0),
    (23, "US survey yard", 3600.0 / 3937.0),
    (24, "US survey mile", 6_336_000.0 / 3937.0),
];

/// What the file says its drawing units are.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum Units {
    /// `$INSUNITS` is 0 or absent: the file does not say. A caller that needs a length unit
    /// chooses one ([`Units::as_millimetres`] is the application's choice).
    Unitless,
    /// A unit of the reference's table (codes 1 to 24).
    Known {
        /// The `$INSUNITS` code.
        code: u8,
        /// How many metres one drawing unit is.
        metres_per_unit: f64,
    },
    /// A code the table does not have (or a negative one): returned as read, never taken
    /// for millimetres.
    Unknown {
        /// The `$INSUNITS` value.
        code: i64,
    },
}

impl Units {
    /// The units `$INSUNITS = code` names.
    #[must_use]
    pub fn from_code(code: i64) -> Self {
        if code == 0 {
            return Self::Unitless;
        }
        TABLE.iter().find(|(c, _, _)| i64::from(*c) == code).map_or(
            Self::Unknown { code },
            |&(c, _, m)| Self::Known {
                code: c,
                metres_per_unit: m,
            },
        )
    }

    /// The `$INSUNITS` code (0 for [`Units::Unitless`]).
    #[must_use]
    pub const fn code(&self) -> i64 {
        match self {
            Self::Unitless => 0,
            Self::Known { code, .. } => *code as i64,
            Self::Unknown { code } => *code,
        }
    }

    /// The unit's name, for a known one.
    #[must_use]
    pub fn name(&self) -> Option<&'static str> {
        match self {
            Self::Known { code, .. } => TABLE
                .iter()
                .find(|(c, _, _)| c == code)
                .map(|&(_, name, _)| name),
            _ => None,
        }
    }

    /// Metres per drawing unit, for a known unit.
    #[must_use]
    pub const fn metres_per_unit(&self) -> Option<f64> {
        match self {
            Self::Known {
                metres_per_unit, ..
            } => Some(*metres_per_unit),
            _ => None,
        }
    }

    /// How many of `to`'s units one of these is (`self` metres per unit over `to`'s), when
    /// both are known units.
    #[must_use]
    pub fn factor_to(&self, to: &Self) -> Option<f64> {
        let f = self.metres_per_unit()? / to.metres_per_unit()?;
        f.is_finite().then_some(f)
    }

    /// Millimetres per drawing unit, taking an unstated unit ([`Units::Unitless`]) for
    /// millimetres (the application's convention, made explicit): `None` only for a code the
    /// table does not have.
    #[must_use]
    pub fn as_millimetres(&self) -> Option<f64> {
        match self {
            Self::Unitless => Some(1.0),
            Self::Known {
                metres_per_unit, ..
            } => Some(metres_per_unit / 1e-3),
            Self::Unknown { .. } => None,
        }
    }
}
