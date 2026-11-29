// Written for solidcorex. Apache-2.0.
//! [`DxfError`]: why a DXF file could not be read, with the line it was found on.

use core::fmt;

use scx_num::error::ErrorKind;

/// Why reading failed, and where.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DxfError {
    /// Where: the line of the group's code in an ASCII file (1-based), or the group's place
    /// (1-based, counting groups) in a binary file; 0 for a fault before the first group.
    pub line: u64,
    /// Why.
    pub cause: DxfCause,
}

/// The cause of a [`DxfError`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum DxfCause {
    /// The bytes are not DXF.
    Malformed(Malformed),
    /// Valid input this crate does not read.
    Unsupported(Unsupported),
    /// The budget ran out.
    Exhausted,
    /// The stop flag was set.
    Cancelled,
}

/// What is wrong with a file that is not DXF.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Malformed {
    /// An ASCII group code line is not an integer.
    BadCode,
    /// A value that must be an integer is not.
    BadInteger,
    /// A value that must be a real is not, or is not finite.
    BadReal,
    /// An ASCII group code has no value line after it.
    MissingValue,
    /// A binary group runs past the end of the file.
    Truncated,
    /// A binary text value has no terminating zero byte.
    UnterminatedText,
    /// A binary group code has no known value type, so its length is unknown.
    UnknownGroup {
        /// The group code.
        code: u32,
    },
    /// `SECTION` is not followed by a group 2 naming the section.
    SectionWithoutName,
    /// `SECTION` inside a section.
    NestedSection,
    /// `ENDSEC` outside a section.
    EndWithoutSection,
    /// The file ended inside a section.
    UnclosedSection,
    /// A group other than a comment (999) or `SECTION` between sections.
    GroupOutsideSection {
        /// The group code.
        code: i32,
    },
}

/// What is valid but not read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Unsupported {
    /// A `DWG` file (a binary `AutoCAD` drawing), not a DXF.
    Dwg,
}

impl DxfError {
    /// The class of the error (docs/01-architecture.md §5.1).
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self.cause {
            DxfCause::Malformed(_) => ErrorKind::Refused,
            DxfCause::Unsupported(_) => ErrorKind::Unsupported,
            DxfCause::Exhausted => ErrorKind::Exhausted,
            DxfCause::Cancelled => ErrorKind::Cancelled,
        }
    }

    pub(crate) const fn at(line: u64, cause: DxfCause) -> Self {
        Self { line, cause }
    }

    pub(crate) const fn malformed(line: u64, why: Malformed) -> Self {
        Self::at(line, DxfCause::Malformed(why))
    }
}

impl fmt::Display for Malformed {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::BadCode => f.write_str("a group code is not an integer"),
            Self::BadInteger => f.write_str("an integer value is not an integer"),
            Self::BadReal => f.write_str("a real value is not a finite number"),
            Self::MissingValue => f.write_str("a group code has no value"),
            Self::Truncated => f.write_str("a binary group runs past the end of the file"),
            Self::UnterminatedText => f.write_str("a binary text value is not terminated"),
            Self::UnknownGroup { code } => write!(f, "group code {code} has no known type"),
            Self::SectionWithoutName => f.write_str("a SECTION has no name"),
            Self::NestedSection => f.write_str("a SECTION inside a section"),
            Self::EndWithoutSection => f.write_str("an ENDSEC outside a section"),
            Self::UnclosedSection => f.write_str("the file ends inside a section"),
            Self::GroupOutsideSection { code } => {
                write!(f, "group {code} between sections")
            }
        }
    }
}

impl fmt::Display for DxfError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "line {}: ", self.line)?;
        match self.cause {
            DxfCause::Malformed(m) => m.fmt(f),
            DxfCause::Unsupported(Unsupported::Dwg) => {
                f.write_str("a DWG file, not a DXF (unsupported)")
            }
            DxfCause::Exhausted => f.write_str("the budget ran out"),
            DxfCause::Cancelled => f.write_str("stopped"),
        }
    }
}

impl std::error::Error for DxfError {}
