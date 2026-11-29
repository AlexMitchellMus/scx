// Written for solidcorex. Apache-2.0.
//! Names as the bytes the file holds, and their decoding on request.
//!
//! A DXF file before R2007 (`$ACADVER` below `AC1021`) writes text in the code page its
//! `$DWGCODEPAGE` names; from R2007 text is UTF-8. The reader never decodes: a [`RawName`] is
//! the bytes, and [`Drawing::encoding`](crate::Drawing::encoding) with [`decode`] turns them
//! into a string when the caller asks.

use core::fmt;

use scx_num::error::ErrorKind;

/// A name or text value as the bytes of the file: a layer, a block.
#[derive(Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct RawName(pub Vec<u8>);

impl RawName {
    /// The bytes.
    #[must_use]
    pub fn as_bytes(&self) -> &[u8] {
        &self.0
    }

    /// Whether the two names are equal when ASCII letters are taken without case (how
    /// `AutoCAD` matches block and layer names).
    #[must_use]
    pub fn eq_ignore_ascii_case(&self, other: &[u8]) -> bool {
        self.0.eq_ignore_ascii_case(other)
    }
}

/// The `$DWGCODEPAGE` a file names.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum CodePage {
    /// `ASCII`, `US-ASCII`.
    Ascii,
    /// `ISO8859-1`, `ISO8859_1`, `LATIN1`.
    Latin1,
    /// `ANSI_1252`.
    Windows1252,
    /// `UTF-8`, `UTF8`.
    Utf8,
    /// Any other name, as read: its bytes are kept, and decoding says it is not supported.
    Other(RawName),
}

impl CodePage {
    /// The code page a `$DWGCODEPAGE` value names (compared without ASCII case).
    #[must_use]
    pub fn from_name(name: &[u8]) -> Self {
        const NAMES: [(&[u8], CodePage); 9] = [
            (b"ASCII", CodePage::Ascii),
            (b"US-ASCII", CodePage::Ascii),
            (b"ISO8859-1", CodePage::Latin1),
            (b"ISO8859_1", CodePage::Latin1),
            (b"LATIN1", CodePage::Latin1),
            (b"ANSI_1252", CodePage::Windows1252),
            (b"UTF-8", CodePage::Utf8),
            (b"UTF8", CodePage::Utf8),
            (b"ANSI_65001", CodePage::Utf8),
        ];
        NAMES
            .iter()
            .find(|(n, _)| n.eq_ignore_ascii_case(name))
            .map_or_else(|| Self::Other(RawName(name.to_vec())), |(_, c)| c.clone())
    }
}

/// How a file's text bytes are to be read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Encoding {
    /// Seven-bit ASCII: any byte above 127 is an error (no code page was declared).
    Ascii,
    /// ISO 8859-1: every byte is the code point of the same value.
    Latin1,
    /// Windows 1252.
    Windows1252,
    /// UTF-8.
    Utf8,
}

/// Why bytes are not text.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum DecodeError {
    /// The file names a code page this crate has no table for.
    UnsupportedCodePage,
    /// A byte above 127 in text with no declared code page.
    NonAscii {
        /// Its offset in the bytes.
        offset: usize,
    },
    /// A byte the code page does not define (Windows 1252 has five holes).
    Undefined {
        /// Its offset in the bytes.
        offset: usize,
    },
    /// Bytes that are not UTF-8.
    InvalidUtf8 {
        /// The offset of the first bad byte.
        offset: usize,
    },
    /// A `\U+XXXX` escape naming a surrogate or a value above U+10FFFF.
    BadEscape {
        /// The offset of the backslash.
        offset: usize,
    },
}

impl DecodeError {
    /// [`ErrorKind::Refused`] for bytes that are not text, [`ErrorKind::Unsupported`] for a
    /// code page without a table.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        match self {
            Self::UnsupportedCodePage => ErrorKind::Unsupported,
            _ => ErrorKind::Refused,
        }
    }
}

impl fmt::Display for DecodeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnsupportedCodePage => f.write_str("the file's code page has no table here"),
            Self::NonAscii { offset } => {
                write!(f, "byte {offset} is not ASCII and no code page is declared")
            }
            Self::Undefined { offset } => write!(f, "byte {offset} is undefined in the code page"),
            Self::InvalidUtf8 { offset } => write!(f, "byte {offset} is not UTF-8"),
            Self::BadEscape { offset } => {
                write!(f, "the escape at byte {offset} is not a character")
            }
        }
    }
}

impl std::error::Error for DecodeError {}

/// Windows 1252 for bytes `0x80..=0x9F`; `'\0'` marks the five undefined ones.
const CP1252_HIGH: [char; 32] = [
    '\u{20AC}', '\0', '\u{201A}', '\u{0192}', '\u{201E}', '\u{2026}', '\u{2020}', '\u{2021}',
    '\u{02C6}', '\u{2030}', '\u{0160}', '\u{2039}', '\u{0152}', '\0', '\u{017D}', '\0', '\0',
    '\u{2018}', '\u{2019}', '\u{201C}', '\u{201D}', '\u{2022}', '\u{2013}', '\u{2014}', '\u{02DC}',
    '\u{2122}', '\u{0161}', '\u{203A}', '\u{0153}', '\0', '\u{017E}', '\u{0178}',
];

/// The character a single byte of a one-byte encoding stands for.
fn one_byte(b: u8, enc: Encoding, offset: usize) -> Result<char, DecodeError> {
    match (enc, b) {
        (_, 0..=0x7F) | (Encoding::Latin1, _) | (Encoding::Windows1252, 0xA0..=0xFF) => {
            Ok(char::from(b))
        }
        (Encoding::Windows1252, _) => {
            let c = CP1252_HIGH
                .get(usize::from(b) - 0x80)
                .copied()
                .unwrap_or('\0');
            if c == '\0' {
                Err(DecodeError::Undefined { offset })
            } else {
                Ok(c)
            }
        }
        _ => Err(DecodeError::NonAscii { offset }),
    }
}

/// The value of a `\U+XXXX` escape at the start of `rest` (the escape the format uses for a
/// character outside the code page), with its length in bytes.
fn escape(rest: &[u8]) -> Option<(u32, usize)> {
    let digits = rest.strip_prefix(b"\\U+")?.get(..4)?;
    let mut v = 0u32;
    for &d in digits {
        v = v * 16 + char::from(d).to_digit(16)?;
    }
    Some((v, 7))
}

/// Decodes `bytes` as `enc`, and the format's `\U+XXXX` escapes (in every encoding).
///
/// # Errors
///
/// [`DecodeError`]: a byte the encoding does not define, bytes that are not UTF-8, or an
/// escape that is not a character.
pub fn decode(bytes: &[u8], enc: Encoding) -> Result<String, DecodeError> {
    let mut out = String::with_capacity(bytes.len());
    let mut at = 0usize;
    while let Some(rest) = bytes.get(at..) {
        let Some(&b) = rest.first() else { break };
        if b == b'\\'
            && let Some((v, n)) = escape(rest)
        {
            out.push(char::from_u32(v).ok_or(DecodeError::BadEscape { offset: at })?);
            at += n;
            continue;
        }
        if enc == Encoding::Utf8 {
            // The longest valid prefix up to the next backslash.
            let stop = rest
                .iter()
                .skip(1)
                .position(|&c| c == b'\\')
                .map_or(rest.len(), |p| p + 1);
            let chunk = rest.get(..stop).unwrap_or(rest);
            match core::str::from_utf8(chunk) {
                Ok(s) => out.push_str(s),
                Err(e) => {
                    return Err(DecodeError::InvalidUtf8 {
                        offset: at + e.valid_up_to(),
                    });
                }
            }
            at += chunk.len();
        } else {
            out.push(one_byte(b, enc, at)?);
            at += 1;
        }
    }
    Ok(out)
}
