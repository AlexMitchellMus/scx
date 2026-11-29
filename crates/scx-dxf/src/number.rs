// Written for solidcorex. Apache-2.0.
//! The writer's scalar encoding (research 79 DX4): a real is spelled as the shortest decimal
//! that reads back to the same bits.
//!
//! The spelling is Rust's shortest round-trip digits for an `f64` (the `Debug` form: a
//! decimal with a point for magnitudes in `[1e-4, 1e16)`, exponent form outside), with two
//! changes: an exponent form always has a point in its mantissa and an upper-case `E`
//! (`1.0E-7`, as DXF files from other writers have it), and nothing else. [`Tokens`] parses
//! a real with Rust's correctly rounded `str::parse::<f64>`, so `parse(spell(x))` is `x`
//! bit for bit for every finite `x`, `-0.0` and the subnormals included. That is proved by
//! test over random bit patterns and the boundary values, not assumed.
//!
//! A real that is not finite has no spelling ([`spell_real`] gives `None`).
//!
//! [`Tokens`]: crate::Tokens

use scx_planar::ScalarEncoding;

/// The shortest spelling of `x` that reads back to the same bits, or `None` for a NaN or an
/// infinity.
#[must_use]
pub fn spell_real(x: f64) -> Option<String> {
    if !x.is_finite() {
        return None;
    }
    let text = format!("{x:?}");
    // Debug gives "1e-7" or "1.5e300" for the exponent form: add the point and the upper case.
    let Some((mantissa, exponent)) = text.split_once('e') else {
        return Some(text);
    };
    let mantissa = if mantissa.contains('.') {
        mantissa.to_owned()
    } else {
        format!("{mantissa}.0")
    };
    Some(format!("{mantissa}E{exponent}"))
}

/// What the writer reads back for `x`: `x` itself when it is finite, since its spelling
/// round-trips, else `None`.
fn written(x: f64) -> Option<f64> {
    spell_real(x).map(|_| x)
}

/// The smallest minor-to-major ratio DXF's `ELLIPSE` allows (the reference gives
/// `0.000001`... to 1).
pub const MIN_ELLIPSE_RATIO: f64 = 1e-6;

/// The [`ScalarEncoding`] the DXF writer certifies against: every finite scalar is written
/// exactly, so a conversion is refused only where a value is not finite or the format's own
/// limits (the ellipse ratio, the whole-turn parameter) say so.
#[must_use]
pub const fn dxf_encoding() -> ScalarEncoding {
    ScalarEncoding {
        length: written,
        dimensionless: written,
        min_ellipse_ratio: MIN_ELLIPSE_RATIO,
        // A parameter just short of a turn is written as it is: the spelling is exact, so
        // nothing is snapped.
        turn_snap_radians: 0.0,
    }
}
