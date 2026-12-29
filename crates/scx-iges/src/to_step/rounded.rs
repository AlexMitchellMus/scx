// Written for solidcorex. Apache-2.0.
//! A transformation matrix (124) written to a few digits. The format's matrices are rotations,
//! with or without a mirror, and a file rounds their entries; taken as they stand, the digits lost
//! are a slight stretch, and a wall a metre from its axis is off by more than it may be. A matrix
//! that a rotation times one scale is written as, its digits rounded or cut off or its entries
//! kept in single precision, is that motion, for every entity under it. One that differs by more
//! is the stretch it says.

use scx_num::fmath;

type M3 = [[f64; 3]; 3];
/// For each entry of a matrix the least and the greatest number it may stand for.
type Ends = [[[f64; 2]; 3]; 3];

/// The most a rounded entry may be off, over the scale: a file of fewer than three decimals is
/// taken at its word.
const WIDEST: f64 = 5e-4;

/// The spacing of single precision at 1. A matrix worked out in it is off by about that much over
/// its scale, however many digits are printed.
const SINGLE: f64 = 1.0 / 8_388_608.0;

/// The powers of ten of the last digit the real `s` is written with and of its first one that is
/// not 0 (none in a zero).
fn places(s: &str) -> Option<(i32, Option<i32>)> {
    let s = s.trim();
    let (mantissa, exponent) = match s.split_once(['E', 'e', 'D', 'd']) {
        Some((m, e)) => (m, e.trim().parse::<i32>().ok()?),
        None => (s, 0),
    };
    let (whole, part) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    let last = exponent.checked_sub(i32::try_from(part.len()).ok()?)?;
    let first = whole
        .bytes()
        .chain(part.bytes())
        .rev()
        .enumerate()
        .filter(|(_, c)| (b'1'..=b'9').contains(c))
        .last();
    let first = match first {
        Some((i, _)) => Some(last.checked_add(i32::try_from(i).ok()?)?),
        None => None,
    };
    Some((last, first))
}

/// One in the last digit kept of each entry, for the digits in `written`. A writer keeps either
/// so many decimals or so many significant digits, and may drop the zeros at the end of any entry:
/// the matrix' longest entry says how many it keeps.
fn units(written: [[&str; 3]; 3]) -> Option<M3> {
    let mut at = [[(0, None); 3]; 3];
    for (to, from) in at.iter_mut().flatten().zip(written.iter().flatten()) {
        *to = places(from)?;
    }
    let all = || at.iter().flatten();
    let finest = all().map(|p| p.0).min()?;
    let digits = all().filter_map(|&(last, first)| first?.checked_sub(last));
    let digits = digits.max()?;
    Some(at.map(|row| {
        row.map(|(last, first)| {
            let kept = first.map_or(finest, |f| finest.max(f.saturating_sub(digits)));
            fmath::powi(10.0, last.min(kept))
        })
    }))
}

/// Rows for columns.
fn turned<T: Copy>(m: &[[T; 3]; 3]) -> [[T; 3]; 3] {
    let [[a, b, c], [d, e, f], [g, h, i]] = *m;
    [[a, d, g], [b, e, h], [c, f, i]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The motion that `m`, written as `written`, comes from: the nearest rotation, mirrored if `m`
/// mirrors, times its scale, which is 1 where the digits allow it. None where no such motion is
/// written as `m`, and where `m` is one already to the last digits of a number.
///
/// A writer rounds every entry, to its last digit or to single precision, or cuts the digits past
/// the last off. A stretch no larger than that cannot be told from it in the file, and is read as
/// the motion.
pub(super) fn motion(m: &M3, written: [[&str; 3]; 3]) -> Option<M3> {
    let largest = m.iter().flatten().fold(0.0, |a: f64, x| a.max(x.abs()));
    if !(largest.is_normal() && largest.recip().is_normal()) {
        return None;
    }
    let units = units(written)?.map(|row| row.map(|u| u / largest));
    let m = m.map(|row| row.map(|x| x / largest));
    let one = (1.0 / largest) * (1.0 / largest);
    let square = m.iter().map(|r| dot(*r, *r)).sum::<f64>() / 3.0;
    if is_motion(&m, square, one) {
        return None;
    }
    let size = square.sqrt();
    // How far the number written may lie past an entry of `m`, towards 0 and away from it.
    let within = |past: fn(f64, f64) -> [f64; 2]| {
        let mut ends: Ends = [[[0.0; 2]; 3]; 3];
        let entries = m.iter().flatten().zip(units.iter().flatten());
        for (to, (&x, &u)) in ends.iter_mut().flatten().zip(entries) {
            let [less, more] = past(u, size).map(|e| e.min(WIDEST * size));
            *to = if x > 0.0 {
                [x - less, x + more]
            } else if x < 0.0 {
                [x - more, x + less]
            } else {
                [-more, more]
            };
        }
        ends
    };
    let rounded = squares(&within(|u, size| [(0.5 * u).max(SINGLE * size); 2]));
    let cut = squares(&within(|u, _| [0.0, u]));
    // A matrix cut off is a little small for a rotation, and passes for one rounded at that scale:
    // no scale at all comes first, however it was written.
    let both = || [rounded, cut].into_iter().flatten();
    let scale = if both().any(|[low, high]| low <= one && one <= high) {
        one.sqrt()
    } else {
        let [low, high] = both().next()?;
        square.clamp(low, high).sqrt()
    };

    // To the nearest rotation by Newton's steps, `r (3 - r^T r) / 2`: what is left of an error
    // `e` is about `e e`, and it starts at 1e-3 or less.
    let mut r = m.map(|row| row.map(|x| x / size));
    for _ in 0..4 {
        let columns = turned(&r);
        let products = columns.map(|a| columns.map(|b| dot(a, b)));
        r = r.map(|row| {
            let ([x, y, z], [a, b, c]) = (row, products.map(|p| dot(row, p)));
            [1.5 * x - 0.5 * a, 1.5 * y - 0.5 * b, 1.5 * z - 0.5 * c]
        });
    }
    Some(r.map(|row| row.map(|x| x * scale * largest)))
}

/// Whether `m` is a rotation times the root of `square` as far as numbers go, and `square` is
/// `one` or plainly another scale's.
fn is_motion(m: &M3, square: f64, one: f64) -> bool {
    let columns = turned(m);
    let mut off = 0.0_f64;
    for (i, a) in columns.iter().enumerate() {
        for (j, b) in columns.iter().enumerate() {
            off = off.max((dot(*a, *b) - if i == j { square } else { 0.0 }).abs());
        }
    }
    let near = (square - one).abs();
    off <= 1e-12 * square && (near <= 1e-12 * one || near > 4.0 * WIDEST * one)
}

/// The least and the greatest square of the scale of a rotation, mirrored or not, times one scale
/// whose entries lie within `ends`. The rows of such a matrix, and its columns, have one square
/// and are square to each other.
fn squares(ends: &Ends) -> Option<[f64; 2]> {
    let (mut low, mut high, mut wide) = (0.0_f64, f64::INFINITY, 0.0_f64);
    for rows in [*ends, turned(ends)] {
        for (i, p) in rows.iter().enumerate() {
            for (j, q) in rows.iter().enumerate().skip(i) {
                // the least and the greatest product of the two, and a little for rounding here
                let (mut from, mut to) = (-4e-15, 4e-15);
                for (&[a, b], &[c, d]) in p.iter().zip(q) {
                    let all = if i != j {
                        [a * c, a * d, b * c, b * d]
                    } else if a <= 0.0 && b >= 0.0 {
                        [0.0, a * a, b * b, 0.0]
                    } else {
                        [a * a, b * b, a * a, b * b]
                    };
                    from += all.into_iter().fold(f64::INFINITY, f64::min);
                    to += all.into_iter().fold(f64::NEG_INFINITY, f64::max);
                }
                if i == j {
                    (low, high, wide) = (low.max(from), high.min(to), wide.max(to - from));
                } else if from > 0.0 || to < 0.0 {
                    return None;
                }
            }
        }
    }
    // Two rows that agree on a scale only at the very ends of what their digits allow are one row
    // written a whole last digit longer than the other: a stretch.
    let at_the_ends = high - low <= 1e-3 * wide;
    (!at_the_ends).then_some([low, high])
}
