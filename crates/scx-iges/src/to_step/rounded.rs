// Written for solidcorex. Apache-2.0.
//! A transformation matrix (124) written to a few digits. The format's matrices are rotations,
//! with or without a mirror, and a file rounds their entries; taken as they stand, the digits lost
//! are a slight stretch, and a wall a metre from its axis is off by more than it may be. A matrix
//! that a rotation times one scale is written as, its digits rounded or cut off or its entries
//! kept in single precision, is that motion, for every entity under it. One that differs by more
//! is the stretch it says.

use scx_num::fmath;

type M3 = [[f64; 3]; 3];
/// For each entry of a matrix the least and the greatest number written as it.
type Ends = [[[f64; 2]; 3]; 3];

/// The most a rounded entry may be off, over the scale: a file of fewer than three decimals is
/// taken at its word.
const WIDEST: f64 = 5e-4;

/// The spacing of single precision at 1. A matrix worked out in it is off by about that much over
/// its scale, however many digits are printed.
const SINGLE: f64 = 1.0 / 8_388_608.0;

/// How much of the way to an end that is off an entry may lie, less than all of it: a shear by one last
/// digit reaches that of a rotation's entries, and its rows then miss being square to each other by
/// less than numbers tell.
const INSIDE: f64 = 1e-5;

/// The rounds of the search for a motion: matrices of three to nine digits took one or two as a rule,
/// and 50 at most in a trial of some thousands.
const ROUNDS: usize = 100;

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

/// The motion that `m`, written as `written`, comes from: a rotation, mirrored if `m` mirrors,
/// times its scale, which is 1 where the digits allow it. None where no such motion is written as
/// `m`, and where `m` is one already to the last digits of a number.
///
/// A writer rounds every entry to its last digit, or keeps it in single precision, or cuts the
/// digits past the last off: one of these for the whole matrix. The motion given is written as `m`
/// in one of them, all nine entries. A stretch that is written as a motion is cannot be told from it
/// in the file, and is read as the motion; where none is found the matrix is the stretch it says.
pub(super) fn motion(m: &M3, written: [[&str; 3]; 3]) -> Option<M3> {
    let largest = m.iter().flatten().fold(0.0, |a: f64, x| a.max(x.abs()));
    if !(largest.is_normal() && largest.recip().is_normal()) {
        return None;
    }
    let units = units(written)?.map(|row| row.map(|u| u / largest));
    let m = m.map(|row| row.map(|x| x / largest));
    let one = 1.0 / largest;
    let square = m.iter().map(|r| dot(*r, *r)).sum::<f64>() / 3.0;
    if is_motion(&m, square, one * one) {
        return None;
    }
    // Each entry is within `WIDEST` of its motion's, so the nearest motion is no further than that
    // over all nine; a matrix that is further off is a stretch, whatever its digits.
    let size = square.sqrt();
    let near = nearest(&m, None);
    let off = m.iter().flatten().zip(near.iter().flatten());
    let off = off.map(|(a, b)| (a - b) * (a - b)).sum::<f64>().sqrt();
    if off.is_nan() || off > 3.1 * WIDEST * size {
        return None;
    }
    let rounded = ends(&m, &units, |u| [0.5 * u; 2], size, INSIDE);
    let single = ends(&m, &units, |_| [SINGLE * size; 2], size, INSIDE);
    let cut = |inside: f64| ends(&m, &units, |u| [0.0, u], size, inside);
    // A matrix cut off is a little small for a rotation, and passes for one rounded at that scale:
    // no scale at all comes first, however it was written. A turn by a hair has its ones written a
    // last digit short then, so there the end itself counts. Not beside two whole ones: those leave
    // no turn, and the third is short by a stretch.
    let whole = |x: &&f64| x.abs() >= one * (1.0 - 4.0 * f64::EPSILON);
    let short = if m.iter().flatten().filter(whole).count() < 2 {
        0.0
    } else {
        INSIDE
    };
    let motion = [rounded, single, cut(short)]
        .iter()
        .find_map(|e| fitting(&m, e, Some(one)))
        .or_else(|| {
            [rounded, single, cut(INSIDE)]
                .iter()
                .find_map(|e| fitting(&m, e, None))
        })?;
    Some(motion.map(|row| row.map(|x| x * largest)))
}

/// For each entry of `m` the numbers a writer writes as it, by how far they may lie from it towards 0
/// and away from it, for the unit of its last digit. The number at an end that is off is written
/// as the next one, so such an end is further in by the share `inside` of the way; one that is `m`'s
/// own entry is not.
fn ends(m: &M3, units: &M3, past: impl Fn(f64) -> [f64; 2], size: f64, inside: f64) -> Ends {
    let mut ends: Ends = [[[0.0; 2]; 3]; 3];
    let entries = m.iter().flatten().zip(units.iter().flatten());
    for (to, (&x, &u)) in ends.iter_mut().flatten().zip(entries) {
        let [less, more] = past(u).map(|e| (1.0 - inside) * e.min(WIDEST * size));
        *to = if x > 0.0 {
            [x - less, x + more]
        } else if x < 0.0 {
            [x - more, x + less]
        } else {
            [-more, more]
        };
    }
    ends
}

/// The rotation, mirrored or not, times one scale that is nearest to `m`, which is a thousandth or
/// so off one: of the scale `scale`, or of its own.
fn nearest(m: &M3, scale: Option<f64>) -> M3 {
    let size = (m.iter().map(|r| dot(*r, *r)).sum::<f64>() / 3.0).sqrt();
    // Newton's steps, `r (3 - r^T r) / 2`: what is left of an error `e` is about `e e`.
    let mut r = m.map(|row| row.map(|x| x / size));
    for _ in 0..4 {
        let columns = turned(&r);
        let products = columns.map(|a| columns.map(|b| dot(a, b)));
        r = r.map(|row| {
            let ([x, y, z], [a, b, c]) = (row, products.map(|p| dot(row, p)));
            [1.5 * x - 0.5 * a, 1.5 * y - 0.5 * b, 1.5 * z - 0.5 * c]
        });
    }
    let scale =
        scale.unwrap_or_else(|| r.iter().zip(m).map(|(a, b)| dot(*a, *b)).sum::<f64>() / 3.0);
    r.map(|row| row.map(|x| x * scale))
}

/// A motion whose nine entries all lie within `ends`, found from `m`; none where the search finds
/// none, which is no proof that there is none.
///
/// The search is Douglas and Rachford's for a place in two sets, the motions and the matrices
/// within `ends`: where the two share more than a boundary it ends at one after a few rounds.
fn fitting(m: &M3, ends: &Ends, scale: Option<f64>) -> Option<M3> {
    let within = |m: &M3| -> M3 {
        let mut m = *m;
        for (x, [low, high]) in m.iter_mut().flatten().zip(ends.iter().flatten()) {
            *x = x.max(*low).min(*high);
        }
        m
    };
    let mut from = *m;
    for _ in 0..ROUNDS {
        let motion = nearest(&from, scale);
        let held = within(&motion);
        let apart = motion.iter().flatten().zip(held.iter().flatten());
        if apart.fold(0.0, |a: f64, (x, y)| a.max((x - y).abs())) <= 4e-15 {
            return Some(motion);
        }
        let mut over = from;
        for (o, x) in over.iter_mut().flatten().zip(motion.iter().flatten()) {
            *o = 2.0 * x - *o;
        }
        let over = within(&over);
        let steps = over.iter().flatten().zip(motion.iter().flatten());
        for (f, (o, x)) in from.iter_mut().flatten().zip(steps) {
            *f += o - x;
        }
    }
    None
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
