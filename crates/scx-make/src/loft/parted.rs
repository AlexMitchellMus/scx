// Written for solidcorex. Apache-2.0.
//! Whether the walls' corners stay apart on a guided loft's skin between its wires (row `PF4923`).
//!
//! A station that keeps the loft's side planes is sized as its rails ask, down to any width
//! ([`rails`](super::rails)). The rails hold the skin within the tolerance, and that says nothing of a
//! width smaller than the tolerance: between two stations of the right width the skin's opposite walls can go through
//! each other and back, though every station is right and every rail is held. The search for a skin
//! that passes through itself ([`super::passes`]) sees that only where they go past each other by more
//! than twice the zone.
//!
//! So it is proved, on the skin itself ([`parted`]). The line at each corner between two walls is a
//! curve across the skin. For two such lines, between two neighbouring wires, let `e` be the unit way
//! from the one to the other, its mean at the two wires. Their difference along `e` is a polynomial (over
//! a positive weight), and where its Bernstein coefficients, halved up to [`HALVED`] times, are all more
//! than the zone, the two corners neither meet nor change places there. A station sized along one line
//! alone is thinned along it only, and the sides that shrink run along it from corner to corner. A stretch
//! where some pair is not proved gets a station, as one where a rail is not held does.
//!
//! Two corners that meet at a section meet there on the skin: the last coefficient is left out at that
//! end, and the others are to be positive.
//!
//! Not read: what a wall does between its corners, and a section thinned along a way that no two of its
//! corners lie along (a triangle to a line through none of its sides).

use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Vec3;
use scx_nurbs::bezier::{bezier_spans, binomial, split};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};

use super::error::{LoftDefect, LoftError, LoftRefusal};
use super::guide::pay;

/// How often a piece of the skin between two wires is halved to prove two corners apart on it.
const HALVED: u32 = 4;
/// What the coefficients' rounding is taken as, over the size of the points.
const ROUNDING: f64 = 256.0 * f64::EPSILON;

/// A corner's line over a part of one stretch: homogeneous Bernstein coefficients.
type Line = Vec<[f64; 4]>;

/// The stretches between two wires of `skin`, at the parameters `v` and the `places` (span and share
/// of it) of a guided loft, on which two of its `corners` (the lines at `u` 0, 1 and so on) are not
/// proved to be farther apart than the zone `asked` gives for their span; a span it gives none for is
/// not read.
///
/// # Errors
///
/// [`LoftRefusal::WidthLost`] where two corners are within the zone of each other on a station: no more
/// stations change that. `budget` and `stop`, asked for each corner and each pair of them.
// perf: asked once the rails are held, of the spans that keep their side planes (PF4923): a line
// for each corner, and a handful of products for each pair of them and each stretch.
pub(super) fn parted(
    skin: &NurbsSurface<3>,
    corners: usize,
    (v, places): (&[f64], &[(usize, f64)]),
    asked: &dyn Fn(usize) -> Option<f64>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<usize>, LoftError> {
    // (the last wire is at its span's end, and begins no stretch)
    let begins = places.split_last().map_or(&[][..], |(_, begins)| begins);
    if !begins.iter().any(|&(span, _)| asked(span).is_some()) {
        return Ok(Vec::new());
    }
    let net = skin.points();
    let size = (net.points().iter().flatten()).fold(0.0_f64, |m, x| m.max(x.abs()));
    let mut lines = Vec::with_capacity(corners);
    for corner in 0..corners {
        pay(net.points().len(), budget, stop)?;
        lines.push(line(skin, corner as f64, v)?);
    }
    let mut open = Vec::new();
    for (i, a) in lines.iter().enumerate() {
        for b in lines.iter().skip(i + 1) {
            pay(v.len(), budget, stop)?;
            for (k, (a, b)) in a.iter().zip(b).enumerate() {
                let Some(&(span, f)) = begins.get(k) else {
                    continue;
                };
                let Some(zone) = asked(span) else { continue };
                let least = zone + ROUNDING * size;
                let last = places.get(k + 1).is_none_or(|p| p.0 != span || p.1 == 1.0);
                let first = |l: &[Line]| l.first().and_then(|l| l.first()).copied();
                let end = |l: &[Line]| l.last().and_then(|l| l.last()).copied();
                let (Some(from), Some(to)) = (step(first(a), first(b)), step(end(a), end(b)))
                else {
                    return Err(LoftError::Defect(LoftDefect::Matching));
                };
                let meets = [from, to].map(|d| d.length() <= least);
                if (meets[0] && f != 0.0) || (meets[1] && !last) {
                    return Err(LoftError::Refused(LoftRefusal::WidthLost {
                        span,
                        wires: v.len(),
                    }));
                }
                // together at both sections and at no station between: they are one line there
                if meets == [true; 2] {
                    continue;
                }
                let least = if meets == [false; 2] {
                    least
                } else {
                    ROUNDING * size
                };
                let pieces = a.len();
                let apart = (from + to).normalized().is_some_and(|e| {
                    a.iter().zip(b).enumerate().all(|(n, (a, b))| {
                        let met = [meets[0] && n == 0, meets[1] && n + 1 == pieces];
                        clear(&along(a, b, *e, least), met, HALVED)
                    })
                });
                if !apart {
                    open.push(k);
                }
            }
        }
    }
    open.sort_unstable();
    open.dedup();
    Ok(open)
}

/// The line of `skin` at `u`, cut at its knots and at the wires' parameters `v`: its pieces between
/// each two wires.
fn line(skin: &NurbsSurface<3>, u: f64, v: &[f64]) -> Result<Vec<Vec<Line>>, LoftError> {
    let lost = || LoftError::Defect(LoftDefect::Matching);
    let curve = skin.iso(ParamAxis::U, u)?;
    let spans = bezier_spans(&curve).ok_or_else(lost)?;
    let mut knots: Vec<f64> = curve.knot_vector().breakpoints().map(|(k, _)| k).collect();
    knots.dedup();
    let mut stretches = vec![Vec::new(); v.len().saturating_sub(1)];
    for (span, ends) in spans.into_iter().zip(knots.windows(2)) {
        let &[mut lo, hi] = ends else { continue };
        let mut rest: Line = span
            .into_iter()
            .map(|([x, y, z], w)| [x, y, z, w])
            .collect();
        // the stretch `lo` is in, and those that begin before `hi`
        let mut k = v.partition_point(|&at| at <= lo).saturating_sub(1);
        while let Some(&cut) = v.get(k + 1).filter(|&&cut| cut < hi) {
            let (below, above) = split(&rest, (cut - lo) / (hi - lo))?;
            stretches.get_mut(k).ok_or_else(lost)?.push(below);
            (rest, lo, k) = (above, cut, k + 1);
        }
        let k = k.min(stretches.len().saturating_sub(1));
        stretches.get_mut(k).ok_or_else(lost)?.push(rest);
    }
    Ok(stretches)
}

/// From one homogeneous point to the other.
fn step(a: Option<[f64; 4]>, b: Option<[f64; 4]>) -> Option<Vec3> {
    let at = |p: [f64; 4]| Vec3::new(p[0], p[1], p[2]) * (1.0 / p[3]);
    Some(at(b?) - at(a?))
}

/// The Bernstein coefficients of `(b - a) . e - least` times the two lines' weights, which are
/// positive: its sign is theirs.
fn along(a: &Line, b: &Line, e: Vec3, least: f64) -> Vec<[f64; 1]> {
    let dot = |p: &[f64; 4]| p[0] * e.x + p[1] * e.y + p[2] * e.z;
    if a.iter().chain(b).all(|p| p[3] == 1.0) {
        return a
            .iter()
            .zip(b)
            .map(|(a, b)| [dot(b) - dot(a) - least])
            .collect();
    }
    let p = a.len().saturating_sub(1);
    let of = |n: usize, k: usize| binomial(n, k).unwrap_or(f64::NAN);
    (0..=2 * p)
        .map(|k| {
            let terms = a.iter().enumerate().filter_map(|(i, a)| {
                let j = k.checked_sub(i)?;
                let b = b.get(j)?;
                let part = dot(b) * a[3] - dot(a) * b[3] - least * a[3] * b[3];
                Some(of(p, i) * of(p, j) * part)
            });
            [terms.sum::<f64>() / of(2 * p, k)]
        })
        .collect()
}

/// Whether the polynomial of the Bernstein `coefficients` is proved positive, but at an end where it is
/// `met`, 0 there. Not a number is no proof.
fn clear(coefficients: &[[f64; 1]], met: [bool; 2], halvings: u32) -> bool {
    let n = coefficients.len();
    let skipped = |i: usize| (met[0] && i == 0) || (met[1] && i + 1 == n);
    if (coefficients.iter().enumerate()).all(|(i, c)| skipped(i) || c[0] > 0.0) {
        return true;
    }
    // an end that is not more than 0 stays so however it is halved
    let ends = [
        (0, coefficients.first()),
        (n.saturating_sub(1), coefficients.last()),
    ];
    if halvings == 0
        || ends
            .iter()
            .any(|&(i, c)| !skipped(i) && c.is_none_or(|c| c[0] <= 0.0))
    {
        return false;
    }
    split(coefficients, 0.5).is_ok_and(|(below, above)| {
        clear(&below, [met[0], false], halvings - 1) && clear(&above, [false, met[1]], halvings - 1)
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_num::vector3d::Vec3;
    use scx_nurbs::bezier::bernstein;

    use super::{Line, along, clear};

    /// The coefficients along a way are the difference of the two points there, less the least,
    /// times both weights: read back at 0.3 on lines of uneven weights, and on plain ones.
    #[test]
    fn the_coefficients_are_the_lines_difference() {
        let at = |l: &[[f64; 4]], t: f64| {
            let of = |k: usize| -> f64 {
                (l.iter().enumerate())
                    .map(|(i, p)| p[k] * bernstein(l.len() - 1, i, t).unwrap())
                    .sum()
            };
            [of(0), of(1), of(2), of(3)]
        };
        let weighted = |w: [f64; 3], x: [f64; 3]| -> Line {
            (w.iter().zip(x))
                .map(|(&w, x)| [w * x, w * 2.0 * x, w, w])
                .collect()
        };
        let e = Vec3::new(0.6, 0.8, 0.0);
        for w in [[1.0, 0.5, 2.0], [1.0; 3]] {
            let (a, b) = (weighted(w, [0.0, 1.0, -2.0]), weighted(w, [3.0, 1.5, 4.0]));
            let c = along(&a, &b, e, 0.25);
            let degree = c.len() - 1;
            let got: f64 = (c.iter().enumerate())
                .map(|(i, c)| c[0] * bernstein(degree, i, 0.3).unwrap())
                .sum();
            let (p, q) = (at(&a, 0.3), at(&b, 0.3));
            let dot = |p: [f64; 4]| (p[0] * e.x + p[1] * e.y) / p[3];
            let want = (dot(q) - dot(p) - 0.25) * p[3] * q[3];
            assert!((got - want).abs() <= 1e-12, "{w:?}: {got} vs {want}");
        }
    }

    /// A polynomial over 0 everywhere is proved so by halving where its coefficients are not, and one
    /// that dips under 0 or touches it is not; at an end where the corners meet only the rest counts.
    #[test]
    fn a_dip_is_told_from_a_low_coefficient() {
        let proved = |c: [f64; 3], met| clear(&c.map(|c| [c]), met, 4);
        assert!(proved([1.0, -0.5, 1.0], [false; 2]));
        assert!(!proved([1.0, -1.0, 1.0], [false; 2]));
        assert!(!proved([1.0, -1.1, 1.0], [false; 2]));
        assert!(!proved([1.0, 1.0, 0.0], [false; 2]));
        assert!(proved([1.0, 1.0, 0.0], [false, true]));
        assert!(!proved([1.0, -1.0, 0.0], [false, true]));
        assert!(!proved([1.0, f64::NAN, 1.0], [false; 2]));
    }
}
