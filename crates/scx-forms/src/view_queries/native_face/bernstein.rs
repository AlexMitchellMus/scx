// Written for solidcorex. Apache-2.0.
// Ported from solidcore `.../eval/ray_tensor.rs` (`blend`, `Search::split`, `halve_curve`,
// `split_native_tensor`, `value_in_place`) and `.../eval/ray_spline.rs`
// (`trim_parity_through`) (pin ba1011fe0d, #26471 and before). Changes: the pin's `Interval`
// is `Ivl` with its one-ulp operations; its `ProofError`/`SplineError` refusals are
// `FormsError::Invalid`; the scratch rows are vectors. scx's picking proofs
// (`scx_bodyq::pick`) replaced the pin's ray search, so only what the native face reads is
// here.
//! De Casteljau on outward-enclosed homogeneous Bernstein coefficients: the splits and
//! values the region proofs take, and the parity of a trim against a ray.

use scx_num::budget::Budget;
use scx_num::eft::two_sum;
use scx_num::interval::Ivl;

use super::{Control, MAX_DEGREE, Result, bad, ivl, spend, zip};

/// One de Casteljau level over `t` in place: `row[i] = (1 - t) row[i] + t row[i + 1]`. An
/// interval `t` takes the hull of its two ends' blends (the blend is affine in `t`); the
/// halves of two exact coefficients are exact where their sum is.
fn blend(row: &mut [Control], t: Ivl) {
    let low = ivl::at(t.lo);
    let high = ivl::at(t.hi);
    let low_complement = ivl::at(1.0).sub_ulp(low);
    let high_complement = ivl::at(1.0).sub_ulp(high);
    for i in 1..row.len() {
        let Some(&b) = row.get(i) else { break };
        let Some(a) = row.get_mut(i - 1) else { break };
        *a = zip(*a, b, |a, b| {
            if t.lo == 0.5 && t.hi == 0.5 && a.lo == a.hi && b.lo == b.hi {
                let (ha, hb) = (a.lo * 0.5, b.lo * 0.5);
                if ha * 2.0 == a.lo && hb * 2.0 == b.lo {
                    let (middle, residual) = two_sum(ha, hb);
                    if middle.is_finite() && residual == 0.0 {
                        return ivl::at(middle);
                    }
                }
            }
            let first = a.mul_ulp(low_complement).add_ulp(b.mul_ulp(low));
            if t.lo == t.hi {
                return first;
            }
            first.hull(a.mul_ulp(high_complement).add_ulp(b.mul_ulp(high)))
        });
    }
}

/// The two restrictions of a `size[0]` by `size[1]` net (u fastest) at `fraction` of
/// `axis` (the pin's `Search::split`).
fn split_lines(
    net: &[Control],
    size: [usize; 2],
    axis: usize,
    fraction: Ivl,
    budget: &mut Budget,
) -> Result<[Vec<Control>; 2]> {
    let invalid = || bad("invalid Form Bernstein net");
    let count = *size.get(axis).ok_or_else(invalid)?;
    let lines = *size.get(1 - axis).ok_or_else(invalid)?;
    spend(budget, 8 * lines * count * count)?;
    let mut left = vec![[ivl::ZERO; 4]; net.len()];
    let mut right = vec![[ivl::ZERO; 4]; net.len()];
    let [nu, _] = size;
    for line in 0..lines {
        let index = |i| {
            if axis == 0 {
                line * nu + i
            } else {
                i * nu + line
            }
        };
        let mut row = (0..count)
            .map(|i| net.get(index(i)).copied().ok_or_else(invalid))
            .collect::<Result<Vec<_>>>()?;
        *left.get_mut(index(0)).ok_or_else(invalid)? = *row.first().ok_or_else(invalid)?;
        *right.get_mut(index(count - 1)).ok_or_else(invalid)? =
            *row.get(count - 1).ok_or_else(invalid)?;
        for level in 1..count {
            let n = count - level;
            blend(row.get_mut(..=n).ok_or_else(invalid)?, fraction);
            *left.get_mut(index(level)).ok_or_else(invalid)? = *row.first().ok_or_else(invalid)?;
            *right.get_mut(index(n - 1)).ok_or_else(invalid)? =
                *row.get(n - 1).ok_or_else(invalid)?;
        }
    }
    Ok([left, right])
}

/// The two halves of an enclosed Bézier curve.
pub(super) fn halve_curve(controls: &[Control], budget: &mut Budget) -> Result<[Vec<Control>; 2]> {
    if !(2..=MAX_DEGREE + 1).contains(&controls.len()) {
        return Err(bad("invalid Form Bernstein net"));
    }
    split_lines(controls, [controls.len(), 1], 0, ivl::at(0.5), budget)
}

/// Both restrictions of a positive-weight tensor net of `size` (u fastest) at the chart
/// `fraction` of `axis`.
pub(super) fn split_native_tensor(
    controls: &[Control],
    size: [usize; 2],
    axis: usize,
    fraction: Ivl,
    budget: &mut Budget,
) -> Result<[Vec<Control>; 2]> {
    if axis > 1
        || size.iter().any(|n| !(2..=MAX_DEGREE + 1).contains(n))
        || size[0] * size[1] != controls.len()
    {
        return Err(bad("invalid Form Bernstein net"));
    }
    split_lines(controls, size, axis, fraction, budget)
}

/// The curve's value at `t` by de Casteljau in `row`, which it overwrites.
pub(super) fn value_in_place(row: &mut [Control], t: Ivl) -> Option<Control> {
    for n in (2..=row.len()).rev() {
        blend(row.get_mut(..n)?, t);
    }
    row.first().copied()
}

/// Whether a positive-weight enclosed trim crosses the ray from `at` along `+axis` an odd
/// number of times (half-open in the other coordinate); `None` where `levels` halvings
/// cannot tell (the pin's `ray_spline::trim_parity_through`).
pub(super) fn parity_through(
    controls: &[Control],
    query: [Ivl; 2],
    at: [f64; 2],
    axis: usize,
    levels: usize,
    budget: &mut Budget,
) -> Result<Option<bool>> {
    let invalid = || bad("invalid Form trim parity spline");
    if axis > 1 {
        return Err(invalid());
    }
    spend(budget, 8 * controls.len())?;
    let (Some(first), Some(last)) = (controls.first(), controls.last()) else {
        return Err(invalid());
    };
    let bounds = controls.iter().fold(
        [first[0].div_ulp(first[3]), first[1].div_ulp(first[3])],
        |[u, v], &[x, y, _, w]| [u.hull(x.div_ulp(w)), v.hull(y.div_ulp(w))],
    );
    if bounds.iter().any(|b| !b.is_finite()) {
        return Ok(None);
    }
    if bounds
        .iter()
        .zip(query)
        .any(|(a, b)| ivl::intersect(*a, b).is_none())
    {
        let other = 1 - axis;
        let (bx, by, ax, ay) = (
            *bounds.get(axis).ok_or_else(invalid)?,
            *bounds.get(other).ok_or_else(invalid)?,
            *at.get(axis).ok_or_else(invalid)?,
            *at.get(other).ok_or_else(invalid)?,
        );
        if bx.hi < ax || by.hi <= ay || by.lo > ay {
            return Ok(Some(false));
        }
        if bx.lo > ax {
            // The whole positive-weight path is on the ray's side: it deforms into its end
            // chord without crossing the probe, so its parity is the chord's.
            let above = |p: &Control| {
                let t = p.get(other)?.div_ulp(p[3]);
                if t.lo > ay {
                    Some(true)
                } else if t.hi <= ay {
                    Some(false)
                } else {
                    None
                }
            };
            if let (Some(a), Some(b)) = (above(first), above(last)) {
                return Ok(Some(a != b));
            }
        }
    }
    if levels == 0 {
        return Ok(None);
    }
    let [a, b] = halve_curve(controls, budget)?;
    let Some(left) = parity_through(&a, query, at, axis, levels - 1, budget)? else {
        return Ok(None);
    };
    Ok(parity_through(&b, query, at, axis, levels - 1, budget)?.map(|right| left ^ right))
}
