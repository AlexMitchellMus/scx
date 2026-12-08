// Written for solidcorex. Apache-2.0.
// Ported from solidcore `.../eval/forms_view_queries/native_face/enclosure.rs` (pin ba1011fe0d,
// #26471). Changes: see the parent module.
//! Outward bounds for trim and native join certificates: Bernstein extraction of a knot span
//! by the interval blossom, applied once per control line, and a chart span's bounds over a
//! parameter box evaluated directly from the stored net.

use scx_num::budget::Budget;
use scx_num::interval::Ivl;

use super::bernstein::halve_curve;
use super::prepare::TensorNet;
use super::{
    Control, Homogeneous, MAX_CONTROLS, MAX_DEGREE, Result, bad, disjoint, ivl, spend, zip,
};

/// Whether an enclosed trim certainly misses the closed `rect` (left, bottom, right, top in
/// uv), halving it up to 12 times.
pub(super) fn curve_clear(
    controls: &[Control],
    rect: [f64; 4],
    budget: &mut Budget,
    depth: usize,
) -> Result<bool> {
    spend(budget, controls.len())?;
    let mut bounds: Option<[Ivl; 2]> = None;
    for &[x, y, _, w] in controls {
        let p = [x.div_ulp(w), y.div_ulp(w)];
        if w.lo <= 0.0 || p.iter().any(|v| !v.is_finite()) {
            return Err(bad("unresolved Form trim clearance bound"));
        }
        bounds = Some(bounds.map_or(p, |old| zip(old, p, Ivl::hull)));
    }
    let [x, y] = bounds.ok_or_else(|| bad("empty Form trim clearance bound"))?;
    if disjoint([x.lo, y.lo, x.hi, y.hi], rect) {
        return Ok(true);
    }
    if depth >= 12 || (rect[0] <= x.lo && x.hi <= rect[2] && rect[1] <= y.lo && y.hi <= rect[3]) {
        return Ok(false);
    }
    let [a, b] = halve_curve(controls, budget)?;
    Ok(curve_clear(&a, rect, budget, depth + 1)? && curve_clear(&b, rect, budget, depth + 1)?)
}

/// A closed rectangle inside one non-empty knot span of the net. De Boor's algorithm runs
/// directly on the stored coefficients over the whole parameter interval, so every discarded
/// preimage has its own certificate from the original data.
pub(super) struct ChartSpan<'a> {
    net: &'a TensorNet,
    ends: [usize; 2],
}

impl<'a> ChartSpan<'a> {
    pub(super) fn new(net: &'a TensorNet, uv: [[f64; 2]; 2]) -> Result<Self> {
        let [nu, nv] = net.count;
        if nu.checked_mul(nv) != Some(net.ctrl.len()) || net.ctrl.len() > MAX_CONTROLS {
            return Err(bad("invalid Form join source coefficient count"));
        }
        let mut ends = [0; 2];
        for ((((&range, knots), &degree), &count), end) in uv
            .iter()
            .zip(&net.knots)
            .zip(&net.degree)
            .zip(&net.count)
            .zip(&mut ends)
        {
            let k = knots
                .partition_point(|&v| v <= range[0])
                .checked_sub(1)
                .ok_or_else(|| bad("missing Form join knot span"))?;
            if !(1..=MAX_DEGREE).contains(&degree)
                || k < degree
                || k >= count
                || knots.get(k + 1).is_none_or(|&b| range[1] > b)
            {
                return Err(bad("invalid Form join native knot span"));
            }
            *end = k;
        }
        Ok(Self { net, ends })
    }

    pub(super) fn bounds(&self, uv: [[f64; 2]; 2], budget: &mut Budget) -> Result<[Ivl; 3]> {
        let rows = self.u_rows(uv[0], budget)?;
        self.v_bounds(rows, uv[1], budget)
    }

    /// Every v restriction above this u interval reads the same row enclosures.
    pub(super) fn u_rows(&self, range: [f64; 2], budget: &mut Budget) -> Result<Vec<Control>> {
        let [p, q] = self.net.degree;
        let [nu, _] = self.net.count;
        let [u, v] = self.ends;
        spend(budget, 8 * (q + 1) * (p + 1) * (p + 1))?;
        let mut rows = Vec::with_capacity(q + 1);
        for j in v - q..=v {
            let start = j * nu + u - p;
            let source = self
                .net
                .ctrl
                .get(start..=start + p)
                .ok_or_else(|| bad("missing Form join source row"))?;
            let row = source.iter().map(|h| h.map(ivl::at)).collect();
            rows.push(de_boor(row, &self.net.knots[0], u, |_| range)?);
        }
        Ok(rows)
    }

    pub(super) fn v_bounds(
        &self,
        rows: Vec<Control>,
        range: [f64; 2],
        budget: &mut Budget,
    ) -> Result<[Ivl; 3]> {
        let q = self.net.degree[1];
        spend(budget, 8 * (q + 1) * (q + 1))?;
        let [x, y, z, w] = de_boor(rows, &self.net.knots[1], self.ends[1], |_| range)?;
        let result = [x, y, z].map(|v| v.div_ulp(w));
        if w.lo <= 0.0 || result.iter().any(|v| !v.is_finite()) {
            return Err(bad("native Form join rational bound is unresolved"));
        }
        Ok(result)
    }
}

/// A nominal coefficient and its outward enclosure.
#[derive(Clone, Copy, Default)]
pub(super) struct Coefficient {
    pub(super) nominal: Homogeneous,
    pub(super) bounds: Control,
}

impl Coefficient {
    fn stored(nominal: Homogeneous) -> Self {
        Self {
            bounds: nominal.map(ivl::at),
            nominal,
        }
    }

    /// `nominal` clamped into `bounds` (their middle where it is not finite).
    fn bounded(nominal: Homogeneous, bounds: Control) -> Self {
        let nominal = zip(nominal, bounds, |value, bound| {
            if value.is_finite() {
                value.max(bound.lo).min(bound.hi)
            } else {
                bound.lo.midpoint(bound.hi)
            }
        });
        Self { nominal, bounds }
    }
}

/// The Bernstein extraction rows of one knot span. They depend only on the axis's knots, so
/// the same rows serve every control line of the net rather than a blossom per coefficient.
pub(super) struct Extraction {
    pub(super) range: [f64; 2],
    start: usize,
    weights: Vec<Vec<(f64, Ivl)>>,
}

impl Extraction {
    pub(super) fn spans(
        knots: &[f64],
        degree: usize,
        count: usize,
        [low, high]: [f64; 2],
        budget: &mut Budget,
    ) -> Result<Vec<Self>> {
        let mut spans = Vec::new();
        for (k, pair) in knots.windows(2).enumerate().take(count).skip(degree) {
            let &[a, b] = pair else {
                return Err(bad("missing Form extraction span"));
            };
            let range = [a.max(low), b.min(high)];
            if range[0] >= range[1] {
                continue;
            }
            let n = degree + 1;
            let mut weights = Vec::with_capacity(n);
            for i in 0..n {
                let mut row = Vec::with_capacity(n);
                // The blossom of the identity basis, four basis functions at a time through
                // the same homogeneous evaluator.
                for block in (0..n).step_by(4) {
                    spend(budget, 10 * n * n)?;
                    let identity = (0..n)
                        .map(|j| {
                            Coefficient::stored(core::array::from_fn(|lane| {
                                f64::from(u8::from(j == block + lane))
                            }))
                        })
                        .collect();
                    let out = blossom(
                        identity,
                        knots,
                        k,
                        |level| {
                            [if level > degree - i {
                                range[1]
                            } else {
                                range[0]
                            }; 2]
                        },
                        |left, right, parameter, a, b, t| {
                            // A representative from the source knots beside the interval;
                            // both factors are formed directly, for a small coefficient
                            // beside a large weight.
                            let alpha = (parameter - a) / (b - a);
                            let beta = (b - parameter) / (b - a);
                            let nominal =
                                zip(left.nominal, right.nominal, |x, y| x * beta + y * alpha);
                            Coefficient::bounded(nominal, blend(left.bounds, right.bounds, t))
                        },
                    )?;
                    row.extend(out.nominal.into_iter().zip(out.bounds).take(n - block));
                }
                weights.push(row);
            }
            spans.push(Self {
                range,
                start: k - degree,
                weights,
            });
        }
        Ok(spans)
    }

    fn apply(&self, source: &[Coefficient], budget: &mut Budget) -> Result<Vec<Coefficient>> {
        let n = self.weights.len();
        let source = source
            .get(self.start..self.start + n)
            .ok_or_else(|| bad("missing Form extraction source row"))?;
        spend(budget, n * (6 * n + 1))?;
        let anchor = *source
            .first()
            .ok_or_else(|| bad("empty Form extraction source"))?;
        let hull = source
            .iter()
            .fold(anchor.bounds, |a, b| zip(a, b.bounds, Ivl::hull));
        let relative: Vec<Control> = source
            .iter()
            .map(|h| zip(h.bounds, anchor.bounds, Ivl::sub_ulp))
            .collect();
        let mut output = Vec::with_capacity(n);
        for weights in &self.weights {
            // The basis is non-negative and sums to one. Translating by a source coefficient
            // before summing keeps a large common offset from amplifying the weights'
            // uncertainty.
            let mut value = anchor.bounds;
            let mut nominal = [0.; 4];
            let mut active = None;
            let mut unique = true;
            for ((&(weight, w), delta), &point) in weights.iter().zip(&relative).zip(source) {
                if w.hi == 0. {
                    continue;
                }
                unique &= active.is_none();
                active = Some(point);
                value = zip(value, *delta, |v, d| v.add_ulp(w.mul_ulp(d)));
                nominal = zip(nominal, point.nominal, |sum, x| sum + weight * x);
            }
            output.push(if unique {
                active.ok_or_else(|| bad("empty Form extraction basis support"))?
            } else {
                Coefficient::bounded(
                    nominal,
                    zip(value, hull, |v, h| ivl::intersect(v, h).unwrap_or(h)),
                )
            });
        }
        Ok(output)
    }

    /// The span applied along u to every v row of the net: one column per output u index.
    pub(super) fn columns(
        &self,
        net: &TensorNet,
        budget: &mut Budget,
    ) -> Result<Vec<Vec<Coefficient>>> {
        let [nu, nv] = net.count;
        let mut columns: Vec<_> = self
            .weights
            .iter()
            .map(|_| Vec::with_capacity(nv))
            .collect();
        for row in net.ctrl.chunks_exact(nu) {
            spend(budget, row.len())?;
            let source: Vec<_> = row.iter().copied().map(Coefficient::stored).collect();
            for (column, h) in columns.iter_mut().zip(self.apply(&source, budget)?) {
                column.push(h);
            }
        }
        Ok(columns)
    }

    /// The span applied along v to the u columns: one tile, u fastest.
    pub(super) fn tile(
        &self,
        columns: &[Vec<Coefficient>],
        budget: &mut Budget,
    ) -> Result<Vec<Coefficient>> {
        let nu = columns.len();
        let mut result = vec![Coefficient::default(); nu * self.weights.len()];
        for (i, column) in columns.iter().enumerate() {
            for (out, h) in result
                .iter_mut()
                .skip(i)
                .step_by(nu)
                .zip(self.apply(column, budget)?)
            {
                *out = h;
            }
        }
        Ok(result)
    }
}

/// De Boor's algorithm on enclosures at the parameter intervals `argument(level)`.
pub(super) fn de_boor(
    row: Vec<Control>,
    knots: &[f64],
    span: usize,
    argument: impl Fn(usize) -> [f64; 2],
) -> Result<Control> {
    blossom(row, knots, span, argument, |a, b, _, _, _, t| {
        blend(a, b, t)
    })
}

/// The blossom of `row` (the coefficients of knot span `span`) at `argument(level)` for each
/// level, combining pairs with `mix(left, right, low, a, b, t)`.
fn blossom<T: Copy>(
    mut row: Vec<T>,
    knots: &[f64],
    span: usize,
    argument: impl Fn(usize) -> [f64; 2],
    mix: impl Fn(T, T, f64, f64, f64, Ivl) -> T,
) -> Result<T> {
    let degree = row
        .len()
        .checked_sub(1)
        .ok_or_else(|| bad("empty Form join coefficient row"))?;
    let first = span
        .checked_sub(degree)
        .ok_or_else(|| bad("invalid Form join span degree"))?;
    for level in 1..=degree {
        let [low, high] = argument(level);
        for j in (level..=degree).rev() {
            let i = first + j;
            let a = *knots
                .get(i)
                .ok_or_else(|| bad("missing Form join start knot"))?;
            let b = *knots
                .get(i + degree + 1 - level)
                .ok_or_else(|| bad("missing Form join end knot"))?;
            if !(a <= low && low <= high && high <= b && a < b) {
                return Err(bad("invalid Form join knot restriction"));
            }
            let Some([left, right]) = row.get_mut(j - 1..=j) else {
                return Err(bad("missing Form join coefficient pair"));
            };
            if high == a {
                *right = *left;
            } else if low != b {
                let t = ivl::intersect(
                    Ivl::new(low, high)
                        .sub_ulp(ivl::at(a))
                        .div_ulp(ivl::at(b).sub_ulp(ivl::at(a))),
                    ivl::UNIT,
                )
                .ok_or_else(|| bad("unresolved Form join knot ratio"))?;
                *right = mix(*left, *right, low, a, b, t);
            }
        }
    }
    row.last()
        .copied()
        .ok_or_else(|| bad("empty Form join coefficient row"))
}

/// `(1 - t) left + t right` over the parameter interval `t`. The blend is affine in one
/// shared parameter, so its extremes are at the interval's ends, even with a large common
/// translation of the coefficients.
fn blend(left: Control, right: Control, t: Ivl) -> Control {
    let lo = ivl::at(t.lo);
    let hi = ivl::at(t.hi);
    let one = ivl::at(1.);
    let (slo, shi) = (one.sub_ulp(lo), one.sub_ulp(hi));
    zip(left, right, |a, b| {
        let hull = a.hull(b);
        let low = a.mul_ulp(slo).add_ulp(b.mul_ulp(lo));
        let range = if t.lo == t.hi {
            low
        } else {
            low.hull(a.mul_ulp(shi).add_ulp(b.mul_ulp(hi)))
        };
        ivl::intersect(range, hull).unwrap_or(hull)
    })
}

/// `uv` split at a representable middle of `axis`. Both children are evaluated afresh from
/// the stored net at these stored ends.
pub(super) fn children(uv: [[f64; 2]; 2], axis: usize) -> Option<[[[f64; 2]; 2]; 2]> {
    let [lo, hi] = *uv.get(axis)?;
    let cut = lo.midpoint(hi);
    if !(lo < cut && cut < hi) {
        return None;
    }
    let [mut left, mut right] = [uv; 2];
    left.get_mut(axis)?[1] = cut;
    right.get_mut(axis)?[0] = cut;
    Some([left, right])
}
