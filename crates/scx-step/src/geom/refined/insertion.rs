// Written for solidcorex. Apache-2.0.
//! Exact knot insertion for one quadratic or cubic basis function at a time.

use super::{Fault, Instance, MAX_NODES, Q, Result, list};

/// A local function of degree p has p + 2 knots, counting repeats. Only a
/// domain end may occur p + 1 times. Visit the runs without allocating.
fn support(
    e: &Instance,
    n: usize,
    p: usize,
    mut visit: impl FnMut(usize, usize) -> Result<()>,
) -> Result<()> {
    let Some([_, degree, ids, mult]) = e.record("LOCAL_B_SPLINE") else {
        return Err(Fault::Support);
    };
    if degree.as_i64().and_then(|d| usize::try_from(d).ok()) != Some(p) {
        return Err(Fault::Unsupported);
    }
    let (ids, mult) = (list(ids)?, list(mult)?);
    let mut left = p + 2;
    if !(2..=left).contains(&ids.len()) || mult.len() != ids.len() {
        return Err(Fault::Support);
    }
    let mut previous = 0;
    for (id, m) in ids.iter().zip(mult) {
        let i = usize::try_from(id.as_i64().ok_or(Fault::Support)?).map_err(|_| Fault::Support)?;
        let m = usize::try_from(m.as_i64().ok_or(Fault::Support)?).map_err(|_| Fault::Support)?;
        let limit = p + usize::from(i == 1 || i == n);
        if i <= previous || i > n || !(1..=limit).contains(&m) {
            return Err(Fault::Support);
        }
        left = left.checked_sub(m).ok_or(Fault::Support)?;
        visit(i - 1, m)?;
        previous = i;
    }
    if left != 0 {
        return Err(Fault::Support);
    }
    Ok(())
}

/// A common axis takes the largest multiplicity at each interior knot.
/// Before any allocation, the distinct grid already fits `MAX_NODES` and
/// the other axis has at least two knots.
pub(super) struct Plan {
    degree: usize,
    copies: [u8; MAX_NODES / 2],
    pub(super) count: usize,
}

impl Plan {
    pub(super) fn new(distinct: usize, degree: usize) -> Self {
        // With simple interior knots, two clamped ends give n + 2p knots
        // with repetition and hence n + p - 1 coefficients.
        Self {
            degree,
            copies: [1; MAX_NODES / 2],
            count: distinct + degree - 1,
        }
    }

    pub(super) fn include(&mut self, e: &Instance, n: usize) -> Result<()> {
        support(e, n, self.degree, |i, m| {
            if i != 0 && i + 1 != n {
                let copies = self.copies.get_mut(i).ok_or(Fault::Size)?;
                let m = u8::try_from(m).map_err(|_| Fault::Support)?;
                if m > *copies {
                    self.count += usize::from(m - *copies);
                    *copies = m;
                }
            }
            Ok(())
        })
    }

    pub(super) fn axis(&self, knots: &[f64]) -> Axis {
        let mut mult = Vec::with_capacity(knots.len());
        let mut inner = Vec::with_capacity(self.count + self.degree - 1);
        for (i, (&x, &copies)) in knots.iter().zip(&self.copies).enumerate() {
            let end = i == 0 || i + 1 == knots.len();
            let m = if end {
                self.degree + 1
            } else {
                usize::from(copies)
            };
            mult.push(m);
            // Consecutive windows of p inner knots index the coefficients.
            inner.extend(core::iter::repeat_n(x, m - usize::from(end)));
        }
        Axis {
            degree: self.degree,
            mult,
            inner,
        }
    }
}

pub(super) struct Axis {
    pub(super) degree: usize,
    pub(super) mult: Vec<usize>,
    inner: Vec<f64>,
}

fn local<const N: usize>(e: &Instance, knots: &[f64]) -> Result<[f64; N]> {
    let mut out = [0.0; N];
    let mut rest = out.as_mut_slice();
    support(e, knots.len(), N - 2, |i, m| {
        let (copies, tail) = std::mem::take(&mut rest)
            .split_at_mut_checked(m)
            .ok_or(Fault::Support)?;
        copies.fill(*knots.get(i).ok_or(Fault::Support)?);
        rest = tail;
        Ok(())
    })?;
    Ok(out)
}

impl Axis {
    /// The coefficients of the local function `e` along this axis, each told to `made` before the
    /// next is worked out: knots far apart in size make them long, and slow.
    pub(super) fn coefficients<E: From<Fault>>(
        &self,
        e: &Instance,
        knots: &[f64],
        mut made: impl FnMut(&Q) -> core::result::Result<(), E>,
    ) -> core::result::Result<Vec<Q>, E> {
        let mut told = |c: Result<Q>| {
            let c = c?;
            made(&c)?;
            Ok(c)
        };
        match self.degree {
            2 => {
                let k = local(e, knots)?;
                let pairs = self.inner.array_windows();
                pairs.map(|&pair| told(insert(k, pair))).collect()
            }
            3 => {
                let k = local(e, knots)?;
                let triples = self.inner.array_windows();
                triples.map(|&triple| told(cubic(k, triple))).collect()
            }
            _ => Err(Fault::Unsupported.into()),
        }
    }
}

/// The Boehm insertion factor (x - a)/(b - a), also used with reversed ends.
fn fraction(x: f64, a: f64, b: f64) -> Result<Q> {
    let start = Q::from_f64(a)?;
    let span = Q::from_f64(b)?.try_sub(&start)?;
    Ok(Q::from_f64(x)?.try_sub(&start)?.try_div(&span)?)
}

/// Oslo knot insertion, specialized to degree two. For the target basis
/// with inner knots x,y, apply the two de Boor steps to a single unit
/// coefficient. No local knot lies strictly between x and y. On the first
/// and last span only one path survives, on the middle span both do.
/// Empty spans are skipped, including at a clamped end or a double knot.
fn insert([a, b, c, d]: [f64; 4], [x, y]: [f64; 2]) -> Result<Q> {
    if x < a || y > d {
        return Ok(Q::zero());
    }
    if y <= b && a < b {
        return Ok(fraction(x, a, b)?.try_mul(&fraction(y, a, c)?)?);
    }
    if x >= c && c < d {
        return Ok(fraction(x, d, c)?.try_mul(&fraction(y, d, b)?)?);
    }
    if b < c && b <= x && y <= c {
        let left = fraction(x, c, b)?.try_mul(&fraction(y, a, c)?)?;
        let right = fraction(x, b, c)?.try_mul(&fraction(y, d, b)?)?;
        return Ok(left.try_add(&right)?);
    }
    Err(Fault::Support)
}

/// Boehm insertion for one cubic coefficient. The three consecutive inner
/// knots of the target function identify it even at a triple knot. Insert
/// just the missing copies of those knots into the local function. A knot
/// outside the triple cannot alter its coefficient: it changes only an
/// outer knot of the target, with factor one. Once all three are present,
/// the coefficient is one for the matching middle triple and zero otherwise.
///
/// Each split adds a missing copy and drops one end. If a needed copy is
/// dropped it is now at or beyond an end and that branch contributes zero.
/// Thus there are at most three splits on a path, independent of grid size.
fn cubic(local @ [a, b, c, d, e]: [f64; 5], target @ [x, _, z]: [f64; 3]) -> Result<Q> {
    if x < a || z > e {
        return Ok(Q::zero());
    }
    if target == [b, c, d] {
        return Ok(Q::one());
    }
    let Some(&t) = target.iter().find(|&t| {
        local.iter().filter(|k| *k == t).count() < target.iter().filter(|k| *k == t).count()
    }) else {
        return Ok(Q::zero());
    };
    if t <= a || t >= e {
        return Ok(Q::zero());
    }
    let mut split = [a, b, c, d, e, t];
    split.sort_unstable_by(f64::total_cmp);
    let [_, i, j, k, l, _] = split;
    let mut left = cubic([a, i, j, k, l], target)?;
    let mut right = cubic([i, j, k, l, e], target)?;
    if !left.is_zero() && t < d {
        left = left.try_mul(&fraction(t, a, d)?)?;
    }
    if !right.is_zero() && t > b {
        right = right.try_mul(&fraction(t, e, b)?)?;
    }
    Ok(left.try_add(&right)?)
}
