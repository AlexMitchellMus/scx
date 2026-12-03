// Written for solidcorex. Apache-2.0.
//! Interpolation at given parameters, with end conditions (The NURBS Book §9.2.1, §9.2.2).

use super::FitError;
use super::band::Band;
use super::ends::{End, MAX_END_ORDER, Spline};
use super::knots::{averaging, check_increasing};
use super::param::check_finite;
use crate::{Approach, KnotVector};

/// The curve of `degree` through `data` at the parameters `t`, with the conditions `start`
/// and `end`, on the knot vector [`averaging`] of `t` gives.
///
/// It has `n + 1 + start.order() + end.order()` control points for `n + 1` data points, and
/// every datum is met to rounding: the system is solved by rotations with no pivoting and no
/// normal equations, in `O(n p^2)` work and `O(n p)` storage.
///
/// Errors for fewer than two points, data or parameters that are not finite or not strictly
/// increasing, parameter and point counts that differ, and an end condition the degree
/// cannot hold (an order not below the degree); [`FitError::Overflow`] when the solve of finite
/// data overflows (a control point not finite). For any one parameterisation of the same
/// points, see [`parameters`](super::parameters).
pub fn interpolate<const N: usize>(
    data: &[[f64; N]],
    t: &[f64],
    degree: usize,
    start: &End<N>,
    end: &End<N>,
) -> Result<Spline<N>, FitError> {
    if t.len() != data.len() {
        return Err(FitError::ParameterCount {
            count: t.len(),
            points: data.len(),
        });
    }
    let knots = averaging(t, degree, start.order(), end.order())?;
    interpolate_on(&knots, data, t, start, end)
}

/// The curve through `data` at the parameters `t`, with the conditions `start` and `end`, on
/// the given `knots`.
///
/// The first and last parameter must be the ends of the knots' domain, and the knots must
/// give exactly `n + 1 + start.order() + end.order()` control points. A system without a
/// unique solution (the parameters and knots break the Schoenberg-Whitney condition) is
/// [`FitError::Singular`]; a solve that overflows is [`FitError::Overflow`].
pub fn interpolate_on<const N: usize>(
    knots: &KnotVector,
    data: &[[f64; N]],
    t: &[f64],
    start: &End<N>,
    end: &End<N>,
) -> Result<Spline<N>, FitError> {
    let p = knots.degree();
    if data.len() < 2 {
        return Err(FitError::TooFewPoints {
            count: data.len(),
            needed: 2,
        });
    }
    if t.len() != data.len() {
        return Err(FitError::ParameterCount {
            count: t.len(),
            points: data.len(),
        });
    }
    check_finite(data)?;
    check_increasing(t)?;
    start.check_finite()?;
    end.check_finite()?;
    let order = start.order().max(end.order());
    if order > p {
        return Err(FitError::DegreeTooLow { degree: p, order });
    }
    let (lo, hi) = knots.ends();
    if t.first() != Some(&lo) || t.last() != Some(&hi) {
        return Err(FitError::EndsNotOnDomain);
    }
    let expected = data.len() + start.order() + end.order();
    if knots.point_count() != expected {
        return Err(FitError::KnotCount {
            points: knots.point_count(),
            expected,
        });
    }

    let mut band = Band::<N>::new(expected, p + 1)?;
    let derivative_rows = |at: f64, cond: &End<N>, band: &mut Band<N>| -> Result<(), FitError> {
        if cond.order() == 0 {
            return Ok(());
        }
        let rows = knots.basis_derivs::<{ MAX_END_ORDER + 1 }>(at, Approach::Above)?;
        for (k, d) in cond.derivatives().iter().take(cond.order()).enumerate() {
            let row = rows.row(k + 1).ok_or(FitError::Defect {
                why: "a basis derivative row is missing",
            })?;
            band.push(rows.first(), row, *d)?;
        }
        Ok(())
    };
    let point_row = |u: f64, q: [f64; N], band: &mut Band<N>| -> Result<(), FitError> {
        let basis = knots.basis(u, Approach::Above)?;
        band.push(basis.first(), basis.values(), q)
    };

    let ((q0, qn), (&t0, &tn)) = (
        data.first().zip(data.last()).ok_or(FitError::Defect {
            why: "data went missing",
        })?,
        t.first().zip(t.last()).ok_or(FitError::Defect {
            why: "parameters went missing",
        })?,
    );
    point_row(t0, *q0, &mut band)?;
    derivative_rows(t0, start, &mut band)?;
    for (&u, q) in t.iter().zip(data).skip(1).take(data.len() - 2) {
        point_row(u, *q, &mut band)?;
    }
    derivative_rows(tn, end, &mut band)?;
    point_row(tn, *qn, &mut band)?;
    Spline::solved(knots.clone(), band.solve()?)
}

/// The knot vector of [`interpolate_tangents`]: degree 2 or 3, clamped on `t[0]` and `t[k]`,
/// with `2k + 2` control points for `k + 1` parameters (the pin's `knots_derivs`).
///
/// Degree 2 puts a knot at every interior parameter and one at the middle of every span;
/// degree 3 puts two knots at the thirds of every interior span and one at the middle of
/// each end span (none for two parameters, a Bezier segment).
///
/// Errors for fewer than two parameters, parameters that are not finite or not strictly
/// increasing, and [`FitError::HermiteDegree`] for a degree other than 2 or 3.
pub fn hermite_knots(t: &[f64], degree: usize) -> Result<KnotVector, FitError> {
    if !matches!(degree, 2 | 3) {
        return Err(FitError::HermiteDegree { degree });
    }
    check_increasing(t)?;
    let (&first, &last) =
        t.first()
            .zip(t.last())
            .filter(|_| t.len() >= 2)
            .ok_or(FitError::TooFewPoints {
                count: t.len(),
                needed: 2,
            })?;
    let spans = t.windows(2).filter_map(|w| w.first().zip(w.get(1)));
    let mut knots = vec![first; degree + 1];
    match degree {
        2 => {
            for (i, (&a, &b)) in spans.enumerate() {
                if i > 0 {
                    knots.push(a);
                }
                knots.push(0.5 * (a + b));
            }
        }
        3 => {
            let last_span = t.len() - 2;
            if last_span > 0 {
                for (i, (&a, &b)) in spans.enumerate() {
                    if i == 0 || i == last_span {
                        knots.push(0.5 * (b + a));
                    } else {
                        knots.push(2.0 / 3.0 * a + 1.0 / 3.0 * b);
                        knots.push(1.0 / 3.0 * a + 2.0 / 3.0 * b);
                    }
                }
            }
        }
        _ => return Err(FitError::HermiteDegree { degree }),
    }
    knots.extend(core::iter::repeat_n(last, degree + 1));
    Ok(KnotVector::new(degree, knots)?)
}

/// The curve of `degree` 2 or 3 through `data` at the parameters `t` with the first
/// derivative `tangents[k]` at every `t[k]` (The NURBS Book §9.2.4; the pin's
/// `interp_first_derivs_and_knots`), on [`hermite_knots`]: `2n + 2` control points for
/// `n + 1` points, every point and derivative met to rounding by one banded solve.
///
/// Errors as [`interpolate_on`], plus [`FitError::ParameterCount`] when the tangents do not
/// match the points and [`FitError::HermiteDegree`] for a degree other than 2 or 3.
pub fn interpolate_tangents<const N: usize>(
    data: &[[f64; N]],
    tangents: &[[f64; N]],
    t: &[f64],
    degree: usize,
) -> Result<Spline<N>, FitError> {
    for count in [t.len(), tangents.len()] {
        if count != data.len() {
            return Err(FitError::ParameterCount {
                count,
                points: data.len(),
            });
        }
    }
    check_finite(data)?;
    if tangents.iter().any(|d| !d.iter().all(|x| x.is_finite())) {
        return Err(FitError::NotFinite { index: usize::MAX });
    }
    let knots = hermite_knots(t, degree)?;
    let mut band = Band::<N>::new(knots.point_count(), degree + 1)?;
    for ((&u, q), d) in t.iter().zip(data).zip(tangents) {
        let rows = knots.basis_derivs::<2>(u, Approach::Above)?;
        let derivative = rows.row(1).ok_or(FitError::Defect {
            why: "a basis derivative row is missing",
        })?;
        let value = rows.row(0).ok_or(FitError::Defect {
            why: "a basis row is missing",
        })?;
        band.push(rows.first(), value, *q)?;
        band.push(rows.first(), derivative, *d)?;
    }
    Spline::solved(knots, band.solve()?)
}
