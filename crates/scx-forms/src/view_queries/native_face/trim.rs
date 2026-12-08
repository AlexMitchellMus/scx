// Written for solidcorex. Apache-2.0.
// Ported from solidcore `.../eval/forms_view_queries/native_face/trim.rs` and the ops wrapper
// `solidcore_ops::forms_view_queries::pcurve_pieces` (pin ba1011fe0d, #26471). Changes: the
// pcurve is scx's `NurbsCurve<2>` (the pin's record `Curve2` spline kinds), so the wrapper's
// size, degree and domain checks and the restriction are one function, [`restrict_trim`];
// the restriction is `guide_curves::restrict_pieces` (the pin's `restrict_bezier_spans`).
//! A trim's homogeneous restrictions start at the stored B-spline, before knot insertion.
//! Selection uses the enclosures; the nominal coefficients are for callers that accept an
//! approximation and for fast paths proved to be single points.

use scx_num::budget::Budget;
use scx_num::expansion::Expansion;
use scx_num::interval::Ivl;
use scx_nurbs::NurbsCurve;

use super::{Control, Homogeneous, MAX_CONTROLS, MAX_DEGREE, Result, bad, enclosure, ivl, spend};
use crate::error::FormsError;
use crate::guide_curves::restrict_pieces;

/// One oriented Bernstein restriction of a trim in native uv, homogeneous `[w u, w v, 0, w]`.
#[derive(Clone, Debug)]
pub struct TrimPiece {
    pub(super) nominal: Vec<Homogeneous>,
    pub(super) bounds: Option<Vec<Control>>,
}

impl TrimPiece {
    pub(super) const fn stored(nominal: Vec<Homogeneous>) -> Self {
        Self {
            nominal,
            bounds: None,
        }
    }

    /// The straight piece from `start` to `end` in uv, each end an outward enclosure of its
    /// coordinates: a degree-1 restriction whose nominal ends are the enclosures' midpoints.
    ///
    /// # Errors
    ///
    /// [`FormsError::Invalid`] for an end that is not finite.
    pub fn segment(start: [Ivl; 2], end: [Ivl; 2]) -> Result<Self> {
        let ends = [start, end];
        if ends.iter().flatten().any(|x| !x.is_finite() || x.lo > x.hi) {
            return Err(bad("unresolved native Form trim endpoint"));
        }
        let bounds: Vec<Control> = ends
            .iter()
            .map(|[u, v]| [*u, *v, ivl::ZERO, ivl::at(1.0)])
            .collect();
        let nominal: Vec<Homogeneous> = ends
            .iter()
            .map(|[u, v]| {
                [
                    u.mid().clamp(u.lo, u.hi),
                    v.mid().clamp(v.lo, v.hi),
                    0.0,
                    1.0,
                ]
            })
            .collect();
        let exact = ends.iter().flatten().all(|x| x.lo == x.hi);
        Ok(Self {
            nominal,
            bounds: (!exact).then_some(bounds),
        })
    }

    /// The piece with its parameter reversed, its enclosure too.
    pub fn reverse(&mut self) {
        self.nominal.reverse();
        if let Some(bounds) = &mut self.bounds {
            bounds.reverse();
        }
    }

    /// The nominal uv controls, for scalar consumers.
    #[must_use]
    pub fn nominal_controls(&self) -> &[Homogeneous] {
        &self.nominal
    }

    /// The enclosures of the controls, `None` where the nominal controls are exact.
    #[must_use]
    pub fn bounds(&self) -> Option<&[Control]> {
        self.bounds.as_deref()
    }

    pub(super) fn end(&self, first: bool) -> Result<TrimEndpoint> {
        let i = if first {
            0
        } else {
            self.nominal.len().saturating_sub(1)
        };
        let h = *self
            .nominal
            .get(i)
            .ok_or_else(|| bad("missing native trim endpoint"))?;
        let bound = self
            .bounds
            .as_ref()
            .and_then(|b| b.get(i))
            .copied()
            .unwrap_or_else(|| h.map(ivl::at));
        if h.iter().any(|x| !x.is_finite()) || h[3] < f64::MIN_POSITIVE {
            return Err(bad("invalid Form trim endpoint"));
        }
        let p = [h[0] / h[3], h[1] / h[3]];
        if p.iter().any(|x| !x.is_finite()) {
            return Err(bad("unresolved native Form trim endpoint"));
        }
        let uv = [bound[0], bound[1]].map(|x| x.div_ulp(bound[3]));
        if uv.iter().any(|b| !b.is_finite()) {
            return Err(bad("unresolved native Form trim endpoint"));
        }
        let nominal = [
            p[0].clamp(uv[0].lo, uv[0].hi),
            p[1].clamp(uv[1].lo, uv[1].hi),
        ];
        Ok(TrimEndpoint {
            nominal,
            uv,
            hom: bound,
        })
    }
}

/// A stored pcurve end. Its nominal uv may serve as a connector only together with its
/// original homogeneous enclosure.
#[derive(Clone, Copy, Debug)]
pub struct TrimEndpoint {
    pub(super) nominal: [f64; 2],
    pub(super) uv: [Ivl; 2],
    hom: Control,
}

impl From<[f64; 2]> for TrimEndpoint {
    fn from([x, y]: [f64; 2]) -> Self {
        Self {
            nominal: [x, y],
            uv: [x, y].map(ivl::at),
            hom: [x, y, 0.0, 1.0].map(ivl::at),
        }
    }
}

impl TrimEndpoint {
    /// Whether the two ends are certainly the same uv.
    pub(super) fn same(self, other: Self) -> bool {
        if self
            .uv
            .into_iter()
            .zip(other.uv)
            .all(|(a, b)| a.lo == a.hi && a.lo == b.lo && a.lo == b.hi)
        {
            return true;
        }
        // Equal rational ends need no connector even where their common Cartesian
        // coordinate is not a double.
        if self.hom.iter().chain(&other.hom).any(|v| v.lo != v.hi) {
            return false;
        }
        self.hom.into_iter().zip(other.hom).take(2).all(|(a, b)| {
            Expansion::of(a.lo)
                .mul(&Expansion::of(other.hom[3].lo))
                .sub(&Expansion::of(b.lo).mul(&Expansion::of(self.hom[3].lo)))
                .sign()
                == 0
        })
    }

    pub(super) const fn connector_control(self) -> Control {
        [self.uv[0], self.uv[1], ivl::ZERO, ivl::at(1.)]
    }
}

/// `curve`'s homogeneous controls `[w u, w v, 0, w]`, weight 1 where it is polynomial.
fn homogeneous(curve: &NurbsCurve<2>) -> Vec<Homogeneous> {
    match (curve.weighted_points(), curve.weights()) {
        (Some(wp), Some(w)) => wp
            .iter()
            .zip(w)
            .map(|(p, &w)| [p[0], p[1], 0.0, w])
            .collect(),
        _ => curve
            .points()
            .iter()
            .map(|p| [p[0], p[1], 0.0, 1.0])
            .collect(),
    }
}

/// Restrict a stored pcurve to its edge's interval `range` (clamped to the curve's domain:
/// past its end knots a pcurve adds only its constant end) as oriented Bernstein pieces.
///
/// The `i`th Bernstein coefficient on `[a, b]` is the blossom with `p - i` copies of `a` and
/// `i` of `b`; evaluating it in intervals from the original knot span covers both interior
/// insertion and partial-span rounding.
///
/// # Errors
///
/// [`FormsError::Invalid`] past [`MAX_CONTROLS`] or [`MAX_DEGREE`], for a range that is not
/// finite or not increasing inside the domain, a weight under the least normal, or a
/// coefficient the enclosure cannot resolve; [`FormsError::Exhausted`] when the budget runs
/// out.
pub fn restrict_trim(
    curve: &NurbsCurve<2>,
    range: [f64; 2],
    budget: &mut Budget,
) -> Result<Vec<TrimPiece>> {
    let knots = curve.knots();
    let n = curve.points().len();
    let p = curve.degree();
    if n > MAX_CONTROLS || knots.len() > MAX_CONTROLS {
        return Err(bad("raw Form pcurve exceeds its borrowed-size budget"));
    }
    if p == 0 || p > MAX_DEGREE || n <= p {
        return Err(bad("invalid raw Form pcurve coefficient shape"));
    }
    spend(budget, 4 * n + knots.len())?;
    let domain = [
        *knots
            .get(p)
            .ok_or_else(|| bad("missing pcurve start knot"))?,
        *knots.get(n).ok_or_else(|| bad("missing pcurve end knot"))?,
    ];
    let range =
        clamp_trim_range(range, domain).ok_or_else(|| bad("invalid raw Form pcurve domain"))?;
    let controls = homogeneous(curve);
    spend(budget, knots.len() + n)?;
    let lifted = lift(curve, &controls)?;
    let pieces = restrict_pieces(&lifted, range, budget)?;
    let mut out: Vec<TrimPiece> = Vec::with_capacity(pieces.len());
    let mut total = 0usize;
    for piece in pieces {
        let [a, b] = piece.parameter;
        let k = knots
            .partition_point(|&x| x <= a)
            .checked_sub(1)
            .ok_or_else(|| bad("missing native trim span"))?;
        if k < p
            || k >= n
            || knots.get(k + 1).is_none_or(|&end| end < b)
            || piece.controls.len() != p + 1
        {
            return Err(bad("native trim spans lost their parameter range"));
        }
        total = total.saturating_add(p + 1);
        if total > MAX_CONTROLS {
            return Err(bad(
                "native Form trim exceeds its source coefficient budget",
            ));
        }
        let source = controls
            .get(k - p..=k)
            .ok_or_else(|| bad("missing native trim coefficients"))?;
        let (first, left) = knots
            .get(k - p..=k)
            .and_then(|ks| ks.split_first())
            .ok_or_else(|| bad("missing native trim start knots"))?;
        let right = knots
            .get(k + 1..=k + p)
            .ok_or_else(|| bad("missing native trim end knots"))?;
        // Multiplicity p on either side of an uncut span already makes it Bernstein.
        let span = if left.iter().all(|&x| x == a) && right.iter().all(|&x| x == b) {
            TrimPiece::stored(source.to_vec())
        } else {
            spend(budget, 8 * (p + 1).pow(3))?;
            let row: Vec<Control> = source.iter().map(|h| h.map(ivl::at)).collect();
            let mut nominal = piece.controls;
            let mut enclosed = Vec::with_capacity(p + 1);
            for (i, h) in nominal.iter_mut().enumerate() {
                let bound = enclosure::de_boor(row.clone(), knots, k, |level| {
                    [if level > p - i { b } else { a }; 2]
                })?;
                if bound.iter().any(|v| !v.is_finite()) || bound[3].lo <= 0. {
                    return Err(bad("unresolved native trim coefficient"));
                }
                for (x, r) in h.iter_mut().zip(bound) {
                    *x = x.clamp(r.lo, r.hi);
                }
                enclosed.push(bound);
            }
            let exact = nominal
                .iter()
                .zip(&enclosed)
                .all(|(a, b)| a.iter().zip(b).all(|(x, r)| *x == r.lo && *x == r.hi));
            TrimPiece {
                nominal,
                bounds: (!exact).then_some(enclosed),
            }
        };
        // A knot of multiplicity p + 1 would allow a jump; a stored edge has no vertex there
        // to allow one.
        if *first == a
            && let Some(previous) = out.last()
            && !previous.end(false)?.same(span.end(true)?)
        {
            return Err(bad(
                "native Form pcurve is discontinuous at an internal knot",
            ));
        }
        out.push(span);
    }
    Ok(out)
}

/// `range` clamped to the active domain (the pin's `ray_spline::clamp_trim_range`).
fn clamp_trim_range(range: [f64; 2], [low, high]: [f64; 2]) -> Option<[f64; 2]> {
    (low.is_finite() && high.is_finite() && low < high && range.iter().all(|t| t.is_finite()))
        .then(|| range.map(|t| t.clamp(low, high)))
}

/// The pcurve as a curve in the `z = 0` plane, its homogeneous controls kept bit for bit.
fn lift(curve: &NurbsCurve<2>, controls: &[Homogeneous]) -> Result<NurbsCurve<3>> {
    let knots = curve.knot_vector().clone();
    let lifted = if curve.weights().is_some() {
        NurbsCurve::from_homogeneous(
            knots,
            controls.iter().map(|h| [h[0], h[1], 0.0]).collect(),
            controls.iter().map(|h| h[3]).collect(),
        )
    } else {
        NurbsCurve::new(
            knots,
            curve.points().iter().map(|p| [p[0], p[1], 0.0]).collect(),
            None,
        )
    };
    lifted.map_err(FormsError::from)
}
